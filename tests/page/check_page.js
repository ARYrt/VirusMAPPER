// Drives the window's page in a real browser and reads back what a person would
// see. Run by tests/test_gui.py; by hand:
//
//     virusmapper gui --mode serve            (prints the address)
//     node tests/page/check_page.js ADDRESS [SCREENSHOT_FOLDER]
//
// Needs Playwright with Chromium. Exits non-zero on the first wrong thing.
const { chromium } = require("playwright");
const path = require("path");
const assert = require("assert");

const [address, shots] = process.argv.slice(2);

(async () => {
  const browser = await chromium.launch(process.env.VM_CHROMIUM ? { executablePath: process.env.VM_CHROMIUM } : {});
  const page = await browser.newPage({ viewport: { width: 1200, height: 820 }, deviceScaleFactor: 2 });
  const problems = [];
  page.on("pageerror", (error) => problems.push("page error: " + error.message));
  page.on("console", (message) => { if (message.type() === "error") problems.push("console: " + message.text()); });
  page.on("request", (request) => { if (!request.url().startsWith("http://127.0.0.1:") && !request.url().startsWith("data:")) problems.push("left this computer: " + request.url()); });
  const shot = async (name) => { if (shots) await page.screenshot({ path: path.join(shots, name + ".png") }); };
  const notice = async (where) => {
    const visible = await page.locator("#notice").isVisible();
    assert(visible && /EPPO PM 7\/151/.test(await page.locator("#notice").innerText()), "the notice is not visible on " + where);
    const box = await page.locator("#notice").boundingBox();
    assert(box.y >= 0 && box.y + box.height <= 821, "the notice is off the screen on " + where);
  };
  const run = async (sample) => {
    await page.click('.nav-item:has-text("New analysis")');
    await page.click("#sample-demo_" + sample);
    await page.waitForSelector("#start:not([disabled])");
    await notice("New analysis");
    if (sample === "divergent") { await page.mouse.move(700, 640); await shot("window-new"); }
    await page.click("#start");
    await page.waitForSelector(".loader-stage svg");
    await notice("Running");
    if (sample === "divergent") { await page.waitForTimeout(900); await shot("window-running"); }
    await page.waitForSelector(".headline", { timeout: 60000 });
    await page.mouse.move(700, 60);
    await page.waitForTimeout(400);
    await notice("Result");
    await shot("window-result-" + sample);
    return page.locator("#content").innerText();
  };

  await page.goto(address);
  await page.waitForSelector("#start");
  assert(!page.url().includes("t="), "the token stayed in the address");
  assert(await page.locator("#start").isDisabled(), "a run could start with nothing chosen");

  const divergent = await run("divergent");
  const row = await page.locator("#rows tr").first().innerText();
  for (const needle of ["Weak signal", "86.2%", "Below species level", "genus Potyvirus"]) assert(row.includes(needle), "the divergent row lacks " + needle + ": " + row);
  assert.strictEqual(await page.locator("#rows tr b").first().innerText(), "Something in the genus Potyvirus");
  assert(/NOT of Potato virus Y/.test(divergent), "the species caveat is missing");
  assert(/Read-distribution score/.test(divergent) && /not a probability of infection/.test(divergent), "the score is not explained");

  const positive = await run("positive");
  assert(/We detected something matching 2 references/.test(positive), positive);
  assert.strictEqual(await page.locator("#rows tr").count(), 2);
  assert(!/\bnull\b|undefined|NaN/.test(positive), "a missing value reached the page");

  const negative = await run("negative");
  assert(/not evidence that the sample is free of viruses/.test(negative), "an empty result reads as a clean sample");

  await page.click('.nav-item:has-text("History")');
  await page.waitForSelector(".history .row");
  const history = await page.locator(".history").innerText();
  for (const needle of ["1 weak signal", "86.2% identity", "Below species level", "2 signals detected", "No alignment"]) assert(history.includes(needle), "History lacks " + needle);
  await notice("History"); await shot("window-history");

  await page.click('.nav-item:has-text("Databases")');
  assert(/Not a screening database/.test((await page.locator("#content").innerText()).replace(/\s+/g, " ")), "the demo database is not labelled");
  await notice("Databases"); await shot("window-databases");

  await page.click('.nav-item:has-text("About")');
  const about = await page.locator("#content").innerText();
  for (const name of ["Claude and Ary Rivillas", "Pablo Gutierrez", "Mauricio Marin", "Yuliana Gallo", "Daniel Tejada", "Andrea Restrepo", "Susana Giraldo", "COL0001119", "1101-805-62787"]) assert(about.includes(name), "About lacks " + name);
  await notice("About"); await shot("window-about");

  for (const text of [divergent, positive, negative, history]) assert(!/infected|diagnosed|virus-free|healthy/i.test(text), "wording: " + text);

  await page.click('.nav-item:has-text("New analysis")');
  await page.click("summary:has-text('Options')");
  await page.fill("input[value='90']", "80");
  await page.keyboard.press("Tab");
  assert(await page.locator("#start").isDisabled(), "a changed threshold did not ask for confirmation");
  await page.check(".callout input");
  assert(await page.locator("#start").isEnabled());

  assert.deepStrictEqual(problems, []);
  await browser.close();
  console.log("the page shows what it should");
})().catch((error) => { console.error(error.message); process.exit(1); });
