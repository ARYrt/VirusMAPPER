// Opens the window in the browser this system has, runs one bundled sample and
// says when each step happens. scripts/capture_window.py photographs the screen
// meanwhile.
//
//     node scripts/capture_window.js ADDRESS CHANNEL WIDTH HEIGHT [READS1 READS2]
//
// With two files of reads it takes the longer tour the teaser needs: a run big
// enough to show several laboratory scenes, a weak result, and the databases.
const { chromium } = require("playwright");
const fs = require("fs");
const os = require("os");
const path = require("path");

const [address, channel, width, height, reads1, reads2] = process.argv.slice(2);
const mark = (name) => console.log(name);
const wait = (ms) => new Promise((done) => setTimeout(done, ms));

// Pulls the rocket up its panel and lets go, as a person would.
async function takeOff(page) {
  const pad = await page.locator("#start").boundingBox();
  const x = pad.x + pad.width * 0.5, y = pad.y + pad.height * 0.85;
  await page.mouse.move(x, y, { steps: 10 });
  await page.mouse.down();
  for (let i = 1; i <= 24; i++) { await page.mouse.move(x, y - pad.height * 0.55 * (i / 24) ** 1.6); await wait(28); }
  await wait(250);
  await page.mouse.up();
}

async function tour(page) {
  await page.click('.nav-item:has-text("New analysis")');
  await page.click("#sample-demo_divergent");
  await page.waitForSelector("#start[aria-disabled=false]");
  await takeOff(page);
  await page.waitForSelector(".loader-stage svg");
  await page.waitForSelector(".headline");
  await page.mouse.move(700, 20);
  mark("weak");
  await wait(2500);
  await page.click('.nav-item:has-text("Databases")');
  mark("databases");
  await wait(2500);
  await page.click('.nav-item:has-text("New analysis")');
  // The page's own state, in place of the system's file dialog.
  await page.evaluate(async (paths) => {
    /* global app, call, viewNew */
    for (const [slot, path] of Object.entries(paths)) app.form[slot] = await call("inspect", { path });
    viewNew();
  }, { r1: reads1, r2: reads2 });
  await takeOff(page);
  await page.waitForSelector(".loader-stage svg");
  mark("long");
  await page.waitForSelector(".headline", { timeout: 180000 });
  mark("long-result");
  await wait(1500);
}

(async () => {
  const profile = fs.mkdtempSync(path.join(os.tmpdir(), "vm-window-"));
  const context = await chromium.launchPersistentContext(profile, {
    channel, headless: false, colorScheme: "dark", viewport: null, chromiumSandbox: true,
    ignoreDefaultArgs: ["--enable-automation"],
    args: ["--force-dark-mode", "--app=" + address, `--window-size=${width},${height}`, "--window-position=30,40"],
  });
  const page = context.pages()[0] || await context.waitForEvent("page");
  page.setDefaultTimeout(60000);
  await page.waitForSelector("#start");
  // The welcome of a first start.
  await page.click("#welcome-skip");
  await wait(1500);
  mark("new");
  await wait(700);
  await page.click("#sample-demo_positive");
  await page.waitForSelector("#start[aria-disabled=false]");
  mark("chosen");
  await wait(900);
  mark("launch");
  await takeOff(page);
  await page.waitForSelector(".loader-stage svg");
  mark("running");
  await page.waitForSelector(".headline");
  mark("result");
  await wait(2500);
  if (reads1) await tour(page);
  mark("end");
  await context.close();
})().catch((error) => { console.error(error); process.exit(1); });
