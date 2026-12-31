// Drives the window's page in a real browser and reads back what a person would
// see. Run by tests/test_gui.py; by hand:
//
//     virusmapper gui --mode serve            (prints the address)
//     node tests/page/check_page.js ADDRESS [SCREENSHOT_FOLDER]
//
// Needs Playwright with Chromium. Exits non-zero on the first wrong thing.
const { chromium } = require("playwright");
const fs = require("fs");
const os = require("os");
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
  // Pulls the rocket this far up its panel, 0 to 1, and lets go.
  const pull = async (distance, picture) => {
    const pad = await page.locator("#start").boundingBox();
    const x = pad.x + pad.width * 0.5, y = pad.y + pad.height * 0.85;
    await page.mouse.move(x, y); await page.mouse.down();
    await page.mouse.move(x, y - pad.height * distance, { steps: 12 });
    if (picture) await shot(picture);
    const words = await page.locator("#launch-hint").innerText();
    await page.mouse.up();
    return words;
  };
  const started = async () => (await page.locator('.nav-item:has-text("Running")').count()) > 0;
  const begin = {
    divergent: async () => {
      // Short of the mark, or a stray click, starts nothing.
      assert.strictEqual(await pull(0.12), "Keep going");
      await page.click("#start");
      await page.waitForTimeout(1300);
      assert(!await started(), "a short drag or a click started a run");
      assert.strictEqual(await pull(0.55, "launch-armed"), "Let go to launch");
      await page.waitForTimeout(350); await shot("launch-flying");
      await page.waitForTimeout(1500); await shot("launch-cruise");
    },
    positive: async () => { await page.focus("#start"); await page.keyboard.press("Enter"); },
    negative: async () => page.click("#start-click"),
  };
  const run = async (sample) => {
    await page.click('.nav-item:has-text("New analysis")');
    await page.click("#sample-demo_" + sample);
    await page.waitForSelector("#start[aria-disabled=false]");
    await notice("New analysis");
    if (sample === "divergent") { await page.mouse.move(700, 640); await shot("window-new"); }
    await begin[sample]();
    await page.waitForSelector(".loader-stage svg");
    await notice("Running");
    if (sample === "divergent") { await page.waitForTimeout(900); await shot("window-running"); }
    await page.waitForSelector(".headline", { timeout: 60000 });
    await page.mouse.move(700, 60);
    await page.waitForTimeout(400);
    await notice("Result");
    await page.keyboard.type("ary");
    assert.strictEqual(await page.locator(".signature-rain").count(), 0, "the rain fell over a result");
    await shot("window-result-" + sample);
    // Green is for structure. On a finding it would read as healthy.
    const green = await page.evaluate(() => {
      const probe = document.createElement("i"); document.body.append(probe);
      const shades = ["--unal", "--unal-text", "--unal-soft"].map((name) => { probe.style.color = `var(${name})`; return getComputedStyle(probe).color; });
      probe.remove();
      return [...document.querySelectorAll(".headline, tbody *, .detail *:not(summary)")].filter((one) => { const look = getComputedStyle(one); return ["color", "backgroundColor", "fill", "stroke", "borderTopColor"].some((key) => shades.includes(look[key])); }).map((one) => one.outerHTML.slice(0, 80));
    });
    assert.deepStrictEqual(green, [], "green on a finding");
    return page.locator("#content").innerText();
  };

  const locked = async () => (await page.getAttribute("#start", "aria-disabled")) === "true";
  await page.goto(address);
  await page.waitForSelector("#start");
  // The welcome comes once, and its switches put the gestures away.
  await page.waitForSelector("#welcome-next"); await page.waitForTimeout(250); await shot("welcome-1");
  await page.click("#welcome-next"); await shot("welcome-2");
  await page.click("#welcome-next"); await shot("welcome-3");
  await page.click("#set-drag_rocket");
  await page.waitForSelector(".launch.sober");
  await page.click("#welcome-next"); await shot("welcome-4");
  assert(/EPPO PM 7\/151/.test(await page.locator(".sheet").innerText()), "the welcome does not ask for confirmation");
  await page.click("#welcome-skip");
  assert(!await page.locator("#start").isVisible(), "the rocket was put away and is still there");
  assert.strictEqual(await page.locator("#start-click").innerText(), "Start analysis");
  await page.click("#start-click", { force: true }); await page.waitForSelector("#toast:has-text('First choose your reads')");
  await shot("window-sober");
  await page.click("#settings"); await page.click("#set-drag_rocket"); await page.keyboard.press("Escape");
  await page.waitForSelector("#start");
  await page.reload(); await page.waitForSelector("#start"); await page.waitForTimeout(400);
  assert.strictEqual(await page.locator("#welcome-next").count(), 0, "the welcome came twice");

  // A database is dragged from the side panel, or clicked.
  // The program's name leads to New analysis, by mouse and by keyboard.
  const at = () => page.locator('.nav-item[aria-current="page"]').innerText();
  await page.click('.nav-item:has-text("About")'); await page.hover("#home"); await shot("window-home");
  await page.click("#home"); assert.strictEqual((await at()).trim(), "New analysis");
  await page.click('.nav-item:has-text("Files")'); await page.focus("#home"); await page.keyboard.press("Enter"); assert.strictEqual((await at()).trim(), "New analysis");
  await page.click('.nav-item:has-text("About")'); await page.click("#shelf-toggle");
  const chosen = () => page.evaluate(() => app.form.slots.find(Boolean) || null);
  const forget = () => page.evaluate(() => { app.form.slots = [null, null, null, null]; navigation(); if (app.view === "new") viewNew(); });
  const drag = async (letGo) => {
    await forget();
    const from = await page.locator(".shelf-item").first().boundingBox();
    await page.mouse.move(from.x + 30, from.y + 12); await page.mouse.down();
    await page.mouse.move(from.x + 130, from.y + 60, { steps: 5 }); await page.mouse.move(...letGo, { steps: 8 });
    await shot("window-carry"); await page.mouse.up(); await page.waitForTimeout(60);
    return chosen();
  };
  assert(await drag([700, 400]), "a dragged database was not taken");
  assert.strictEqual(await drag([100, 700]), null, "a database let go elsewhere was taken");
  await page.locator(".shelf-item").first().click(); assert(await chosen(), "a click did not take the database");
  // A second click takes it out again.
  await page.locator(".shelf-item").first().click(); assert.strictEqual(await chosen(), null, "a second click left the database in"); assert.strictEqual(await page.locator(".shelf-item").first().getAttribute("aria-pressed"), "false");
  await page.locator(".shelf-item").first().click(); assert(await chosen());
  // A long list: a search box beside it, and only the chosen one on the analysis.
  const real = await page.evaluate(() => { const kept = app.state.databases; app.state.databases = [...kept, ...Array.from({ length: 24 }, (_x, i) => ({ ...kept[0], kind: "custom", name: "Potato set " + (i + 1), path: "/sets/" + (i + 1), built_at: "2026-11-05T10:00:00Z" }))]; navigation(); viewNew(); return kept; });
  assert.strictEqual(await page.locator("#databases-card .slot.filled").count(), 1); assert.strictEqual(await page.locator(".shelf-item:visible").count(), 25);
  // Three slots. A drop goes into the slot under the pointer, and one database is never in two.
  const slots = () => page.evaluate(() => app.form.slots);
  const drop = async (name, slot) => {
    const from = await page.locator(`.shelf-item:has(b:text-is("${name}"))`), to = page.locator(`.slot[data-slot="${slot}"]`);
    await from.scrollIntoViewIfNeeded(); const a = await from.boundingBox(), b = await to.boundingBox();
    await page.mouse.move(a.x + 30, a.y + 12); await page.mouse.down(); await page.mouse.move(b.x + 60, b.y + 60, { steps: 6 });
    assert.strictEqual(await page.locator(".slot.over").getAttribute("data-slot"), String(slot)); if (slot === 1) await shot("window-slot-over"); await page.mouse.up();
  };
  const demoPath = (await slots())[0];
  await drop("Potato set 2", 2); assert.deepStrictEqual(await slots(), [demoPath, null, "/sets/2", null]);
  assert(/two databases take longer/.test(await page.locator("#slots-say").innerText())); assert.strictEqual(await page.locator(".slot").count(), 3);
  await drop("Potato set 3", 1); await drop("Potato set 2", 0); assert.deepStrictEqual(await slots(), ["/sets/2", "/sets/3", demoPath, null]);
  await shot("window-slots");
  await page.locator('.shelf-item:has(b:text-is("Potato set 4"))').click(); assert.strictEqual((await slots())[3], "/sets/4"); await shot("window-slots-four");
  await page.locator('.shelf-item:has(b:text-is("Potato set 5"))').click(); assert(/four slots are full/.test(await page.locator("#toast").innerText())); assert(!(await slots()).includes("/sets/5"));
  await drop("Potato set 5", 0); assert.deepStrictEqual(await slots(), ["/sets/5", "/sets/3", demoPath, "/sets/4"]);
  await page.locator(".slot-out").nth(1).click(); assert.deepStrictEqual(await slots(), ["/sets/5", null, demoPath, "/sets/4"]);
  await forget(); await page.locator(".slot-empty").first().click(); assert.strictEqual(await page.evaluate(() => document.activeElement.id), "shelf-words");
  await shot("window-many-databases");
  await page.fill("#shelf-words", "SET 24"); assert.strictEqual(await page.locator(".shelf-item:visible").count(), 1);
  await page.locator(".shelf-item:visible").click(); assert.strictEqual(await chosen(), "/sets/24"); assert.strictEqual(await page.locator("#shelf-words").inputValue(), "SET 24");
  await page.fill("#shelf-words", "nothing"); assert(await page.isVisible("text=No database has that name."));
  await page.evaluate((kept) => { app.state.databases = kept; navigation(); viewNew(); }, real); assert(!await page.locator("#shelf-words").count());
  await forget(); await page.click("#shelf-toggle");
  assert(!page.url().includes("t="), "the token stayed in the address");
  assert(await locked(), "a run could start with nothing chosen");
  assert(await page.locator("#start-click").isHidden(), "the other way to start is offered with nothing chosen");
  assert(/sample|reads/i.test(await page.locator("#launch-reason").innerText()), "the start control does not say what is missing");
  // A press on the rocket too early says what is missing, from any view.
  for (const from of ["New analysis", "About"]) {
    await page.click('.nav-item:has-text("' + from + '")');
    await page.locator("#start").click({ force: true });
    await page.waitForSelector("#reads-card.wanted");
    assert(/First choose your reads, or press demo_/.test(await page.locator("#toast").innerText()), "the locked rocket does not say what is missing");
    assert.strictEqual(await page.evaluate(() => document.activeElement.id), "choose-r1");
  }
  await shot("window-locked");
  const [about0, start0, engine0] = await Promise.all(['.nav-item:has-text("About")', "#start", "#engine"].map((one) => page.locator(one).boundingBox()));
  const edition = await page.locator("#version").boundingBox(), actions = await page.locator("#settings").boundingBox();
  assert(/^VirusMAPPER 2\.0, v\d/.test(await page.locator("#version").innerText()) && edition.y > actions.y && edition.y + edition.height <= 820, "the version is not at the foot of the side panel");
  assert(about0.y < start0.y && start0.y < engine0.y, "the start control is not between About and BLAST+");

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

  // Three databases: three runs, a tab for each result, and one report over them.
  const demoAt = await page.evaluate(() => app.state.databases.find((entry) => entry.kind === "demo").path);
  const copies = fs.mkdtempSync(path.join(os.tmpdir(), "vm-slots-"));
  for (const name of ["Potato-viruses-2025", "Lab-collection"]) {
    const folder = path.join(copies, name); fs.cpSync(demoAt, folder, { recursive: true });
    const card = path.join(folder, "catalogue.json"), words = JSON.parse(fs.readFileSync(card, "utf8")); Object.assign(words.metadata || words, { catalogue_id: name, catalogue_class: "custom", built_at: "2026-11-05T10:00:00Z" }); fs.writeFileSync(card, JSON.stringify(words));
    await page.evaluate(async (file) => { app.state.databases = (await call("database-add", { path: file })).databases; }, folder);
  }
  await page.click('.nav-item:has-text("New analysis")'); await page.evaluate(() => { app.form.r1 = null; navigation(); });
  await page.click("#sample-demo_positive"); await page.waitForSelector("#start[aria-disabled=false]");
  await page.evaluate(() => { app.form.slots = [...app.form.slots.filter(Boolean), ...app.state.databases.map((entry) => entry.path).filter((one) => !app.form.slots.includes(one))].slice(0, 3); viewNew(); navigation(); });
  assert(/against 3 databases/.test(await page.locator(".launch").innerText()));
  await page.click("#start-click"); await page.waitForSelector(".loader-stage svg");
  const parts = new Set(); const until = Date.now() + 90000;
  while (!(await page.locator("#together-strip").count()) && Date.now() < until) { const under = page.locator("#toolbar .sub"); if (await under.count()) parts.add((await under.innerText().catch(() => "")).split(",")[0]); await page.waitForTimeout(40); }
  for (const part of ["Database 1 of 3", "Database 2 of 3", "Database 3 of 3"]) assert(parts.has(part), "the running page did not say " + part + ", only " + [...parts].join("; "));
  assert.strictEqual(await page.locator("#together-strip button").count(), 4);
  const first = await page.evaluate(() => app.result.directory);
  await page.locator("#together-strip button").nth(2).click(); await page.waitForFunction((one) => app.result.directory !== one, first);
  assert.strictEqual(await page.locator('#together-strip [aria-pressed="true"]').count(), 1); assert.strictEqual(await page.locator("#rows tr").count(), 2);
  await notice("Result"); await page.waitForTimeout(300); await shot("window-together");
  await page.click("#open-pdf"); await page.waitForTimeout(300);
  await page.click("#all-together"); await page.waitForSelector(".page:first-child svg"); assert(/Consolidated report/.test(await page.locator(".page").first().innerText())); await notice("Joined report");
  assert.strictEqual(await page.locator("#together-strip [aria-pressed=true]").innerText(), "All 3 side by side"); await shot("window-report-together");
  await page.click("#open-pdf"); await page.waitForTimeout(300); await page.click("#read-result"); await page.waitForSelector("#rows");
  await page.evaluate(async () => { for (const entry of app.state.databases.filter((one) => one.kind !== "demo")) app.state.databases = (await call("database-forget", { path: entry.path })).databases; app.form.slots = [app.state.databases[0].path, null, null, null]; });
  fs.rmSync(copies, { recursive: true, force: true });

  await page.click('.nav-item:has-text("History")');
  await page.waitForSelector(".history .row");
  const history = await page.locator(".history").innerText();
  for (const needle of ["1 weak signal", "86.2% identity", "Below species level", "2 signals detected", "No alignment"]) assert(history.includes(needle), "History lacks " + needle);
  // Files: make, rename, bin, undo, and nothing goes for good by accident.
  await page.click('.nav-item:has-text("Files")'); await page.click('.room:has-text("My files")');
  const make = async (button, name) => { await page.click(button); await page.fill("#file-name", name); await page.click("#file-name-go"); await page.waitForSelector(`.file:has-text("${name}")`); };
  await make("#files-new", "Finca 7"); await make("#files-new", "Finca 8");
  await page.check('.file:has-text("Finca 7") input'); await make("#files-rename", "Finca 9");
  await page.locator('.file:has-text("Finca 9")').dragTo(page.locator('.file:has-text("Finca 8")'));
  await page.waitForSelector(".undo:has-text('Finca 9 moved to Finca 8')"); assert.strictEqual(await page.locator(".file").count(), 1);
  await page.click("#files-undo"); await page.waitForSelector('.file:has-text("Finca 9")');
  await page.check('.file:has-text("Finca 9") input'); await shot("window-files");
  await page.click("#files-discard"); await page.waitForSelector(".undo:has-text('bin')");
  await page.click("#files-bin"); await page.click("#bin-empty");
  await page.fill("#bin-word", "delete"); assert(await page.locator("#bin-empty-go").isDisabled(), "the bin empties too easily");
  await page.waitForTimeout(250); await shot("window-bin"); await page.keyboard.press("Escape");
  await page.click("text=Put back"); await page.waitForSelector("text=The bin is empty.");
  await page.click('.nav-item:has-text("History")'); await page.waitForSelector(".history .row");
  // A bug report: nothing to send until something is said, and no path in it.
  await page.click("#bug");
  assert(await page.locator("#bug-email").isDisabled(), "an empty report was offered");
  await page.fill("#bug-happened", "The search stopped"); await page.click(".sheet summary");
  const bug = await page.locator("#bug-preview").innerText();
  assert(/The search stopped/.test(bug) && /VirusMAPPER \d/.test(bug) && /BLAST\+/.test(bug) && !/\/tmp|\/home/.test(bug), bug);
  await page.waitForTimeout(250); await shot("window-bug");
  await page.click("#bug-email"); await page.waitForSelector("#toast:has-text('open')");
  await page.keyboard.press("Escape");
  // The filters: by result, by words in any order, and all cleared at once.
  const rows = () => page.locator(".history .row").count();
  const all = await rows();
  await page.selectOption("#history-outcome", "weak");
  assert.strictEqual(await rows(), 1, "the weak filter"); assert(/^1 of /.test(await page.locator("#history-count").innerText()));
  await page.click("#history-clear"); assert.strictEqual(await rows(), all, "clearing the filters");
  await page.fill("#history-words", "demo NEGATIVE"); assert.strictEqual(await rows(), 1, "the search");
  await page.fill("#history-words", "no such run"); await page.waitForSelector("text=No run matches");
  await page.click("#history-clear");
  await page.selectOption("#history-kind", "TEST"); assert.strictEqual(await rows(), all - 2, "the runs on the demo database are tests, the two on other databases are not"); await page.click("#history-clear");
  // The calendar: one click is a day, two are a range, and it takes the place of the list of periods.
  const dayBefore = (days) => page.evaluate((n) => { const day = new Date(); day.setDate(day.getDate() - n); return dayOf(day); }, days);
  const [thisDay, dayAgo] = [await dayBefore(0), await dayBefore(1)], pressed = () => page.locator(".days .inside").count();
  await page.selectOption("#history-since", "7"); await page.click("#history-calendar"); await page.click(`[data-day="${thisDay}"]`);
  assert.strictEqual(await page.inputValue("#history-since"), ""); assert(await rows() > 0, "today's runs"); assert(await page.locator(".days .has-runs").count() > 0);
  if (dayAgo.slice(0, 7) === thisDay.slice(0, 7)) {
    await page.click(`[data-day="${dayAgo}"]`); assert.strictEqual(await pressed(), 2, "no range"); assert.strictEqual(await rows(), all); await page.waitForTimeout(150); await shot("window-calendar");
    await page.click(`[data-day="${dayAgo}"]`); assert.strictEqual(await rows(), 0, "a day without runs shows some");
  }
  await page.click("#month-before"); assert(await page.locator("#month-after").isEnabled()); await page.keyboard.press("Escape"); assert.strictEqual(await page.locator(".calendar-panel").count(), 0);
  await page.selectOption("#history-since", "7"); assert.strictEqual(await page.locator("#history-calendar").innerText(), "Calendar"); await page.click("#history-clear"); assert.strictEqual(await rows(), all);
  assert(await page.locator("#together").isDisabled(), "a joint report was offered over nothing");
  const ticks = page.locator(".run input[type=checkbox]");
  await ticks.nth(1).check(); await ticks.nth(2).check();
  await notice("History"); await shot("window-history");
  assert.strictEqual(await page.locator("#together").innerText(), "One report of 2");
  await page.click("#together");
  await page.waitForSelector("#open-consolidated", { timeout: 30000 });
  await page.waitForTimeout(250); await shot("window-consolidated");
  await page.click("#open-consolidated"); await page.waitForTimeout(300);
  assert.strictEqual(await page.locator("#print-consolidated").innerText(), "Open PDF printable version");
  await Promise.all([page.waitForResponse((reply) => reply.url().endsWith("/api/consolidated-open")), page.click("#print-consolidated")]);
  await page.keyboard.press("Escape");
  await page.locator(".history .row").first().click();
  await page.click("#open-pdf"); await page.waitForTimeout(300);
  // The report inside the window: the pages of the PDF, larger and smaller, dark and white.
  await page.click("#read-report"); await page.waitForSelector(".page svg"); await notice("Report");
  await page.waitForSelector(".page:first-child svg");
  const paper = () => page.locator(".page").first(), pageWidth = async () => (await paper().boundingBox()).width, colour = () => page.locator(".page svg path").first().getAttribute("fill");
  for (const words of ["Run report", "Not a diagnosis"]) assert((await paper().innerText()).includes(words), "the report lacks " + words);
  assert(/^Page 1 of \d+$/.test(await page.locator("#page-at").innerText()));
  const barAt = (await page.locator(".result-bar").boundingBox()).y, fitted = await pageWidth(); await page.click("#zoom-in"); assert(await pageWidth() > fitted); await page.click("#zoom-in"); await page.click("#zoom-in");
  await page.evaluate(() => { $("content").scrollTop = 500; });
  assert.strictEqual((await page.locator(".result-bar").boundingBox()).y, barAt, "the bar moved");
  await page.click("#zoom-out"); await page.click("#zoom-fit"); assert(Math.abs(await pageWidth() - fitted) < 2, "the page does not fit again");
  const dark = await colour(); await page.click("#paper-white"); await page.waitForFunction((was) => { const first = document.querySelector(".page svg path"); return first && first.getAttribute("fill") !== was; }, dark);
  assert.strictEqual(await colour(), "#ffffff"); await page.click("#paper-dark"); await page.waitForSelector(".page:first-child svg");
  await page.evaluate(() => { $("content").scrollTop = $("content").scrollHeight; }); await page.waitForFunction(() => /^Page ([2-9]) of \1$/.test($("page-at").textContent)); await page.waitForTimeout(300); await shot("window-report");
  await page.click("#read-result"); await page.waitForSelector(".headline"); await page.click("#print-pdf");

  await page.click('.nav-item:has-text("Databases")');
  await page.hover(".is-demo .explains");
  assert(/Not a screening database/.test(await page.locator("#explain").innerText()), "the demo database is not labelled");
  await notice("Databases"); await shot("window-databases");
  await page.click('button:has-text("Build new")');
  // The steps are out of the way until asked for, then stay beside the form.
  assert.strictEqual(await page.locator(".sheet ol").count(), 0, "the steps lengthen the form");
  const form = await page.locator(".sheet .inside").evaluate((node) => node.scrollHeight - node.clientHeight);
  const needed = () => page.locator("#still-needed").innerText(), ready = () => page.locator('.sheet footer button:has-text("Build")').isEnabled();
  assert.strictEqual(await needed(), "Give it a name."); assert.strictEqual(await page.locator(".option").count(), 0, "questions come before the files");
  await page.fill('.sheet input[type="text"] >> nth=0', "first"); assert.strictEqual(await needed(), "Choose the sequence files.");
  await page.click(".notes > summary");
  await page.click("#ncbi-link");
  await page.click("#ncbi-open");
  assert(await page.locator("#ncbi-steps ol li").count() > 4, "the steps for a first database are missing");
  assert(/check that the filters on the page/.test(await page.locator("#ncbi-steps").innerText()), "the links do not ask to check the filters");
  const box = () => page.locator("#ncbi-steps").boundingBox();
  const before = await box(); const grip = await page.locator("#ncbi-steps .grip").boundingBox();
  await page.waitForTimeout(250); await shot("window-build");
  await page.mouse.move(grip.x + 60, grip.y + 10); await page.mouse.down(); await page.mouse.move(grip.x - 90, grip.y + 90, { steps: 5 }); await page.mouse.up();
  const after = await box();
  assert(Math.abs(after.x - before.x + 150) < 2 && Math.abs(after.y - before.y - 80) < 2, "the steps did not move with the pointer");
  await page.mouse.move(after.x + 60, after.y + 20); await page.mouse.down(); await page.mouse.move(5000, 5000); await page.mouse.up();
  const kept = await box(); const view = page.viewportSize();
  assert(kept.x + kept.width <= view.width + 1 && kept.y < view.height - 40, "the steps can be lost off the window");
  await page.locator("#ncbi-steps .grip").focus(); for (let i = 0; i < 30; i++) await page.keyboard.press("ArrowUp");
  await page.fill('.sheet input[type="text"] >> nth=1', "still open");
  assert(/\S/.test(await page.inputValue('.sheet input[type="text"] >> nth=2')), "the search was not written into the form");
  // They stay while a file is chosen, and so does what was typed.
  await page.click('button:has-text("Choose files")');
  await page.waitForSelector(".picker");
  assert(await page.locator("#ncbi-steps").isVisible(), "choosing a file closed the steps");
  await page.click('.sheet footer button:has-text("Cancel")');
  assert.strictEqual(await page.inputValue('.sheet input[type="text"] >> nth=1'), "still open");
  await page.locator("#ncbi-steps .grip").focus(); await page.keyboard.press("Escape");
  assert(await page.locator("#ncbi-steps").count() === 0 && await page.locator(".sheet").isVisible(), "Escape in the steps closed the form");
  assert(form < 200, "the form is long again: " + form);
  // Sequences first, then a template with their accessions, then back in as the table.
  const choose = async (folder, name) => {
    await page.waitForSelector(".places button"); await page.fill(".sheet input[type=text]", folder); await page.keyboard.press("Enter");
    if (name) await page.click(".picker button:has-text('" + name + "')");
    else await page.waitForFunction((wanted) => document.querySelector(".places") && document.querySelector(".sheet input").value === wanted && !document.querySelector(".sheet footer .primary").disabled, folder);
    await page.click(".sheet footer .primary");
  };
  const folder = fs.realpathSync(fs.mkdtempSync(path.join(os.tmpdir(), "vm-template-")));
  await page.click('button:has-text("Choose files")'); await choose(path.resolve("testdata", "catalogue"), "sequences.fasta");
  // For FASTA the table is recommended, and the build waits for it or for the other answer.
  await page.waitForSelector("#options-names");
  assert.deepStrictEqual(await page.locator(".option:has(em) b").allInnerTexts(), ["Add a table with the names"]);
  assert(!(await ready()) && /^Choose the table/.test(await needed()));
  await page.check('input[name="names"][value="files"]'); assert(await ready(), "the build waits for a table nobody wants"); assert(!(await page.locator("#make-template").isVisible()));
  await page.check('input[name="names"][value="table"]'); await page.click("#make-template"); await choose(folder);
  await page.waitForSelector('#toast:has-text("metadata_template.csv is ready, with 5 rows")');
  await page.waitForTimeout(300); await shot("window-build-form");
  await page.click('button:has-text("Choose table")'); await choose(folder, "metadata_template.csv");
  await page.waitForSelector('.sheet :text("Chosen: metadata_template.csv")'); assert(await ready());
  // A file that is neither kind is refused, and the answers so far stay.
  fs.writeFileSync(path.join(folder, "wrong.fasta"), "hello\n"); await page.click('button:has-text("Change files")'); await choose(folder, "wrong.fasta");
  await page.waitForSelector(".sheet :text(\"Chosen: metadata_template.csv\")"); assert(await ready(), "a wrong file emptied the form");
  assert(problems.length === 1 && /status of 400/.test(problems[0]), problems.join()); problems.length = 0;
  // For GenBank there is nothing to do, and the marked records stay out.
  const records = path.join(folder, "records.gb"); fs.writeFileSync(records, "LOCUS       X 4 bp DNA linear VRL\n//\n");
  await page.click('button:has-text("Change files")'); await choose(folder, "records.gb"); await page.waitForSelector("#options-unverified");
  assert.deepStrictEqual(await page.locator(".option.on b").allInnerTexts(), ["Take them from the GenBank files", "Leave them out"]); assert(await ready());
  await page.waitForTimeout(300); await shot("window-build-genbank");
  await page.click("#ncbi-link");
  await page.keyboard.press("Escape"); await page.keyboard.press("Escape");
  assert.strictEqual(await page.locator("#ncbi-steps, .sheet").count(), 0);

  await page.click('.nav-item:has-text("About")');
  const about = await page.locator("#content").innerText();
  for (const name of ["Claude and Ary Rivillas", "Pablo Gutierrez", "Mauricio Marin", "Yuliana Gallo", "Daniel Tejada", "Andrea Restrepo", "Susana Giraldo", "COL0001119", "1101-805-62787"]) assert(about.includes(name), "About lacks " + name);
  assert(await page.locator("img.workflow").evaluate((image) => image.decode().then(() => image.naturalWidth > 0, () => false)), "the workflow diagram did not load");
  await notice("About"); await shot("window-about");
  await page.click(".signature");
  assert(/complement reads TYR/.test(await page.locator(".signature-words").innerText()), "the author's mark says nothing");
  await page.keyboard.type("ary"); await page.waitForTimeout(3200); await notice("About, under the rain"); await shot("window-rain");
  const [rain, foot] = await Promise.all([".signature-rain", "#notice"].map((one) => page.locator(one).boundingBox()));
  assert(rain.y + rain.height <= foot.y + 1, "the rain falls over the notice");
  await page.waitForSelector(".signature-rain", { state: "detached" });
  if (shots) { await page.locator(".about .callout").scrollIntoViewIfNeeded(); await page.evaluate(() => { $("content").scrollTop = 1e6; }); await shot("window-about-end"); }
  if (shots) { await page.locator("img.workflow").scrollIntoViewIfNeeded(); await shot("window-workflow"); }

  for (const text of [divergent, positive, negative, history]) assert(!/infected|diagnosed|virus-free|healthy/i.test(text), "wording: " + text);

  await page.click('.nav-item:has-text("New analysis")');
  await page.click("summary:has-text('Options')");
  // Every threshold explains itself.
  const words = page.locator(".thresholds .explains"); assert.strictEqual(await words.count(), await page.locator(".thresholds input").count());
  for (let i = 0; i < await words.count(); i++) { await words.nth(i).click(); assert((await page.locator("#explain p").innerText()).length > 60); }
  await page.click('.explains[aria-label^="What is Read-distribution"]');
  assert(/not a probability of infection/.test(await page.locator("#explain").innerText()));
  await shot("window-thresholds");
  await page.fill("input[value='90']", "80");
  await page.keyboard.press("Tab");
  assert(await locked(), "a changed threshold did not ask for confirmation");
  await page.check(".callout input");
  assert(!await locked());

  const drum = await page.locator("#databases-card .slot.is-demo").boundingBox();
  assert(drum.height <= 150, "a database takes too much room: " + drum.height);
  await page.hover("#databases-card .is-demo .explains");
  assert(/Not a screening database/.test(await page.locator("#explain").innerText()), "the database's description is not in its tooltip");
  await shot("window-database-info");
  await page.hover("#storage-line .explains");
  const room = await page.locator("#explain").innerText(), bubble = await page.locator("#explain").boundingBox();
  assert(/How much room VirusMAPPER takes/.test(room) && bubble.y >= 0 && bubble.y + bubble.height <= 820, "disk space is not explained");
  await shot("window-disk-info");
  await page.click("#storage"); await page.waitForSelector(".storage-total");
  assert(/Databases and their search indexes/.test(await page.locator(".sheet").innerText()));
  await page.waitForTimeout(250); await shot("window-storage");
  // Old results go to the bin by hand, and come back.
  const home = await page.evaluate(() => app.storage.data_folder);
  for (const [name, days, size] of [["results-RUN-greenhouse_4-local_potato", 240, 180000], ["results-RUN-field_12-local_potato", 500, 420000]]) {
    const old = path.join(home, "results", name), at = Date.now() / 1000 - days * 86400; fs.mkdirSync(old, { recursive: true });
    fs.writeFileSync(path.join(old, "run_manifest.json"), '{"status": "completed"}'); fs.writeFileSync(path.join(old, "report.pdf"), "x".repeat(size));
    for (const file of fs.readdirSync(old)) fs.utimesSync(path.join(old, file), at, at);
  }
  await page.click("#free-space"); await page.waitForSelector("#old-list .old");
  assert.strictEqual(await page.locator("#old-list .old").count(), 2); assert(await page.locator("#old-go").isDisabled(), "old results are chosen for the person");
  await page.click("#old-12"); assert.strictEqual(await page.locator("#old-list .old").count(), 1);
  await page.click("#old-24"); assert.strictEqual(await page.locator("#old-list .old").count(), 0); await page.click("#old-6");
  await page.click("#old-all"); assert(/^2 items, /.test(await page.locator("#old-said").innerText())); await page.waitForTimeout(250); await shot("window-free-space");
  await page.click("#old-go"); await page.waitForSelector("#old-bin"); assert(!fs.existsSync(path.join(home, "results", "results-RUN-field_12-local_potato"))); await page.waitForTimeout(250); await shot("window-free-space-bin");
  await page.click("#old-undo"); await page.waitForSelector('#toast:has-text("back in its place")'); assert(fs.existsSync(path.join(home, "results", "results-RUN-field_12-local_potato")));

  // The robot moves smoothly: nothing jumps between two frames, in place or in speed.
  for (const scene of ["leaf", "vortex", "pipette", "reader", "store"]) {
    const fastest = await page.evaluate((scene) => {
      const host = document.createElement("div"); document.body.append(host);
      const api = VMLoader.mount(host, { reducedMotion: false, scene, _debug: 1 }); const worker = api._; worker.stop();
      let before = null, speeds = null, top = 0, jolt = 0;
      for (let i = 0; i < 1200; i++) {
        worker.update(1 / 60);
        const now = worker.pan && worker.pan.t > 0.05 ? null : [[worker.headX, worker.headY], ...worker.hand.map((h) => [h.x, h.y]), ...worker.hand.map((h) => [h.e[0].v, h.e[1].v])];
        const speed = now && before ? now.map((p, k) => [(p[0] - before[k][0]) * 60, (p[1] - before[k][1]) * 60]) : null;
        if (speed) speed.forEach((v, k) => { top = Math.max(top, Math.hypot(...v)); if (speeds) jolt = Math.max(jolt, Math.hypot(v[0] - speeds[k][0], v[1] - speeds[k][1])); });
        speeds = speed;
        before = now;
      }
      api.destroy(); host.remove(); return [top, jolt];
    }, scene);
    assert(fastest[0] < 900 && fastest[1] < 260, scene + ": something jumps, at " + fastest.map(Math.round));
  }

  // Quit asks first, and says more when something is running.
  await page.evaluate(() => { window.close = () => { window.closed_by_quit = true; }; app.job = { state: "running" }; });
  await page.click("#quit"); assert(/still running/.test(await page.locator(".sheet").innerText())); await page.waitForTimeout(250); await shot("window-quit-running"); await page.click("#quit-stay");
  assert(await page.evaluate(() => { const event = new Event("beforeunload", { cancelable: true }); window.dispatchEvent(event); return event.defaultPrevented; }), "the X closes a running analysis without a question");
  await page.evaluate(() => { app.job = null; }); await page.click("#quit"); assert(/are saved/.test(await page.locator(".sheet").innerText())); await page.waitForTimeout(250); await shot("window-quit");
  await page.click("#quit-go"); await page.waitForSelector("text=VirusMAPPER is closed"); assert(await page.evaluate(() => window.closed_by_quit));

  assert.deepStrictEqual(problems, []);
  await browser.close();
  console.log("the page shows what it should");
})().catch((error) => { console.error(error.message); process.exit(1); });
