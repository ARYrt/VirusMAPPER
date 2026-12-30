// Opens the window in the browser this system has, runs one bundled sample and
// says when each step happens. scripts/capture_window.py photographs the screen
// meanwhile.
//
//     node scripts/capture_window.js ADDRESS CHANNEL WIDTH HEIGHT
const { chromium } = require("playwright");
const fs = require("fs");
const os = require("os");
const path = require("path");

const [address, channel, width, height] = process.argv.slice(2);
const mark = (name) => console.log(name);
const wait = (ms) => new Promise((done) => setTimeout(done, ms));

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
  await wait(1500);
  mark("new");
  await wait(700);
  await page.click("#sample-demo_positive");
  await page.waitForSelector("#start:not([disabled])");
  mark("chosen");
  await wait(900);
  await page.click("#start");
  mark("running");
  await page.waitForSelector(".headline");
  mark("result");
  await wait(2500);
  mark("end");
  await context.close();
})().catch((error) => { console.error(error); process.exit(1); });
