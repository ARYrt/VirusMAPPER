// Cuts the README's teaser from real material.
//
//     node scripts/make_teaser.js CAPTURES TERMINAL.json OUT_FOLDER
//
// CAPTURES holds the folders Windows, Linux and macOS written by
// scripts/capture_window.py on each system. TERMINAL.json is a list of
// [seconds, text], the output of a real `virusmapper run` as it arrived. The
// windows are photographs. The terminal is drawn here, from that output, and
// only the part from the run's header to its flags is shown. The three windows
// are played at different speeds so that they finish together.
//
// Needs Playwright and ffmpeg. Writes teaser.gif and teaser.mp4.
const { chromium } = require("playwright");
const { execFileSync } = require("child_process");
const fs = require("fs");
const path = require("path");

const [captures, terminal, out] = process.argv.slice(2);
const SECONDS = 10.4;
// The window's own edges in each screen, found by eye: x, y, width, height.
const CROP = JSON.parse(fs.readFileSync(path.join(captures, "crop.json"), "utf8"));
const COMMAND = "virusmapper run --r1 demo_positive_R1.fastq.gz --r2 demo_positive_R2.fastq.gz --db ../catalogue";

const systems = ["Windows", "Linux", "macOS"].map((name) => {
  const folder = path.join(captures, name);
  const data = JSON.parse(fs.readFileSync(path.join(folder, "frames.json"), "utf8"));
  const from = data.marks.running, to = data.marks.result + 0.5;
  const frames = data.frames.filter(([, t]) => t >= from && t <= to + 0.4)
    .map(([file, t]) => [(t - from) / (to - from), file]);
  return { name, crop: CROP[name], frames: frames.map(([at, file]) =>
    [at, "data:image/png;base64," + fs.readFileSync(path.join(folder, file)).toString("base64")]) };
});
const events = JSON.parse(fs.readFileSync(terminal, "utf8")).map(([t, text]) => [t, text.replace(/\r/g, "")]);

const HTML = `<!doctype html><meta charset="utf-8"><style>
*{box-sizing:border-box;margin:0}body{width:1200px;height:675px;overflow:hidden;background:#0b1430;color:#eef3ff;font-family:Inter,sans-serif;position:relative}
.abs{position:absolute}
#hook{left:40px;top:30px;font-size:40px;font-weight:700;letter-spacing:-.03em}
#term{left:40px;top:104px;width:1120px;height:540px;transform-origin:0 0;border-radius:12px;background:#0d1117;border:1px solid #33415f;overflow:hidden}
#bar{height:34px;background:#1a2233;color:#94a3c0;font-size:14px;text-align:center;line-height:34px}
#screen{position:absolute;top:34px;left:0;right:0;bottom:0;overflow:hidden}
#text{position:absolute;left:18px;top:12px;white-space:pre;font:17px/24px "DejaVu Sans Mono",monospace;color:#d9e2f2}
#text .p{color:#4ade80}#text .c{color:#fff;font-weight:700}#text .w{color:#e8b84a}#text .h{color:#7fb2ff}#text .hit{color:#fff;background:#1d4ed8;font-weight:700}
.win{width:372px;top:374px}.win .shot{position:relative;overflow:hidden;border-radius:7px;width:372px;height:253px}
.win img{position:absolute;display:block}.win p{margin-top:8px;text-align:center;font-size:17px;font-weight:600;color:#c9d8ff}
#say{left:752px;top:34px;width:420px}#say h1{font-size:50px;line-height:1.02;letter-spacing:-.04em}#say h1 b{color:#6ea0ff}
#say p{margin-top:14px;font-size:20px;line-height:1.35;color:#c9d8ff}#say small{display:block;margin-top:14px;font-size:15.5px;line-height:1.4;color:#aebfe6}
</style><div id="hook" class="abs">Which references do these reads match?</div>
<div id="term" class="abs"><div id="bar">Terminal</div><div id="screen"><div id="text"></div></div></div>
<div id="wins"></div>
<div id="say" class="abs"><h1>VirusMAPPER</h1><p>At home in the terminal.<br>Same engine in a window on Windows, Linux and macOS.</p><small>Screening, not a diagnosis. Confirm every reported record with an independent targeted assay (EPPO PM 7/151).</small></div>`;

function setup({ systems, events, command }) {
  const clamp = (x) => Math.max(0, Math.min(1, x));
  const ease = (x) => { x = clamp(x); return x * x * (3 - 2 * x); };
  const mix = (a, b, x) => a + (b - a) * x;
  const node = (id) => document.getElementById(id);
  const wins = systems.map((s, i) => {
    const box = document.createElement("div"); box.className = "win abs"; box.style.left = 24 + i * 390 + "px";
    const shot = document.createElement("div"); shot.className = "shot"; box.append(shot);
    const [x, y, w, h] = s.crop; const k = 372 / w; shot.style.height = h * k + "px";
    const pictures = s.frames.map(([at, source]) => { const img = new Image(); img.src = source; img.style.cssText = `transform-origin:0 0;transform:scale(${k});left:${-x * k}px;top:${-y * k}px;visibility:hidden`; shot.append(img); return [at, img]; });
    const label = document.createElement("p"); label.textContent = s.name; box.append(label); node("wins").append(box);
    return { box, pictures };
  });
  const paint = (line) => {
    const span = document.createElement("span"); span.textContent = line + "\n";
    if (/^\s*!/.test(line)) span.className = "w"; else if (/^ACCESSION/.test(line)) span.className = "h"; else if (/^NC_/.test(line)) span.className = "hit";
    return span;
  };
  window.draw = (t) => {
    const typed = Math.floor(clamp((t - 0.35) / 1.35) * command.length);
    const text = node("text"); text.replaceChildren();
    const prompt = document.createElement("span"); prompt.className = "p"; prompt.textContent = "$ ";
    const said = document.createElement("span"); said.className = "c"; said.textContent = command.slice(0, typed) + (typed < command.length || t < 1.9 ? "▋" : "") + "\n"; text.append(prompt, said);
    const printed = events.filter(([at]) => t - 1.9 >= at).map(([, s]) => s).join("");
    if (printed) printed.replace(/\n$/, "").split("\n").forEach((line) => text.append(paint(line)));
    // Scrolled so that the run's header is the first line.
    const start = [...text.children].findIndex((n) => n.textContent.startsWith("VirusMAPPER run"));
    text.style.top = (start > 0 ? 12 - text.children[start].offsetTop : 12) + "px";
    const shrink = ease((t - 5.0) / 0.7);
    node("term").style.transform = `translate(${mix(0, -16, shrink)}px,${mix(0, -80, shrink)}px) scale(${mix(1, 0.625, shrink)})`;
    node("hook").style.opacity = 1 - clamp((t - 4.9) / 0.3);
    node("say").style.opacity = ease((t - 5.6) / 0.4);
    wins.forEach(({ box, pictures }, i) => {
      const rise = ease((t - 5.15 - i * 0.12) / 0.6); box.style.opacity = rise; box.style.transform = `translateY(${mix(320, 0, rise)}px)`;
      const at = (t - 5.6) / 2.3; let current = pictures[0][1];
      for (const [when, img] of pictures) { img.style.visibility = "hidden"; if (when <= at) current = img; }
      current.style.visibility = "visible";
    });
  };
  return Promise.all([...document.images].map((i) => i.decode()));
}

(async () => {
  const browser = await chromium.launch(process.env.VM_CHROMIUM ? { executablePath: process.env.VM_CHROMIUM } : {});
  const frames = fs.mkdtempSync(path.join(require("os").tmpdir(), "teaser-"));
  const FPS = 20;
  const font = fs.readFileSync(path.join(__dirname, "..", "virusmapper/gui/web/fonts/inter.woff2")).toString("base64");
  const page = await browser.newPage({ viewport: { width: 1200, height: 675 }, deviceScaleFactor: 1.6 });
  await page.setContent(HTML);
  await page.addStyleTag({ content: `@font-face{font-family:Inter;font-weight:100 900;src:url(data:font/woff2;base64,${font})}` });
  await page.evaluate(setup, { systems, events, command: COMMAND });
  await page.evaluate(() => document.fonts.ready);
  const count = Math.round(SECONDS * FPS);
  for (let i = 0; i < count; i++) {
    await page.evaluate((t) => window.draw(t), i / FPS);
    await page.screenshot({ path: path.join(frames, String(i).padStart(4, "0") + ".jpg"), type: "jpeg", quality: 95 });
  }
  await browser.close();
  fs.mkdirSync(out, { recursive: true });
  const input = ["-y", "-loglevel", "error", "-framerate", String(FPS), "-i", path.join(frames, "%04d.jpg")];
  execFileSync("ffmpeg", [...input, "-c:v", "libx264", "-crf", "20", "-pix_fmt", "yuv420p", "-movflags", "+faststart", path.join(out, "teaser.mp4")]);
  execFileSync("ffmpeg", [...input, "-vf", "fps=10,scale=1100:-1:flags=lanczos,split[a][b];[a]palettegen=max_colors=160:stats_mode=full[p];[b][p]paletteuse=dither=none:diff_mode=rectangle", "-loop", "0", path.join(out, "teaser.gif")]);
  fs.rmSync(frames, { recursive: true });
})().catch((error) => { console.error(error); process.exit(1); });
