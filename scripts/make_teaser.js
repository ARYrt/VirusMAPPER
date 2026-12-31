// Cuts the README's teaser from real material.
//
//     node scripts/make_teaser.js CAPTURES OUT_FOLDER
//
// CAPTURES holds the folders Windows, Linux and macOS written by
// scripts/capture_window.py on each system; Tour, the same script's longer tour
// on one system; Terminal, with positive.json and weak.json, each the output of
// a real `virusmapper run` as a list of [seconds, text]; and crop.json.
//
// The windows are photographs. The terminal is drawn here, from that output,
// and only the part from the run's header down is shown. Where three windows
// are side by side they are played at different speeds, to finish together. The
// tour is cut, and plays at its real speed.
//
// Needs Playwright and ffmpeg. Writes teaser.gif and teaser.mp4.
const { chromium } = require("playwright");
const { execFileSync } = require("child_process");
const fs = require("fs");
const os = require("os");
const path = require("path");
const { pathToFileURL } = require("url");

const [captures, out] = process.argv.slice(2);
const SECONDS = 30;
const FPS = 20;
// The window's own edges in each screen, found by eye: x, y, width, height.
const CROP = JSON.parse(fs.readFileSync(path.join(captures, "crop.json"), "utf8"));
const COMMAND = (sample) => `virusmapper run --r1 ${sample}_R1.fastq.gz --r2 ${sample}_R2.fastq.gz --db ../catalogue`;
const read = (...parts) => JSON.parse(fs.readFileSync(path.join(captures, ...parts), "utf8"));
const address = (...parts) => pathToFileURL(path.resolve(captures, ...parts)).href;

// When things happen, in seconds.
const TIMES = { weak: 6.4, four: 12, lab: 17, scenes: 19.6, result: 23.5, databases: 26, end: 27.8 };

const systems = ["Windows", "Linux", "macOS"].map((name) => {
  const data = read(name, "frames.json");
  const from = data.marks.running, to = data.marks.result + 0.5;
  // Twice as many as are shown is enough; a slow run took hundreds.
  const kept = data.frames.filter(([, t]) => t >= from && t <= to + 0.4);
  const every = Math.max(1, Math.floor(kept.length / 90));
  return { name, crop: CROP[name], frames: kept.filter((_, i) => i % every === 0 || i === kept.length - 1)
    .map(([file, t]) => [(t - from) / (to - from), address(name, file)]) };
});

// The tour's cuts: when each starts in the teaser, and where in the recording.
const tour = (() => {
  const { marks, frames } = read("Tour", "frames.json");
  const cuts = [
    [TIMES.lab, marks.long - 2.1, 2.6],
    [TIMES.scenes, marks.long + 2.2, 1.3], [TIMES.scenes + 1.3, marks.long + 12.2, 1.3], [TIMES.scenes + 2.6, marks.long + 20.4, 1.3],
    [TIMES.result, marks.weak + 0.5, 2.6], [TIMES.databases, marks.databases + 0.4, 2.2],
  ];
  const shown = [];
  for (const [at, from, length] of cuts)
    for (const [file, t] of frames) if (t >= from && t < from + length) shown.push([at + t - from, address("Tour", file)]);
  return { crop: CROP.Tour, frames: shown };
})();
const terminal = ["positive", "weak"].map((name) => ({ command: COMMAND("demo_" + (name === "weak" ? "divergent" : name)),
  events: read("Terminal", name + ".json").map(([t, text]) => [t, text.replace(/\r/g, "")]) }));

const HTML = `<!doctype html><meta charset="utf-8"><style>
*{box-sizing:border-box;margin:0}body{width:1200px;height:675px;overflow:hidden;background:#0b1430;color:#eef3ff;font-family:Inter,sans-serif;position:relative}
.abs{position:absolute}
#hook{left:40px;top:30px;font-size:40px;font-weight:700;letter-spacing:-.03em}
#term{left:40px;top:104px;width:1120px;height:540px;transform-origin:0 0;border-radius:12px;background:#0d1117;border:1px solid #33415f;overflow:hidden}
#bar{height:34px;background:#1a2233;color:#94a3c0;font-size:14px;text-align:center;line-height:34px}
#screen{position:absolute;top:34px;left:0;right:0;bottom:0;overflow:hidden}
#text{position:absolute;left:18px;top:12px;white-space:pre-wrap;overflow-wrap:anywhere;font:17px/24px "DejaVu Sans Mono",monospace;color:#d9e2f2}
#text .p{color:#4ade80}#text .c{color:#fff;font-weight:700}#text .w{color:#e8b84a}#text .h{color:#7fb2ff}#text .hit{color:#fff;background:#1d4ed8;font-weight:700}
.win{width:372px;top:374px}.win .shot{position:relative;overflow:hidden;border-radius:7px;width:372px;height:253px}
.win img{position:absolute;display:block}.win p{margin-top:8px;text-align:center;font-size:17px;font-weight:600;color:#c9d8ff}
#say{left:752px;top:34px;width:420px}#say h1{font-size:50px;line-height:1.02;letter-spacing:-.04em}#say h1 b{color:#6ea0ff}
#say p{margin-top:14px;font-size:20px;line-height:1.35;color:#c9d8ff}#say small{display:block;margin-top:14px;font-size:15.5px;line-height:1.4;color:#aebfe6}
#big{left:322px;top:24px;width:856px;height:599px;border-radius:10px;overflow:hidden;box-shadow:0 18px 60px rgba(0,0,0,.5);opacity:0}#big img{position:absolute;display:block;visibility:hidden}
#side{left:34px;top:196px;width:268px;opacity:0}#side h2{font-size:37px;line-height:1.08;letter-spacing:-.035em}#side p{margin-top:16px;font-size:19px;line-height:1.4;color:#c9d8ff}
#close{inset:0;opacity:0;text-align:center;padding-top:186px}#close h1{font-size:92px;letter-spacing:-.045em;line-height:1}#close p{margin-top:22px;font-size:29px;color:#c9d8ff}#close small{display:block;margin-top:30px;font-size:20px;color:#e8b84a}
#foot{left:0;right:0;bottom:14px;text-align:center;font-size:15px;color:#aebfe6;opacity:0}
</style><div id="hook" class="abs"></div>
<div id="term" class="abs"><div id="bar">Terminal</div><div id="screen"><div id="text"></div></div></div>
<div id="wins"></div>
<div id="say" class="abs"><h1>VirusMAPPER 2.0</h1><p>At home in the terminal.<br>Same engine in a window on Windows, Linux and macOS.</p><small>Screening, not a diagnosis. Confirm every reported record with an independent targeted assay (EPPO PM 7/151).</small></div>
<div id="big" class="abs"></div><div id="side" class="abs"><h2></h2><p></p></div>
<div id="foot" class="abs">Screening, not a diagnosis. Confirm every reported record with an independent targeted assay (EPPO PM 7/151).</div>
<div id="close" class="abs"><h1>VirusMAPPER 2.0</h1><p>The command line first. A window when you want one.</p><small>Screening, not a diagnosis. Confirm every reported record with an independent targeted assay (EPPO PM 7/151).</small></div>`;

function setup({ systems, tour, terminal, times }) {
  const clamp = (x) => Math.max(0, Math.min(1, x));
  const ease = (x) => { x = clamp(x); return x * x * (3 - 2 * x); };
  const mix = (a, b, x) => a + (b - a) * x;
  const node = (id) => document.getElementById(id);
  const between = (t, from, to, fade = 0.3) => clamp((t - from) / fade) * (1 - clamp((t - to) / fade));
  const film = (box, width, [x, y, w], frames) => frames.map(([at, source]) => {
    const img = new Image(); const k = width / w; img.src = source;
    img.style.cssText = `transform-origin:0 0;transform:scale(${k});left:${-x * k}px;top:${-y * k}px;visibility:hidden`;
    box.append(img); return [at, img];
  });
  const play = (pictures, at) => {
    let current = pictures[0][1];
    for (const [when, img] of pictures) { img.style.visibility = "hidden"; if (when <= at) current = img; }
    current.style.visibility = "visible";
  };
  const captions = [
    [times.lab, "Pull, let go, take off", "Pull the rocket up to start. A plain button does the same, and the analysis stays on this computer."],
    [times.scenes, "While it runs, a robot does the lab work", "Fifteen jobs from a plant virus laboratory. A tube fills for each tenth of the work."],
    [times.result, "Call, identity and flags together", "A weak signal is called weak, and says what it is not."],
    [times.databases, "Your own database", "It says what it holds before every run. Your reads stay on this computer."],
  ];
  const wins = systems.map((s, i) => {
    const box = document.createElement("div"); box.className = "win abs"; box.style.left = 24 + i * 390 + "px";
    const shot = document.createElement("div"); shot.className = "shot"; box.append(shot);
    shot.style.height = s.crop[3] * 372 / s.crop[2] + "px";
    const pictures = film(shot, 372, s.crop, s.frames);
    const label = document.createElement("p"); label.textContent = s.name; box.append(label); node("wins").append(box);
    return { box, pictures };
  });
  const big = film(node("big"), 856, tour.crop, tour.frames);
  const paint = (line) => {
    const span = document.createElement("span"); span.textContent = line + "\n";
    if (/^\s*!/.test(line)) span.className = "w"; else if (/^ACCESSION/.test(line)) span.className = "h"; else if (/^NC_/.test(line)) span.className = "hit";
    return span;
  };
  window.draw = (t) => {
    // The terminal: one run, then another.
    const second = t >= times.weak; const { command, events } = terminal[second ? 1 : 0]; const clock = second ? t - times.weak : t;
    node("hook").textContent = second ? "And when the match is distant?" : "Which references do these reads match?";
    const typed = Math.floor(clamp((clock - 0.35) / 1.35) * command.length);
    const text = node("text"); text.replaceChildren();
    const prompt = document.createElement("span"); prompt.className = "p"; prompt.textContent = "$ ";
    const said = document.createElement("span"); said.className = "c"; said.textContent = command.slice(0, typed) + (clock < 1.9 ? "▋" : "") + "\n"; text.append(prompt, said);
    const printed = events.filter(([at]) => clock - 1.9 >= at).map(([, s]) => s).join("");
    if (printed) printed.replace(/\n$/, "").split("\n").forEach((line) => text.append(paint(line)));
    // Scrolled so that the run's header is the first line.
    const start = [...text.children].findIndex((n) => n.textContent.startsWith("VirusMAPPER 2.0, run"));
    // Until it is there, the newest line stays in sight, as in a terminal.
    const room = node("screen").clientHeight - 24;
    text.style.top = (start > 0 ? 12 - text.children[start].offsetTop : 12 - Math.max(0, text.offsetHeight - room)) + "px";
    const shrink = ease((t - times.four) / 0.7);
    node("term").style.transform = `translate(${mix(0, -16, shrink)}px,${mix(0, -80, shrink)}px) scale(${mix(1, 0.625, shrink)})`;
    node("hook").style.opacity = 1 - clamp((t - times.four + 0.1) / 0.3);
    // The same run in three windows beside it.
    const leave = 1 - clamp((t - times.lab + 0.3) / 0.3);
    node("term").style.opacity = leave; node("say").style.opacity = ease((t - times.four - 0.6) / 0.4) * leave;
    wins.forEach(({ box, pictures }, i) => {
      const rise = ease((t - times.four - 0.15 - i * 0.12) / 0.6); box.style.opacity = rise * leave; box.style.transform = `translateY(${mix(320, 0, rise)}px)`;
      play(pictures, (t - times.four - 0.6) / 2.7);
    });
    // One window, large.
    const near = between(t, times.lab, times.end - 0.3); node("big").style.opacity = near; node("side").style.opacity = near; node("foot").style.opacity = near;
    play(big, t);
    const [, title, line] = captions.filter(([at]) => t >= at).pop() || captions[0];
    node("side").children[0].textContent = title; node("side").children[1].textContent = line;
    node("close").style.opacity = ease((t - times.end) / 0.4);
  };
  return Promise.all([...document.images].map((i) => i.decode()));
}

(async () => {
  const browser = await chromium.launch(process.env.VM_CHROMIUM ? { executablePath: process.env.VM_CHROMIUM } : {});
  const frames = fs.mkdtempSync(path.join(os.tmpdir(), "teaser-"));
  const font = fs.readFileSync(path.join(__dirname, "..", "virusmapper/gui/web/fonts/inter.woff2")).toString("base64");
  const page = await browser.newPage({ viewport: { width: 1200, height: 675 }, deviceScaleFactor: 1.6 });
  // From a file, so that it may show the pictures, which are files too.
  const sheet = path.join(frames, "teaser.html"); fs.writeFileSync(sheet, HTML);
  await page.goto(pathToFileURL(sheet).href);
  await page.addStyleTag({ content: `@font-face{font-family:Inter;font-weight:100 900;src:url(data:font/woff2;base64,${font})}` });
  await page.evaluate(setup, { systems, tour, terminal, times: TIMES });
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
