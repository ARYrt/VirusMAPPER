"use strict";
/* The window's page. Text from files (virus names, paths, errors) only ever
   reaches the document through textContent, never as markup. */

const params = new URLSearchParams(location.hash.slice(1));
const token = params.get("t") || sessionStorage.getItem("vm-token") || "";
if (token) sessionStorage.setItem("vm-token", token);
history.replaceState(null, "", location.pathname);

const MANY_DATABASES = 6;
const NO_FILTER = { words: "", outcome: "", database: "", since: "", kind: "", from: "", to: "" };
const app = {
  state: null, view: "new", job: null, result: null, chosen: null, picked: new Set(), filter: { ...NO_FILTER }, bug: { doing: "", happened: "" }, loader: null, timer: null,
  form: { paired: true, r1: null, r2: null, slots: [null, null, null, null], thresholds: {}, accepted: false, threads: "", host: null, open: false },
};
const $ = (id) => document.getElementById(id);

async function call(name, body) {
  const reply = await fetch("/api/" + name, {
    method: "POST", headers: { "X-VirusMAPPER-Token": token }, body: JSON.stringify(body || {}),
  });
  const value = await reply.json();
  if (!reply.ok) throw new Error(value.error || "the program did not answer");
  return value;
}

/* ---------- small helpers ---------- */

function el(tag, attributes, ...children) {
  const node = document.createElement(tag);
  for (const [key, value] of Object.entries(attributes || {})) {
    if (value === null || value === undefined || value === false) continue;
    if (key.startsWith("on")) node.addEventListener(key.slice(2), value);
    else if (key === "class") node.className = value;
    else if (key in node && typeof value !== "string") node[key] = value;
    else node.setAttribute(key, value === true ? "" : value);
  }
  for (const child of children.flat(4)) if (child !== null && child !== undefined && child !== false) node.append(child);
  return node;
}
const SVG = "http://www.w3.org/2000/svg";
function draw(tag, attributes, ...children) {
  const node = document.createElementNS(SVG, tag);
  for (const [key, value] of Object.entries(attributes || {})) node.setAttribute(key, value);
  node.append(...children);
  return node;
}
const ICONS = {
  new: "M12 5v14M5 12h14", run: "M7 4.5 19 12 7 19.5z", history: "M12 7v5l3.5 2M12 3.5a8.5 8.5 0 1 1-7.6 4.7M4 4v4.5h4.5",
  database: "M5 6.5c0-4 14-4 14 0v11c0 4-14 4-14 0zM5 6.5c0 4 14 4 14 0M5 12c0 4 14 4 14 0", about: "M12 21a9 9 0 1 1 0-18 9 9 0 0 1 0 18zM12 11v5M12 7.6v.1",
  result: "M4 19h16M6.5 15.5V11M12 15.5V5M17.5 15.5V8.5",
  folder: "M3.5 7c0-1 .7-1.7 1.7-1.7h4L11.300 7.500h7.500c1 0 1.700.7 1.700 1.700v8c0 1-.7 1.700-1.700 1.700H5.200c-1 0-1.700-.7-1.700-1.700z", file: "M7 3.500h7l4 4v13H7zM14 3.500v4h4",
  copy: "M9 9h10v11H9zM15 9V4H5v11h4", print: "M7 9V4h10v5M7 17H4.500V9h15v8H17M7 14h10v6H7z",
  calendar: "M5 6.500h14v13H5zM5 10.500h14M8.500 4v4M15.500 4v4", bin: "M5 7h14M9.5 7V4.500h5V7M7 7l1 12.500h8L17 7M10.500 10.500v5.500M13.500 10.500v5.500", caret: "M7 10l5 5 5-5",
  up: "M12 19V5M6 11l6-6 6 6", detected: "M5 12.500h3l2.500-7 3.500 13 2.500-6H20", weak: "M4 13c3 0 3-3 5.300-3s2.700 5 5.400 5S17 12 20 12", below_threshold: "M5 12h14",
};
function icon(name, size) {
  return draw("svg", { width: size || 18, height: size || 18, viewBox: "0 0 24 24", fill: "none", stroke: "currentColor",
    "stroke-width": 1.8, "stroke-linecap": "round", "stroke-linejoin": "round", "aria-hidden": "true" }, draw("path", { d: ICONS[name] }));
}
const count = (value) => Number(value).toLocaleString("en-US");
const plural = (value, one, many) => count(value) + " " + (value === 1 ? one : many || one + "s");
function bytes(value) {
  const units = ["B", "KB", "MB", "GB"]; let index = 0;
  while (value >= 1000 && index < 3) { value /= 1000; index += 1; }
  return (index && value < 100 ? value.toFixed(1) : Math.round(value)) + " " + units[index];
}
function duration(seconds) {
  if (seconds < 60) return seconds.toFixed(1) + " s";
  return Math.floor(seconds / 60) + " min " + String(Math.floor(seconds % 60)).padStart(2, "0") + " s";
}
const when = (iso) => iso ? new Date(iso).toLocaleString([], { dateStyle: "medium", timeStyle: "short" }) : "";
const baseName = (path) => path.split(/[\\/]/).pop();
let toastTimer;
function toast(text) {
  $("toast").replaceChildren(el("div", {}, text));
  clearTimeout(toastTimer);
  toastTimer = setTimeout(() => $("toast").replaceChildren(), 6000);
}
const attempt = (action) => async (...rest) => { try { return await action(...rest); } catch (error) { toast(error.message); } };

/* ---------- wording: a signal, never an infection ---------- */

const CALLS = { detected: "Signal detected", weak: "Weak signal", below_threshold: "Below threshold" };
const FLAG_NAMES = {
  ref_below_species_demarcation: "Below species level", ref_reads_tied: "Reads fit two references", ref_low_breadth: "Low breadth", ref_low_depth: "Low depth",
  ref_single_read: "Single read", ref_tie_position: "Tied positions", ref_uneven_coverage: "Uneven coverage",
  ref_terminal_reads_clipped: "Clipped at ends", ref_circular_wrap: "Wraps origin", host_filter_skipped: "Host reads not removed", host_reads_subtracted: "Host reads removed",
  threshold_overridden: "Threshold changed", dedup_strand_collapsed: "Duplicate reads merged", input_ambiguous_bases: "Ambiguous bases",
  input_quality_low: "Low-quality reads", input_mate_mismatch: "Mates differ",
};
const flagName = (name) => FLAG_NAMES[name] || name.replace(/_/g, " ");
const CONFIDENCE = "How much the spread of reads along this reference resembles a true positive, from a curve fitted on 12 datasets. It is not a probability of infection, and it does not know which species this is.";
const divergent = (record) => Boolean(record.identity.below_species_demarcation);

/* Below the species demarcation the reads are evidence of something in the
   genus, so the species name must not be the title. */
function title(record) {
  const taxonomy = record.taxonomy;
  if (!divergent(record)) return taxonomy.name;
  return taxonomy.genus ? "Something in the genus " + taxonomy.genus.trim() : "Something related to this reference";
}
const subtitle = (record) => divergent(record)
  ? "closest reference: " + record.taxonomy.name + ", " + record.reference : record.reference;
const identity = (record) => record.identity.mean_percent === null ? "unknown" : record.identity.mean_percent.toFixed(1) + "%";
function callBadge(record) {
  return el("span", { class: "call " + record.call }, icon(record.call, 15), CALLS[record.call] || record.call);
}
function flagTags(names, empty) {
  if (!names.length) return el("span", { class: "quiet small" }, empty || "None");
  return el("div", { class: "flags" }, [...names].sort((a, b) => severity(b) - severity(a)).map((name) => {
    const known = app.state.flags[name];
    return el("span", { class: "tag" + (known && known.severity !== "info" ? " warn" : ""), title: known ? known.description : "" }, flagName(name));
  }));
}
const severity = (name) => (name === "ref_below_species_demarcation" ? 2 : (app.state.flags[name] || {}).severity === "warn" ? 1 : 0);
function headline(records) {
  if (!records.length) return "No read aligned to any reference in this database.";
  const detected = records.filter((r) => r.call === "detected").length;
  const weak = records.filter((r) => r.call === "weak").length;
  if (detected) return "We detected something matching " + plural(detected, "reference") + (weak ? ", and " + plural(weak, "weaker signal") + "." : ".");
  if (weak) return "We found " + plural(weak, "weak signal") + ", and nothing that passed every threshold.";
  return "Some reads aligned, but nothing passed the reporting thresholds.";
}

/* ---------- frame ---------- */

const VIEWS = { new: ["New analysis", "new"], running: ["Running", "run"], result: ["Result", "result"], history: ["History", "history"], databases: ["Databases", "database"], files: ["Files", "folder"], about: ["About", "about"] };
const busy = () => app.job && app.job.state === "running";
function navigation() {
  const shown = Object.keys(VIEWS).filter((name) => (name !== "running" || busy()) && (name !== "result" || app.result));
  const item = (name) => el("button", {
    class: "nav-item", "aria-current": app.view === name ? "page" : null, onclick: () => show(name),
  }, icon(VIEWS[name][1]), VIEWS[name][0], name === "running" ? el("span", { class: "live" }) : null);
  // The arrow beside Databases opens their list, to drag from or to click.
  const caret = () => el("button", { class: "caret", id: "shelf-toggle", "aria-expanded": String(Boolean(app.shelf)), "aria-label": "List of databases", title: "List of databases", onclick: () => { app.shelf = !app.shelf; navigation(); $("shelf-toggle").focus(); } }, icon("caret", 16));
  $("nav").replaceChildren(...shown.flatMap((name) => name !== "databases" ? [item(name)] : [el("div", { class: "nav-row" }, item(name), caret()), app.shelf ? databaseShelf() : null].filter(Boolean)));
  readyToLaunch();
}
function show(name) {
  const open = $("explain"); if (open) open.remove();
  if (app.loader && name !== "running") { app.loader.destroy(); app.loader = null; }
  app.view = name;
  navigation();
  ({ new: viewNew, running: viewRunning, result: viewResult, history: viewHistory, databases: viewDatabases, files: viewFiles, about: viewAbout })[name]();
  $("content").scrollTop = 0;
}
function frame(heading, sub, actions, ...body) {
  // The title is centred over the column its page is laid out in.
  const wide = { running: 860, results: 1180, about: 800 }[body[0] && body[0].className] || 1000;
  $("toolbar").style.setProperty("--column", wide + "px");
  $("toolbar").replaceChildren(el("div", { class: "titles" }, el("h1", {}, heading), sub ? el("div", { class: "sub" }, sub) : null), el("div", { class: "actions" }, ...(actions || [])));
  $("content").replaceChildren(...body);
}

/* ---------- sheets and file picking ---------- */

function sheet(heading, build) {
  return new Promise((resolve) => {
    const before = document.activeElement;
    const close = (value) => { document.removeEventListener("keydown", onKey); $("sheet-root").replaceChildren(); if (before) before.focus(); resolve(value); };
    const onKey = (event) => { if (event.key === "Escape") close(null); };
    document.addEventListener("keydown", onKey);
    const inside = el("div", { class: "inside" }); const footer = el("footer");
    const panel = el("div", { class: "sheet", role: "dialog", "aria-modal": String(!$("panel-root").firstChild), "aria-label": heading }, el("header", {}, el("h2", {}, heading)), inside, footer);
    $("sheet-root").replaceChildren(el("div", { class: "scrim" }, panel));
    build(inside, footer, close);
    const first = panel.querySelector("input,button"); if (first) first.focus();
  });
}
// A small panel beside a sheet. It can be moved by its title, or with the arrow
// keys, resized from its corner, and it stays while the sheet is filled in.
function floating(id, heading, body, closed) {
  const root = $("panel-root");
  const place = (x, y) => {
    const box = panel.getBoundingClientRect();
    panel.style.left = Math.max(0, Math.min(x, innerWidth - box.width)) + "px";
    panel.style.top = Math.max(0, Math.min(y, innerHeight - 60)) + "px";
  };
  const again = () => { const box = panel.getBoundingClientRect(); place(box.left, box.top); };
  const close = () => { removeEventListener("resize", again); root.replaceChildren(); document.body.classList.remove("beside"); if (closed) closed(); };
  const grip = el("button", { class: "grip", type: "button", title: "Drag to move, or use the arrow keys", "aria-label": heading + ". Move with the arrow keys" }, el("span", { "aria-hidden": "true" }, "⠿"), heading);
  const panel = el("section", { class: "floating", id, role: "dialog", "aria-label": heading }, el("header", {}, grip, el("button", { class: "button", id: id + "-close", onclick: close }, "Close")), body);
  let held = null;
  grip.addEventListener("pointerdown", (event) => { if (event.button) return; const box = panel.getBoundingClientRect(); held = [event.clientX - box.left, event.clientY - box.top]; grip.setPointerCapture(event.pointerId); });
  grip.addEventListener("pointermove", (event) => { if (held) place(event.clientX - held[0], event.clientY - held[1]); });
  for (const end of ["pointerup", "pointercancel"]) grip.addEventListener(end, () => { held = null; });
  grip.addEventListener("keydown", (event) => {
    const step = { ArrowLeft: [-24, 0], ArrowRight: [24, 0], ArrowUp: [0, -24], ArrowDown: [0, 24] }[event.key];
    if (step) { event.preventDefault(); const box = panel.getBoundingClientRect(); place(box.left + step[0], box.top + step[1]); }
  });
  // Escape in the panel closes the panel and leaves the sheet with its answers.
  panel.addEventListener("keydown", (event) => { if (event.key === "Escape") { event.stopPropagation(); close(); } });
  addEventListener("resize", again);
  root.replaceChildren(panel); document.body.classList.add("beside");
  const sheetOpen = document.querySelector(".sheet"); if (sheetOpen) sheetOpen.setAttribute("aria-modal", "false");
  place(innerWidth - panel.offsetWidth - 16, 64); grip.focus();
  return close;
}
async function pick(kind, heading) {
  if (app.state.native_dialogs) {
    const reply = await call("pick", { kind, title: heading });
    if (reply.native) return reply.paths.length ? reply.paths : null;
  }
  return browse(kind, heading);
}
function browse(kind, heading) {
  const folderKind = kind === "folder"; const many = kind === "sequences";
  return sheet(heading, (inside, footer, close) => {
    const where = el("input", { type: "text", "aria-label": "Folder" });
    const places = el("div", { class: "places" }); const list = el("div", { class: "picker" });
    const chosen = new Set(); let here = null;
    const accept = el("button", { class: "button primary", disabled: true, onclick: () => done() }, folderKind ? "Use this folder" : "Choose");
    const done = () => { const paths = folderKind || (!chosen.size && here.is_database) ? [here.path] : [...chosen]; localStorage.setItem("vm-folder", here.path); close(paths); };
    const refresh = () => { accept.disabled = !(folderKind || chosen.size || (kind === "database" && here.is_database));
      for (const button of list.children) button.setAttribute("aria-pressed", String(chosen.has(button.dataset.path))); };
    const go = attempt(async (path) => {
      here = await call("browse", { kind, path }); chosen.clear(); where.value = here.path;
      places.replaceChildren(...here.places.map((p) => el("button", { class: "button", onclick: () => go(p.path) }, p.name)));
      list.replaceChildren(...[here.parent && el("button", { onclick: () => go(here.parent) }, icon("up"), "Parent folder", el("span"))].filter(Boolean), ...here.entries.map((entry) => el("button", {
        "data-path": entry.path,
        ondblclick: () => { if (!entry.folder) done(); },
        onclick: () => { if (entry.folder) return go(entry.path);
          if (!many) chosen.clear(); if (!chosen.delete(entry.path)) chosen.add(entry.path); refresh(); },
      }, icon(entry.folder ? "folder" : "file"), el("span", {}, entry.name), el("span", {}, entry.folder ? "" : bytes(entry.bytes)))));
      if (!here.entries.length) list.append(el("p", { class: "quiet", style: "padding:12px" }, folderKind ? "No folders here." : "No matching files here."));
      refresh();
    });
    where.addEventListener("keydown", (event) => { if (event.key === "Enter") go(where.value); });
    inside.append(places, where, list);
    if (kind === "database") inside.append(el("p", { class: "quiet small" }, "Open a folder that holds catalogue.json, or pick a BLAST index (.nin, .nal) or a thesis table (.tsv)."));
    if (kind === "host") inside.append(el("p", { class: "quiet small" }, "Pick the .nin or .nal file of a BLAST database of your host plant."));
    footer.append(el("button", { class: "button", onclick: () => close(null) }, "Cancel"), accept);
    go(localStorage.getItem("vm-folder") || "~");
  });
}

/* ---------- new analysis ---------- */

const THRESHOLDS = {
  min_breadth: ["Breadth of coverage", 0.05, "How much of the virus genome the reads must cover. 0.5 means half of it. Reads that all sit in one small spot are weaker evidence than reads along the whole genome."],
  weak_breadth: ["Breadth for a weak signal", 0.05, "A match that misses one of the other limits is still called a weak signal if its reads cover this much of the genome. 0.1 means one tenth. With less, it is called below threshold."],
  min_depth_median: ["Median depth", 1, "How many times a typical position of the genome was read, counting only the positions that were read at all. More readings of the same position make its letter more certain."],
  min_reads: ["Reads", 1, "The smallest number of reads that must match this virus. One or two reads can match by accident."],
  min_identity: ["Mean identity, %", 0.5, "How similar the reads must be to the reference in the database, letter by letter. 90 means that 90 of every 100 letters are the same."],
  species_demarcation: ["Species demarcation, %", 0.5, "Below this similarity the match keeps only the name of the genus, because the reads may come from a relative of the virus. Species limits differ between groups of viruses, so check the one for yours."],
  min_confidence: ["Read-distribution score", 1, "A score from 0 to 100 for how the reads are spread along the genome. Reads spread all along it score high, and reads piled up in one place score low. The scale was fitted on 12 datasets. It is not a probability of infection."],
  min_rpm: ["Reads per million", 0.1, "How many of every million reads in the sample match this virus. It lets you compare samples with different numbers of reads."],
  min_evenness: ["Evenness", 0.05, "How evenly the reads are spread along the genome. 1 is perfectly even, and 0 means that all of them are in one spot."],
  max_evalue: ["Highest E-value", "any", "How many matches this good you would expect by pure chance in a database of this size. Smaller is stricter. 1e-10 is 0.0000000001."],
  min_base_phred: ["Base quality, Phred", 1, "How sure the sequencing machine was of each letter it read. 20 means about 1 wrong letter in 100. Reads with a lower average are counted and flagged, not removed."],
};
// An "i" beside a word. It explains on hover, on keyboard focus and on a press.
function info(label, meaning) {
  const hide = () => { const open = $("explain"); if (open) open.remove(); };
  const button = el("button", { class: "explains", type: "button", "aria-label": "What is " + label + "? " + meaning }, icon("about", 15));
  const tell = () => {
    hide();
    const bubble = el("div", { id: "explain", role: "tooltip" }, el("b", {}, label), el("p", {}, meaning)); document.body.append(bubble);
    const at = button.getBoundingClientRect(); const size = bubble.getBoundingClientRect(); const foot = $("notice").getBoundingClientRect().top;
    bubble.style.left = Math.max(8, Math.min(at.left - 20, innerWidth - size.width - 8)) + "px";
    bubble.style.top = Math.max(8, at.bottom + 8 + size.height > foot ? at.top - size.height - 8 : at.bottom + 8) + "px";
  };
  for (const [event, act] of [["mouseenter", tell], ["focus", tell], ["mouseleave", hide], ["blur", hide]]) button.addEventListener(event, act);
  button.addEventListener("click", (event) => { event.preventDefault(); tell(); });
  button.addEventListener("keydown", (event) => { if (event.key === "Escape") hide(); });
  return button;
}
const chooseReads = attempt(async (which) => {
  const paths = await pick("reads", which === "r1" ? "Choose Reads 1" : "Choose Reads 2");
  if (!paths) return;
  const found = await call("inspect", { path: paths[0] });
  app.form[which] = found;
  // Only fills an empty place: a file the person chose is never replaced.
  if (app.form.paired && found.mate) {
    const other = which === "r1" ? "r2" : "r1";
    if (!app.form[other]) {
      app.form[other] = await call("inspect", { path: found.mate.path });
      if (found.mate.is_first !== (other === "r1")) [app.form.r1, app.form.r2] = [app.form.r2, app.form.r1];
      toast("Found the matching pair beside it: " + baseName(found.mate.path));
    }
  }
  viewNew();
});
const useSample = attempt(async (sample) => {
  app.form.paired = true;
  [app.form.r1, app.form.r2] = await Promise.all([call("inspect", { path: sample.r1 }), call("inspect", { path: sample.r2 })]);
  const demo = app.state.databases.find((entry) => entry.kind === "demo");
  if (demo) app.form.slots = [demo.path, null, null, null];
  viewNew(); navigation();
});
function readsRow(which, label) {
  const file = app.form[which];
  return el("div", { class: "row" }, el("span", { class: "label" }, label),
    el("div", { class: "grow" }, file
      ? [el("div", { class: "ellipsis", title: file.path }, file.name), el("div", { class: "quiet small" }, bytes(file.bytes) + ", first read " + file.read_length + " bases")]
      : el("span", { class: "quiet" }, "No file chosen")),
    file ? el("button", { class: "link", onclick: () => { app.form[which] = null; viewNew(); } }, "Clear") : null,
    el("button", { class: "button", id: "choose-" + which, onclick: () => chooseReads(which) }, "Choose…"));
}
const DATABASE_KINDS = { demo: "Demo", thesis_test: "Thesis test", custom: "Yours", broken: "Not readable" };
const kindPill = (entry) => el("span", { class: "pill is-" + entry.kind }, DATABASE_KINDS[entry.kind] || "Older format");
// What it is called, when it was made and how much is in it. The rest is in the "i".
function databaseBody(entry) {
  if (entry.kind === "broken") return [el("h3", {}, entry.name), el("p", { class: "problem small" }, "Cannot be read: " + entry.note)];
  return [el("div", { class: "disk" }, icon("database", 34), el("div", {}, el("h3", {}, el("span", {}, entry.name), info(entry.name, aboutDatabase(entry))), el("p", { class: "quiet small" }, databaseDate(entry)))),
    el("p", { class: "facts num" }, [plural(entry.records, "sequence"), count(entry.bases) + " bases", bytes(entry.bytes)].map((one) => el("span", {}, one)))];
}
function databaseCard(entry, extra) {
  return el("div", { class: "database is-" + entry.kind }, el("div", { class: "slot-head" }, kindPill(entry)), databaseBody(entry), extra);
}
// An analysis has up to four slots. Every filled one is a run of its own.
const inSlots = () => app.form.slots.filter(Boolean);
const databaseAt = (path) => app.state.databases.find((entry) => entry.path === path);
function fillSlot(path, at = -1) {
  const slots = app.form.slots, before = slots.indexOf(path);
  if (at < 0) at = before >= 0 ? before : slots.indexOf(null);
  if (at < 0) return -1;
  // Already in another slot: the two change places.
  if (before >= 0) slots[before] = slots[at];
  slots[at] = path;
  return at;
}
function emptySlot(path) { const at = app.form.slots.indexOf(path); if (at >= 0) app.form.slots[at] = null; }
function databaseSlot(path, at) {
  const entry = path && databaseAt(path), number = at + 1;
  const open = () => { app.shelf = true; navigation(); const first = $("shelf-words") || document.querySelector(".shelf-item"); if (first) first.focus(); toast("Choose one from the list under Databases"); };
  // The fourth is offered when the first three are taken.
  if (at === 3 && !entry && inSlots().length < 3) return null;
  return el("div", { class: "slot" + (entry ? " filled is-" + entry.kind : ""), "data-slot": String(at) },
    entry ? [el("div", { class: "slot-head" }, el("i", { "aria-hidden": "true" }), "Slot " + number, kindPill(entry),
      el("button", { class: "slot-out", type: "button", title: "Take it out", "aria-label": "Take " + entry.name + " out of slot " + number, onclick: () => { emptySlot(path); viewNew(); navigation(); } }, "×")), databaseBody(entry)]
      : el("button", { class: "slot-empty", type: "button", "aria-label": "Slot " + number + ", empty. Choose a database", onclick: open }, el("i", { "aria-hidden": "true" }, "+"),
        el("b", {}, at === 3 ? "One more" : app.state.settings.drag_database ? "Drag a database here" : "Choose a database"), el("span", {}, app.state.settings.drag_database ? at === 3 ? "drag or click" : "or click to choose" : "from the list under Databases")));
}
// The order of the work, drawn from the slots that are filled.
function slotsSay() {
  const many = inSlots().length, arrow = () => el("span", { class: "arrow", "aria-hidden": "true" }, "→");
  if (many < 2) return [el("p", { class: "quiet small" }, "One database is enough. With more, each is searched on its own, and one report puts the results side by side.")];
  const chips = app.form.slots.flatMap((path, at) => path ? [el("span", { class: "chip" }, "Slot " + (at + 1))] : []);
  return [el("p", { class: "order" }, "Your reads", arrow(), "one search for each database", chips, arrow(), "one report, side by side"),
    el("p", { class: "quiet small" }, "The searches run one after the other, so " + ["", "", "two", "three", "four"][many] + " databases take longer than one. Each result belongs to its own database.")];
}
function aboutDatabase(entry) {
  const sentences = [entry.description, entry.kind === "custom" && entry.description ? null : entry.note, entry.genera ? plural(entry.genera, "genus", "genera") : null,
    entry.version ? "Version " + entry.version + (entry.masked ? ", masked" : "") : null, "Kept in " + entry.path];
  return sentences.filter(Boolean).map((one) => one.replace(/\.$/, "")).join(". ");
}
function missing() {
  const form = app.form;
  if (!app.state.tools.blastn.available) return "BLAST+ was not found";
  if (busy()) return "Another job is running";
  if (!form.r1) return "First choose your reads";
  if (form.paired && !form.r2) return "Choose Reads 2, or switch to single reads";
  if (!inSlots().length) return "Choose a database";
  if (Object.keys(form.thresholds).length && !form.accepted) return "Confirm the changed thresholds";
  return null;
}
function viewNew() {
  const form = app.form; const scroll = $("content").scrollTop;
  // The toggle event comes late: a redraw before it would close the options.
  const shown = $("options"); if (shown) form.open = shown.open;
  const samples = app.state.samples;
  const changed = Object.keys(form.thresholds).length;
  const details = el("details", { class: "card", id: "options", open: form.open, ontoggle: (event) => { form.open = event.target.open; } }, el("summary", {}, "Options", changed ? el("span", { class: "tag warn" }, plural(changed, "threshold") + " changed") : null),
    el("div", { class: "row" }, el("span", { class: "label" }, "Results"), el("div", { class: "grow ellipsis", title: app.state.output_root }, app.state.output_root),
      el("button", { class: "button", onclick: attempt(async () => { const p = await pick("folder", "Where should results go?"); if (p) { app.state.output_root = p[0]; viewNew(); } }) }, "Choose…")),
    el("div", { class: "row" }, el("span", { class: "label" }, "Processors"), el("div", { class: "grow quiet" }, "Of " + app.state.threads + " on this computer. Left empty, one is used. More is faster on a large sample and slows other programs meanwhile. The search cannot use a graphics card."),
      el("input", { type: "number", min: "1", max: String(app.state.threads), value: form.threads, "aria-label": "Processors", onchange: (event) => { form.threads = event.target.value; } })),
    el("div", { class: "row" }, el("span", { class: "label" }, "Host reads"), el("div", { class: "grow" }, form.host ? el("div", { class: "ellipsis", title: form.host.path }, "Removed first, against " + form.host.name) : el("span", { class: "quiet" }, "Not removed. For a real plant sample, choose a BLAST database of the plant.")),
      form.host ? el("button", { class: "link", onclick: () => { form.host = null; viewNew(); } }, "Clear") : null,
      el("button", { class: "button", onclick: attempt(async () => { const p = await pick("host", "Choose the host database"); if (p) { form.host = await call("inspect-host", { path: p[0] }); viewNew(); } }) }, "Choose…")),
    el("div", { class: "row" }, el("div", { class: "grow" }, el("b", {}, "Thresholds"), el("p", { class: "quiet small" }, "They decide what a match is called, never whether you see it. Lowering one reports more matches, not more real viruses.")),
      changed ? el("button", { class: "button", onclick: () => { form.thresholds = {}; form.accepted = false; viewNew(); } }, "Restore defaults") : null),
    el("div", { class: "thresholds" }, Object.entries(THRESHOLDS).map(([key, [label, step, meaning]]) => el("label", {}, el("span", {}, label, info(label, meaning)),
      el("input", { type: "number", min: "0", step: String(step), class: key in form.thresholds ? "changed" : null, value: String(form.thresholds[key] ?? app.state.thresholds[key]), onchange: (event) => {
        const value = Number(event.target.value);
        if (event.target.value === "" || !Number.isFinite(value) || value === app.state.thresholds[key]) delete form.thresholds[key]; else form.thresholds[key] = value;
        form.accepted = false; viewNew(); } })))),
    changed ? el("div", { style: "padding:0 16px 16px" }, el("label", { class: "callout check", id: "accept-thresholds" }, el("input", { type: "checkbox", checked: form.accepted, onchange: (event) => { form.accepted = event.target.checked; viewNew(); } }),
      el("span", {}, "I understand this run will not be comparable with a default run. The change is recorded on the report."))) : null);
  frame("New analysis", "Sequencing reads in, matches against your database out. Everything stays on this computer.", [],
    el("div", { class: "stack" },
      app.state.tools.blastn.available ? null : el("div", { class: "callout error" }, "BLAST+ was not found, so no analysis can start. Install it, or use the portable download, which carries it. Then reopen this window."),
      el("section", { class: "group" }, el("h2", {}, "Reads", el("span", { class: "grow" }),
        el("div", { class: "segmented" }, [[true, "Paired"], [false, "Single"]].map(([value, label]) => el("button", { "aria-pressed": String(form.paired === value), onclick: () => { form.paired = value; viewNew(); } }, label)))),
      el("div", { class: "card", id: "reads-card" }, readsRow("r1", form.paired ? "Reads 1" : "Reads"), form.paired ? readsRow("r2", "Reads 2") : null,
        samples.length ? el("div", { class: "row" }, el("span", { class: "label" }, "Try it with"), el("div", { class: "grow", style: "display:flex;gap:18px;flex-wrap:wrap" }, samples.map((sample) => el("button", { class: "link", id: "sample-" + sample.name, title: "Simulated reads. Expected: " + sample.expected, onclick: () => useSample(sample) }, sample.name)))) : null)),
      el("section", { class: "group", id: "databases-section" }, el("h2", {}, el("span", {}, "Database", inSlots().length > 1 ? el("small", { id: "slots-count" }, inSlots().length + " databases, searched one after the other") : null), el("span", { class: "grow" }), el("button", { class: "button", onclick: addDatabase }, "Add existing…"), el("button", { class: "button", onclick: buildDatabase }, "Build new…")),
        el("div", { class: "slots" + (inSlots().length > 2 ? " four" : ""), id: "databases-card" }, form.slots.map(databaseSlot)),
        el("div", { id: "slots-say" }, slotsSay())),
      details));
  $("content").scrollTop = scroll;
  readyToLaunch();
}
// The start control is in the side panel, so it is there from every view.
function readyToLaunch() {
  const { r1 } = app.form, chosen = inSlots(), entry = chosen.length === 1 && databaseAt(chosen[0]), against = chosen.length > 1 ? chosen.length + " databases" : entry ? entry.name : "";
  app.launch.update({ playful: app.state.settings.drag_rocket, ready: missing() === null, busy: Boolean(busy()), hint: missing() || "", cargo: r1 ? r1.name.replace(/\.gz$/i, "").replace(/\.(fastq|fq)$/i, "") + (against ? " against " + against : "") : "" });
}
// Pressing the rocket too early leads to the part of the page that needs an answer.
function showMissing() {
  show("new");
  const form = app.form;
  if (!app.state.tools.blastn.available) return toast("BLAST+ was not found, so no analysis can start");
  if (busy()) return toast("Wait for the job that is running");
  const which = !form.r1 ? "r1" : form.paired && !form.r2 ? "r2" : null;
  if (!which && inSlots().length && $("options")) $("options").open = true;
  const place = which ? $("reads-card") : !inSlots().length ? $("databases-card") : $("accept-thresholds");
  if (!place) return;
  place.scrollIntoView({ block: "center" });
  place.classList.remove("wanted"); void place.offsetWidth; place.classList.add("wanted");
  const field = which ? $("choose-" + which) : place.querySelector("input, button");
  if (field) field.focus({ preventScroll: true });
  const sample = which === "r1" && app.state.samples.length;
  toast(missing() + (sample ? ", or press " + app.state.samples[0].name + " to try the sample" : ""));
}
const startRun = attempt(async () => {
  const form = app.form;
  app.job = await call("run", { r1: form.r1.path, r2: form.paired ? form.r2.path : null, databases: inSlots(), output_root: app.state.output_root, thresholds: form.thresholds, threads: Number(form.threads) || null, host_db: form.host ? form.host.path : null });
  show("running"); poll();
});

/* ---------- running ---------- */

const STEPS = { collapse: "Read and collapse", search: "Search", score: "Score", write: "Write the report" };
function stepText(step) {
  const c = step.counts;
  if (step.name === "collapse" && c.reads) return plural(c.reads, "read") + (c.unique ? ", " + count(c.unique) + " distinct" : "");
  if (step.name === "search") return step.done ? plural(c.hits, "alignment") + " kept" : step.seconds === null ? "" : (c.doing === "host" ? "Removing host reads, " : "BLAST is searching, ") + duration(step.seconds);
  if (step.name === "score" && c.references !== undefined) return c.references ? "Reference " + c.scored + " of " + c.references : "Nothing aligned, nothing to score";
  return step.done ? "Done" : "";
}
// Several databases are several runs. The page says which one it is at.
function partOf(job) {
  if (!(job.parts > 1)) return "";
  if (job.joining) return "Putting the " + job.parts + " results in one report";
  const entry = databaseAt(job.database);
  return "Database " + job.part + " of " + job.parts + (entry ? ", " + entry.name : "");
}
function viewRunning() {
  if (!app.job || app.job.kind !== "run") return app.job ? viewBuilding() : show("new");
  const stage = el("div");
  app.part = app.job.part;
  frame(app.job.title, partOf(app.job), [el("span", { class: "quiet num", id: "clock" }), el("button", { class: "button", id: "stop", onclick: attempt(async () => { app.job = await call("stop"); updateRunning(); }) }, "Stop")],
    el("div", { class: "running" }, el("div", { class: "card loader-stage" }, stage), el("div", { class: "card steps", id: "steps" }), el("p", { class: "quiet small", style: "text-align:center" }, "The rack has ten tubes. A tube fills only when that much of the work is done." + (app.job.parts > 1 ? " It starts again for each database." : ""))));
  app.loader = window.VMLoader ? window.VMLoader.mount(stage, {}) : null;
  updateRunning();
}
function viewBuilding() {
  const together = app.job.kind === "report";
  const stop = together ? el("button", { class: "button", onclick: attempt(async () => { app.job = await call("stop"); }) }, "Stop") : null;
  frame((together ? "" : "Building ") + app.job.title, "", [el("span", { class: "quiet num", id: "clock" }), stop].filter(Boolean), el("div", { class: "running" }, el("div", { class: "card empty" }, el("h2", { id: "build-message" }, together ? "Reading the results" : "Reading the sequences"), el("p", {}, together ? "Every sample keeps its call, identity and flags together." : "This uses the files you chose and nothing from the internet."))));
}
function updateRunning() {
  const job = app.job;
  if (app.view !== "running" || !job) return;
  if ($("clock")) $("clock").textContent = duration(job.seconds);
  if (job.kind !== "run") { if ($("build-message") && job.message) $("build-message").textContent = job.message[0].toUpperCase() + job.message.slice(1); return; }
  if (app.part !== job.part && job.state === "running") return viewRunning();
  const line = $("toolbar").querySelector(".sub"); if (line) line.textContent = partOf(job);
  if ($("stop")) { $("stop").disabled = job.stopping || job.state !== "running"; $("stop").textContent = job.stopping ? "Stopping…" : "Stop"; }
  $("steps").replaceChildren(...job.stages.map((step) => el("div", { class: "step" + (step.done ? " done" : step.seconds !== null ? " now" : "") }, el("b", {}, el("i"), STEPS[step.name]), el("span", { class: "num" }, stepText(step)))));
  if (app.loader && job.state === "running") {
    if (job.stage) app.loader.setStage(job.stage);
    for (const step of job.stages) if (step.seconds !== null) app.loader.progress(step.name, step.fraction);
  }
}
async function poll() {
  clearTimeout(app.timer);
  try { app.job = await call("job"); } catch (error) {
    if (app.view === "running") toast("The program stopped answering. Was it closed?");
    app.timer = setTimeout(poll, 3000); return;
  }
  updateRunning();
  if (busy()) { app.timer = setTimeout(poll, 150); return; }
  if (app.job) await finished(app.job);
  measureStorage();
}
async function finished(job) {
  const watching = app.view === "running";
  if (watching && app.loader) await (job.state === "done" ? app.loader.finish() : app.loader.fail());
  const still = watching && app.view === "running";
  if (job.state === "stopped") { toast(job.kind === "report" ? "Stopped. No report was written." : "Stopped. The partial run and its manifest are kept in History" + (job.part > 1 ? ", with the results already finished." : ".")); if (still) show("new"); }
  else if (job.state === "failed") {
    if (still) frame("This did not finish", job.title, [el("button", { class: "button", id: "report-this", onclick: reportBug }, "Report a bug"), el("button", { class: "button primary", onclick: () => show("new") }, "Back")], el("div", { class: "running" }, el("div", { class: "callout error selectable" }, job.error), el("details", { class: "card" }, el("summary", {}, "Technical details"), el("pre", { class: "mono selectable", style: "padding:0 16px 14px;white-space:pre-wrap;margin:0" }, job.detail || ""))));
    else toast(job.error);
  } else if (job.kind === "build") {
    app.state.databases = (await call("databases")).databases; fillSlot(job.result.database.path);
    toast(job.title + " is ready"); if (still) show("databases");
  } else if (job.kind === "report") {
    app.picked.clear(); if (still) show("history");
    await sheet("The report is ready", (inside, footer, close) => {
      inside.append(el("p", {}, job.title + ". It is a PDF, with the same figures as a table beside it."), el("p", { class: "quiet small selectable" }, job.result.directory), ...(job.result.warnings || []).map((line) => el("p", { class: "callout" }, line)));
      footer.append(el("button", { class: "button", onclick: () => close(null) }, "Close"), el("button", { class: "button", onclick: attempt(() => call("consolidated-open", { folder: true })) }, "Open folder"),
        el("button", { class: "button", id: "print-consolidated", title: "The same report on white pages, which uses less ink", onclick: attempt(() => call("consolidated-open", { print: true })) }, "Open PDF printable version"),
        el("button", { class: "button primary", id: "open-consolidated", onclick: attempt(() => call("consolidated-open", {})) }, "Open PDF"));
    });
  } else {
    app.together = job.result.runs.length > 1 ? job.result.runs : null;
    await openRun(job.result.directory, still);
    if (!still) toast(job.title + " has finished");
  }
  navigation();
}

/* ---------- result ---------- */

const openRun = attempt(async (directory, go = true, open = false) => {
  app.reading = { ...app.reading, open, together: false };
  app.result = await call("result", { directory });
  app.chosen = app.result.payload.viruses.length ? app.result.payload.viruses[0].reference : null;
  if (go) show("result"); else navigation();
});
const ROWS = 200;
function viewResult() {
  const run = app.result; const data = run.payload; const records = data.viruses;
  const kind = data.catalogue.catalogue_class === "demo" ? "Potato demo" : data.catalogue.catalogue_id || "unnamed database";
  const reading = app.reading;
  frame(data.run.sample, reading.together ? "One report over " + app.together.length + " databases" : count(data.run.total_reads) + " reads against " + kind + ", " + when(run.finished_at), []);
  $("toolbar").style.setProperty("--column", "1180px"); $("toolbar").append(resultBar(run));
  if (reading.open) return viewReport(run);
  $("content").replaceChildren(el("div", { class: "results" },
    el("p", { class: "headline" }, headline(records)),
    run.overridden.length ? el("div", { class: "callout" }, "Not comparable with a default run. Changed: " + run.overridden.map((o) => (THRESHOLDS[o.name] || [o.name])[0] + " " + o.value + " (default " + o.default + ")").join("; ") + ".") : null,
    records.length ? [el("div", { class: "card table-wrap" }, el("table", {}, el("thead", {}, el("tr", {}, ["Match", "Call", "Identity", "Flags"].map((t) => el("th", { scope: "col" }, t)), ["Reads", "Breadth", "Median depth"].map((t) => el("th", { class: "right", scope: "col" }, t)))),
      el("tbody", { id: "rows" }, records.slice(0, ROWS).map(resultRow)))),
    records.length > ROWS ? el("p", { class: "quiet small" }, "Showing the first " + ROWS + " of " + count(records.length) + ". The summary table in the run folder has all of them.") : null,
    el("div", { class: "card detail", id: "detail" })]
      : el("div", { class: "card empty" }, el("h2", {}, "Nothing to report from this database"), el("p", {}, "The search can only find what is in the database, which holds " + plural(data.catalogue.record_count || 0, "reference") + ". This is not evidence that the sample is free of viruses.")),
    el("div", { class: "card" }, el("div", { class: "row" }, el("span", { class: "label" }, "Whole run"), el("div", { class: "grow" }, flagTags(data.flags.map((f) => f.flag).filter((n) => !n.startsWith("ref_")), "No flags")), el("span", { class: "quiet small" }, run.host_line.replace(" (no --host-db given)", ""))),
      el("div", { class: "row" }, el("span", { class: "label" }, "Database"), el("div", { class: "grow quiet small" }, [kind, data.catalogue.version ? "version " + data.catalogue.version : "no version recorded", plural(data.catalogue.record_count || 0, "reference")].join(", ") + ". " + (data.catalogue.catalogue_class_description || ""))),
      el("details", { style: "border-top:1px solid var(--line-soft)" }, el("summary", {}, "Files and versions"), el("div", { class: "files selectable" }, el("div", {}, el("span", { class: "quiet" }, run.directory)),
        run.files.map((f) => el("div", {}, el("span", {}, f.name), el("span", { class: "quiet num" }, bytes(f.bytes)))), run.tools.map((t) => el("div", {}, el("span", {}, t.name), el("span", { class: "quiet" }, t.version))))))));
  if (records.length) detail(records.find((r) => r.reference === app.chosen) || records[0]);
}
function resultRow(record) {
  const choose = () => { app.chosen = record.reference; for (const row of $("rows").children) row.setAttribute("aria-selected", String(row.dataset.reference === record.reference)); detail(record); };
  return el("tr", { "data-reference": record.reference, tabindex: "0", "aria-selected": String(record.reference === app.chosen), onclick: choose, onkeydown: (event) => { if (event.key === "Enter" || event.key === " ") { event.preventDefault(); choose(); } } },
    el("td", { class: "match" }, el("b", {}, title(record)), el("span", {}, subtitle(record))), el("td", {}, callBadge(record)), el("td", { class: "num" }, identity(record)), el("td", {}, flagTags(record.flags || [])),
    el("td", { class: "right num" }, count(record.reads.total)), el("td", { class: "right num" }, (100 * record.coverage.breadth_fraction).toFixed(1) + "%"), el("td", { class: "right num" }, count(record.coverage.depth_median)));
}
function metric(label, value, note, line) { return el("div", { class: "metric" + (line ? " line" : "") }, el("span", {}, label), el("b", { class: "num" }, value), note ? el("small", {}, note) : null); }
const REASONS = { breadth: "Breadth", depth_median: "Median depth", reads: "Reads", confidence: "Read-distribution score", mean_identity: "Mean identity", rpm: "Reads per million", evenness: "Evenness" };
function reason(text, failed) {
  const match = /^(\w+)=(\S+) \(floor (\S+)\)$/.exec(text);
  return el("li", { class: failed ? "fail" : null }, el("span", {}, match ? REASONS[match[1]] || match[1] : text), match ? el("span", { class: "num" }, match[2] + (failed ? ", under the minimum of " : ", minimum ") + match[3]) : null);
}
function detail(record) {
  const chart = el("div", { class: "chart" });
  $("detail").replaceChildren(...[
    el("div", { class: "detail-head" }, el("div", { class: "grow" }, el("h2", {}, title(record)), el("p", { class: "quiet selectable" }, subtitle(record) + (record.taxonomy.family ? ", " + record.taxonomy.family.trim() : ""))), el("div", {}, callBadge(record))),
    divergent(record) ? el("div", { class: "callout" }, "Identity is " + identity(record) + ", " + record.note) : null,
    record.tied_note ? el("p", { class: "callout info" }, record.tied_note) : null,
    el("div", { class: "metrics" }, metric("Identity", identity(record)), el("div", { class: "metric wide" }, el("span", {}, "Flags"), el("div", { style: "margin-top:5px" }, flagTags(record.flags || []))),
      metric("Breadth", (100 * record.coverage.breadth_fraction).toFixed(1) + "%", "of " + count(record.consensus.reference_length) + " bases"), metric("Median depth", count(record.coverage.depth_median)), metric("Reads", count(record.reads.total), count(Math.round(record.reads.rpm)) + " per million"),
      metric("Read-distribution score", record.confidence_percent.toFixed(1), CONFIDENCE, true)),
    el("div", {}, el("p", { class: "small", style: "margin-bottom:6px;font-weight:550" }, "Read depth along the reference"), chart),
    el("details", { style: "margin:0 -16px -12px;border-top:1px solid var(--line-soft)", open: record.call !== "detected" }, el("summary", {}, "Why this call"), el("ul", { class: "why" }, record.call_failures.map((t) => reason(t, true)), record.call_reasons.map((t) => reason(t, false))))].filter(Boolean));
  attempt(async () => coverage(chart, await call("depth", { directory: app.result.directory, reference: record.reference, length: record.consensus.reference_length, bins: 500 })))();
}
function coverage(holder, profile) {
  const W = Math.max(320, holder.clientWidth); const H = 150; const left = 42; const bottom = 20; const top = 8;
  const peak = Math.max(1, ...profile.depth); const step = 10 ** Math.floor(Math.log10(peak)); const ceiling = Math.ceil(peak / step) * step;
  const x = (i) => left + (W - left) * i / profile.depth.length; const y = (v) => top + (H - top - bottom) * (1 - v / ceiling);
  let path = "M" + x(0) + " " + y(0); profile.depth.forEach((v, i) => { path += "L" + x(i).toFixed(1) + " " + y(v).toFixed(1) + "L" + x(i + 1).toFixed(1) + " " + y(v).toFixed(1); }); path += "L" + x(profile.depth.length) + " " + y(0) + "Z";
  const svg = draw("svg", { viewBox: `0 0 ${W} ${H}`, preserveAspectRatio: "none", role: "img", "aria-label": `Read depth along ${count(profile.length)} bases, highest ${count(profile.peak)}` });
  for (const v of [0, ceiling / 2, ceiling]) { svg.append(draw("line", { x1: left, x2: W, y1: y(v), y2: y(v), stroke: "var(--line)" })); const t = draw("text", { x: left - 8, y: y(v) + 4, "text-anchor": "end" }); t.textContent = count(v); svg.append(t); }
  svg.append(draw("path", { d: path, fill: "var(--accent)", "fill-opacity": ".8" }));
  [[0, "start", "1"], [.5, "middle", count(Math.round(profile.length / 2))], [1, "end", count(profile.length) + " nt"]].forEach(([at, anchor, label]) => { const t = draw("text", { x: left + (W - left) * at, y: H - 4, "text-anchor": anchor }); t.textContent = label; svg.append(t); });
  const cursor = draw("line", { y1: top, y2: H - bottom, stroke: "var(--ink)", "stroke-width": 1, visibility: "hidden" }); svg.append(cursor);
  const tip = el("div", { class: "tip", hidden: true });
  svg.addEventListener("pointermove", (event) => { const box = svg.getBoundingClientRect(); const px = (event.clientX - box.left) * W / box.width; const i = Math.floor((px - left) / (W - left) * profile.depth.length);
    if (i < 0 || i >= profile.depth.length) return; cursor.setAttribute("x1", px); cursor.setAttribute("x2", px); cursor.setAttribute("visibility", "visible"); tip.hidden = false; tip.style.left = Math.min(W - 90, Math.max(90, px)) + "px";
    tip.textContent = "Position " + count(Math.round((i + .5) * profile.length / profile.depth.length)) + ", depth " + count(Math.round(profile.depth[i])); });
  svg.addEventListener("pointerleave", () => { cursor.setAttribute("visibility", "hidden"); tip.hidden = true; });
  holder.replaceChildren(svg, tip);
}

/* ---------- history, databases, about ---------- */

// Every filter is over what the list already holds, so it answers as one types.
const OUTCOMES = { "": "Any result", detected: "Signal detected", weak: "Weak signal", none: "Nothing passed", unfinished: "Failed or stopped" };
const SINCE = { "": "Any date", 1: "Last 24 hours", 7: "Last 7 days", 30: "Last 30 days", 365: "Last 12 months" };
const KINDS = { "": "Samples and tests", RUN: "Samples only", TEST: "Tests only" };
const PAGE = 60;
const plain = (text) => String(text || "").normalize("NFD").replace(/[\u0300-\u036f]/g, "").toLowerCase();
// A day as 2026-12-30, on this computer's clock, so that days compare as text.
const dayOf = (at) => { const day = new Date(at); return [day.getFullYear(), day.getMonth() + 1, day.getDate()].map((n) => String(n).padStart(2, "0")).join("-"); };
const dayText = (day, form) => new Date(day + "T12:00").toLocaleDateString([], form || { dateStyle: "medium" });
// A month to click in. One click is one day, a second click makes it a range.
// A dot marks the days that have runs.
function calendar(filter, runs, changed) {
  const busyDays = new Set(runs.filter((run) => run.started_at).map((run) => dayOf(run.started_at))), today = dayOf(Date.now());
  const label = el("span"), root = el("div", { class: "calendar" });
  const button = el("button", { class: "button", type: "button", id: "history-calendar", "aria-haspopup": "dialog", "aria-expanded": "false", onclick: () => root.contains(panel) ? close() : open() }, icon("calendar", 16), label);
  const panel = el("div", { class: "calendar-panel", role: "dialog", "aria-label": "Choose a day or a range of days" }); let shown = null;
  const outside = (event) => { if (!root.isConnected) return close(); if (!root.contains(event.target)) close(); };
  const onKey = (event) => { if (event.key === "Escape") { close(); button.focus(); } };
  const close = () => { panel.remove(); button.setAttribute("aria-expanded", "false"); document.removeEventListener("pointerdown", outside); document.removeEventListener("keydown", onKey); };
  const open = () => {
    const start = new Date((filter.to || today) + "T12:00"); shown = new Date(start.getFullYear(), start.getMonth(), 1, 12);
    // To the side that has room.
    root.append(panel); panel.classList.toggle("rightwards", button.getBoundingClientRect().right - 268 < $("content").getBoundingClientRect().left + 8); draw(); button.setAttribute("aria-expanded", "true"); document.addEventListener("pointerdown", outside); document.addEventListener("keydown", onKey);
  };
  const choose = (day) => {
    if (filter.from && filter.from === filter.to && day !== filter.from) [filter.from, filter.to] = [filter.from, day].sort();
    else filter.from = filter.to = day;
    tell(); draw(); changed(); const again = panel.querySelector(`[data-day="${day}"]`); if (again) again.focus();
  };
  const turn = (by) => { shown = new Date(shown.getFullYear(), shown.getMonth() + by, 1, 12); draw(); };
  const draw = () => {
    const year = shown.getFullYear(), month = shown.getMonth(), blank = (shown.getDay() + 6) % 7, days = new Date(year, month + 1, 0).getDate();
    const names = [1, 2, 3, 4, 5, 6, 7].map((n) => new Date(2024, 0, n, 12).toLocaleDateString([], { weekday: "narrow" }));
    panel.replaceChildren(el("header", {}, el("button", { class: "button", type: "button", id: "month-before", "aria-label": "Month before", onclick: () => turn(-1) }, "‹"), el("b", { role: "status" }, shown.toLocaleDateString([], { month: "long", year: "numeric" })), el("button", { class: "button", type: "button", id: "month-after", "aria-label": "Month after", disabled: dayOf(new Date(year, month + 1, 1, 12)) > today, onclick: () => turn(1) }, "›")),
      el("div", { class: "days" }, names.map((name) => el("i", { "aria-hidden": "true" }, name)), Array.from({ length: blank }, () => el("span")), Array.from({ length: days }, (_none, at) => {
        const day = dayOf(new Date(year, month, at + 1, 12)), inside = filter.from && day >= filter.from && day <= filter.to;
        return el("button", { type: "button", "data-day": day, class: (busyDays.has(day) ? "has-runs" : "") + (inside ? " inside" : "") + (day === filter.from || day === filter.to ? " edge" : ""), disabled: day > today, "aria-pressed": String(Boolean(inside)), "aria-label": dayText(day) + (busyDays.has(day) ? ", has runs" : ""), onclick: () => choose(day) }, String(at + 1));
      })), el("p", { class: "quiet small" }, !filter.from ? "Click a day. Click another for a range." : filter.from === filter.to ? "Click another day for a range." : "Click a day to start again."));
  };
  const tell = () => {
    label.textContent = !filter.from ? "Calendar" : filter.from === filter.to ? dayText(filter.from) : dayText(filter.from, { month: "short", day: "numeric" }) + " to " + dayText(filter.to);
    button.classList.toggle("chosen", Boolean(filter.from));
  };
  tell(); root.append(button);
  return { root, tell };
}
function chosenRuns(runs, filter) {
  const words = plain(filter.words).split(/\s+/).filter(Boolean), oldest = filter.since ? Date.now() - filter.since * 864e5 : 0;
  return runs.filter((run) => {
    const calls = run.calls, unfinished = ["failed", "cancelled", "running"].includes(run.status);
    const outcome = { "": true, detected: Boolean(calls.detected), weak: Boolean(calls.weak), none: !unfinished && !calls.detected && !calls.weak, unfinished }[filter.outcome];
    return outcome && (!filter.kind || run.kind === filter.kind) && (!filter.database || run.database === filter.database) && (!oldest || new Date(run.started_at) >= oldest)
      && (!filter.from || (Boolean(run.started_at) && dayOf(run.started_at) >= filter.from && dayOf(run.started_at) <= filter.to))
      && words.every((word) => plain([run.sample, run.database, baseName(run.directory)].join(" ")).includes(word));
  });
}
const viewHistory = attempt(async () => {
  const data = await call("history");
  if (app.view !== "history") return;
  const status = { failed: "Failed", cancelled: "Stopped", running: "Unfinished" };
  const together = el("button", { class: "button primary", id: "together", onclick: attempt(async () => { app.job = await call("consolidate", { directories: [...app.picked] }); show("running"); poll(); }) });
  const tally = () => { const n = app.picked.size; together.disabled = n < 2 || Boolean(busy()); together.textContent = n < 2 ? "One report of several" : "One report of " + n; together.title = n < 2 ? "Tick two or more results" : ""; };
  const known = new Set(data.runs.map((run) => run.directory)); for (const one of app.picked) if (!known.has(one)) app.picked.delete(one);
  tally();
  const runRow = (run) => {
    const bad = status[run.status];
    const tick = el("input", { type: "checkbox", disabled: Boolean(bad), checked: app.picked.has(run.directory), "aria-label": "Include " + (run.sample || "this sample") + ", " + when(run.started_at), onchange: () => { app.picked[tick.checked ? "add" : "delete"](run.directory); tally(); } });
    return el("div", { class: "run" }, el("label", { class: "tick" }, tick), el("button", { class: "row", disabled: Boolean(bad), onclick: () => openRun(run.directory) }, el("div", { class: "grow" }, el("b", {}, run.sample || "Unnamed sample"), el("div", { class: "quiet small" }, [when(run.started_at), run.database, run.interface === "cli" ? "command line" : null, bad ? run.error : null].filter(Boolean).join(", "))),
      bad ? el("span", { class: "tag bad" }, bad) : el("div", { class: "outcome" }, Object.keys(CALLS).filter((name) => run.calls[name]).map((name) => {
        const call = run.calls[name]; const range = call.identity ? [...new Set(call.identity.map((v) => v.toFixed(1)))].join(" to ") + "% identity" : "identity unknown";
        return el("div", {}, el("span", { class: "tag " + { detected: "blue", weak: "warn" }[name] }, call.count + " " + (name === "below_threshold" ? "below threshold" : plural(call.count, name === "weak" ? "weak signal" : "signal").replace(/^\S+ /, "") + (name === "detected" ? " detected" : ""))),
          el("span", { class: "small num" }, range), call.flags.map((flag) => el("span", { class: "tag" }, flagName(flag))));
      }), !Object.keys(run.calls).length ? el("span", { class: "tag" }, "No alignment") : null, run.overridden ? el("span", { class: "tag warn" }, "Thresholds changed") : null)));
  };
  const where = "Runs from this window and from the command line, in " + data.output_root;
  if (!data.runs.length) return frame("History", where, [], el("div", { class: "stack" }, el("div", { class: "card empty" }, el("h2", {}, "No runs yet"), el("p", {}, "Finished analyses appear here, including those you run from the command line into the same folder."), el("button", { class: "button", onclick: () => show("new") }, "Start one"))));

  const filter = app.filter, databases = [...new Set(data.runs.map((run) => run.database).filter(Boolean))].sort();
  if (filter.database && !databases.includes(filter.database)) filter.database = "";
  const list = el("div", { class: "history-list" }), told = el("p", { class: "quiet small", id: "history-count", role: "status" });
  const words = el("input", { type: "search", id: "history-words", placeholder: "Search sample or database", "aria-label": "Search sample or database", value: filter.words, oninput: () => { filter.words = words.value; fill(); } });
  const choices = (key, heading, entries) => {
    const box = el("select", { id: "history-" + key, "aria-label": heading, onchange: () => { filter[key] = box.value; if (key === "since") { filter.from = filter.to = ""; days.tell(); } fill(); } }, entries.map(([value, label]) => el("option", { value, selected: String(filter[key]) === value }, label)));
    return box;
  };
  const pickers = [choices("outcome", "Result", Object.entries(OUTCOMES)), choices("database", "Database", [["", "Any database"], ...databases.map((name) => [name, name])]), choices("since", "Date", [["", SINCE[""]], ...Object.entries(SINCE).filter(([value]) => value)]), choices("kind", "Kind", Object.entries(KINDS))];
  // The list of periods and the calendar ask the same thing, so one replaces the other.
  const days = calendar(filter, data.runs, () => { filter.since = ""; $("history-since").value = ""; fill(); });
  const clear = el("button", { class: "link", id: "history-clear", onclick: () => { Object.assign(filter, NO_FILTER); words.value = ""; for (const box of pickers) box.value = ""; days.tell(); fill(); words.focus(); } }, "Clear");
  // Rows are drawn as they are scrolled to, a page at a time, under their month.
  let found = [], drawn = 0, month = "", card = null;
  const month_of = (run) => run.started_at ? new Date(run.started_at).toLocaleDateString([], { month: "long", year: "numeric" }) : "No date";
  const more = () => {
    for (const run of found.slice(drawn, drawn + PAGE)) {
      if (!card || month_of(run) !== month) { month = month_of(run); card = el("div", { class: "card history" }); end.before(el("section", { class: "group" }, el("h2", {}, month), card)); }
      card.append(runRow(run));
    }
    drawn = Math.min(found.length, drawn + PAGE); end.hidden = drawn >= found.length;
  };
  const end = el("button", { class: "button", id: "history-more", onclick: () => more() }, "Show more");
  const fill = () => {
    found = chosenRuns(data.runs, filter); drawn = 0; card = null;
    const narrowed = Object.values(filter).some(Boolean);
    told.textContent = narrowed ? count(found.length) + " of " + plural(data.runs.length, "run") : plural(data.runs.length, "run");
    clear.hidden = !narrowed; list.replaceChildren(end); more();
    if (!found.length) list.append(el("div", { class: "card empty" }, el("h2", {}, "No run matches"), el("p", {}, "Change the search or a filter, or clear them all.")));
  };
  frame("History", where, [together], el("div", { class: "stack" }, el("div", { class: "filters", role: "search" }, words, pickers.slice(0, 3), days.root, pickers[3], el("div", { class: "filters-foot" }, told, clear)), list));
  fill();
  const nearEnd = new IntersectionObserver((seen) => { if (!end.isConnected && !list.isConnected) nearEnd.disconnect(); else if (seen.some((one) => one.isIntersecting) && !end.hidden) more(); }, { root: $("content"), rootMargin: "400px" });
  nearEnd.observe(end);
});

/* ---------- report a bug ---------- */

// The program writes the report and opens a message with it. The person reads
// it and sends it. Nothing leaves this computer from here.
const reportBug = attempt(async () => {
  const about = await call("bug"), draft = app.bug;
  await sheet("Report a bug", (inside, footer, close) => {
    const field = (key, heading, hint) => {
      const box = el("textarea", { id: "bug-" + key, rows: "3", placeholder: hint, oninput: () => { draft[key] = box.value; refresh(); } }); box.value = draft[key];
      return el("label", { class: "field" }, el("span", {}, heading), box);
    };
    const whole = () => about.template.replace(/\{(doing|happened|facts)\}/g, (_all, key) => key === "facts" ? about.facts : draft[key].trim() || "-");
    const preview = el("pre", { class: "mono selectable bug-preview", id: "bug-preview" });
    const copy = async () => { try { await navigator.clipboard.writeText(whole()); return true; } catch (error) { return false; } };
    const open = (place) => attempt(async () => {
      const copied = await copy(), reply = await call("bug-open", { where: place, text: whole() });
      const by = place === "email" ? "Your mail program opens with the report. Read it and press Send." : "GitHub opens in your browser. Read it and submit it.";
      toast(reply.opened ? by : copied ? "No program opened. The report is copied: paste it in a message to " + about.email : "No program opened. Copy the report below and send it to " + about.email);
    });
    const email = el("button", { class: "button primary", id: "bug-email", onclick: open("email") }, "Write the email");
    const copier = el("button", { class: "button", id: "bug-copy", onclick: async () => { toast(await copy() ? "Copied. Paste it in a message to " + about.email : "Could not copy. Select the text below"); } }, "Copy");
    const github = el("button", { class: "link", id: "bug-github", title: "Needs a GitHub account. Anyone can read it", onclick: open("github") }, "Post it on GitHub instead");
    const refresh = () => { preview.textContent = whole(); for (const one of [email, copier, github]) one.disabled = !draft.happened.trim(); };
    inside.append(field("happened", "What went wrong?", "The search stopped at the second step and showed an error"), field("doing", "What were you doing?", "I chose two files and pulled the rocket up"),
      el("p", { class: "small" }, "Press ", el("b", {}, "Write the email"), " and your mail program opens with everything filled in. No mail program on this computer? Press ", el("b", {}, "Copy"), " and paste it in a message to ", el("span", { class: "selectable" }, about.email), "."),
      el("details", {}, el("summary", {}, "See the whole report"), preview),
      el("p", { class: "quiet small" }, "Nothing is sent until you send it. File names and folders are left out. Please do not add sequences or sample names."));
    footer.append(github, el("span", { class: "grow" }), el("button", { class: "button", onclick: () => close(null) }, "Close"), copier, email); refresh();
  });
});
const addDatabase = attempt(async () => {
  const paths = await pick("database", "Add an existing database");
  if (!paths) return;
  const reply = await call("database-add", { path: paths[0] });
  if (reply.needs_import) return importDatabase(reply.needs_import);
  app.state.databases = reply.databases; const at = fillSlot(reply.added.path); toast(reply.added.name + (at < 0 ? " added to the list. The four slots are full" : " added")); show(app.view);
});
const TEXT_FIELD = (heading, hint, attributes) => { const input = el("input", { type: "text", ...attributes }); return [input, el("label", { class: "field" }, el("span", {}, heading), input, hint ? el("span", { class: "quiet small", style: "font-weight:400" }, hint) : null)]; };
async function importDatabase(source) {
  if (busy()) throw new Error("Another job is running. Wait for it to finish, or stop it.");
  const thesisLikely = /PlantVirusesDB_0420/i.test(source);
  const wanted = await sheet("Import this database", (inside, footer, close) => {
    const go = el("button", { class: "button primary", onclick: () => close({ source, name: name.value, description: description.value, thesis_test: thesis.checked }) }, "Import");
    const [name, nameField] = TEXT_FIELD("Name", "", { value: thesisLikely ? "thesis-april-2020" : baseName(source).replace(/\.[^.]*$/, ""), oninput: () => { go.disabled = !name.value.trim(); } });
    const [description, descriptionField] = TEXT_FIELD("What it is for", "Printed on every report that uses it.", {});
    const thesis = el("input", { type: "checkbox", checked: thesisLikely });
    inside.append(el("p", { class: "quiet" }, baseName(source) + " has no catalogue, so a run could not say what it searched. Importing makes a copy with one: a version, a checksum and where it came from. The original is not changed."), nameField, descriptionField,
      el("label", { class: "check" }, thesis, el("span", {}, "This is the April 2020 thesis test database", el("span", { class: "quiet small", style: "display:block" }, "It is labelled as a test database whose curation was not recorded, and its size is checked against the documented one."))));
    footer.append(el("button", { class: "button", onclick: () => close(null) }, "Cancel"), go);
  });
  if (!wanted) return;
  app.job = await call("database-import", wanted); show("running"); poll();
}
function ncbiSteps(searched, closed) {
  const guide = app.state.ncbi; const steps = el("div", { class: "guide-steps" });
  const lesson = () => {
    const one = guide.presets.find((entry) => entry.id === choice.value);
    steps.replaceChildren(...[el("p", { class: "quiet small" }, one.note),
      el("div", {}, el("button", { class: "button primary", id: "ncbi-open", title: one.url, onclick: attempt(async () => { await call("ncbi-open", { id: one.id }); searched(one); toast("The search is opening in your browser"); }) }, "Open this search on " + one.site)),
      one.tested ? null : el("p", { class: "callout" }, guide.untested), el("ol", {}, one.steps.map((step) => el("li", {}, step))), one.narrowing.length ? el("p", { class: "small" }, "To narrow the list: " + one.narrowing.join(" ")) : null, el("p", { class: "quiet small" }, one.format_note), ...guide.good_to_know.slice(1).map((line) => el("p", { class: "quiet small" }, line))].filter(Boolean));
  };
  const choice = el("select", { id: "ncbi-choice", onchange: lesson }, guide.presets.map((one) => el("option", { value: one.id }, one.title)));
  lesson();
  return floating("ncbi-steps", "Sequences from NCBI", el("div", { class: "guide-body" }, el("p", { class: "quiet small" }, "Ready-made searches on NCBI's own pages. Nothing is fetched by this program, and no account is needed."),
    el("label", { class: "field" }, el("span", {}, "What are you looking for?"), choice), steps), closed);
}
// A question with a few answers. The first is the one we recommend, and it is
// chosen already. The long explanation is behind the small i.
function options(id, question, meaning, answers, value, changed) {
  const state = { value: answers.some(([key]) => key === value) ? value : answers[0][0] };
  const rows = answers.map(([key, label, line, more], index) => {
    const input = el("input", { type: "radio", name: id, value: key, checked: key === state.value, onchange: () => { state.value = key; tell(); changed(); } });
    return { key, more, row: el("div", { class: "option" }, el("label", {}, input, el("span", {}, el("b", {}, label), index ? null : el("em", {}, "Recommended"), el("span", { class: "quiet small" }, line))), more || null) };
  });
  const tell = () => rows.forEach((one) => { one.row.classList.toggle("on", one.key === state.value); if (one.more) one.more.hidden = one.key !== state.value; });
  tell();
  state.field = el("div", { class: "field options", id: "options-" + id, role: "radiogroup", "aria-label": question }, el("span", {}, question, info(question, meaning)), ...rows.map((one) => one.row));
  return state;
}
const template = attempt(async (files) => {
  const folder = await pick("folder", "Where should the template go?");
  if (!folder) return;
  const made = await call("metadata-template", { folder: folder[0], files });
  toast(baseName(made.path) + " is ready, with " + plural(made.rows, "row") + " to fill in");
});
const buildDatabase = attempt(async () => {
  if (busy()) throw new Error("Another job is running. Wait for it to finish, or stop it.");
  let draft = { name: "", description: "", query: "", files: [], metadata: null, names: null, include_unverified: false };
  // The steps live outside the sheet, so they stay open while files are chosen.
  let queryField = null, closeSteps = null;
  const searched = (one) => {
    const known = (text) => !text.trim() || app.state.ncbi.presets.some((entry) => entry.query === text);
    if (queryField && queryField.isConnected) { if (known(queryField.value)) queryField.value = one.query; } else if (known(draft.query)) draft.query = one.query;
  };
  const openSteps = () => { if (closeSteps) return $("ncbi-steps").querySelector(".grip").focus(); closeSteps = ncbiSteps(searched, () => { closeSteps = null; if ($("ncbi-link")) $("ncbi-link").focus(); }); };
  try { for (;;) {
    // Choosing files opens another sheet, so the answers so far are carried over.
    const reply = await sheet("Build a database", (inside, footer, close) => {
      const now = () => ({ ...draft, name: name.value, description: description.value, query: query.value, names: names.value, include_unverified: unverified.value === "use" });
      const refresh = () => { const missing = !name.value.trim() ? "Give it a name." : !draft.files.length ? "Choose the sequence files." : own() && !draft.metadata ? "Choose the table, or pick the other option." : ""; go.disabled = Boolean(missing); $("still-needed").textContent = missing; };
      const go = el("button", { class: "button primary", onclick: () => close({ draft: now() }) }, "Build");
      const [name, nameField] = TEXT_FIELD("Name", "", { placeholder: "potato-colombia-2026", value: draft.name, oninput: refresh });
      const [description, descriptionField] = TEXT_FIELD("What it is for", "", { placeholder: "Potato viruses, Antioquia, RefSeq plus our isolates", value: draft.description });
      const [query, queryLabel] = TEXT_FIELD("Where the sequences came from", "", { placeholder: "NCBI search, date, who chose them", value: draft.query });
      const leave = (kind) => () => close({ draft: now(), pick: kind });
      const chosen = draft.files.length > 0;
      const table = el("div", { class: "option-more" }, draft.metadata
        ? el("p", { class: "small" }, "Chosen: " + baseName(draft.metadata) + " ", el("button", { class: "link", onclick: () => close({ draft: { ...now(), metadata: null }, pick: "none" }) }, "Clear"))
        : el("ol", { class: "small" }, el("li", {}, el("button", { class: "button", id: "make-template", onclick: leave("template") }, "Get a template…"), " Fill it in with Excel or LibreOffice."), el("li", {}, el("button", { class: "button", onclick: leave("table") }, "Choose table…"), " Save it as CSV, then choose it.")));
      const own = () => names.value === "table";
      const names = options("names", "Virus names (annotation, metadata)", "A FASTA file holds only a title and the sequence. A table adds the virus name, genus, family, host, country, and whether the genome is linear or circular. A GenBank file usually states these already.",
        draft.fasta
          ? [["table", "Add a table with the names", "One row for each sequence.", table], ["files", "Use the FASTA titles", "Genus and family stay empty. Every genome counts as linear."]]
          : [["files", "Take them from the GenBank files", "Nothing to do."], ["table", "Correct them with a table", "Only if a name in the files is wrong or missing.", table]],
        draft.names, () => refresh());
      const unverified = options("unverified", "Records NCBI marks UNVERIFIED", "NCBI adds this mark when it could not confirm a sequence or its annotation. The mark is read from GenBank files only. The database keeps a list of every record left out.",
        [["leave", "Leave them out", "Safer: a wrong reference can give a misleading match."], ["use", "Use them too", "Only if you need one of these records."]],
        draft.include_unverified ? "use" : "leave", () => {});
      queryField = query;
      const notes = el("details", { class: "notes" }, el("summary", {}, "Notes for later, optional"), el("div", { class: "notes-body" }, descriptionField, queryLabel));
      notes.open = Boolean(draft.notes); notes.addEventListener("toggle", () => { draft.notes = notes.open; });
      inside.append(nameField,
        el("div", { class: "field" }, el("span", {}, "Sequence files", info("Sequence files", "One or more GenBank or FASTA files that you already have. This program does not download sequences.")),
          el("p", { class: "quiet small" }, chosen ? draft.files.map(baseName).join(", ") : "GenBank is best: it carries the virus names. FASTA works too."),
          el("div", { class: "beside-link" }, el("button", { class: "button", onclick: leave("sequences") }, chosen ? "Change files…" : "Choose files…"),
            el("span", { class: "small", id: "ncbi-offer" }, chosen ? null : "None yet? ", el("button", { class: "link", id: "ncbi-link", onclick: openSteps }, chosen ? "Get more from NCBI" : "Get them from NCBI, step by step")))),
        ...(chosen ? [names.field, draft.genbank ? unverified.field : null] : []).filter(Boolean), notes);
      footer.append(el("button", { class: "button", onclick: () => close(null) }, "Cancel"), go); footer.prepend(el("span", { class: "quiet small grow", id: "still-needed", role: "status" })); refresh();
    });
    if (!reply) return;
    draft = reply.draft;
    if (!reply.pick) break;
    if (reply.pick === "none") continue;
    if (reply.pick === "template") { await template(draft.files); continue; }
    const paths = await pick(reply.pick, reply.pick === "table" ? "Choose the metadata table" : "Choose sequence files");
    if (paths) { if (reply.pick === "table") draft.metadata = paths[0]; else await attempt(async () => { const kinds = await call("sequence-kinds", { files: paths }); draft = { ...draft, files: paths, ...kinds, names: null, metadata: null }; })(); }
  } } finally { if (closeSteps) closeSteps(); }
  app.job = await call("database-build", { ...draft, metadata: draft.names === "table" ? draft.metadata : null }); show("running"); poll();
});
function viewDatabases() {
  const thesis = app.state.databases.some((entry) => entry.kind === "thesis_test");
  frame("Databases", "A search can only find what its database holds.", [el("button", { class: "button", onclick: addDatabase }, "Add existing…"), el("button", { class: "button primary", onclick: buildDatabase }, "Build new…")], el("div", { class: "stack" },
    el("div", { class: "databases" }, app.state.databases.map((entry) => databaseCard(entry,
      el("div", { class: "database-does" }, entry.kind === "broken" ? null : el("button", { class: "link", onclick: () => takeDatabase(entry) }, "Use for an analysis"),
        entry.kind === "demo" ? null : el("button", { class: "link", title: "The files stay where they are", onclick: attempt(async () => { app.state.databases = (await call("database-forget", { path: entry.path })).databases; emptySlot(entry.path); viewDatabases(); }) }, "Remove from list"))))),
    thesis ? null : el("div", { class: "callout info" }, el("b", {}, "The April 2020 thesis test database is not included. "), "It holds 37,019 sequences and 112.5 million bases, and was built for the university thesis and tested against real laboratory sequencing outputs. How it was curated is not recorded. If you have a copy, use Add existing and choose its .nin file.")));
}
function viewAbout() {
  const c = app.state.credits; const signature = window.VMSignature.mark();
  const text = (heading, ...body) => el("div", { class: "card text selectable" }, el("h3", {}, heading), ...body);
  frame("About", "", [], el("div", { class: "about" },
    el("div", { class: "card about-head" }, el("img", { src: "icon.svg", width: "84", height: "84", alt: "" }), el("div", { class: "who" }, el("h2", {}, "VirusMAPPER 2.0"), el("p", { class: "quiet" }, "Version " + app.state.version + ". Reference-guided detection of plant viruses in sequencing reads."), el("p", {}, "Written by ", el("b", {}, c.author)), el("p", { class: "quiet small" }, c.contact.join(", "))), signature.button, signature.words),
    text("How it works", el("img", { class: "workflow", src: "workflow.svg", alt: "Sequencing reads are read and collapsed. If a host database is chosen, host reads are removed. The rest are searched with BLAST+ against a virus database. The aligned reads are scored for consensus, coverage, identity and flags, and a report, tables and consensus sequences are written. Every record then needs an independent targeted assay." })),
    text("Credits", el("div", { class: "people" }, c.credits.map((n) => el("span", {}, n)))),
    text("Research group", el("p", {}, c.group), el("p", { class: "quiet" }, c.institution)),
    text("Financed by", el("p", {}, c.funding.slice(0, -1).join(", ") + " and " + c.funding[c.funding.length - 1] + ". " + c.agreement + "."), el("p", {}, "Project: “" + c.project + "” (" + c.project_code + ").")),
    text("Method", el("p", {}, c.method), el("p", { class: "quiet" }, "doi:" + c.method_doi)),
    text("What this tool does not tell you", ["scope", "detection_meaning", "confidence_is", "confirmation_notice", "no_performance_claim"].map((key) => el("p", {}, app.state.constraints[key]))),
    text("Software", c.software.map((n) => el("p", { class: "quiet" }, n))), el("div", { class: "callout info" }, app.state.licence.join(" ")), el("div", { class: "quiet small", style: "text-align:center" }, c.copyright.map((line) => el("p", {}, line)))));
}

/* ---------- disk space ---------- */

// The size of VirusMAPPER's own folders, measured again after everything that writes.
const measureStorage = async () => {
  try { app.storage = await call("storage"); } catch (error) { return; }
  $("storage").textContent = "Disk space: " + bytes(app.storage.total_bytes); $("storage-line").hidden = false;
};
const showStorage = attempt(async () => {
  await measureStorage(); const s = app.storage; if (!s) return;
  await sheet("Disk space VirusMAPPER uses", (inside, footer, close) => {
    inside.append(el("p", {}, el("b", { class: "storage-total" }, bytes(s.total_bytes)), s.free_bytes === null ? "" : ", with " + bytes(s.free_bytes) + " free on this disk"),
      el("div", { class: "storage-bar", "aria-hidden": "true" }, s.kinds.filter((one) => one.bytes).map((one) => el("i", { class: "s-" + one.kind, style: "flex-grow:" + one.bytes / s.total_bytes }))),
      el("div", { class: "card" }, s.kinds.map((one) => el("div", { class: "row" }, el("i", { class: "storage-key s-" + one.kind, "aria-hidden": "true" }), el("div", { class: "grow" }, one.label), el("span", { class: "quiet small num" }, plural(one.files, "file")), el("b", { class: "num" }, bytes(one.bytes))))),
      el("p", {}, "Sequence files take " + bytes(s.sequence_bytes) + " of this."),
      el("p", { class: "quiet small selectable", style: "overflow-wrap:anywhere" }, "Counted: " + s.data_folder + " and " + s.program_folder + ". Reads, databases and results you keep in folders of your own are not counted."));
    footer.append(el("button", { class: "button", id: "free-space", onclick: () => { close(null); freeSpace(); } }, "Free up space…"), el("span", { class: "grow" }), el("button", { class: "button", onclick: attempt(() => call("storage-open")) }, "Open folder"), el("button", { class: "button primary", onclick: () => close(null) }, "Close"));
  });
});

/* ---------- start ---------- */

// Quit is asked here, in our own words. The X of a browser window can only show
// the browser's own question, so it does that when there is something to lose.
let asking = false;
async function askToQuit() {
  if (asking || app.quitting) return; asking = true;
  const running = busy();
  const sure = await sheet("Quit VirusMAPPER?", (inside, footer, close) => {
    inside.append(running ? el("p", { class: "callout" }, "Something is still running. If you quit now, it stops and is not finished.") : el("p", {}, "Your results and databases are saved."));
    footer.append(el("button", { class: "button", id: "quit-stay", onclick: () => close(false) }, running ? "Keep it running" : "Stay"), el("button", { class: "button " + (running ? "danger" : "primary"), id: "quit-go", onclick: () => close(true) }, running ? "Stop and quit" : "Quit"));
  }).finally(() => { asking = false; });
  if (!sure) return;
  await call("quit"); app.quitting = true; clearTimeout(app.timer);
  document.body.replaceChildren(el("div", { class: "goodbye" }, el("img", { src: "icon.svg", alt: "", width: "72", height: "72" }), el("h1", {}, "VirusMAPPER is closed"), el("p", { class: "quiet" }, "You can close this window.")));
  window.close();
}
window.addEventListener("beforeunload", (event) => { if (busy() && !app.quitting) event.preventDefault(); });
window.addEventListener("pagehide", () => navigator.sendBeacon("/api/bye?t=" + encodeURIComponent(token)));
let resizing;
window.addEventListener("resize", () => { clearTimeout(resizing); resizing = setTimeout(() => { if (app.view === "result" && app.result && app.chosen) detail(app.result.payload.viruses.find((r) => r.reference === app.chosen)); }, 200); });

// Once files.js and welcome.js are here too.
document.addEventListener("DOMContentLoaded", async () => {
  try { app.state = await call("state"); } catch (error) {
    $("content").replaceChildren(el("div", { class: "card empty" }, el("h2", {}, "This window has lost its program"), el("p", {}, "Close it and open VirusMAPPER again. (" + error.message + ")"))); return;
  }
  $("version").textContent = "VirusMAPPER 2.0, v" + app.state.version;
  const blast = app.state.tools.blastn;
  $("engine").classList.toggle("missing", !blast.available);
  $("engine").append(el("i"), el("span", { class: "ellipsis" }, blast.available ? (blast.version || "BLAST+").replace("blastn: ", "BLAST+ ") : "BLAST+ not found"));
  app.job = app.state.job;
  window.VMSignature.listen(() => !busy() && !["running", "result"].includes(app.view) && !$("sheet-root").firstChild ? $("content") : null);
  app.launch = window.VMLaunch.mount($("launch"), { start: startRun, explain: showMissing });
  $("quit").addEventListener("click", attempt(askToQuit));
  $("storage").addEventListener("click", showStorage); measureStorage();
  $("storage-line").append(info("Disk space", "How much room VirusMAPPER takes on this computer: the program, your results, your databases and what is in the bin. Files you keep in other folders are not counted. Press the number to see each part."));
  $("bug").addEventListener("click", reportBug);
  $("home").addEventListener("click", () => show("new"));
  $("settings").addEventListener("click", showSettings);
  if (busy()) { show("running"); poll(); } else { show("new"); if (!app.state.settings.welcomed) showWelcome(); }
});
