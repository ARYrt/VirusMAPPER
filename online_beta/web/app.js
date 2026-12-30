/* The closed beta page. No library, no outside request. Everything that came
   from a file or from the server reaches the document as text, never as HTML. */
"use strict";

const $ = (id) => document.getElementById(id);
const ROLES = ["r1", "r2", "reference"];
const HINTS = Object.fromEntries(ROLES.map((role) => [role, $("n-" + role).textContent]));
const CALLS = { detected: "Signal detected", weak: "Weak signal", below_threshold: "Below threshold" };
const STATES = { uploading: "Upload not finished", queued: "Waiting", running: "Running", finished: "Finished", failed: "Did not finish" };
/* The same short names the window uses. */
const FLAGS = {
  ref_below_species_demarcation: "Below species level", ref_low_breadth: "Low breadth", ref_low_depth: "Low depth",
  ref_single_read: "Single read", ref_tie_position: "Tied positions", ref_uneven_coverage: "Uneven coverage",
  ref_terminal_reads_clipped: "Clipped at ends", ref_circular_wrap: "Wraps origin",
  host_filter_skipped: "Host reads not removed", host_reads_subtracted: "Host reads removed",
  threshold_overridden: "Threshold changed", dedup_strand_collapsed: "Duplicate reads merged",
  input_ambiguous_bases: "Ambiguous bases", input_quality_low: "Low-quality reads", input_mate_mismatch: "Mates differ",
};

let session = null;
let runs = [];
let view = "new";          // "new" or a run id
let shown = "";            // what the run view was last drawn from
let upload = null;         // {run, queue, total, sent, loaded, xhr, problem}
let creating = false;
let timer = null;
let wait = 3000;

/* ---- small helpers ---- */

function el(tag, attributes, ...children) {
  const node = document.createElement(tag);
  for (const [name, value] of Object.entries(attributes || {})) {
    if (name === "onclick") node.addEventListener("click", value);
    else if (value === true) node.setAttribute(name, "");
    else if (value !== false && value != null) node.setAttribute(name, value);
  }
  node.append(...children.flat().filter((child) => child != null && child !== false));
  return node;
}
const button = (text, onclick, kind) => el("button", { type: "button", class: "button " + (kind || ""), onclick }, text);
const count = (value) => Number(value).toLocaleString("en-US");
const plural = (n, one, many) => count(n) + " " + (n === 1 ? one : many || one + "s");
const flagName = (name) => FLAGS[name] || String(name).replace(/_/g, " ");
const when = (iso) => new Date(iso).toLocaleString("en-US", { dateStyle: "medium", timeStyle: "short" });
function megabytes(bytes) {
  const unit = session && session.limits.max_total_bytes % 1048576 === 0 ? 1048576 : 1e6;
  const value = bytes / unit;
  if (bytes && value < 0.1) return "under 0.1 MB";
  return value.toLocaleString("en-US", { maximumFractionDigits: value < 10 ? 1 : 0 }) + " MB";
}

/* ---- the server ---- */

class Problem extends Error {
  constructor(code, message) { super(message); this.code = code; }
}
const EXPIRED = "Your sign-in has expired. Reload the page to sign in again. Files you had chosen will need choosing again.";
const PAUSED = "The beta is paused at the moment, which also happens when it reaches its monthly spending limit. Your files were not kept. Ask Ary when it will be back.";

async function api(method, path, body) {
  let response;
  try {
    response = await fetch("/api" + path, {
      method, redirect: "manual", cache: "no-store", credentials: "same-origin",
      headers: Object.assign(method === "GET" ? {} : { "X-VirusMAPPER": "1" }, body ? { "Content-Type": "application/json" } : {}),
      body: body ? JSON.stringify(body) : undefined,
    });
  } catch (error) {
    throw new Problem("offline", "The page could not reach the server. Check your connection and try again.");
  }
  // The sign-in service answers an expired session with a redirect to its own page.
  if (response.type === "opaqueredirect" || response.status === 401) throw new Problem("expired", EXPIRED);
  if (response.status === 204) return null;
  const answer = await response.json().catch(() => null);
  if (response.ok && answer) return answer;
  const error = answer && answer.error;
  if (error && error.message) throw new Problem(error.code, error.message);
  // Without our own error body the function itself is switched off or failing.
  if (response.status === 429 || response.status === 503) throw new Problem("paused", PAUSED);
  if (response.status === 403) throw new Problem("refused", "This account is not on the invitation list for the beta.");
  throw new Problem("server", "Something went wrong on the server. Try again in a minute.");
}

function alertWith(error) {
  $("alert").replaceChildren();
  if (!error) return;
  if (!(error instanceof Problem)) { console.error(error); error = new Problem("page", "Something went wrong on this page. Reload it and try again."); }
  $("alert").append(el("div", { class: "callout error" }, el("p", {}, error.message),
    ["expired", "offline", "server", "page"].includes(error.code)
      ? button("Reload", () => location.reload()) : button("Dismiss", () => alertWith(null))));
  $("alert").scrollIntoView({ block: "nearest" });
}

/* ---- the form ---- */

const catalogue = () => document.querySelector("input[name=catalogue]:checked").value;
function chosen() {
  return ROLES.filter((role) => role !== "reference" || catalogue() === "own")
    .map((role) => ({ role, file: $("f-" + role).files[0] })).filter((item) => item.file);
}

function formProblem(files) {
  const has = (role) => files.find((item) => item.role === role);
  const total = files.reduce((sum, item) => sum + item.file.size, 0);
  const empty = files.find((item) => item.file.size === 0);
  if (empty) return empty.file.name + " is empty.";
  if (total > session.limits.max_total_bytes) return "Together these files are over the limit of " + megabytes(session.limits.max_total_bytes) + ". Use the installed version for larger data, or a subset of the reads.";
  if (has("r1") && has("r2") && has("r1").file.name === has("r2").file.name && has("r1").file.size === has("r2").file.size) return "Mate 1 and mate 2 look like the same file.";
  return "";
}

function drawForm() {
  $("reference-card").hidden = catalogue() !== "own";
  for (const role of ROLES) {
    const file = $("f-" + role).files[0];
    const name = $("n-" + role);
    name.textContent = file ? file.name + ", " + megabytes(file.size) : HINTS[role];
    name.classList.toggle("set", Boolean(file));
    document.querySelector(`[data-role="${role}"] .clear`).hidden = !file;
  }
  if (!session) { $("start").disabled = true; return; }
  const files = chosen();
  const total = files.reduce((sum, item) => sum + item.file.size, 0);
  const limit = session.limits.max_total_bytes;
  $("total").textContent = megabytes(total) + " of " + megabytes(limit);
  $("total-bar").max = limit;
  $("total-bar").value = Math.min(total, limit);
  $("total-bar").classList.toggle("over", total > limit);
  const left = Math.max(0, session.usage.limit - session.usage.used);
  $("left").textContent = left ? plural(left, "run") + " left this month, shared by everyone" : "No runs left until " + resetDay();
  const problem = left ? formProblem(files) : "This month's runs are used up. They start again on " + resetDay() + ".";
  $("form-problem").textContent = problem;
  const ready = files.some((item) => item.role === "r1") && (catalogue() === "demo" || files.some((item) => item.role === "reference")) && $("own-data").checked;
  $("start").disabled = Boolean(problem) || !ready || creating || Boolean(upload);
  $("start").textContent = upload ? "Another upload is under way" : "Upload and run";
  if (!problem && !ready && files.length) {
    $("left").textContent = !$("own-data").checked ? "Confirm above that the data is yours" : "Choose the files above to start";
  }
}
function resetDay() {
  return new Date(session.usage.resets_on.slice(0, 10) + "T00:00:00").toLocaleDateString("en-US", { month: "long", day: "numeric" });
}

async function submit(event) {
  event.preventDefault();
  if ($("start").disabled) return;
  alertWith(null);
  const files = chosen();
  creating = true;
  drawForm();
  try {
    const answer = await api("POST", "/runs", {
      label: $("label").value.trim() || files[0].file.name.replace(/\.(fastq|fq)?(\.gz)?$/i, "").slice(0, 80),
      catalogue: catalogue(), not_lab_material: true,
      files: files.map((item) => ({ role: item.role, name: item.file.name, size: item.file.size })),
    });
    session.usage.used += 1;
    upload = {
      run: answer.run, sent: 0, loaded: 0, xhr: null, problem: null,
      total: files.reduce((sum, item) => sum + item.file.size, 0),
      queue: answer.uploads.map((target) => ({ target, file: files.find((item) => item.role === target.role).file })),
    };
    remember(answer.run);
    $("new-view").reset();
    open(answer.run.id);
    sendFiles();
  } catch (error) { alertWith(error); }
  creating = false;
  drawForm();
}

/* ---- uploading ---- */

function sendOne(item) {
  return new Promise((resolve, reject) => {
    const form = new FormData();
    for (const [name, value] of Object.entries(item.target.fields)) form.append(name, value);
    form.append("file", item.file);
    const xhr = new XMLHttpRequest();
    upload.xhr = xhr;
    xhr.open("POST", item.target.url);
    xhr.upload.onprogress = (event) => { upload.loaded = Math.min(event.loaded, item.file.size); drawProgress(); };
    xhr.onload = () => xhr.status < 300 ? resolve() : reject(new Problem("upload", xhr.status === 403
      ? "The time allowed for this upload has run out. Delete this run and start again."
      : "The storage service did not accept " + item.file.name + "."));
    xhr.onerror = () => reject(new Problem("upload", "The upload was interrupted. Check your connection and try again."));
    xhr.onabort = () => reject(new Problem("aborted", ""));
    xhr.send(form);
  });
}

async function sendFiles() {
  const mine = upload;
  mine.problem = null;
  draw();
  try {
    while (mine.queue.length) {
      mine.loaded = 0;
      await sendOne(mine.queue[0]);
      mine.sent += mine.queue.shift().file.size;
      mine.loaded = 0;
    }
    const answer = await api("POST", "/runs/" + encodeURIComponent(mine.run.id) + "/start");
    if (upload === mine) upload = null;
    remember(answer.run);
  } catch (error) {
    if (upload !== mine) return;          // deleted while it was uploading
    mine.problem = error instanceof Problem ? error : new Problem("upload", "The upload stopped. Try again.");
  }
  drawForm();
  draw();
  poll(true);
}

function drawProgress() {
  const bar = $("upload-bar");
  if (!bar || !upload) return;
  const done = upload.sent + upload.loaded;
  bar.max = upload.total;
  bar.value = done;
  $("upload-text").textContent = megabytes(done) + " of " + megabytes(upload.total);
}

/* ---- following a run ---- */

function remember(run) {
  const index = runs.findIndex((item) => item.id === run.id);
  if (index < 0) runs.unshift(run); else runs[index] = Object.assign({}, runs[index], run);
}
const current = () => runs.find((run) => run.id === view);
const live = (run) => run && (run.state === "queued" || run.state === "running");

async function refresh() {
  const id = view;
  if (id === "new") return;
  const before = current();
  const { run } = await api("GET", "/runs/" + encodeURIComponent(id));
  if (!runs.some((item) => item.id === id)) return;    // deleted meanwhile
  if (before && before.state !== run.state) wait = 3000;
  remember(run);
  draw();
}

/* Every 3 seconds at first, then further apart, up to 20. Not while hidden. */
function poll(soon) {
  clearTimeout(timer);
  if (soon) wait = 3000;
  if (!live(current()) || document.hidden) return;
  timer = setTimeout(async () => {
    try { await refresh(); if (["offline", "server"].includes($("alert").dataset.code)) alertWith(null); $("alert").dataset.code = ""; }
    catch (error) {
      alertWith(error);
      $("alert").dataset.code = error.code || "";
      if (["expired", "paused", "refused"].includes(error.code)) return;
    }
    wait = Math.min(wait * 1.3, 20000);
    poll();
  }, wait);
}

async function open(id, focus = true) {
  view = id;
  shown = "";
  const hash = id === "new" ? "" : "#" + id;
  if (location.hash !== hash) history.replaceState(null, "", location.pathname + hash);
  alertWith(null);
  draw();
  if (focus) $("title").focus();
  const run = current();
  if (run && !(upload && upload.run.id === id)) {
    try { await refresh(); } catch (error) { alertWith(error); }
  }
  poll(true);
}

/* ---- drawing ---- */

function drawList() {
  $("nav-new").toggleAttribute("aria-current", false);
  if (view === "new") $("nav-new").setAttribute("aria-current", "page");
  const focused = document.activeElement && document.activeElement.dataset.run;
  $("run-list").replaceChildren(...(runs.length ? runs.map((run) => el("button", {
    type: "button", class: "nav-item", "data-run": run.id, "aria-current": run.id === view ? "page" : null, onclick: () => open(run.id),
  }, el("span", {}, run.label || "Untitled run"), el("span", {}, upload && upload.run.id === run.id ? "Uploading" : STATES[run.state] || run.state)))
    : [el("p", { class: "quiet small" }, "None yet")]));
  if (focused) for (const item of $("run-list").children) if (item.dataset.run === focused) item.focus();
}

function draw() {
  drawList();
  const run = current();
  $("new-view").hidden = Boolean(run);
  $("run-view").hidden = !run;
  if (!run) {
    if (shown === "new") return;
    shown = "new";
    $("title").textContent = "New run";
    $("subtitle").textContent = "Find which reference sequences your reads resemble";
    $("actions").replaceChildren();
    return;
  }
  const mine = upload && upload.run.id === run.id ? upload : null;
  // Signed links change on every answer; redrawing for them would lose the reader's place.
  const signature = JSON.stringify([run.id, run.state, run.message, Boolean(run.result), mine && [Boolean(mine.problem)]]);
  if (signature === shown) return;
  shown = signature;
  $("title").textContent = run.label || "Untitled run";
  $("subtitle").textContent = when(run.created_at) + ", against " + (run.catalogue === "demo" ? "the demo catalogue" : "your own references");
  $("actions").replaceChildren(...deleteControl(run));
  const finished = run.state === "finished";
  $("run-view").classList.toggle("narrow", !finished);
  $("run-view").replaceChildren(...(finished ? drawResult(run) : [drawWaiting(run, mine)]));
  drawProgress();
}

function drawWaiting(run, mine) {
  const at = { uploading: 0, queued: 1, running: 2 }[run.state];
  const steps = run.state === "failed" ? null : el("ol", { class: "steps" }, ["Upload", "Wait for a machine", "Search", "Result"].map((name, index) =>
    el("li", { class: index < at ? "done" : index === at ? "now" : "", "aria-current": index === at ? "step" : null }, el("i", { "aria-hidden": "true" }), name)));
  let body;
  if (run.state === "failed") {
    body = [el("h2", {}, "This run did not finish"), el("p", {}, run.message || "No reason was recorded."),
      el("p", { class: "quiet" }, "Your uploaded files are deleted when a run ends, whatever the outcome. To try again, start a new run."),
      el("div", { class: "buttons" }, button("New run", () => open("new"), "primary"))];
  } else if (mine && mine.problem) {
    body = [el("h2", {}, "The upload stopped"), el("p", { class: "problem" }, mine.problem.message),
      el("div", { class: "buttons" }, button("Try again", sendFiles, "primary"))];
  } else if (mine) {
    body = [el("h2", {}, "Uploading"), el("progress", { id: "upload-bar", "aria-label": "Upload progress" }), el("p", { class: "num", id: "upload-text" }),
      el("p", { class: "quiet" }, "Keep this page open until the upload is done. After that you can close it and come back.")];
  } else if (run.state === "uploading") {
    body = [el("h2", {}, "The upload was not finished"),
      el("p", {}, "The page was closed or reloaded before every file arrived, and an upload cannot be resumed. Delete this run and start a new one.")];
  } else if (run.state === "queued") {
    body = [el("h2", {}, "Waiting for a machine"), el("p", {}, "A machine is started for each run, which can take a few minutes. Runs go one at a time, so it takes longer if someone else's is ahead of yours."),
      run.message && el("p", { class: "quiet" }, run.message), el("p", { class: "quiet" }, "You can close this page and come back.")];
  } else {
    body = [el("h2", {}, "Comparing your reads with the references"), el("p", {}, "The time depends on how many reads there are, and we cannot predict it from here. A run that reaches " + session.limits.max_minutes + " minutes is stopped."),
      run.message && el("p", { class: "quiet" }, run.message), el("p", { class: "quiet" }, "You can close this page and come back. The page checks for the result by itself.")];
  }
  return el("div", { class: "card" }, steps, el("div", { class: "status", role: "status" }, body));
}

function headline(viruses) {
  const detected = viruses.filter((item) => item.call === "detected").length;
  const weak = viruses.filter((item) => item.call === "weak").length;
  if (detected) return "We detected something matching " + plural(detected, "reference") + (weak ? ", and " + plural(weak, "weak signal") : "") + ".";
  if (weak) return "We found " + plural(weak, "weak signal") + ", and nothing that passed every threshold.";
  if (viruses.length) return "Some reads aligned, but nothing reached the reporting thresholds.";
  return "No reference in this catalogue had a retained alignment.";
}

function drawResult(run) {
  const result = run.result;
  if (!result) return [el("div", { class: "card status", role: "status" }, el("h2", {}, "Fetching the result"))];
  const viruses = result.viruses || [];
  const flags = result.flags || [];
  const severity = Object.fromEntries(flags.map((item) => [item.flag, item.severity]));
  const searched = result.catalogue.record_count;
  const parts = [el("h2", { class: "headline" }, headline(viruses))];
  if (viruses.length) {
    const right = ["Identity", "Reads", "Breadth", "Read-distribution score"];
    parts.push(el("div", { class: "card table-wrap", tabindex: "0", role: "region", "aria-label": "Matches" }, el("table", { role: "table" },
      el("thead", { role: "rowgroup" }, el("tr", { role: "row" }, ["Call", "Closest reference", "Identity", "Flags", "Reads", "Breadth", "Read-distribution score"].map((name) =>
        el("th", { role: "columnheader", scope: "col", class: right.includes(name) ? "right" : "" }, name)))),
      el("tbody", { role: "rowgroup" }, viruses.flatMap((item) => drawRecord(item, severity))))));
    if (result.viruses_total > viruses.length) parts.push(el("p", { class: "quiet" }, "Showing the first " + count(viruses.length) + " of " + count(result.viruses_total) + " references. The download has all of them."));
  } else {
    parts.push(el("div", { class: "card pad" }, el("p", {}, "This describes only the " + (searched ? plural(searched, "reference") : "references") + " that were searched. It says nothing about viruses outside that list, and it does not show that none is present.")));
  }
  if (run.catalogue === "demo") parts.push(el("p", { class: "callout" }, "This run used the demo catalogue of five potato virus genomes. It shows how the tool works and is not a screen of your sample."));
  parts.push(el("div", { class: "card pad" }, el("h2", {}, "Downloads"),
    el("div", { class: "downloads" }, (run.downloads || []).map((item) => button(item.name + (item.size ? ", " + megabytes(item.size) : ""), () => download(run.id, item.name)))),
    el("p", { class: "quiet" }, "Your uploaded files have been deleted. These results are deleted within two days of the run, so download what you want to keep.")));
  const total = result.run && result.run.total_reads;
  parts.push(el("div", { class: "card pad" }, el("h2", {}, "How to read this"),
    ["detection_meaning", "confidence_is", "confirmation", "no_performance_claim"].map((key) => session.notices[key] && el("p", { class: key === "confirmation" ? "" : "quiet" }, session.notices[key]))));
  parts.push(el("div", { class: "card pad" }, el("h2", {}, "Notes about the whole run"),
    el("p", { class: "quiet" }, (total ? plural(total, "read") + " in, " : "") + (searched ? plural(searched, "reference") + " searched." : "")),
    el("ul", { class: "lines" }, flags.map((item) => el("li", {}, tag(item.flag, item.severity), el("span", { class: "quiet" }, item.description + (item.count > 1 ? " (" + count(item.count) + ")" : "")))))));
  if (result.report_text) parts.push(el("details", { class: "card" }, el("summary", {}, "Full text report"), el("pre", { tabindex: "0" }, result.report_text)));
  return parts;
}

const tag = (name, severity) => el("span", { class: "tag " + (["warn", "error"].includes(severity) ? severity : "") }, flagName(name));
const fixed = (value, digits, unit) => value == null ? "unknown" : Number(value).toFixed(digits) + (unit || "");

function drawRecord(item, severity) {
  const names = item.flags || [];
  const taxonomy = item.taxonomy || {};
  const name = taxonomy.name || item.reference;
  const divergent = item.identity.below_species_demarcation || names.includes("ref_below_species_demarcation");
  const genus = (taxonomy.genus || "").trim();
  const cell = (label, content, kind) => el("td", { role: "cell", "data-label": label, class: kind || "" }, content);
  const row = [el("tr", { class: "record", role: "row" },
    cell("Call", el("span", { class: "call " + (CALLS[item.call] ? item.call : "") }, CALLS[item.call] || item.call)),
    cell("Closest reference", el("div", { class: "match" },
      divergent && el("b", {}, genus ? "Something in the genus " + genus : "Something related to this reference"),
      divergent ? el("span", {}, "closest: " + name) : el("b", {}, name), el("span", {}, item.reference))),
    cell("Identity", fixed(item.identity.mean_percent, 1, "%"), "right num"),
    cell("Flags", names.length ? el("div", { class: "flags" }, names.map((flag) => tag(flag, severity[flag]))) : el("span", { class: "quiet" }, "None")),
    cell("Reads", count(item.reads.total), "right num"),
    cell("Breadth", fixed(item.coverage.breadth_fraction * 100, 1, "%"), "right num"),
    cell("Read-distribution score", fixed(item.confidence_percent, 1), "right num"))];
  if (divergent) row.push(el("tr", { class: "note", role: "row" }, el("td", { role: "cell", colspan: "7" }, el("div", { class: "callout warn" },
    "Identity is " + fixed(item.identity.mean_percent, 1, "%") + ", below the species demarcation. This is a signal of a virus " +
    (genus ? "in the genus " + genus : "related to this reference") + ", NOT of " + name + ". A high read-distribution score does not change that."))));
  return row;
}

/* Links are signed for a short time, so a fresh one is asked for on each click. */
async function download(id, name) {
  try {
    const { run } = await api("GET", "/runs/" + encodeURIComponent(id));
    const item = (run.downloads || []).find((entry) => entry.name === name);
    if (!item) throw new Problem("gone", "This file is no longer kept. Results are deleted within two days.");
    const url = new URL(item.url, location.href);
    if (!/^https?:$/.test(url.protocol)) throw new Problem("gone", "This download link is not valid.");
    const link = el("a", { href: url.href, download: name, rel: "noopener noreferrer" });
    document.body.append(link);
    link.click();
    link.remove();
  } catch (error) { alertWith(error); }
}

function deleteControl(run) {
  const holder = $("actions");
  const ask = button("Delete now", () => {
    const yes = button(live(run) || run.state === "uploading" ? "Stop and delete" : "Delete run and files", async () => {
      yes.disabled = true;
      try {
        if (upload && upload.run.id === run.id) { const xhr = upload.xhr; upload = null; if (xhr) xhr.abort(); }
        await api("DELETE", "/runs/" + encodeURIComponent(run.id));
        runs = runs.filter((item) => item.id !== run.id);
        open("new");
        drawForm();
      } catch (error) { yes.disabled = false; alertWith(error); }
    }, "danger");
    holder.replaceChildren(el("span", { class: "quiet" }, "This cannot be undone."), yes, button("Keep it", () => { holder.replaceChildren(ask); ask.focus(); }));
    yes.focus();
  });
  return [ask];
}

/* ---- start ---- */

async function begin() {
  for (const role of ROLES) {
    $("f-" + role).addEventListener("change", drawForm);
    document.querySelector(`[data-role="${role}"] .clear`).addEventListener("click", () => { $("f-" + role).value = ""; drawForm(); $("f-" + role).focus(); });
  }
  $("new-view").addEventListener("change", drawForm);
  $("new-view").addEventListener("reset", () => setTimeout(drawForm));
  $("new-view").addEventListener("submit", submit);
  $("nav-new").addEventListener("click", () => open("new"));
  document.addEventListener("visibilitychange", () => poll(true));
  window.addEventListener("hashchange", () => { const id = location.hash.slice(1); if (runs.some((run) => run.id === id)) open(id); });
  draw();
  drawForm();
  try {
    session = await api("GET", "/session");
    $("who").textContent = session.email;
    $("notice").replaceChildren(session.notices.scope + " ", el("b", {}, session.notices.confirmation));
    drawForm();
    runs = (await api("GET", "/runs")).runs;
  } catch (error) {
    alertWith(error);
    if (!session) $("who").textContent = "not known";
    return;
  }
  const id = location.hash.slice(1);
  if (runs.some((run) => run.id === id)) open(id, false); else draw();
}
begin();
