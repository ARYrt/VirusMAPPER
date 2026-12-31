/* The bar over a result, and the PDF report read inside the window. */
"use strict";

const PAGE_AT_100 = 96 / 72; // One point of the PDF in pixels of the page.
const ZOOMS = [.5, .67, .8, 1, 1.25, 1.5, 2, 3];
app.reading = { open: false, together: false, light: false, zoom: null };

// It stays in place while the result scrolls. What it opens is what is shown.
function resultBar(run) {
  const reading = app.reading, all = app.together && app.together.some((one) => one.directory === run.directory) ? app.together : null;
  const go = (change) => () => { Object.assign(reading, change); viewResult(); };
  const tab = (label, name, on, does, more) => el("button", { type: "button", "aria-pressed": String(on), onclick: does, ...more }, icon(name, 16), label);
  const act = (label, name, title, does, more) => el("button", { class: "button", type: "button", title, onclick: attempt(does), ...more }, icon(name, 16), el("span", {}, label));
  const from = reading.together ? "consolidated-open" : "open-pdf", what = reading.together ? {} : { directory: run.directory };
  const databases = all ? el("div", { class: "segmented", id: "together-strip", role: "group", "aria-label": "Database" },
    all.map((one, at) => el("button", { type: "button", "aria-pressed": String(!reading.together && one.directory === run.directory), onclick: () => openRun(one.directory, true, reading.open && !reading.together) }, (at + 1) + ". " + (databaseAt(one.database) || { name: "Database" }).name)),
    el("button", { type: "button", id: "all-together", "aria-pressed": String(reading.together), onclick: go({ together: true, open: true }) }, "All " + all.length + " side by side")) : null;
  return el("div", { class: "result-bar" },
    el("div", { class: "result-row" },
      el("div", { class: "segmented", role: "group", "aria-label": "How to read it" },
        tab("Overview", "result", !reading.open, go({ open: false, together: false }), { id: "read-result" }),
        tab("Report", "file", reading.open, go({ open: true }), { id: "read-report" })),
      el("span", { class: "grow" }),
      reading.together ? null : act("Copy", "copy", "Copy the report as plain text", async () => { await navigator.clipboard.writeText((await call("text", { directory: run.directory })).text); toast("The text report is on the clipboard"); }, { id: "copy-report" }),
      act("Folder", "folder", "Open the folder with all the files", () => reading.together ? call("consolidated-open", { folder: true }) : call("reveal", { directory: run.directory }), { id: "open-folder" }),
      act("Print version", "print", "Open the PDF on white pages, which uses less ink", () => call(from, { ...what, print: true }), { id: "print-pdf" }),
      act("Open PDF", "file", "Open the report in your PDF program", () => call(from, what), { id: "open-pdf", class: "button primary" })),
    databases ? el("div", { class: "result-row" }, databases, reading.open ? null : el("span", { class: "quiet small" }, "Each database was searched on its own. A match missing from one may simply not be in it.")) : null);
}

function viewReport(run) {
  const reading = app.reading, content = $("content");
  const sheets = el("div", { class: "sheets" }), at = el("span", { class: "num", id: "page-at" }), percent = el("button", { class: "num", id: "zoom-fit", type: "button", title: "Fit the page to the window", onclick: () => zoom(null) });
  const ask = { directory: run.directory, together: reading.together, print: reading.light };
  let pages = [];
  const fits = () => Math.min(1.5, Math.max(.3, (content.clientWidth - 60) / ((pages[0] || [595])[0] * PAGE_AT_100)));
  const lay = () => { const by = reading.zoom || fits(); [...sheets.children].forEach((sheet, i) => { if (pages[i]) { sheet.style.width = pages[i][0] * PAGE_AT_100 * by + "px"; sheet.style.aspectRatio = pages[i][0] + " / " + pages[i][1]; } }); percent.textContent = Math.round(100 * by) + "%"; };
  const zoom = (to) => { // The middle of what one reads stays in the middle.
    const middle = (content.scrollTop + content.clientHeight / 2) / content.scrollHeight;
    reading.zoom = to; lay(); content.scrollTop = middle * content.scrollHeight - content.clientHeight / 2;
  };
  const step = (by) => { const now = reading.zoom || fits(); const next = by > 0 ? ZOOMS.find((one) => one > now + .01) : [...ZOOMS].reverse().find((one) => one < now - .01); if (next) zoom(next); };
  const tool = (label, words, does, more) => el("button", { type: "button", title: words, "aria-label": words, onclick: does, ...more }, label);
  const paper = (light, label) => tool(label, light ? "White pages, as they print" : "Dark pages", () => { reading.light = light; viewResult(); }, { "aria-pressed": String(reading.light === light), id: light ? "paper-white" : "paper-dark" });
  const reader = el("div", { class: "reader", id: "reader" }, sheets,
    el("div", { class: "reader-tools", role: "group", "aria-label": "Page and zoom" }, tool("−", "Smaller", () => step(-1), { id: "zoom-out" }), percent, tool("+", "Larger", () => step(1), { id: "zoom-in" }), el("i"), at, el("i"), paper(false, "Dark"), paper(true, "White")));
  reader.addEventListener("wheel", (event) => { if (event.ctrlKey || event.metaKey) { event.preventDefault(); step(-event.deltaY); } }, { passive: false });
  content.replaceChildren(reader); content.scrollTop = 0;
  const say = () => { const middle = content.getBoundingClientRect().top + content.clientHeight / 2; let page = 0; [...sheets.children].forEach((sheet, i) => { if (sheet.getBoundingClientRect().top < middle) page = i; }); at.textContent = "Page " + (page + 1) + " of " + pages.length; };
  const drawn = new IntersectionObserver((seen) => { for (const one of seen) if (one.isIntersecting) { drawn.unobserve(one.target); drawPage(one.target); } }, { root: content, rootMargin: "800px" });
  const drawPage = attempt(async (sheet) => { const page = Number(sheet.dataset.page); const { svg } = await call("report", { ...ask, page }); sheet.replaceChildren(document.adoptNode(new DOMParser().parseFromString(svg, "image/svg+xml").documentElement)); });
  attempt(async () => {
    at.textContent = "Reading the report";
    ({ pages } = await call("report", ask));
    if (!reader.isConnected) return;
    sheets.replaceChildren(...pages.map((_size, i) => el("div", { class: "page", "data-page": String(i) })));
    lay(); say(); for (const sheet of sheets.children) drawn.observe(sheet);
    const resized = new ResizeObserver(() => { if (!reader.isConnected) { resized.disconnect(); content.removeEventListener("scroll", say); return; } if (!reading.zoom) lay(); }); resized.observe(content);
    content.addEventListener("scroll", say, { passive: true });
  })();
}
