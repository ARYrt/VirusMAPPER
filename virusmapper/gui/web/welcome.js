/* The welcome, the two switches, and the databases in the side panel. */
"use strict";

const changeSettings = async (chosen) => {
  app.state.settings = await call("settings", chosen);
  navigation(); if (app.view === "new") viewNew();
};
// Each gesture has a plain way that does the same, so either can be put away.
const GESTURES = {
  drag_rocket: ["Launch the rocket", "Pull the rocket up and let go to start an analysis. Off: a plain Start analysis button."],
  drag_database: ["Drag a database", "Drag a database from the side panel into a slot of the analysis. Off: click it. A click always works."],
};
function gestureSwitch(name) {
  const [heading, words] = GESTURES[name];
  const box = el("input", { type: "checkbox", role: "switch", class: "switch-box", id: "set-" + name, checked: app.state.settings[name], onchange: attempt(async () => { await changeSettings({ [name]: box.checked }); }) });
  return el("label", { class: "row gesture" }, el("span", { class: "grow" }, el("b", {}, heading), el("span", { class: "quiet small", style: "display:block" }, words)), box);
}
const showSettings = attempt(async () => {
  const again = await sheet("Settings", (inside, footer, close) => {
    inside.append(el("div", { class: "card" }, Object.keys(GESTURES).map(gestureSwitch)), el("p", { class: "small" }, el("button", { class: "link", id: "welcome-again", onclick: () => close("welcome") }, "Show the welcome again")));
    footer.append(el("button", { class: "button primary", onclick: () => close(null) }, "Done"));
  });
  if (again) showWelcome();
});

const STEP = (number, heading, words) => el("div", { class: "welcome-step" }, el("i", { "aria-hidden": "true" }, number), el("div", {}, el("b", {}, heading), el("p", { class: "quiet" }, words)));
const WELCOME = [
  () => ["Welcome to VirusMAPPER 2.0", el("div", { class: "welcome-hello" }, el("img", { src: "icon.svg", alt: "", width: "92", height: "92" }), el("p", {}, "It compares the reads of a plant sample with virus genomes, and tells you which ones they resemble."),
    el("p", { class: "quiet" }, "Everything runs on this computer. Your reads are never sent anywhere."))],
  () => ["An analysis in three steps", el("div", { class: "welcome-steps" },
    STEP(1, "Choose your reads", "FASTQ files from the sequencer. Or press demo_positive, a sample that comes with the program."),
    STEP(2, "Choose a database", "Open the arrow beside Databases in the side panel, and drag one into a slot. A plain click does the same. Up to four can be searched, one after the other."),
    STEP(3, "Start", "Pull the rocket up and let go. Or press Start without dragging."))],
  () => ["Use it your way", el("div", { class: "welcome-steps" }, el("p", {}, "Two actions can be done by dragging. Turn them off for a plain window. You can change this later in Settings, at the foot of the side panel."), el("div", { class: "card" }, Object.keys(GESTURES).map(gestureSwitch)))],
  () => ["Reading a result", el("div", { class: "welcome-steps" },
    STEP("a", "The call", "Signal detected, weak signal or below threshold, for each virus."),
    STEP("b", "The identity", "How similar the reads are to that virus, in percent."),
    STEP("c", "The flags", "Anything that asks for care. Read the three together, always."),
    el("p", { class: "callout" }, "This is a screening tool and not a diagnosis. Confirm every reported record with an independent targeted assay (EPPO PM 7/151)."))],
];
const showWelcome = attempt(async () => {
  const next = await sheet("Welcome", (inside, footer, close) => {
    let at = 0;
    const title = inside.parentNode.querySelector("h2"), dots = el("span", { class: "dots", "aria-hidden": "true" });
    const back = el("button", { class: "button", id: "welcome-back", onclick: () => turn(at - 1) }, "Back"), on = el("button", { class: "button primary", id: "welcome-next", onclick: () => at + 1 < WELCOME.length ? turn(at + 1) : close("sample") });
    const turn = (page) => {
      at = page; const [heading, body] = WELCOME[at](), last = at === WELCOME.length - 1;
      title.textContent = heading; inside.replaceChildren(body); inside.scrollTop = 0;
      dots.replaceChildren(...WELCOME.map((_page, i) => el("i", { class: i <= at ? "on" : "" })));
      back.hidden = !at; on.textContent = last ? "Try the sample" : "Next"; skip.textContent = last ? "Start on my own" : "Skip"; on.focus();
    };
    const skip = el("button", { class: "link", id: "welcome-skip", onclick: () => close(null) });
    inside.classList.add("welcome"); footer.append(skip, el("span", { class: "grow" }), dots, el("span", { class: "grow" }), back, on); turn(0); setTimeout(() => on.focus(), 0);
  });
  if (!app.state.settings.welcomed) app.state.settings = await call("settings", { welcomed: true });
  if (next === "sample" && app.state.samples.length) { show("new"); await useSample(app.state.samples[0]); }
});

/* ---------- the databases in the side panel ---------- */

function takeDatabase(entry, wanted) {
  const at = fillSlot(entry.path, wanted); show("new");
  toast(at < 0 ? "The four slots are full. Take one out first, or drag onto the one to replace" : entry.name + " is in slot " + (at + 1));
}
// In the side panel a click chooses a database, and a second click takes it out.
function toggleDatabase(entry) {
  if (!app.form.slots.includes(entry.path)) return takeDatabase(entry);
  emptySlot(entry.path); show("new"); toast(entry.name + " is out of the analysis");
}
const databaseDate = (entry) => entry.built_at && !isNaN(new Date(entry.built_at)) ? new Date(entry.built_at).toLocaleDateString([], { dateStyle: "medium" }) : entry.version ? "Version " + entry.version : "No date";

// Pressed and moved, it is carried; pressed and let go, it is a click. The
// carrying is done with the pointer, so it survives the page behind changing.
function carry(node, entry) {
  node.addEventListener("pointerdown", (event) => {
    if (event.button || !app.state.settings.drag_database) return;
    const x = event.clientX, y = event.clientY; let ghost = null;
    // The slot under the pointer. Elsewhere on the page, the first empty one.
    const over = (at) => {
      const place = $("content").getBoundingClientRect(), slot = (document.elementFromPoint(at.clientX, at.clientY) || document.body).closest(".slot");
      if (slot) return Number(slot.dataset.slot);
      if (!(at.clientX > place.left && at.clientX < place.right && at.clientY > place.top && at.clientY < place.bottom)) return null;
      const there = app.form.slots.indexOf(entry.path); return there >= 0 ? there : app.form.slots.indexOf(null);
    };
    const mark = (number) => { for (const slot of document.querySelectorAll(".slot")) slot.classList.toggle("over", Number(slot.dataset.slot) === number); };
    const move = (at) => {
      if (!ghost) {
        if (Math.hypot(at.clientX - x, at.clientY - y) < 6) return;
        ghost = el("div", { class: "carried" }, icon("database"), entry.name); document.body.append(ghost); document.body.classList.add("carrying");
        if (app.view !== "new") show("new");
        $("databases-section").scrollIntoView({ block: "nearest" });
      }
      ghost.style.transform = `translate(${at.clientX + 12}px, ${at.clientY - 14}px)`;
      mark(over(at));
    };
    const end = () => {
      for (const [name, action] of [["pointermove", move], ["pointerup", up], ["pointercancel", end], ["keydown", key]]) document.removeEventListener(name, action);
      if (ghost) { ghost.remove(); document.body.classList.remove("carrying"); const swallow = (click) => click.stopPropagation(); addEventListener("click", swallow, true); setTimeout(() => removeEventListener("click", swallow, true), 0); }
      mark(null);
    };
    const up = (at) => { const carried = ghost, slot = over(at); end(); if (carried && slot !== null) takeDatabase(entry, slot); };
    const key = (press) => { if (press.key === "Escape") end(); };
    document.addEventListener("pointermove", move); document.addEventListener("pointerup", up); document.addEventListener("pointercancel", end); document.addEventListener("keydown", key);
  });
  return node;
}
function databaseShelf() {
  const drag = app.state.settings.drag_database, readable = app.state.databases.filter((entry) => entry.kind !== "broken");
  const items = readable.map((entry) => carry(el("button", {
    class: "shelf-item" + (drag ? " drags" : ""), type: "button", "aria-pressed": String(app.form.slots.includes(entry.path)), title: app.form.slots.includes(entry.path) ? "Click to take it out" : drag ? "Drag it into a slot, or click" : "Use for the analysis", onclick: () => toggleDatabase(entry),
  }, icon("database", 16), el("span", {}, el("b", {}, entry.name), el("span", {}, databaseDate(entry))), app.form.slots.includes(entry.path) ? el("em", { "aria-label": "in slot " + (app.form.slots.indexOf(entry.path) + 1) }, String(app.form.slots.indexOf(entry.path) + 1)) : null), entry));
  const none = el("p", { class: "quiet small" }, "No database has that name.");
  const find = () => {
    const words = (app.shelfWords || "").trim().toLowerCase();
    items.forEach((item, at) => { item.hidden = !readable[at].name.toLowerCase().includes(words); });
    none.hidden = items.some((item) => !item.hidden);
  };
  const many = readable.length > MANY_DATABASES;
  if (!many) app.shelfWords = "";
  find();
  return el("div", { class: "shelf", id: "shelf" },
    many ? el("input", { type: "search", id: "shelf-words", placeholder: "Find a database", "aria-label": "Find a database", value: app.shelfWords || "", oninput: (event) => { app.shelfWords = event.target.value; find(); } }) : null,
    el("div", { class: "shelf-list" }, ...items, none));
}
