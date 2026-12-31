/* The Files view: VirusMAPPER's own folders and nothing else. The rules (what
   stays, what moves whole, nothing written over) are in gui/files.py; a refusal
   comes back as a sentence and is shown as it is. */
"use strict";

const FILES_PAGE = 100;
const KIND_WORDS = { result: "Result", database: "Database" };
const filesAt = { place: "results", bin: false, words: "", order: "new", ticked: new Set(), undo: null };

const changeFiles = async (change, more) => {
  const reply = await call("files-change", { change, ...more });
  app.state.databases = reply.databases;
  app.form.slots = app.form.slots.map((path) => reply.databases.some((entry) => entry.path === path) ? path : null);
  if (app.result) app.result = await call("result", { directory: app.result.directory }).catch(() => null);
  navigation(); measureStorage();
  return reply.made;
};
const goTo = (place) => { Object.assign(filesAt, { place, bin: false, words: "", ticked: new Set() }); viewFiles(); };
const plainNames = (names) => names.length === 1 ? names[0] : count(names.length) + " items";

// One sheet with one box, for a new folder and for a new name.
function askName(heading, value, label) {
  return sheet(heading, (inside, footer, close) => {
    const [name, field] = TEXT_FIELD("Name", "", { value, id: "file-name" });
    const go = el("button", { class: "button primary", id: "file-name-go", onclick: () => close(name.value) }, label);
    name.addEventListener("keydown", (event) => { if (event.key === "Enter" && name.value.trim()) { event.preventDefault(); close(name.value); } });
    name.addEventListener("input", () => { go.disabled = !name.value.trim(); }); go.disabled = !value;
    inside.append(field); footer.append(el("button", { class: "button", onclick: () => close(null) }, "Cancel"), go);
    setTimeout(() => name.select(), 0);
  });
}

const moveTo = async (places, target) => {
  const names = places.map(baseName), from = places[0].split("/").slice(0, -1).join("/");
  await changeFiles("move", { places, target });
  filesAt.undo = { text: plainNames(names) + " moved to " + target.split("/").pop(), run: () => changeFiles("move", { places: names.map((name) => target + "/" + name), target: from }) };
  filesAt.ticked.clear(); viewFiles();
};
const chooseTarget = attempt(async (places) => {
  const room = places[0].split("/")[0], { folders } = await call("files-folders", { room }), here = places[0].split("/").slice(0, -1).join("/");
  const usable = folders.filter((folder) => folder !== here && !places.some((place) => (folder + "/").startsWith(place + "/")));
  const target = await sheet("Move " + plainNames(places.map(baseName)) + " to", (inside, footer, close) => {
    const list = el("div", { class: "picker" }, usable.map((folder) => el("button", { onclick: () => close(folder), style: "padding-left:" + (12 + 18 * (folder.split("/").length - 1)) + "px" }, icon("folder"), folder === room ? "Top of this folder" : baseName(folder))));
    inside.append(usable.length ? list : el("p", { class: "quiet" }, "There is no other folder here yet. Press New folder first."));
    footer.append(el("button", { class: "button", onclick: () => close(null) }, "Cancel"));
  });
  if (target) await moveTo(places, target);
});
const discard = attempt(async (places) => {
  const ids = await changeFiles("discard", { places });
  filesAt.undo = { text: plainNames(places.map(baseName)) + " moved to the bin", run: () => changeFiles("restore", { ids }) };
  filesAt.ticked.clear(); viewFiles();
});
// Old results and databases, chosen by hand and moved to the bin together. The
// bin still takes room, so the last step says so and leads there.
const freeSpace = attempt(async () => {
  if (busy()) throw new Error("Wait until the analysis or the build has finished.");
  const AGES = [[6, "6 months"], [12, "1 year"], [24, "2 years"]]; const lists = {};
  for (const [age] of AGES) lists[age] = (await call("files-old", { months: age })).entries;
  const chosen = await sheet("Free up space", (inside, footer, close) => {
    let months = 6; const ticks = new Set(); const list = el("div", { class: "card file-list", id: "old-list" });
    const ages = AGES.map(([value, label]) => el("button", { id: "old-" + value, onclick: () => { months = value; ticks.clear(); draw(); } }, label));
    const all = el("button", { class: "link", id: "old-all", onclick: () => { const every = ticks.size === lists[months].length; ticks.clear(); if (!every) lists[months].forEach((one) => ticks.add(one)); draw(); } });
    const said = el("span", { class: "quiet small grow", id: "old-said", role: "status" });
    const go = el("button", { class: "button primary", id: "old-go", onclick: () => close([...ticks]) }, "Move to the bin");
    const tell = () => {
      go.disabled = !ticks.size; all.textContent = ticks.size && ticks.size === lists[months].length ? "Untick all" : "Tick all"; all.hidden = !lists[months].length;
      said.textContent = ticks.size ? plural(ticks.size, "item") + ", " + bytes([...ticks].reduce((sum, one) => sum + one.bytes, 0)) : "";
    };
    const draw = () => {
      ages.forEach((button, i) => button.setAttribute("aria-pressed", String(months === AGES[i][0])));
      list.replaceChildren(...(lists[months].length ? lists[months].map((one) => {
        const box = el("input", { type: "checkbox", checked: ticks.has(one), onchange: () => { if (box.checked) ticks.add(one); else ticks.delete(one); tell(); } });
        return el("label", { class: "old" }, box, icon(one.kind === "database" ? "database" : "result"), el("span", { class: "grow" }, el("b", { class: "ellipsis", title: one.name }, one.name), el("span", { class: "quiet small" }, KIND_WORDS[one.kind] + (one.kind === "database" ? ", last used " : ", from ") + new Date(one.last * 1000).toLocaleDateString([], { dateStyle: "medium" }))), el("b", { class: "num" }, bytes(one.bytes)));
      }) : [el("p", { class: "quiet file-none" }, "Nothing is that old.")]));
      tell();
    };
    inside.append(el("div", { class: "beside-link" }, el("span", {}, "Not used for"), el("div", { class: "segmented", role: "group", "aria-label": "Not used for" }, ages), info("Free up space", "Only results and databases in VirusMAPPER's own folders are listed. The demo database, My files and folders of your own are never touched. A database counts from the last result made with it."), el("span", { class: "grow" }), all), list);
    footer.append(said, el("button", { class: "button", onclick: () => close(null) }, "Cancel"), go); draw();
  });
  if (!chosen || !chosen.length) return;
  const ids = await changeFiles("discard", { places: chosen.map((one) => one.place) });
  const back = () => changeFiles("restore", { ids }), size = bytes(chosen.reduce((sum, one) => sum + one.bytes, 0));
  filesAt.undo = { text: plainNames(chosen.map((one) => one.name)) + " moved to the bin", run: back };
  const next = await sheet("In the bin, not deleted yet", (inside, footer, close) => {
    inside.append(el("p", {}, plural(chosen.length, "item") + " can still be put back. Empty the bin to free " + size + "."));
    footer.append(el("button", { class: "button", id: "old-undo", onclick: () => close("undo") }, "Put back"), el("span", { class: "grow" }), el("button", { class: "button", onclick: () => close(null) }, "Later"), el("button", { class: "button primary", id: "old-bin", onclick: () => close("bin") }, "Open the bin"));
  });
  if (next === "undo") { await back(); filesAt.undo = null; toast("Everything is back in its place"); }
  if (next === "bin") { filesAt.bin = true; show("files"); } else if (["files", "databases", "history"].includes(app.view)) show(app.view);
});
const newFolder = attempt(async () => {
  const name = await askName("New folder", "", "Create"); if (!name) return;
  await changeFiles("create", { place: filesAt.place, name }); viewFiles();
});
const newName = attempt(async (place) => {
  const name = await askName("Rename", baseName(place), "Rename"); if (!name || name === baseName(place)) return;
  await changeFiles("rename", { place, name }); filesAt.ticked.clear(); viewFiles();
});

function filesHead(rooms, binned) {
  return el("div", { class: "rooms", role: "group", "aria-label": "Folders" }, rooms.map(({ room, label }) => el("button", { class: "room", "aria-pressed": String(!filesAt.bin && filesAt.place.split("/")[0] === room), onclick: () => goTo(room) }, icon(room === "databases" ? "database" : room === "results" ? "result" : "folder"), label)),
    el("button", { class: "room", id: "files-bin", "aria-pressed": String(filesAt.bin), onclick: () => { filesAt.bin = true; viewFiles(); } }, icon("bin"), "Bin", binned ? el("span", { class: "quiet num" }, count(binned)) : null));
}
function undoBar() {
  const undo = filesAt.undo; if (!undo) return null;
  return el("div", { class: "undo", role: "status" }, el("span", {}, undo.text + "."), el("button", { class: "link", id: "files-undo", onclick: attempt(async () => { filesAt.undo = null; await undo.run(); viewFiles(); }) }, "Undo"));
}

const viewFiles = attempt(async () => {
  if (filesAt.bin) return viewBin();
  let data;
  try { data = await call("files", { place: filesAt.place }); } catch (error) {
    if (!filesAt.place.includes("/")) throw error;
    toast(error.message); return goTo(filesAt.place.split("/")[0]);
  }
  if (app.view !== "files" || filesAt.bin) return;
  const names = data.place.split("/"), labels = Object.fromEntries(data.rooms.map((one) => [one.room, one.label])), open = data.kind === "folder";
  const under = (name) => data.place + "/" + name;
  const drop = (node, target) => {
    node.addEventListener("dragover", (event) => { if (filesAt.carried && !filesAt.carried.includes(target)) { event.preventDefault(); node.classList.add("over"); } });
    node.addEventListener("dragleave", () => node.classList.remove("over"));
    node.addEventListener("drop", attempt(async (event) => { event.preventDefault(); node.classList.remove("over"); const places = filesAt.carried; filesAt.carried = null; if (places && target !== data.place) await moveTo(places, target); }));
    return node;
  };
  const trail = el("div", { class: "trail" }, names.map((name, i) => {
    const place = names.slice(0, i + 1).join("/"), last = i === names.length - 1;
    return [i ? el("span", { class: "quiet", "aria-hidden": "true" }, "/") : null, last ? el("b", {}, i ? name : labels[name]) : drop(el("button", { class: "link", onclick: () => goTo(place) }, i ? name : labels[name]), place)];
  }));
  const acts = el("div", { class: "file-acts" }), list = el("div", { class: "card file-list" }), more = el("button", { class: "button", id: "files-more", style: "justify-self:center" }, "Show more");
  const ticked = () => [...filesAt.ticked].map(under);
  const tell = () => {
    const n = filesAt.ticked.size;
    acts.replaceChildren(...(n ? [el("span", { class: "quiet small" }, count(n) + " ticked"),
      n === 1 ? el("button", { class: "button", id: "files-rename", onclick: () => newName(ticked()[0]) }, "Rename…") : null,
      el("button", { class: "button", id: "files-move", onclick: () => chooseTarget(ticked()) }, "Move…"),
      el("button", { class: "button", id: "files-discard", onclick: () => discard(ticked()) }, "Move to the bin")].filter(Boolean) : []));
  };
  const row = (entry) => {
    const place = under(entry.name);
    const tick = open ? el("input", { type: "checkbox", checked: filesAt.ticked.has(entry.name), "aria-label": "Tick " + entry.name, onchange: () => { filesAt.ticked[tick.checked ? "add" : "delete"](entry.name); tell(); } }) : null;
    const go = attempt(async () => {
      if (entry.kind === "result") return openRun(entry.path);
      if (entry.kind !== "file") return goTo(place);
      await call("files-open", { place });
    });
    const node = el("div", { class: "file", draggable: open ? "true" : null }, tick ? el("label", { class: "tick" }, tick) : null,
      el("button", { class: "file-name", onclick: go, title: entry.kind === "result" ? "Open this result" : entry.kind === "file" && !entry.opens ? "Show where it is" : "" }, icon({ file: "file", folder: "folder", database: "database", result: "result" }[entry.kind]), el("span", {}, entry.name)),
      KIND_WORDS[entry.kind] ? el("span", { class: "tag" }, KIND_WORDS[entry.kind]) : null,
      KIND_WORDS[entry.kind] ? el("button", { class: "link small", onclick: () => goTo(place) }, "Files") : null,
      el("span", { class: "quiet small num file-size" }, entry.bytes === null ? "" : bytes(entry.bytes)), el("span", { class: "quiet small file-date" }, when(entry.changed * 1000)));
    node.addEventListener("dragstart", (event) => { filesAt.carried = filesAt.ticked.has(entry.name) ? ticked() : [place]; event.dataTransfer.effectAllowed = "move"; event.dataTransfer.setData("text/plain", entry.name); });
    node.addEventListener("dragend", () => { filesAt.carried = null; });
    return entry.kind === "folder" ? drop(node, place) : node;
  };
  let found = [], drawn = 0;
  const further = () => { list.append(...found.slice(drawn, drawn + FILES_PAGE).map(row)); drawn += FILES_PAGE; more.hidden = drawn >= found.length; };
  more.addEventListener("click", further);
  const fill = () => {
    const words = plain(filesAt.words).split(/\s+/).filter(Boolean);
    found = data.entries.filter((entry) => words.every((word) => plain(entry.name).includes(word)));
    const order = { new: (a, b) => b.changed - a.changed, name: (a, b) => a.name.localeCompare(b.name, undefined, { numeric: true }), size: (a, b) => (b.bytes || 0) - (a.bytes || 0) }[filesAt.order];
    found.sort((a, b) => (b.kind === "folder") - (a.kind === "folder") || order(a, b));
    drawn = 0; list.replaceChildren(); further();
    if (!found.length) list.append(el("p", { class: "quiet file-none" }, data.entries.length ? "Nothing here has that name." : names[0] === "files" && names.length === 1 ? "Keep your own files here, such as reads and metadata tables. Press Open folder and copy them in." : "This folder is empty."));
  };
  const search = el("input", { type: "search", placeholder: "Search this folder", "aria-label": "Search this folder", value: filesAt.words, oninput: () => { filesAt.words = search.value; fill(); } });
  const order = el("select", { "aria-label": "Order", onchange: () => { filesAt.order = order.value; fill(); } }, [["new", "Newest first"], ["name", "By name"], ["size", "Largest first"]].map(([value, label]) => el("option", { value, selected: filesAt.order === value }, label)));
  for (const name of [...filesAt.ticked]) if (!data.entries.some((entry) => entry.name === name)) filesAt.ticked.delete(name);
  tell(); fill();
  frame("Files", "Only VirusMAPPER's own folders.", [el("button", { class: "button", onclick: attempt(() => call("files-open", { place: data.place })) }, "Open folder"), open ? el("button", { class: "button primary", id: "files-new", onclick: newFolder }, "New folder") : null].filter(Boolean),
    el("div", { class: "stack files-view" }, filesHead(data.rooms, data.binned), undoBar(), el("div", { class: "filters" }, trail, search, order),
      open ? null : el("p", { class: "quiet small" }, "The files of a " + data.kind + " belong together, so they can be opened here and not changed. The whole " + data.kind + " can be moved from the folder above."), acts, list, more));
});

const viewBin = attempt(async () => {
  const data = await call("files-bin");
  if (app.view !== "files" || !filesAt.bin) return;
  const labels = Object.fromEntries(data.rooms.map((one) => [one.room, one.label]));
  const empty = attempt(async () => {
    const word = await sheet("Empty the bin", (inside, footer, close) => {
      const [box, field] = TEXT_FIELD("Type " + data.word + " to go on", "", { id: "bin-word", autocomplete: "off" });
      const go = el("button", { class: "button danger", id: "bin-empty-go", disabled: true, onclick: () => close(box.value) }, "Delete for good");
      box.addEventListener("input", () => { go.disabled = box.value !== data.word; });
      inside.append(el("p", {}, plural(data.entries.length, "item") + ", " + bytes(data.bytes) + ", will be deleted from this computer. This cannot be undone."), field);
      footer.append(el("button", { class: "button", onclick: () => close(null) }, "Keep them"), go);
    });
    if (word) { await changeFiles("empty", { word }); toast("The bin is empty"); viewFiles(); }
  });
  frame("Files", "What is in the bin still takes disk space.", data.entries.length ? [el("button", { class: "button", id: "bin-empty", onclick: empty }, "Empty the bin…")] : [], el("div", { class: "stack files-view" }, filesHead(data.rooms, data.entries.length), undoBar(),
    el("div", { class: "card file-list" }, data.entries.length ? data.entries.map((entry) => el("div", { class: "file" }, el("span", { class: "file-name" }, icon({ file: "file", folder: "folder", database: "database", result: "result" }[entry.kind]), el("span", {}, entry.name)),
      el("span", { class: "quiet small" }, "from " + entry.place.split("/").slice(0, -1).map((name, i) => i ? name : labels[name]).join(" / ")), el("span", { class: "quiet small num file-size" }, bytes(entry.bytes)),
      el("button", { class: "link", onclick: attempt(async () => { await changeFiles("restore", { ids: [entry.id] }); filesAt.undo = null; toast(entry.name + " is back in its place"); viewFiles(); }) }, "Put back")))
      : el("p", { class: "quiet file-none" }, "The bin is empty."))));
});
