// The start control: a rocket on its pad, in the space of the side panel. Pull
// it up and let go, and it lifts off with the samples and starts the analysis.
// Its thrust is the rain of bases from the author's mark (signature.js). While
// an analysis runs it keeps flying, and it lands when the work is over.
//
//     const launch = VMLaunch.mount(element, { start, explain });
//     launch.update({ ready, busy, hint, cargo });
//
// A pull that stops short sets it down again and starts nothing, and a stray
// click only shows how it moves. Enter, Space and "Start without dragging" do
// the same as the full gesture. While something is missing, a press on the
// rocket calls `explain`, which shows what: a control that ignores a press
// looks broken.
(function () {
  "use strict";
  const NS = "http://www.w3.org/2000/svg";
  // The drawing is 200 units wide and as tall as the panel leaves it.
  const WIDE = 200, PAD = 17, ARMED = 0.72, CLIMB = 1500, LANDING = 1300, STARTS_AT = 620;

  const make = (name, attributes, ...children) => {
    const node = name.startsWith("svg:") ? document.createElementNS(NS, name.slice(4)) : document.createElement(name);
    for (const [key, value] of Object.entries(attributes || {})) node.setAttribute(key, value);
    node.append(...children);
    return node;
  };
  const draw = (name, attributes, ...children) => make("svg:" + name, attributes, ...children);
  const clamp = (value, low, high) => Math.max(low, Math.min(high, value));
  const smooth = (t) => t * t * (3 - 2 * t);
  const still = () => matchMedia("(prefers-reduced-motion: reduce)").matches;
  const STARS = Array.from({ length: 34 }, (_, i) => ({ x: (i * 0.7549 % 1) * 196 + 2, at: (i * 0.5698) % 1, r: i % 4 ? 0.7 : 1.1 }));

  // The hills around Medellín, the pad and its tower, with the ground at y = 0.
  function ground() {
    const braces = Array.from({ length: 6 }, (_, i) => `M58 ${-PAD - i * 12}l10-12M68 ${-PAD - i * 12}l-10-12`).join("");
    return draw("g", {},
      draw("path", { d: "M0 0V-44l20-19 15 12 22-30 20 24 14-10 24 28 20-24 18 17 17-13 30 27V0Z", class: "la-hill" }),
      draw("path", { d: "M0 0V-28l24-13 24 11 20-11 34 15 30-13 28 12 40-14V0Z", class: "la-hill la-near" }),
      draw("path", { d: `M58 ${-PAD}v-76h10v76M54 ${-PAD - 76}h18` + braces, class: "la-tower" }),
      draw("circle", { cx: 63, cy: -PAD - 80, r: 1.8, class: "la-light" }),
      draw("path", { d: "M0-11h200V0H0Z", class: "la-floor" }),
      draw("path", { d: "M72-11l5-6h46l5 6Z", class: "la-table" }),
      ...[14, 34, 54, 146, 166, 186].map((x) => draw("circle", { cx: x, cy: -5.5, r: 1.4, class: "la-light" })));
  }

  // Nose up, the mouth of the engine at y = 0.
  function vehicle() {
    const flame = draw("path", { d: "M-6 0C-8 9-4 17 0 27 4 17 8 9 6 0Z", class: "la-flame" });
    const node = draw("g", { class: "la-rocket" }, flame,
      draw("path", { d: "M-9-30C-18-23-21-12-20 0L-8-9ZM9-30C18-23 21-12 20 0L8-9Z", class: "la-fin" }),
      draw("path", { d: "M-6-8H6L8 0H-8Z", class: "la-engine" }),
      draw("path", { d: "M0-82C10-71 13-55 13-38 13-25 11-15 8-7H-8C-11-15-13-25-13-38-13-55-10-71 0-82Z", class: "la-body" }),
      draw("path", { d: "M0-82C10-71 13-55 13-38 13-25 11-15 8-7H2C8-28 8-60 0-82Z", class: "la-shade" }),
      draw("path", { d: "M0-82C5-76.500 8.500-70 10.600-62.500H-10.600C-8.500-70-5-76.500 0-82Z", class: "la-nose" }),
      draw("path", { d: "M-12.400-26H12.400L11.600-21H-11.600Z", class: "la-band" }),
      draw("circle", { cx: 0, cy: -46, r: 6.6, class: "la-glass" }),
      draw("path", { d: "M-3-43.200c-.6-4 1.900-5.900 6.400-5.700.3 4.300-2 6.300-6.400 5.700Z", class: "la-leaf" }),
      draw("path", { d: "M-1.600-22V-2H1.600V-22Z", class: "la-fin" }));
    return { node, flame };
  }

  // The insulated box the samples travel in, with a leaf on it.
  function parcel() {
    return draw("g", { class: "la-parcel" }, draw("rect", { x: -8, y: -12, width: 16, height: 12, rx: 2 }), draw("path", { d: "M-8-8H8", class: "la-lid" }),
      draw("path", { d: "M-2.500-1.800c-.4-3 1.500-4.500 5-4.300.200 3.300-1.700 4.800-5 4.300Z", class: "la-leaf" }));
  }

  function mount(host, { start, explain }) {
    const land = ground(), box = parcel(), rocket = vehicle();
    const stars = STARS.map((star) => draw("circle", { cx: star.x, cy: 0, r: star.r, class: "la-star" }));
    const back = draw("svg", { "aria-hidden": "true" }, ...stars, land), front = draw("svg", { "aria-hidden": "true" }, box, rocket.node);
    const sky = make("span", { class: "launch-sky" }, back, front);
    const button = make("button", { id: "start", class: "launch-pad", type: "button", "aria-describedby": "launch-hint" }, sky);
    const hint = make("p", { id: "launch-hint", class: "launch-hint", role: "status" });
    const cargo = make("p", { class: "launch-cargo" });
    const plain = make("button", { id: "start-click", class: "link", type: "button" }, "Start without dragging");
    const reason = make("button", { id: "launch-reason", class: "link", type: "button" });
    host.replaceChildren(button, cargo, hint, reason, plain);
    // With the rocket put away in Settings, "Start without dragging" is a
    // button like any other and the only one.
    host.classList.add("launch");

    let state = { playful: true, ready: false, busy: false, hint: "", cargo: "" };
    let tall = 300, thrust = null;
    // What is drawn: how high the rocket is, how far the ground has dropped
    // away (0 to 1), how hard the engine burns (0 to 1).
    let lift = 0, away = 0, power = 0, scroll = 0, clock = 0;
    // pad, held, back, hop, climb, cruise, land
    let phase = "pad", since = 0, from = 0, held = null, flying = false, frame = 0, last = 0;

    const size = () => clamp(tall / 300, 0.55, 1.2);
    const travel = () => clamp(tall * 0.5, 40, 170);
    const cruising = () => Math.max(tall * 0.40 - PAD, 0);
    const along = () => clamp(lift / travel(), 0, 1);

    function fit() {
      const { width, height } = sky.getBoundingClientRect();
      if (!width || !height) return;
      tall = WIDE * height / width;
      for (const one of [back, front]) one.setAttribute("viewBox", `0 0 ${WIDE} ${tall.toFixed(1)}`);
      if (thrust) thrust.canvas.remove();
      const { canvas, pen } = VMSignature.surface(width, height), mask = VMSignature.surface(width, height);
      thrust = { canvas, pen, mask, width, height, fall: VMSignature.rain(width, height, 9, true) };
      back.after(canvas);
      if (phase === "cruise") lift = cruising();
      paint(0);
    }

    // The rain, kept only where the engine throws it: narrow at the nozzle,
    // wide below, and soft at its edges.
    function blow(seconds, x, y) {
      const { pen, mask, width, height, fall } = thrust, unit = width / WIDE;
      pen.clearRect(0, 0, width, height);
      if (power < 0.02) return;
      fall(pen, seconds * (1.2 + 1.8 * power), 1);
      const paper = mask.pen, top = y * unit, middle = x * unit, reach = (30 + tall * 0.95 * power) * unit;
      paper.clearRect(0, 0, width, height);
      const fade = paper.createLinearGradient(0, top, 0, top + reach);
      fade.addColorStop(0, "rgba(0,0,0,.6)"); fade.addColorStop(0.55, "rgba(0,0,0,.5)"); fade.addColorStop(1, "rgba(0,0,0,0)");
      paper.fillStyle = fade;
      for (let ring = 1; ring <= 5; ring++) {
        const mouth = 3 * ring * unit * size(), spread = mouth + reach * 0.075 * ring;
        paper.beginPath(); paper.moveTo(middle - mouth, top); paper.lineTo(middle + mouth, top); paper.lineTo(middle + spread, top + reach); paper.lineTo(middle - spread, top + reach); paper.fill();
      }
      pen.globalCompositeOperation = "destination-in"; pen.drawImage(mask.canvas, 0, 0, width, height); pen.globalCompositeOperation = "source-over";
    }

    function paint(seconds) {
      const loose = still() ? 0 : 1, shake = loose * power * (phase === "cruise" ? 0.25 : 0.7) * Math.sin(clock * 61);
      const drift = loose * away * Math.sin(clock * 0.9), x = 100 + shake + drift * 3, y = tall - PAD - lift + loose * away * Math.sin(clock * 1.5) * 2.5;
      rocket.node.setAttribute("transform", `translate(${x.toFixed(2)} ${y.toFixed(2)}) rotate(${(drift * 1.6).toFixed(2)}) scale(${size().toFixed(3)})`);
      const burn = power * (1 + 0.14 * loose * Math.sin(clock * 47));
      rocket.flame.setAttribute("transform", `scale(${(0.6 + 0.4 * burn).toFixed(3)} ${burn.toFixed(3)})`);
      land.setAttribute("transform", `translate(0 ${(tall + away * 130).toFixed(2)})`);
      stars.forEach((star, i) => star.setAttribute("cy", (((STARS[i].at * tall + scroll) % tall)).toFixed(1)));
      // The box is taken aboard in the first part of the pull.
      const aboard = clamp(away * 8 + along() / 0.2, 0, 1), scale = size();
      box.setAttribute("transform", `translate(${(148 - 44 * aboard).toFixed(2)} ${(tall - 11 - 26 * scale * aboard - (aboard === 1 ? lift : 0)).toFixed(2)}) scale(${(1 - 0.6 * aboard).toFixed(3)})`);
      box.style.opacity = String(1 - clamp((aboard - 0.55) / 0.45, 0, 1));
      host.classList.toggle("armed", Boolean(held) && along() >= ARMED);
      if (thrust) blow(seconds, x, y);
    }

    function enter(next) { phase = next; since = 0; from = lift; wake(); }
    function wake() {
      if (still()) return settle();
      if (!frame) { last = performance.now(); frame = requestAnimationFrame(tick); }
    }
    // Without motion only the end of each step is drawn.
    function settle() {
      if (phase === "climb" || phase === "cruise") { phase = "cruise"; lift = cruising(); away = 1; power = 1; }
      else if (phase !== "held") { phase = "pad"; lift = away = power = 0; }
      else power = along();
      paint(1);
    }
    function tick(now) {
      frame = 0;
      // The computer is busy with the search during a run: 30 pictures a second.
      if (phase === "cruise" && now - last < 30) { frame = requestAnimationFrame(tick); return; }
      const seconds = Math.min(0.05, (now - last) / 1000); last = now; clock += seconds; since += seconds * 1000;
      let burn = 0;
      if (phase === "held") burn = 0.12 + 0.75 * along();
      else if (phase === "back") { const t = clamp(since / 480, 0, 1); lift = from * (1 - smooth(t)); burn = 0.35 * (1 - t); if (t === 1) phase = "pad"; }
      else if (phase === "hop") { const t = clamp(since / 800, 0, 1); lift = 20 * Math.sin(Math.PI * t); burn = t < 0.8 ? 0.4 : 0; if (t === 1) { phase = "pad"; lift = 0; } }
      else if (phase === "climb") {
        // Up to the top of the panel, then back to where it cruises.
        const t = clamp(since / CLIMB, 0, 1), top = Math.max(tall - PAD - 88 * size(), cruising()); burn = 1;
        lift = t < 0.6 ? from + (top - from) * (t / 0.6) ** 2 * (1.6 - 0.6 * t / 0.6) : top + (cruising() - top) * smooth((t - 0.6) / 0.4);
        away = smooth(clamp((t - 0.25) / 0.75, 0, 1)); if (t === 1) phase = "cruise";
      } else if (phase === "cruise") { lift = cruising(); away = 1; burn = 0.9; }
      else if (phase === "land") { const t = clamp(since / LANDING, 0, 1); away = Math.min(away, 1 - smooth(clamp(t / 0.7, 0, 1))); lift = from * (1 - smooth(t)); burn = 0.5 * (1 - t); if (t === 1) phase = "pad"; }
      power += (burn - power) * Math.min(1, seconds * 9); scroll += seconds * 130 * away;
      if (phase === "pad") { lift = away = 0; if (power < 0.02) power = 0; }
      paint(seconds);
      if (sky.isConnected && (phase !== "pad" || power)) frame = requestAnimationFrame(tick);
    }

    function say() {
      const armed = held && along() >= ARMED;
      hint.textContent = flying ? (state.playful ? "Lift-off" : "Starting") : state.busy ? "Running, on this computer" : !state.ready ? "" : armed ? "Let go to launch" : held ? "Keep going" : state.playful ? "Pull the rocket up, then let go" : "";
      plain.textContent = state.playful ? "Start without dragging" : "Start analysis";
      cargo.textContent = state.cargo; cargo.hidden = !state.cargo;
      reason.textContent = state.ready || state.busy ? "" : state.hint;
      reason.hidden = !reason.textContent; hint.hidden = !hint.textContent; plain.hidden = state.playful && !state.ready && !state.busy && !flying;
      // Kept in place while a run is on, so that nothing jumps.
      plain.style.visibility = flying || state.busy ? "hidden" : "";
    }

    async function takeOff() {
      if (flying || !state.ready) return;
      flying = true; held = null; host.classList.add("flying"); button.disabled = true;
      let started = null;
      const begin = () => { if (!started) started = Promise.resolve().then(start); return started; };
      say(); enter("climb");
      // A timer and not the animation, which a hidden window stops.
      await new Promise((done) => setTimeout(done, still() || !state.playful ? 0 : STARTS_AT));
      try { await begin(); } finally { flying = false; host.classList.remove("flying"); refresh(); }
    }

    const unit = () => WIDE / Math.max(1, sky.getBoundingClientRect().width);
    const onDown = (event) => {
      if (!state.ready || flying || event.button !== 0) return;
      held = { id: event.pointerId, from: event.clientY, moved: false }; button.setPointerCapture(event.pointerId);
      lift = away = 0; enter("held"); say();
    };
    const onMove = (event) => {
      if (!held || event.pointerId !== held.id) return;
      const distance = held.from - event.clientY;
      if (Math.abs(distance) > 4) held.moved = true;
      lift = clamp(distance * unit(), 0, travel()); wake(); say();
    };
    const onUp = (event) => {
      if (!held || event.pointerId !== held.id) return;
      const { moved } = held, go = along() >= ARMED; held = null;
      if (go) takeOff(); else enter(moved ? "back" : "hop");
      say();
    };
    const letGo = () => { if (held) { held = null; enter("back"); say(); } };
    button.addEventListener("pointerdown", onDown);
    button.addEventListener("pointermove", onMove);
    button.addEventListener("pointerup", onUp);
    button.addEventListener("pointercancel", letGo);
    document.addEventListener("keydown", (event) => { if (event.key === "Escape") letGo(); });
    // A press from the keyboard or a screen reader has no pointer behind it.
    button.addEventListener("click", (event) => { if (!state.ready && !state.busy && !flying) explain(); else if (event.detail === 0) takeOff(); });
    plain.addEventListener("click", () => { if (state.ready) takeOff(); else if (!state.busy && !flying) explain(); });
    reason.addEventListener("click", explain);

    function refresh() {
      const usable = state.ready && !state.busy;
      host.classList.toggle("sober", !state.playful); plain.className = state.playful ? "link" : "button primary"; plain.setAttribute("aria-disabled", String(!usable));
      if (!flying) {
        button.disabled = state.busy;
        button.setAttribute("aria-disabled", String(!usable));
        host.classList.toggle("ready", usable); host.classList.toggle("away", state.busy);
        if (!usable && held) { held = null; enter("back"); }
        const up = phase === "climb" || phase === "cruise";
        if (state.busy && !up) enter("climb"); else if (!state.busy && up) enter("land");
      }
      button.setAttribute("aria-label", usable ? "Start analysis" + (state.cargo ? " of " + state.cargo : "") : "Start analysis, not ready: " + (state.busy ? "running" : state.hint));
      say();
    }
    new ResizeObserver(fit).observe(sky);
    refresh(); paint(0);
    return { update(next) { state = { ...state, ...next }; refresh(); } };
  }

  window.VMLaunch = { mount };
})();
