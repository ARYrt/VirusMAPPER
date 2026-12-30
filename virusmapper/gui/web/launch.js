// The start control: a small plane on a runway. Drag it along and let go, and it
// takes off with the samples, the way the laboratory sends them overseas to be
// sequenced. It starts the analysis and nothing else.
//
//     const launch = VMLaunch.mount(element, { start, explain });
//     launch.update({ ready, busy, hint, cargo });
//
// A drag that stops short rolls back and starts nothing, and a stray click only
// shows how it moves. Enter, Space and "Start without dragging" do the same as
// the full gesture. While something is missing, a press on the plane calls
// `explain`, which shows what: a control that ignores a press looks broken.
(function () {
  "use strict";
  const NS = "http://www.w3.org/2000/svg";
  const REST = 53, RUN = 92, LIFT = 0.55, ARMED = 0.72, GROUND = 82;
  const FLIGHT = 1050, STARTS_AT = 620;

  const make = (name, attributes, ...children) => {
    const node = name.startsWith("svg:") ? document.createElementNS(NS, name.slice(4)) : document.createElement(name);
    for (const [key, value] of Object.entries(attributes || {})) node.setAttribute(key, value);
    node.append(...children);
    return node;
  };
  const draw = (name, attributes, ...children) => make("svg:" + name, attributes, ...children);
  const clamp = (value, low, high) => Math.max(low, Math.min(high, value));
  const still = () => matchMedia("(prefers-reduced-motion: reduce)").matches;

  function scenery() {
    const stars = [[22, 14], [58, 9], [83, 23], [112, 12], [141, 27], [38, 30], [168, 9], [186, 22]].map(([x, y], i) => draw("circle", { cx: x, cy: y, r: i % 3 ? 0.7 : 1, class: "la-star" }));
    const lights = Array.from({ length: 9 }, (_, i) => draw("circle", { cx: 24 + i * 15, cy: 98, r: 1.3, class: "la-light" }));
    return [
      ...stars,
      // Home: the hills around Medellín. Then the sea, and a far shore with its lights on.
      draw("path", { d: "M0 84V58l14-13 12 9 17-20 15 17 9-6 17 22 12 7v10Z", class: "la-hill" }),
      draw("path", { d: "M0 88V70l18-9 16 8 15-8 20 12 14 4v11Z", class: "la-hill la-near" }),
      draw("path", { d: "M150 88h50v24h-50Z", class: "la-sea" }),
      draw("path", { d: "M160 94h9M176 97h12M165 102h14M186 106h8", class: "la-wave" }),
      draw("path", { d: "M168 88l6-3h7l4-4h6l3 3h6v4Z", class: "la-hill" }),
      ...[178, 184, 189, 195].map((x, i) => draw("circle", { cx: x, cy: 86 - (i % 2), r: 0.8, class: "la-light" })),
      draw("path", { d: "M64 70C96 30 146 22 187 78", class: "la-route" }),
      draw("path", { d: "M0 88h154v16H0Z", class: "la-runway" }),
      draw("path", { d: "M10 93.5h136", class: "la-dash" }),
      ...lights,
    ];
  }

  // Nose to the right, wheels at y = 0.
  function aircraft() {
    return draw("g", { class: "la-plane" },
      draw("path", { d: "M-24-14-32-29h8l10 13Z", class: "la-tail" }),
      draw("path", { d: "M-31-13C-30-17-24-19-14-19H14c10 0 17 4 19 9 0 3-6 5-13 5h-36c-8 0-14-3-15-8Z", class: "la-body" }),
      draw("path", { d: "M-29-9.5c2 3 7 4.500 13 4.500h36c5 0 10-1 12-3.500Z", class: "la-belly" }),
      draw("path", { d: "M21-17.500c4 1.500 7 3.500 9 5.500h-9Z", class: "la-glass" }),
      ...[-10, -4, 2, 8, 14].map((x) => draw("rect", { x: x - 1.4, y: -15, width: 2.8, height: 3.4, rx: 1.2, class: "la-glass" })),
      draw("path", { d: "M-4-10h13L-8 1h-8Z", class: "la-wing" }),
      draw("path", { d: "M-25-14h8l-10 5h-6Z", class: "la-wing" }),
      draw("g", { class: "la-wheels" }, draw("path", { d: "M18-5v3M-11-5v3" }), draw("circle", { cx: 18, cy: -1.6, r: 1.900 }), draw("circle", { cx: -11, cy: -1.600, r: 1.900 })));
  }

  // The insulated box the samples travel in, with a leaf on it.
  function parcel() {
    return draw("g", { class: "la-parcel" }, draw("rect", { x: -7, y: -11, width: 14, height: 11, rx: 2 }), draw("path", { d: "M-7-7.500H7", class: "la-lid" }),
      draw("path", { d: "M-2.500-1.800c-.4-3 1.500-4.500 5-4.300.200 3.300-1.700 4.800-5 4.300Z", class: "la-leaf" }));
  }

  function mount(host, { start, explain }) {
    const plane = aircraft(), box = parcel(), trail = draw("path", { class: "la-trail", d: "" });
    const picture = draw("svg", { viewBox: "0 0 200 112", "aria-hidden": "true" }, ...scenery(), trail, box, plane);
    const button = make("button", { id: "start", class: "launch-pad", type: "button", "aria-describedby": "launch-hint" }, picture);
    const hint = make("p", { id: "launch-hint", class: "launch-hint", role: "status" });
    const cargo = make("p", { class: "launch-cargo" });
    const plain = make("button", { id: "start-click", class: "link", type: "button" }, "Start without dragging");
    const reason = make("button", { id: "launch-reason", class: "link", type: "button" });
    host.replaceChildren(cargo, button, hint, reason, plain);
    host.classList.add("launch");

    let state = { ready: false, busy: false, hint: "", cargo: "" };
    let along = 0, held = null, flying = false, frame = 0;

    const place = (x, y, angle, scale = 1) => plane.setAttribute("transform", `translate(${x.toFixed(2)} ${y.toFixed(2)}) rotate(${angle.toFixed(2)}) scale(${scale.toFixed(3)})`);
    function roll(fraction, shake = 0) {
      along = fraction;
      const up = clamp((fraction - LIFT) / (1 - LIFT), 0, 1);
      place(REST + RUN * fraction, GROUND + 6 - up * 5 + shake, -11 * up);
      // The box is taken aboard in the first part of the roll.
      const aboard = clamp(fraction / 0.16, 0, 1);
      box.setAttribute("transform", `translate(${(12 + 26 * aboard).toFixed(2)} ${(GROUND + 6 - 6 * aboard).toFixed(2)}) scale(${(1 - 0.6 * aboard).toFixed(3)})`);
      box.style.opacity = String(1 - clamp((aboard - 0.6) / 0.4, 0, 1));
      host.classList.toggle("armed", fraction >= ARMED && !flying);
    }
    function say() {
      const armed = held && along >= ARMED;
      hint.textContent = flying ? "Taking off" : state.busy ? "Running, on this computer" : !state.ready ? "" : armed ? "Let go to take off" : held ? "Keep going" : "Drag the plane, then let go";
      cargo.textContent = state.cargo;
      reason.textContent = state.ready || state.busy ? "" : state.hint;
      reason.hidden = !reason.textContent; hint.hidden = !hint.textContent; plain.hidden = !state.ready && !state.busy && !flying;
      // Kept in place while a run is on, so that nothing jumps.
      plain.style.visibility = flying || state.busy ? "hidden" : "";
    }
    function animate(length, step) {
      cancelAnimationFrame(frame);
      return new Promise((resolve) => {
        const began = performance.now();
        const tick = (now) => {
          const t = clamp((now - began) / length, 0, 1); step(t);
          if (t < 1) frame = requestAnimationFrame(tick); else resolve();
        };
        frame = requestAnimationFrame(tick);
      });
    }
    function rollBack() {
      const from = along;
      say();
      if (still() || !from) return roll(0);
      animate(420, (t) => roll(from * Math.pow(1 - t, 3)));
    }
    function nudge() {
      if (!still()) animate(700, (t) => roll(0.22 * Math.sin(Math.PI * t)));
    }

    async function takeOff() {
      if (flying || !state.ready) return;
      flying = true; held = null; host.classList.add("flying"); host.classList.remove("armed"); button.disabled = true;
      const from = along; let started = null;
      const begin = () => { if (!started) started = Promise.resolve().then(start); };
      say();
      // The clock is a timer and not the animation, which a hidden window stops.
      const clock = setTimeout(begin, still() ? 0 : STARTS_AT);
      if (!still()) {
        if (from < ARMED) await Promise.race([animate(420, (t) => roll(from + (ARMED - from) * t * t)), new Promise((done) => setTimeout(done, 600))]);
        const x0 = REST + RUN * along, y0 = GROUND + 6 - 5 * clamp((along - LIFT) / (1 - LIFT), 0, 1);
        const points = [];
        await Promise.race([animate(FLIGHT, (t) => {
          const far = t * t * (1.6 - 0.6 * t);
          const x = x0 + 78 * far, y = y0 - 74 * Math.pow(far, 1.25);
          place(x, y, -11 - 17 * Math.sin(Math.PI * Math.min(1, t * 0.9)), 1 - 0.62 * far);
          points.push(`${(x - 22 * (1 - 0.6 * far)).toFixed(1)} ${(y - 8).toFixed(1)}`);
          trail.setAttribute("d", "M" + points.slice(-26).join("L"));
          trail.style.opacity = String(0.7 * (1 - t));
        }), new Promise((done) => setTimeout(done, FLIGHT + 500))]);
        trail.setAttribute("d", "");
      }
      clearTimeout(clock); begin();
      try { await started; } finally {
        flying = false; host.classList.remove("flying"); refresh();
      }
    }

    const scale = () => 200 / Math.max(1, button.getBoundingClientRect().width);
    const onDown = (event) => {
      if (!state.ready || flying || event.button !== 0) return;
      cancelAnimationFrame(frame);
      held = { id: event.pointerId, from: event.clientX, moved: false }; button.setPointerCapture(event.pointerId); roll(0); say();
    };
    const onMove = (event) => {
      if (!held || event.pointerId !== held.id) return;
      const distance = event.clientX - held.from;
      if (Math.abs(distance) > 4) held.moved = true;
      const before = along >= ARMED;
      roll(clamp(distance * scale() / RUN, 0, 1), still() ? 0 : Math.sin(event.timeStamp / 18) * 0.35 * along);
      if (before !== along >= ARMED || distance < 12) say();
    };
    const onUp = (event) => {
      if (!held || event.pointerId !== held.id) return;
      const { moved } = held; held = null;
      if (along >= ARMED) takeOff(); else if (moved) rollBack(); else { roll(0); nudge(); }
      say();
    };
    const letGo = () => { if (held) { held = null; rollBack(); } };
    button.addEventListener("pointerdown", onDown);
    button.addEventListener("pointermove", onMove);
    button.addEventListener("pointerup", onUp);
    button.addEventListener("pointercancel", letGo);
    document.addEventListener("keydown", (event) => { if (event.key === "Escape") letGo(); });
    // A press from the keyboard or a screen reader has no pointer behind it.
    button.addEventListener("click", (event) => { if (!state.ready && !state.busy && !flying) explain(); else if (event.detail === 0) takeOff(); });
    plain.addEventListener("click", takeOff);
    reason.addEventListener("click", explain);

    function refresh() {
      const usable = state.ready && !state.busy;
      if (!flying) {
        button.disabled = state.busy;
        button.setAttribute("aria-disabled", String(!usable));
        host.classList.toggle("ready", usable); host.classList.toggle("away", state.busy);
        if (!usable) held = null;
        if (!held) { cancelAnimationFrame(frame); roll(0); }
      }
      button.setAttribute("aria-label", usable ? "Start analysis" + (state.cargo ? " of " + state.cargo : "") : "Start analysis, not ready: " + (state.busy ? "running" : state.hint));
      say();
    }
    refresh();
    return { update(next) { state = { ...state, ...next }; refresh(); } };
  }

  window.VMLaunch = { mount };
})();
