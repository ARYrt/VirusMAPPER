// The author's mark: a double helix with a rain of nucleotide letters, the four
// bases and the IUPAC ambiguity codes.
//
// ARY is itself a sequence in that alphabet. A is adenine, R is either purine
// (A or G) and Y either pyrimidine (C or T), and its complement reads TYR. The
// mark says so when it is pressed. The start control's rocket burns the same
// rain (launch.js). Typing a, r, y outside a text box lets the
// rain fall over the page for a moment; never over a run, a result or the
// notice, and it takes no clicks.
(function () {
  "use strict";
  const LETTERS = "ACGTACGTACGTRYSWKMBDHVN";
  const NAME = ["A", "R", "Y"], COMPLEMENT = ["T", "Y", "R"];
  const MEANING = "ARY is a sequence too: A, then R (A or G), then Y (C or T). Its complement reads TYR.";
  const still = () => matchMedia("(prefers-reduced-motion: reduce)").matches;
  const colour = (name) => getComputedStyle(document.documentElement).getPropertyValue(name).trim();
  const letter = () => LETTERS[Math.floor(Math.random() * LETTERS.length)];

  function surface(width, height) {
    const canvas = document.createElement("canvas"), sharp = Math.max(1, Math.min(3, devicePixelRatio || 1));
    canvas.width = Math.round(width * sharp); canvas.height = Math.round(height * sharp);
    canvas.style.width = width + "px"; canvas.style.height = height + "px";
    canvas.setAttribute("aria-hidden", "true");
    const pen = canvas.getContext("2d"); pen.scale(sharp, sharp);
    return { canvas, pen };
  }

  // A rain has gaps between its trails. With `pour` each trail follows the last.
  function rain(width, height, size, pour = false) {
    const step = size * 0.95, line = size * 1.12, rows = Math.ceil(height / line) + 1;
    const columns = Array.from({ length: Math.ceil(width / step) }, (_, i) => ({
      x: i * step + step / 2, head: Math.random() * (rows + 14), speed: 3.5 + Math.random() * 6, tail: (7 + Math.random() * 12) * (pour ? 1.5 : 1),
      letters: Array.from({ length: rows }, letter),
    }));
    return (pen, seconds, strength) => {
      pen.font = `600 ${size}px ui-monospace, Consolas, Menlo, monospace`; pen.textAlign = "center"; pen.textBaseline = "top";
      const green = colour("--unal"), bright = colour("--ink");
      for (const column of columns) {
        column.head += column.speed * seconds;
        if (!pour && column.head - column.tail > rows) { column.head = -Math.random() * 8; column.speed = 3.5 + Math.random() * 6; }
        for (let row = pour ? 0 : Math.max(0, Math.ceil(column.head - column.tail)); row < rows && (pour || row <= column.head); row++) {
          const behind = pour ? (((column.head - row) % column.tail) + column.tail) % column.tail : column.head - row, age = behind / column.tail;
          if (Math.random() < seconds * 0.5) column.letters[row] = letter();
          pen.globalAlpha = strength * (1 - age) ** 1.3; pen.fillStyle = behind < 1 ? bright : green;
          pen.fillText(column.letters[row], column.x, row * line);
        }
      }
      pen.globalAlpha = 1;
    };
  }

  // Two strands around a slanted axis, the nearer drawn over the farther.
  function helix(pen, size, turn) {
    const pieces = [], radius = size * 0.2, blue = colour("--accent"), light = colour("--accent-2"), dark = colour("--accent-deep");
    const point = (t, side) => {
      const angle = turn + t * 7.4 + (side ? Math.PI * 0.8 : 0), along = (t - 0.5) * size * 1.5, off = Math.cos(angle) * radius;
      return { x: size / 2 + along * 0.52 + off * 0.85, y: size / 2 + along * 0.85 - off * 0.52, z: Math.sin(angle) };
    };
    const tube = (a, b, z, width, colours) => pieces.push({ z, paint: () => {
      pen.lineCap = "round";
      colours.forEach(([stroke, share, shift]) => {
        pen.strokeStyle = stroke; pen.lineWidth = width * share; pen.beginPath();
        pen.moveTo(a.x - shift * width, a.y - shift * width); pen.lineTo(b.x - shift * width, b.y - shift * width); pen.stroke();
      });
    } });
    const steps = 90;
    for (const side of [0, 1]) for (let i = 0; i < steps; i++) {
      const a = point(i / steps, side), b = point((i + 1) / steps, side), near = (a.z + 1) / 2;
      tube(a, b, a.z, size * (0.05 + 0.028 * near), [["#0d1a3c", 1.25, 0], [near > 0.5 ? blue : dark, 1, 0], [light, 0.28, 0.2 * near]]);
    }
    for (let i = 1; i < 21; i++) {
      const a = point(i / 21, 0), b = point(i / 21, 1), middle = { x: (a.x + b.x) / 2, y: (a.y + b.y) / 2 };
      tube(a, middle, a.z * 0.6 - 0.1, size * 0.027, [["#0d1a3c", 1.4, 0], [light, 1, 0]]);
      tube(middle, b, b.z * 0.6 - 0.1, size * 0.027, [["#0d1a3c", 1.4, 0], [dark, 1, 0]]);
    }
    pieces.sort((a, b) => a.z - b.z).forEach((piece) => piece.paint());
  }

  function animate(canvas, draw, seconds) {
    let last = performance.now(); const began = last;
    return new Promise((resolve) => {
      const tick = (now) => {
        if (!canvas.isConnected || (seconds && now - began > seconds * 1000)) return resolve();
        draw(Math.min(0.1, (now - last) / 1000), (now - began) / 1000); last = now;
        requestAnimationFrame(tick);
      };
      requestAnimationFrame(tick);
    });
  }

  function mark(size = 148) {
    const { canvas, pen } = surface(size, size), fall = rain(size, size, 8.5);
    const button = document.createElement("button"); button.type = "button"; button.className = "signature"; button.title = "The author's mark";
    button.setAttribute("aria-label", "The author's mark: a DNA double helix in a rain of bases"); button.append(canvas);
    const words = document.createElement("p"); words.className = "signature-words small"; words.setAttribute("role", "status");
    button.addEventListener("click", () => { words.textContent = words.textContent ? "" : MEANING; });
    let turn = 0.5;
    const draw = (seconds) => { turn += seconds * 0.45; pen.clearRect(0, 0, size, size); fall(pen, seconds, 1); helix(pen, size, turn); };
    draw(0);
    if (!still()) requestAnimationFrame(() => animate(canvas, draw));
    return { button, words };
  }

  // The name and its complement, paired: A with T, R with Y, Y with R.
  function paired(pen, width, height, shown) {
    const size = Math.min(92, width / 8), x0 = width / 2 - size * 1.5, y0 = height / 2 - size * 1.5;
    pen.textAlign = "center"; pen.textBaseline = "middle"; pen.lineCap = "round"; pen.font = `700 ${size}px ui-monospace, Consolas, Menlo, monospace`;
    NAME.forEach((base, i) => {
      const x = x0 + i * size * 1.5; pen.globalAlpha = Math.max(0, Math.min(1, shown * 2 - i * 0.35));
      pen.fillStyle = colour("--unal"); pen.fillText(base, x, y0);
      pen.strokeStyle = colour("--accent-2"); pen.lineWidth = 5; pen.beginPath(); pen.moveTo(x, y0 + size * 0.68); pen.lineTo(x, y0 + size * 1.45); pen.stroke();
      pen.fillStyle = colour("--accent"); pen.fillText(COMPLEMENT[i], x, y0 + size * 2.15);
    });
    pen.globalAlpha = 1;
  }

  async function pour(over) {
    if (document.querySelector(".signature-rain")) return;
    const box = over.getBoundingClientRect(), { canvas, pen } = surface(box.width, box.height), fall = rain(box.width, box.height, 17), length = 5.5;
    canvas.className = "signature-rain"; canvas.style.left = box.left + "px"; canvas.style.top = box.top + "px"; document.body.append(canvas);
    const quiet = still();
    const draw = (seconds, at) => {
      const edge = Math.min(1, at / 0.5, (length - at) / 0.9);
      pen.clearRect(0, 0, box.width, box.height); pen.globalAlpha = 0.82 * Math.max(0, edge); pen.fillStyle = colour("--window"); pen.fillRect(0, 0, box.width, box.height); pen.globalAlpha = 1;
      if (!quiet) fall(pen, seconds, 0.75 * Math.max(0, edge));
      paired(pen, box.width, box.height, Math.max(0, Math.min(1, (at - 1) / 1.4, (length - at) / 0.6)));
    };
    await animate(canvas, draw, length); canvas.remove();
  }

  // `where` answers with the element the rain may fall over, or nothing.
  function listen(where) {
    let typed = "";
    document.addEventListener("keydown", (event) => {
      if (event.ctrlKey || event.metaKey || event.altKey || event.key.length !== 1 || event.target.closest("input, textarea, select")) { typed = ""; return; }
      typed = (typed + event.key.toLowerCase()).slice(-3);
      const over = typed === "ary" && where(); if (over) { typed = ""; pour(over); }
    });
    // Moving to another view ends it.
    document.addEventListener("click", () => document.querySelectorAll(".signature-rain").forEach((one) => one.remove()));
  }

  window.VMSignature = { mark, listen, rain, surface };
})();
