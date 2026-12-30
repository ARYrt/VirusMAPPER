/* VirusMAPPER progress loader: a lab scientist stacks ten cans, one row per pipeline stage.
   Original artwork and animation. Plain script, no dependencies, no network. See README.md. */
(function () {
  'use strict';
  var NS = 'http://www.w3.org/2000/svg';
  var STAGES = ['collapse', 'search', 'score', 'write'], ROWS = [4, 3, 2, 1], START = [0, 4, 7, 9], TOTAL = 10;
  var GY = 292;                    // ground line of pile and trolley (he stands just behind it)
  var FY = 285;                    // ground line of his feet
  var CW = 36, CH = 39;            // can width, stacking height
  var HOME = 266;                  // where he idles, between trolley and pile
  var HIP = 96.5, UA = 38, FA = 36, PALM = 7, TH = 45, SH = 44.5, ANK = 9;
  var uid = 0;

  // ---------------------------------------------------------------- layout
  var SLOT = [], CRATE = [];
  (function () {
    for (var r = 0; r < 4; r++) for (var i = ROWS[r] - 1; i >= 0; i--)   // far can first, so he never reaches through the pile
      SLOT.push({ x: 338 + 19 * r + 38 * i + 19, y: GY - r * CH, r: r, i: i });
    [165, 130, 95].forEach(function (x) { CRATE.push(V(x, GY - 48)); });
    [182.5, 147.5, 112.5, 77.5].forEach(function (x) { CRATE.push(V(x, GY - 55)); });
    [165, 130, 95].forEach(function (x) { CRATE.push(V(x, GY - 62)); });
  })();

  // ---------------------------------------------------------------- maths
  var abs = Math.abs, sin = Math.sin, cos = Math.cos, max = Math.max, min = Math.min, sqrt = Math.sqrt, exp = Math.exp, floor = Math.floor,
    hypot = Math.hypot, atan2 = Math.atan2, ceil = Math.ceil, round = Math.round, PI = Math.PI;
  function random() { return Math.random(); }
  function V(x, y) { return { x: x, y: y }; }
  function xy(a, b) { return n(a) + ' ' + n(b); }
  function pt(p) { return n(p[0]) + ' ' + n(p[1]); }
  function poly(a) { return 'M' + a.map(pt).join('L'); }
  function clamp(v, a, b) { return v < a ? a : v > b ? b : v; }
  function mix(a, b, t) { return a + (b - a) * t; }
  function ss(a, b, t) { t = clamp((t - a) / (b - a), 0, 1); return t * t * (3 - 2 * t); }  // smoothstep between a and b
  function n(v) { return round(v * 10) / 10; }
  function rnd(a, b) { return a + random() * (b - a); }

  // critically damped follower: smooth from any state, any target, any dt
  function Ch(v) { this.v = v; this.d = 0; }
  Ch.prototype.to = function (t, w, dt) {
    var e = exp(-w * dt), c = this.v - t, k = (this.d + w * c) * dt;
    this.d = (this.d - w * k) * e; this.v = t + (c + k) * e; return this.v;
  };
  // underdamped spring for cloth and hair
  function Sp(f, z) { this.v = 0; this.d = 0; this.k = f * f * 39.5; this.c = 2 * z * f * 6.283; }
  Sp.prototype.step = function (push, lim, dt) {
    for (var i = 0, h = dt / 3; i < 3; i++) { this.d += (-this.k * this.v - this.c * this.d + push) * h; this.v += this.d * h; }
    if (this.v > lim) { this.v = lim; this.d *= .3; } else if (this.v < -lim) { this.v = -lim; this.d *= .3; }
    return this.v;
  };

  // Catmull-Rom through points, continuing an open path
  function curve(p, start) {
    var s = (start || 'M') + xy(p[0][0], p[0][1]), i, a, b, c, d;
    for (i = 0; i < p.length - 1; i++) {
      a = p[i ? i - 1 : 0]; b = p[i]; c = p[i + 1]; d = p[i + 2] || c;
      s += 'C' + xy(b[0] + (c[0] - a[0]) / 6, b[1] + (c[1] - a[1]) / 6) + ' ' +
        xy(c[0] - (d[0] - b[0]) / 6, c[1] - (d[1] - b[1]) / 6) + ' ' + xy(c[0], c[1]);
    }
    return s;
  }
  // tapered limb outline a-b-c with a soft joint
  function limb(a, b, c, ra, rb, rc, ox, oy, side) {
    var p = [], L = [], R = [], i, t, q, k = .34;
    var m = V(mix(b.x, a.x, k), mix(b.y, a.y, k)), o = V(mix(b.x, c.x, k), mix(b.y, c.y, k));
    p.push([a.x, a.y, ra], [mix(a.x, m.x, .6), mix(a.y, m.y, .6), mix(ra, rb, .42)]);
    for (i = 0; i < 5; i++) {
      t = i / 4; q = 1 - t;
      p.push([q * q * m.x + 2 * q * t * b.x + t * t * o.x, q * q * m.y + 2 * q * t * b.y + t * t * o.y, mix(mix(ra, rb, .72), mix(rb, rc, .28), t)]);
    }
    p.push([mix(c.x, o.x, .5), mix(c.y, o.y, .5), mix(rb, rc, .7)], [c.x, c.y, rc]);
    for (i = 0; i < p.length; i++) {
      var u = p[i ? i - 1 : 0], v = p[i + 1] || p[i], dx = v[0] - u[0], dy = v[1] - u[1], l = sqrt(dx * dx + dy * dy) || 1;
      dx /= l; dy /= l;
      L.push([p[i][0] - dy * p[i][2] + (ox || 0), p[i][1] + dx * p[i][2] + (oy || 0)]);
      R.unshift([p[i][0] + dy * p[i][2] + (ox || 0), p[i][1] - dx * p[i][2] + (oy || 0)]);
    }
    var cap = 'A' + xy(ra, ra) + ' 0 0 ', w = side < 0 ? L[0] : R[8], g;
    if (side) { // sleeve: leave the armhole side open so it reads as sewn to the coat, not stuck on
      dx = p[1][0] - a.x; dy = p[1][1] - a.y; l = sqrt(dx * dx + dy * dy) || 1;
      g = xy(a.x + (w[0] - a.x) * -.1 - dx / l * ra, a.y + (w[1] - a.y) * -.1 - dy / l * ra);
    }
    if (side < 0) return 'M' + g + cap + '0 ' + xy(L[0][0], L[0][1]) + curve(L, 'L') + 'A' + xy(rc, rc) + ' 0 0 0 ' + xy(R[0][0], R[0][1]) + curve(R, 'L');
    if (side > 0) return curve(L) + 'A' + xy(rc, rc) + ' 0 0 0 ' + xy(R[0][0], R[0][1]) + curve(R, 'L') + cap + '0 ' + g;
    return curve(L) + 'A' + xy(rc, rc) + ' 0 0 0 ' + xy(R[0][0], R[0][1]) + curve(R, 'L') +
      'A' + xy(ra, ra) + ' 0 0 0 ' + xy(L[0][0], L[0][1]) + 'Z';
  }
  // two-bone IK. The joint offset is scaled by how far the pole lies in the picture plane,
  // which is what a 3D elbow or knee looks like from the front: no flips, no pops.
  function ik(a, b, l1, l2, px, py) {
    var dx = b.x - a.x, dy = b.y - a.y, d = sqrt(dx * dx + dy * dy) || .001, m = (l1 + l2) * .995;
    var e = V(b.x, b.y);
    if (d > m) { e.x = a.x + dx / d * m; e.y = a.y + dy / d * m; dx = e.x - a.x; dy = e.y - a.y; d = m; }
    var D = max(d, abs(l1 - l2) + 6);
    var s = (l1 * l1 - l2 * l2 + D * D) / (2 * D), h = sqrt(max(0, l1 * l1 - s * s));
    var nx = -dy / d, ny = dx / d, f = clamp((nx * px + ny * py) * 1.5, -1, 1);
    return { j: V(a.x + dx / D * s + nx * h * f, a.y + dy / D * s + ny * h * f), e: e };
  }

  // ---------------------------------------------------------------- artwork
  function el(tag, cls, parent) {
    var e = document.createElementNS(NS, tag);
    if (cls) e.setAttribute('class', cls);
    if (parent) parent.appendChild(e);
    return e;
  }
  function group(html, parent) { var g = el('g', '', parent); g.innerHTML = html; return g; }
  function set(e, k, v) { var c = e._c || (e._c = {}); if (c[k] !== v) { c[k] = v; e.setAttribute(k, v); } }
  function move(e, x, y, rot, sx, sy) {
    set(e, 'transform', 'translate(' + xy(x, y) + ')' + (rot ? 'rotate(' + n(rot) + ')' : '') +
      (sx !== undefined ? 'scale(' + round(sx * 1000) / 1000 + ' ' + round(sy * 1000) / 1000 + ')' : ''));
  }
  function D(e, p) { set(e, 'd', p); }
  function show(e, on) { set(e, 'display', on ? 'inline' : 'none'); }

  var MARKS = [
    '<path class="cg-mark" d="M-15-16v10M-11-16v10M-8.5-16v10M-4-16v10M0-16v10M2.5-16v10M7-16v10M11-16v10"/>',
    '<path class="cg-mark" d="M-15-15C-9-15-7-6-1-6S7-15 13-15M-15-6C-9-6-7-15-1-15S7-6 13-6"/><path class="cg-mark-thin" d="M-13-13v5M-3-13v5M1-13v5M11-13v5"/>',
    '<path class="cg-mark" d="M-14-15h15M-14-11h24M-14-7h9M-1-7h12"/>',
    '<path class="cg-mark" d="M-15-15C-9-15-7-6-1-6S7-15 13-15M-15-6C-9-6-7-15-1-15S7-6 13-6"/>'];
  function canHTML(r, id) {
    return '<g><path class="cg-can-line" fill="url(#' + id + 'metal)" d="M-18-37V-3.5A18 3.4 0 0 0 18-3.5V-37Z"/>' +
      '<path class="cg-l' + r + '" d="M-18-30.5A18 3.4 0 0 0 18-30.5V-9A18 3.4 0 0 1-18-9Z"/>' +
      '<g clip-path="url(#' + id + 'clip)"><g transform="translate(0-7)"><g class="cg-spin"><g transform="translate(-52)">' + MARKS[r] + '</g>' + MARKS[r] + '</g></g></g>' +
      '<path fill="url(#' + id + 'round)" d="M-18-37V-3.5A18 3.4 0 0 0 18-3.5V-37Z"/>' +
      '<ellipse class="cg-lid cg-can-line" cy="-37" rx="18" ry="3.4"/><ellipse class="cg-lid-in" cy="-36.8" rx="14.5" ry="2.3"/></g>';
  }
  var HAND = '<path class="cg-skin" d="M-7-4.6C-3-5.2 0-6 4-5.6C9-5.2 13.5-4 14-1.5C14.4 1 13 4 9 5C4 6-3 5.4-7 4.6Z"/>' +
    '<path class="cg-skin" d="M-1-4C1-8.5 5-10.5 7.2-9.3C9-8 6.5-5.5 4.5-3Z"/>' +
    '<path class="cg-skin-line" d="M6.5-2.2L12.8-1.7M6.3 1L12.6 1.5" opacity=".75"/>';
  var TIPS = '<path class="cg-skin" d="M-7.5-3.5h14a1.9 1.9 0 0 1 1.8 2L8 3a1.9 1.9 0 0 1-3.7.5A1.9 1.9 0 0 1 .6 4 1.9 1.9 0 0 1-3.2 3.5 1.9 1.9 0 0 1-7 2Z"/>' +
    '<path class="cg-skin-line" d="M4.2-1V2.5M.5-1V3M-3.2-1V2.5" stroke-width=".8"/>';

  function build(root, id) {
    var svg = el('svg', 'cg-svg'), v = { svg: svg, cans: [] }, i;
    svg.setAttribute('viewBox', '24 26 512 292.5');
    svg.setAttribute('role', 'img');
    svg.setAttribute('aria-label', 'Progress illustration: a scientist in a lab coat stacks ten cans into a pyramid, one row per analysis stage');
    svg.setAttribute('focusable', 'false');
    function grad(name, stops, attrs) {
      return '<linearGradient id="' + id + name + '" ' + (attrs || '') + '>' + stops.map(function (s) {
        return '<stop offset="' + s[0] + '" style="stop-color:' + s[1] + ';stop-opacity:' + (s[2] === undefined ? 1 : s[2]) + '"/>';
      }).join('') + '</linearGradient>';
    }
    var defs = el('defs', '', svg);
    defs.innerHTML =
      grad('metal', [[0, 'var(--_metal-2)'], [.3, 'var(--_metal)'], [.65, 'var(--_metal)'], [1, 'var(--_metal-2)']]) +
      grad('round', [[0, '#14244c', .22], [.18, '#14244c', .02], [.32, '#fff', .28], [.46, '#fff', 0], [.75, '#14244c', .03], [1, '#14244c', .26]]) +
      grad('panelL', [[0, 'var(--_coat-shade)'], [.28, 'var(--_coat)'], [.8, 'var(--_coat)'], [1, 'var(--_coat-mid)']]) +
      grad('panelR', [[0, 'var(--_coat)'], [.45, 'var(--_coat-mid)'], [1, 'var(--_coat-shade)']]) +
      grad('under', [[0, '#14244c', .16], [1, '#14244c', 0]], 'x1="0" y1="0" x2="0" y2="1"') +
      grad('crate', [[0, '#fff', .18], [1, '#0b1f55', .18]], 'x1="0" y1="0" x2="0" y2="1"') +
      '<clipPath id="' + id + 'clip"><path d="M-17.4-30.5A18 3.4 0 0 0 17.4-30.5V-9A18 3.4 0 0 1-17.4-9Z"/></clipPath>';

    // reference shelf, ground, shadows
    group('<path class="cg-ground" d="M34 293.5H526"/>' +
      '<path class="cg-wood" d="M70 81h126a2.5 2.5 0 0 1 0 6H70a2.5 2.5 0 0 1 0-6Z"/><path class="cg-metal-line" d="M88 88v7M178 88v7"/>' +
      [[78, 34, 0], [92, 30, 1], [106, 36, 2], [124, 31, 1], [138, 35, 0], [152, 29, 3], [170, 33, 2]].map(function (b) {
        return '<rect class="cg-l' + b[2] + '" x="' + b[0] + '" y="' + (81 - b[1]) + '" width="12.5" height="' + b[1] + '" rx="2" opacity=".72"/>' +
          '<rect x="' + (b[0] + 3) + '" y="' + (87 - b[1]) + '" width="6.5" height="11" rx="1.2" fill="#fff" opacity=".85"/>' +
          '<path class="cg-mark" stroke-width="1.5" d="M' + (b[0] + 3.5) + ' 75h5.5"/>';
      }).join('') + '<ellipse class="cg-shadow" cx="130" cy="295" rx="88" ry="4"/>', svg);
    v.pileShadow = el('ellipse', 'cg-shadow', svg); set(v.pileShadow, 'cy', 295); set(v.pileShadow, 'ry', 4);
    v.manShadow = el('ellipse', 'cg-shadow', svg); set(v.manShadow, 'cy', 289); set(v.manShadow, 'ry', 3.6);

    // ---- the scientist, body layer (behind trolley and pile)
    var man = el('g', '', svg);
    v.lining = el('path', 'cg-lining', man);
    v.legs = [0, 1].map(function () {
      var g = el('g', '', man), foot = group('<path class="cg-shoe"/><path class="cg-sole"/>', g);
      return { foot: foot, shoe: foot.childNodes[0], sole: foot.childNodes[1], leg: el('path', 'cg-leg', g), g: g };
    });
    v.back = el('g', '', man);
    v.pelvis = el('path', 'cg-leg', man);
    v.shirt = el('path', 'cg-shirt', man);
    v.shirtTint = el('path', 'cg-shirt-tint', man);
    v.placket = el('path', 'cg-shirt-line', man);
    v.belt = el('path', 'cg-belt', man);
    v.neck = el('path', 'cg-skin-2', man);
    v.shirtCollar = el('path', 'cg-shirt-collar', man);
    v.panels = [0, 1].map(function (k) {
      var g = el('g', '', man), p = {};
      p.shape = el('path', 'cg-coat', g); p.shape.setAttribute('fill', 'url(#' + id + (k ? 'panelR' : 'panelL') + ')');
      p.fold = el('path', 'cg-fold', g); p.pocket = el('path', 'cg-coat', g); p.pocket.setAttribute('fill', 'var(--_coat)');
      p.flap = el('path', 'cg-seam', g);
      return p;
    });
    v.buttons = [0, 1, 2].map(function () { var b = el('ellipse', 'cg-button', man); set(b, 'ry', 1.9); return b; });
    v.pen = el('path', 'cg-pen', man);
    v.breast = el('path', 'cg-coat', man); v.breast.setAttribute('fill', 'var(--_coat)');
    v.lapelU = [0, 1].map(function () { return el('path', 'cg-lapel-shadow', man); });
    v.lapels = [0, 1].map(function () { var l = el('path', 'cg-coat', man); l.setAttribute('fill', 'var(--_coat)'); return l; });

    // ---- head
    var h = v.head = el('g', '', man);
    v.hairBack = el('path', 'cg-hair', h);
    v.earB = [0, 1].map(function () { return group('<ellipse class="cg-skin-2" rx="3.4" ry="4.8"/>', h); });
    v.face = group('<path class="cg-skin" d="M-15.5-8C-15.5-20 15.5-20 15.5-8C15.7 1 14.5 8 10.5 13C7.5 16.7 4 18.5 0 18.5S-7.5 16.7-10.5 13C-14.5 8-15.7 1-15.5-8Z"/>', h);
    v.earF = [0, 1].map(function () { return group('<ellipse class="cg-skin" rx="3.6" ry="5"/><path class="cg-skin-line" d="M-1-2.2C1.5-2.5 1.5 1.5-.5 2"/>', h); });
    v.temple = el('path', 'cg-temple', h);
    v.nose = el('path', 'cg-skin-line', h);
    v.mouth = el('path', 'cg-mouth', h);
    v.eyes = [0, 1].map(function () { return group('<ellipse class="cg-eye" rx="2.1" ry="2.9"/><circle r=".75" cx=".7" cy="-1" fill="#fff"/>', h); });
    v.lens = el('path', 'cg-lens', h);
    v.glint = el('path', 'cg-glint', h);
    v.brows = [0, 1].map(function () { return el('path', 'cg-brow', h); });
    v.hairFront = el('path', 'cg-hair', h);
    v.hairLine = el('path', 'cg-hair-line', h);

    // ---- trolley and crate
    group('<path class="cg-metal-line" d="M62 252V284M198 252V284"/><path class="cg-wood-2" d="M60 270h140v5H60Z"/>' +
      '<circle class="cg-wheel" cx="62" cy="288" r="5"/><circle class="cg-wheel" cx="198" cy="288" r="5"/>' +
      '<rect class="cg-wood" x="48" y="245" width="164" height="8" rx="4"/>', svg);
    group('<path class="cg-crate-back" d="M58 218H202V244H58Z"/>', svg);
    v.crate = el('g', '', svg);
    v.pile = el('g', '', svg);
    v.frontA = el('g', '', svg);
    v.held = el('g', '', svg);
    v.tips = [0, 1].map(function () { return group(TIPS, svg); });
    v.frontB = el('g', '', svg);
    group('<rect class="cg-crate" x="54" y="220" width="152" height="26" rx="5"/><rect x="54" y="220" width="152" height="26" rx="5" fill="url(#' + id + 'crate)"/>' +
      '<path class="cg-crate-line" d="M112 231H148"/>', svg);
    v.fly = el('g', '', svg);

    // ---- arms (re-parented between back, frontA and frontB as he turns)
    v.arms = [0, 1].map(function () {
      var g = el('g', '', v.frontA), a = { g: g, layer: v.frontA };
      a.base = el('path', 'cg-sleeve-base', g);
      a.prop = el('g', '', g);
      a.hand = group(HAND, g);
      a.top = el('path', 'cg-sleeve-top', g);
      a.fold = el('path', 'cg-fold', g);
      a.cuff = el('path', 'cg-coat', g); a.cuff.setAttribute('fill', 'var(--_coat-mid)');
      g.insertBefore(a.hand, a.base); g.insertBefore(a.prop, a.hand);
      return a;
    });
    v.mag = group('<circle class="cg-ring" r="11.5" cx="0" cy="-25"/><path class="cg-glint" d="M-7-28A8 8 0 0 1-2-32.5"/><path class="cg-handle" d="M0-11V6"/>', v.arms[1].prop);
    v.clip = group('<rect class="cg-board" x="-17" y="-23" width="34" height="44" rx="3.5"/><rect class="cg-paper" x="-14" y="-18" width="28" height="36" rx="1.5"/>' +
      '<rect x="-6" y="-25.5" width="12" height="6" rx="2" fill="var(--_metal-line)"/><path class="cg-scrib"/>', v.arms[0].prop);
    v.scrib = v.clip.lastChild;
    v.stylus = group('<path class="cg-pen" d="M5-7L-3 5"/><path class="cg-pen-tip" d="M-3 5L-5.5 8.8"/>', v.arms[1].prop);

    for (i = 0; i < TOTAL; i++) {
      var c = group(canHTML(SLOT[i].r, id), v.crate);
      c._spin = c.querySelector('.cg-spin'); v.cans.push(c);
    }
    root.appendChild(svg);
    return v;
  }

  // ---------------------------------------------------------------- idle behaviour
  // A beat is { d: seconds, f: function (t, P, S) }. It only writes pose targets into P; followers smooth
  // everything, so any beat can be cut short at any time without a seam.
  function canPose(P, S, x, y) { P.can = V(S.b.x + x, y); }
  function atCan(P, S) { var c = S.hand[0].can; if (c) P.look = V(c.x, c.y - 20); }
  function shelfLook(P, x) { P.look = V(x, 66); }

  var REST = [
    { d: 4.2, f: function (t, P) { P.yaw = .12; P.x += 3 * ss(0, .8, t); P.look = V(420, 190); } },
    { d: 3.6, f: function (t, P) { P.yaw = -.08; P.x -= 3; P.roll = -1.5; } },
    { d: 4.4, f: function (t, P, S) { P.yaw = .1; pocketHand(P, S, 0); P.look = V(400, 215); } }
  ];
  function pocketHand(P, S, k) { P.h[k] = V(S.b.x + (k ? 23 : -23), S.hp.y + 7); P.pocket[k] = 1; }

  var BEATS = {
    collapse: [
      { // lift the next can out of the crate, read it, put it back
        d: 5, can: 1, f: function (t, P, S) {
          P.x = 238; P.yaw = -.3;
          if (t < 3.1) {
            canPose(P, S, -23, 176 - 5 * sin(t * 1.6)); P.can.r = -5 + 7 * ss(.4, 1.2, t) - 5 * ss(1.8, 2.5, t);
            P.spin = 26 * ss(.4, 1.3, t) + 30 * ss(1.7, 2.7, t); atCan(P, S); P.roll = -3 * ss(.5, 1, t) + 5 * ss(1.8, 2.5, t);
            P.h[1] = V(S.b.x + 6, 172);
          } else S.putBack(P, t - 3.1);
        }
      },
      { // count along the crate with a fingertip
        d: 4, f: function (t, P, S) {
          var k = clamp(floor((t - .5) / .52), 0, 5), q = clamp((t - .5) / .52 - k, 0, 1), x = 178 - 15 * k;
          P.x = 236; P.yaw = -.42; P.lean = -4; P.w = 14;
          if (t < 3.7) { P.h[0] = V(x, 186 + 5 * sin(q * PI)); P.look = V(x - 6, 214); P.nod = 3 * sin(q * PI); }
          pocketHand(P, S, 1);
        }
      },
      { // square the front cans up with both hands
        d: 3.4, f: function (t, P, S) {
          var s = 4 * max(0, sin(clamp((t - .8) / 1.5, 0, 1) * PI * 3));
          P.x = 214; P.yaw = -.34; P.lean = -5; P.crouch = 7; P.look = V(150, 215);
          if (t < 2.7) { P.h[0] = V(150 + s, 200); P.h[1] = V(196 - s, 203); S.nudge = s / 4; }
        }
      },
      { d: 3, f: function (t, P, S) { P.x = 250; P.yaw = .3 * ss(.1, .7, t); P.look = V(420, 235); pocketHand(P, S, 0); P.nod = 3 * ss(1.4, 1.7, t) * (1 - ss(1.7, 2.1, t)); } }
    ],
    search: [
      { // read the label through the magnifier, turning the can
        d: 7, f: function (t, P, S) {
          var s = ss(.3, 1.6, t) + ss(2.6, 4, t) + ss(5, 6.3, t); inspect(P, S, sin(t * .9) * 5, sin(t * 1.25) * 3);
          P.spin = 24 * s; P.roll = -4 + 3 * ss(2.4, 3.2, t);
        }
      },
      { // look along the shelf, label by label, then back at the can
        d: 6.2, f: function (t, P, S) {
          inspect(P, S, 0, 0);
          if (t > .3 && t < 4.7) {
            var k = floor((t - .3) / .88); shelfLook(P, 178 - 24 * k); P.yaw = -.42; P.roll = 3;
            P.h[1] = V(S.b.x + 21, 183); canPose(P, S, -25, 184);
          }
        }
      },
      { // hold the can up towards the shelf and compare
        d: 6.4, f: function (t, P, S) {
          inspect(P, S, 0, 0);
          if (t > .3 && t < 5) {
            P.x -= 10; canPose(P, S, -45, 146 + 1.5 * sin(t * 1.4)); P.can.r = -4; P.yaw = -.42; P.h[1] = V(S.b.x + 17, 176);
            var k = floor(t / 1.15) % 2; if (k) shelfLook(P, 150 - t * 6); else atCan(P, S);
            P.spin = 12 * ss(1.3, 2.2, t) - 12 * ss(3.4, 4.3, t);
          }
        }
      },
      { // shift weight, glance at the pile, stretch the neck
        d: 5.6, f: function (t, P, S) {
          inspect(P, S, 0, 0); P.x += 7 * ss(.1, .9, t); P.yaw = -.12; P.h[1] = V(S.b.x + 20, 180); canPose(P, S, -21, 182);
          P.look = t < 2.6 ? V(410, 225) : V(300, 120); P.yaw = .16 - .28 * ss(2.5, 3.2, t); P.roll = 3 * ss(.3, 1, t) - 5 * ss(2.8, 3.8, t);
        }
      },
      { // a quiet one: tilt the can, lean in, lean back
        d: 5.8, f: function (t, P, S) {
          inspect(P, S, 3 * sin(t * 1.1), 0); var q = ss(.6, 1.6, t) * (1 - ss(3.6, 4.6, t));
          P.lean = -5 * q; P.nod = 4 * q; P.can.r = 12 * q; P.x -= 4 * q; P.spin = -18 * q;
        }
      }
    ],
    score: [
      { // weigh two cans against each other
        d: 6, can: 2, f: function (t, P, S) {
          var q = sin(clamp((t - .4) / 4.4, 0, 1) * PI * 4) * 9 * (1 - ss(3.6, 4.8, t));
          P.yaw = -.05; canPose(P, S, -29, 178 + q); P.can2 = V(S.b.x + 29, 178 - q);
          P.look = V(S.b.x + (sin((t + .1) * 1.43 ) > 0 ? -34 : 34), 158); P.roll = -q * .35; P.hipx = -q * .25;
        }
      },
      { // think it over
        d: 5, f: function (t, P, S) {
          P.yaw = .08; P.h[1] = V(S.headX + 7, S.headY + 24); P.h[0] = V(S.b.x + 7, 184);
          P.look = t < 1.8 ? V(205, 60) : t < 3.4 ? V(345, 66) : V(420, 200); P.roll = 4 - 6 * ss(1.6, 2.4, t); P.x += 3 * ss(1.5, 2.6, t);
        }
      },
      { // hold one can out against the pile
        d: 5.4, can: 1, f: function (t, P, S) {
          P.x = 268; P.yaw = .3; canPose(P, S, 14 + 13 * ss(.3, 1.1, t), 172); P.can.r = 3;
          P.look = (t % 2.4) < 1.2 ? V(420, 215) : V(S.b.x + 30, 160); P.spin = 26 * ss(1, 1.9, t) + 26 * ss(3, 4, t); P.roll = 3 * ss(1, 1.8, t);
        }
      },
      { // tap the nearest can of the pile and listen
        d: 4.6, f: function (t, P, S) {
          var e = S.edge(), hit = 0; P.x = e.x - 72; P.yaw = .42; P.lean = 5; P.look = V(e.x, e.y - 40);
          [1.1, 1.5].forEach(function (a) { hit = max(hit, ss(a - .16, a, t) * (1 - ss(a, a + .16, t))); });
          if (t > .3 && t < 2.3) { P.h[1] = V(e.x - 9, e.y - 53 + 9 * hit); P.w = 18; }
          S.once(1.1, t, function () { S.tap(e, 1); }); S.once(1.5, t, function () { S.tap(e, .7); }); P.roll = 7 * ss(1.7, 2.2, t) * (1 - ss(3.6, 4.2, t)); pocketHand(P, S, 0);
        }
      }
    ],
    write: [
      { d: 5.4, f: function (t, P, S) { writing(P, S, t, (t % 2.7) < 2.3); } },
      { d: 5, f: function (t, P, S) { var up = t > .5 && t < 3.2; writing(P, S, t, !up); if (up) { P.look = V(400 + 40 * sin(t * 1.7), 215 - 22 * t); P.yaw = .3; P.h[1] = V(S.b.x + 31, 170 - 3 * abs(sin(t * 5))); } } },
      { d: 4.6, f: function (t, P, S) { var up = t > .4 && t < 2.8; writing(P, S, t, !up); if (up) { P.h[1] = V(S.headX + 10, S.headY + 25); P.look = V(232, 66); P.roll = 4; } } }
    ]
  };
  function inspect(P, S, mx, my) {
    P.x = HOME - 2; P.yaw = -.22; canPose(P, S, -17, 172); P.h[1] = V(P.can.x + 9 + mx, P.can.y + 5 + my); atCan(P, S); P.nod = 2;
  }
  function writing(P, S, t, on) {
    var q = t * 2.1 % 1, line = floor(t * 2.1) % 4;
    P.yaw = .16; P.h[0] = V(S.b.x - 7, 188); P.look = V(S.b.x + 5, 185); P.nod = 3; P.scrib = 1;
    P.h[1] = on ? V(S.b.x + 8 + 13 * q, 171 + line * 2.2 + 1.6 * sin(t * 34)) : V(S.b.x + 22, 172); if (on) P.w = 22;
  }

  // what he carries between placements, per stage
  var KIT = { collapse: { prop: null }, search: { prop: 'mag', hold: 1 }, score: { prop: null }, write: { prop: 'clip' } };

  // ---------------------------------------------------------------- instance
  function Loader(element, options) {
    var self = this, id = 'cg' + (++uid) + '-';
    this.root = document.createElement('div'); this.root.className = 'cg-root';
    element.appendChild(this.root);
    this.v = build(this.root, id);
    this.forced = options && typeof options.reducedMotion === 'boolean' ? options.reducedMotion : null;
    this.mq = window.matchMedia ? window.matchMedia('(prefers-reduced-motion: reduce)') : null;
    this.tick = function (now) { self.frame(now); };
    this.onHide = function () { if (document.hidden) { self.stop(); if (self.done) self.skip(); } else self.wake(); };
    this.onMq = function () { self.reduced = self.isReduced(); if (self.reduced) self.still(); else self.wake(); };
    document.addEventListener('visibilitychange', this.onHide);
    if (this.mq) { if (this.mq.addEventListener) this.mq.addEventListener('change', this.onMq); else if (this.mq.addListener) this.mq.addListener(this.onMq); }
    this.reduced = this.isReduced();
    this.init();
  }
  var L = Loader.prototype;
  L.isReduced = function () { return this.forced !== null ? this.forced : !!(this.mq && this.mq.matches); };

  L.init = function () {
    var v = this.v, i, self = this;
    this.time = 0; this.stage = -1; this.due = 0; this.next = 0; this.done = null; this.doneT = 0;
    this.act = null; this.beat = null; this.beatT = 0; this.bag = []; this.last = null; this.nudge = 0;
    this.prop = null; this.propV = 0; this.fired = {}; this.blinkAt = 1.4; this.blink = 0; this.spinBase = 0;
    this.cans = v.cans.map(function (e, k) {
      var c = { e: e, k: k, x: CRATE[k].x, y: CRATE[k].y, r: 0, rx: 0, sq: 0, sqd: 0, wob: 0, spin: k * 17 % 52, at: 'crate' };
      return c;
    });
    CRATE.map(function (p, k) { return k; }).sort(function (a, b) { return CRATE[a].y - CRATE[b].y; }).forEach(function (k) { v.crate.appendChild(v.cans[k]); });
    this.b = { x: HOME, vx: 0 };
    this.c = {}; var s = { x: HOME, yaw: .1, hyaw: .1, lean: 0, crouch: 0, nod: 0, roll: 0, gx: 0, gy: 0, tip: 0, hipx: 0, sag: 0 };
    for (i in s) this.c[i] = new Ch(s[i]);
    this.hand = [0, 1].map(function (k) { return { x: new Ch(k ? 25 : -25), y: new Ch(222), wx: 0, wy: 0, can: null, ox: 0, oy: 0, rot: new Ch(0), grip: 0 }; });
    this.feet = [0, 1].map(function (k) { return { x: HOME + (k ? 10 : -10), y: 0, yaw: k ? .3 : -.3, t: 1, sx: 0, d: .2, rot: 0 }; });
    this.tail = [new Sp(1.7, .3), new Sp(1.95, .3)]; this.tuft = new Sp(2.6, .28); this.pvx = 0; this.breath = 0;
    this.headX = HOME; this.headY = 102;
    clearTimeout(this.timer); this.timer = 0;
    this.hipY = undefined; this.run = false; this.runD = 1; this.pose();
    for (i = 0; i < 20; i++) self.update(.03);
    this.render();
    if (this.reduced) this.still(); else this.wake();
  };

  // ---- public contract
  L.setStage = function (name) {
    var s = STAGES.indexOf(name);
    if (s < 0 || this.dead || this.done || s <= this.stage) return;
    this.stage = s; this.due = max(this.due, START[s]); this.newBeat(); this.nudged();
  };
  L.progress = function (name, f) {
    var s = STAGES.indexOf(name); f = +f;
    if (s < 0 || this.dead || this.done || f !== f) return;
    if (s > this.stage) this.setStage(name);
    this.due = max(this.due, START[s] + floor(clamp(f, 0, 1) * ROWS[s] + 1e-6)); this.nudged();
  };
  L.end = function (kind) {
    var self = this;
    if (this.dead) return Promise.resolve();
    if (this.done && (this.done.kind === kind || this.done.settled)) return this.done.promise;
    var d = { kind: kind, settled: false, prev: this.done }; this.doneT = 0; this.beat = null;
    d.promise = new Promise(function (ok) { d.ok = ok; });
    this.done = d;
    if (kind === 'finish') this.due = TOTAL; else { this.due = this.next; this.startFail(); }
    clearTimeout(this.timer);
    if (this.reduced) { this.still(); this.timer = setTimeout(function () { self.settle(); }, 180); }
    else if (document.hidden) this.skip();
    else { this.timer = setTimeout(function () { self.skip(); }, 3200); this.wake(); }   // safety net if the window stops painting
    return d.promise;
  };
  L.finish = function () { return this.end('finish'); };
  L.fail = function () { return this.end('fail'); };
  L.settle = function () {
    var d = this.done; clearTimeout(this.timer); this.timer = 0;
    while (d) { if (!d.settled) { d.settled = true; d.ok(); } d = d.prev; }
  };
  L.reset = function () { if (this.dead) return; this.settle(); this.stop(); this.init(); };
  L.destroy = function () {
    if (this.dead) return;
    this.stop(); this.settle(); this.dead = true;
    document.removeEventListener('visibilitychange', this.onHide);
    if (this.mq) { if (this.mq.removeEventListener) this.mq.removeEventListener('change', this.onMq); else if (this.mq.removeListener) this.mq.removeListener(this.onMq); }
    if (this.root.parentNode) this.root.parentNode.removeChild(this.root);
  };

  // ---- clock
  L.wake = function () { if (!this.raf && !this.dead && !this.reduced && !document.hidden) { this.lastT = 0; this.raf = requestAnimationFrame(this.tick); } };
  L.stop = function () { if (this.raf) cancelAnimationFrame(this.raf); this.raf = 0; };
  L.frame = function (now) {
    this.raf = requestAnimationFrame(this.tick);
    var dt = this.lastT ? min((now - this.lastT) / 1000, .1) : 1 / 60; this.lastT = now;
    if (dt <= 0) return;
    for (var k = ceil(dt / .02), i = 0; i < k; i++) this.update(dt / k);
    this.render();
  };
  L.nudged = function () { if (this.reduced) this.still(); };
  // Jump to a settled still: used for reduced motion, and when nobody can see the window.
  L.still = function () {
    this.stop(); this.jump(); this.render();
  };
  L.jump = function () {
    var self = this, i;
    this.act = null;
    this.hand.forEach(function (h) { h.can = null; });
    this.cans.forEach(function (c) {
      if (c.at === 'fallen') return;
      var p = c.k < self.due ? SLOT[c.k] : CRATE[c.k];
      c.x = p.x; c.y = p.y; c.r = c.wob = c.sq = c.sqd = 0; self.putAt(c, c.k < self.due ? 'pile' : 'crate');
    });
    this.next = max(this.next, this.due); this.beat = null; this.bag = []; this.quiet = true;
    for (i = 0; i < 110; i++) this.update(.03);
    this.quiet = false; this.blink = 0;
  };
  L.skip = function () { this.jump(); this.render(); this.settle(); };

  // ---- can bookkeeping
  L.putAt = function (c, where) {
    if (c.at === where) return;
    c.at = where; var p = where === 'crate' ? this.v.crate : where === 'held' ? this.v.held : where === 'fly' ? this.v.fly : this.v.pile, q;
    if (where === 'crate') {
      for (q = p.firstChild; q; q = q.nextSibling) { var o = this.cans[this.v.cans.indexOf(q)]; if (o !== c && CRATE[o.k].y > CRATE[c.k].y) break; }
      p.insertBefore(c.e, q);
    } else p.appendChild(c.e);
  };
  L.fly = function (c, to, dest, dur, lift, delay) {
    c.f = { x0: c.x, y0: c.y, r0: c.r, x1: to.x, y1: to.y, t: -(delay || 0), d: dur, h: lift, to: dest };
    this.hand.forEach(function (h) { if (h.can === c) h.can = null; });
    this.putAt(c, 'fly'); if (dest === 'crate') this.v.held.appendChild(c.e);   // goes back behind the crate wall
  };
  L.land = function (c, hard) { c.x = SLOT[c.k].x; c.y = SLOT[c.k].y; c.r = 0; this.putAt(c, 'pile'); c.sqd = -(hard || 2.6); this.jolt(c, .35); };
  L.jolt = function (c, a) { // the cans it sits on feel it slightly
    var s = SLOT[c.k];
    this.cans.forEach(function (o) { if (o.at === 'pile' && SLOT[o.k].r === s.r - 1 && abs(SLOT[o.k].x - s.x) < 25) o.sqd -= a; });
  };
  L.tap = function (c, a) { if (c) c.wob = a; };
  L.edge = function () { // near can of the highest row, for the tap beat
    var best = null; this.cans.forEach(function (c) { if (c.at === 'pile' && (!best || SLOT[c.k].r > SLOT[best.k].r || (SLOT[c.k].r === SLOT[best.k].r && c.x < best.x))) best = c; });
    return best || V(357, GY);
  };
  L.once = function (at, t, fn) { if (t >= at && !this.fired[at]) { this.fired[at] = 1; fn(); } };
  L.take = function (k, c) {
    var h = this.hand[k]; h.can = c; h.ox = h.wx - c.x; h.oy = h.wy - c.y; h.gx = h.ox; h.gy = h.oy; h.grip = 0; this.putAt(c, 'held');
  };
  L.putBack = function (P, t) {
    var c = this.hand[0].can, k = c || this.cans[this.next]; if (!k) return;
    var p = CRATE[k.k]; P.look = V(p.x, p.y - 24); P.spin = 0; P.yaw = -.42; P.lean = -4; P.x = max(HOME - 58, p.x + 64); P.w = 11;
    if (c) { P.can = V(p.x, p.y - 26 * (1 - ss(.45, .85, t))); if (t > .95) this.fly(c, p, 'crate', .1, 0); }
  };
  L.dropAll = function (keep) { var self = this; this.hand.forEach(function (h) { if (h.can && h.can !== keep) self.fly(h.can, CRATE[h.can.k], 'crate', .3, 16); }); };

  // ---- choosing what to do
  L.newBeat = function () { this.beat = null; this.bag = []; };
  L.pick = function () {
    var set_ = this.stage < 0 || this.done ? REST : BEATS[STAGES[this.stage]], left = TOTAL - this.next;
    if (!this.bag.length || this.bagOf !== set_) {
      this.bagOf = set_; this.bag = set_.slice();
      if (!this.quiet) for (var i = this.bag.length - 1; i > 0; i--) { var j = floor(random() * (i + 1)), t = this.bag[i]; this.bag[i] = this.bag[j]; this.bag[j] = t; }
      if (this.bag.length > 1 && this.bag[0] === this.last) this.bag.push(this.bag.shift());
    }
    var b = this.bag.shift();
    if (b.can && b.can > left) b = set_[1];
    this.beat = b; this.last = b; this.beatT = 0; this.fired = {}; this.spinBase += this.spinNow || 0; this.spinNow = 0;
  };
  L.queue = function () { return this.due - this.next; };
  L.start = function () {
    var q = this.queue(), self = this, c = this.cans[this.next], s = SLOT[this.next];
    if (q >= 3 || this.run) {
      this.run = true;
      var G = [], r = s.r; for (var k = this.next; k < this.due && SLOT[k].r === r; k++) G.push(this.cans[k]);
      this.dropAll(); G.forEach(function (o) { if (o.at === 'fly') { o.x = CRATE[o.k].x; o.y = CRATE[o.k].y; self.putAt(o, 'crate'); } });
      this.act = { toss: 1, G: G, t: 0, hx: [this.hand[0].wx, this.hand[1].wx], hy: [this.hand[0].wy, this.hand[1].wy], from: G.map(function (o) { return V(o.x, o.y); }) };
    } else {
      this.dropAll(c);
      var held = this.hand[0].can === c || this.hand[1].can === c; this.hand.forEach(function (h) { if (h.can === c) h.can = null; });
      if (!held && c.at === 'fly') { c.x = CRATE[c.k].x; c.y = CRATE[c.k].y; self.putAt(c, 'crate'); }
      this.act = { c: c, s: s, t: held ? .27 : 0, held: held, x0: this.c.x.v, fx: c.x, fy: c.y, hx: [this.hand[0].wx, this.hand[1].wx], hy: [this.hand[0].wy, this.hand[1].wy] };
      if (held) this.putAt(c, 'held');
    }
    this.beat = null;
  };
  L.startFail = function () {
    var self = this, last = this.cans[this.next - 1];
    if (this.act) { var a = this.act; this.act = null; if (a.c && !a.placed) { if (a.c.at === 'held') this.fly(a.c, CRATE[a.c.k], 'crate', .42, 14); } if (a.G) a.G.forEach(function (c) { if (c.at === 'held') self.fly(c, CRATE[c.k], 'crate', .4, 14); }); }
    this.dropAll(); this.failCan = last && last.at !== 'crate' ? last : null; this.failT = 0;
  };

  // ---- one simulation step
  L.update = function (dt) {
    this.time += dt; if (this.done) this.doneT += dt;
    var S = this, C = this.c, b = this.b, H = this.hand, i, k, o;
    var P = this.P = { x: HOME, yaw: .05, lean: 0, crouch: 0, nod: 0, roll: 0, hipx: 0, tip: 0, sag: 0, look: null, h: [null, null], can: null, can2: null, spin: 0, w: 9, bw: 7, pocket: [0, 0], prop: null };
    this.nudge = 0; if (this.queue() <= 0 && !this.act) { this.run = false; this.runD = 1; }

    if (!this.act && this.queue() > 0) this.start();
    var A = this.act, fast = 1;
    if (A) A.toss ? this.tossPlan(A, P, dt) : this.carryPlan(A, P, dt);
    else if (this.done && this.done.kind === 'fail') this.failPlan(P, dt);
    else this.idle(P, dt);
    if (A) fast = 3;

    // body
    var ox = b.x; b.x = P.xNow !== undefined ? (C.x.v = P.xNow) : C.x.to(P.x, P.bw, dt); if (P.xNow !== undefined) C.x.d = (b.x - ox) / dt;
    var vx = (b.x - ox) / dt, ax = clamp((vx - this.pvx) / dt, -5000, 5000); this.pvx = vx; b.vx = mix(b.vx, vx, 1 - exp(-30 * dt));
    var yaw = C.yaw.to(P.yaw, 7 * fast, dt); C.lean.to(P.lean, 7 * fast, dt); C.hipx.to(P.hipx, 6, dt); C.tip.to(P.tip, 9 * fast, dt); C.sag.to(P.sag, 5, dt);
    if (A) this.canMove(A, P);

    // look: eyes first, head after, torso last
    var lk = P.look || V(b.x + 60 * yaw + 6, 118), dx = lk.x - this.headX, dy = lk.y - this.headY, dl = sqrt(dx * dx + dy * dy) || 1;
    var wantY = clamp(dx / 85, -1, 1), wantP = clamp(dy / 85, -1, 1);
    C.hyaw.to(clamp(wantY * .72 + yaw * .25, -.86, .86), 8 + 5 * (fast - 1), dt); C.nod.to(clamp(wantP * 9, -7, 9) + P.nod, 8 + 4 * (fast - 1), dt); C.roll.to(P.roll + C.lean.v * .3, 6, dt);
    var g0 = C.gx.v; C.gx.to(clamp(dx / 45, -1, 1) * min(1, dl / 25), 34, dt); C.gy.to(clamp(dy / 45, -1, 1), 34, dt);
    if (abs(C.gx.v - g0) > .09 && this.blink <= 0 && this.time > this.blinkAt - 1.8) this.blinkAt = this.time;
    if (this.time >= this.blinkAt && !this.quiet) { this.blink = .15; this.blinkAt = this.time + (random() < .14 ? .28 : rnd(2, 5.6)); }
    this.blink = max(0, this.blink - dt);

    // bend for low targets, computed from where the hands have to be
    var low = 0; for (k = 0; k < 2; k++) if (P.h[k] && !P.pocket[k]) low = max(low, P.h[k].y - (FY - HIP - 48 + 58));
    if (P.need) low = max(low, P.need);
    C.crouch.to(clamp(low, 0, 46) + P.crouch, 7 * fast, dt);
    this.breath += dt * (this.done && this.done.kind === 'fail' ? 1.5 : 1.7);
    this.tail[0].step(-ax * .55 - vx * .9, 13, dt); this.tail[1].step(-ax * .5 - vx * .8, 13, dt); this.tuft.step(-ax * .35 - C.nod.d * 3, 6, dt);
    this.walk(dt, yaw); this.pose();

    // hands
    for (k = 0; k < 2; k++) {
      var h = H[k], sg = k ? 1 : -1, sh = this.sh[k], t = P.h[k], other = this.feet[1 - k];
      if (h.can && P[k ? 'can2' : 'can']) {
        var q = P[k ? 'can2' : 'can']; h.grip = min(1, h.grip + dt * 2.6); var gs = h.grip * h.grip * (3 - 2 * h.grip);
        h.gx = mix(h.ox, sg * 8, gs); h.gy = mix(h.oy, -13, gs); t = V(q.x + h.gx, q.y + h.gy);
      }
      if (!t) { // hang relaxed, swing with the opposite foot
        var sw = clamp((other.x - b.x) * .45, -20, 20) * clamp(abs(b.vx) / 120, 0, 1);
        t = V(sh.x + sg * 7 * cos(yaw) - 3 * yaw + sw, sh.y + 78.5 - abs(sw) * .25);
      }
      if (P.hNow && P.hNow[k]) { h.x.v = P.hNow[k].x - b.x; h.x.d = 0; h.y.v = P.hNow[k].y; h.y.d = 0; }
      else { h.x.to(t.x - b.x, P.w * (A ? 1.7 : 1), dt); h.y.to(t.y, P.w * (A ? 1.7 : 1), dt); }
      h.wx = b.x + h.x.v; h.wy = h.y.v;
      if (h.can) { o = h.can; o.x = h.wx - h.gx; o.y = h.wy - h.gy; o.r += ((P[k ? 'can2' : 'can'] || { r: 0 }).r - o.r || 0) * (1 - exp(-9 * dt)); }
    }
    if (H[0].can) { this.spinNow = P.spin; H[0].can.spinT = this.spinBase + P.spin; }

    // flying cans, squash springs, wobble
    for (i = 0; i < TOTAL; i++) {
      o = this.cans[i];
      if (o.spinT !== undefined) o.spin += (o.spinT - o.spin) * (1 - exp(-10 * dt));
      if (o.at === 'fly') {
        var f = o.f; f.t += dt; var u = clamp(f.t / f.d, 0, 1);
        o.x = mix(f.x0, f.x1, u); o.y = mix(f.y0, f.y1, u) - f.h * 4 * u * (1 - u); o.r = f.r0 * (1 - u) + (f.to === 'pile' ? sin(u * PI) * 9 : 0);
        if (u >= 1) { if (f.to === 'pile') this.land(o, 3.4); else { o.x = f.x1; o.y = f.y1; o.r = 0; this.putAt(o, 'crate'); o.sqd = -1.2; } }
      }
      if (o.sq || o.sqd) { for (k = 0; k < 2; k++) { o.sqd += (-900 * o.sq - 22 * o.sqd) * dt / 2; o.sq += o.sqd * dt / 2; } if (abs(o.sq) + abs(o.sqd) < .002) o.sq = o.sqd = 0; }
      if (o.wob) { o.wob *= exp(-4.5 * dt); if (o.wob < .02) o.wob = 0; if (o.at === 'pile') o.rx = sin(this.time * 42) * o.wob * 1.6; }
      else o.rx = 0;
    }
    // props
    var want = P.prop; if (this.prop !== want) { this.propV -= dt * (A ? 9 : 4.5); if (this.propV <= 0) { this.prop = want; this.propV = 0; } } else if (want) this.propV = min(1, this.propV + dt * 4);

    // done?
    var d = this.done;
    if (d && !d.settled) {
      if (d.kind === 'finish') {
        var all = !this.act && this.next >= TOTAL && this.cans.every(function (c) { return c.at === 'pile'; });
        if (all && !d.at) d.at = this.doneT;
        if (all && this.doneT >= max(d.at + .26, min(d.at + .6, 1.2)) && !this.quiet) this.settle();
      } else if (this.doneT > 1.5 && !this.quiet) this.settle();
    }
  };

  L.idle = function (P, dt) {
    var kit = this.stage < 0 || this.done ? {} : KIT[STAGES[this.stage]], H = this.hand, left = TOTAL - this.next;
    if (this.done) { // a short, neutral settle: brush the hands, straighten the coat, stand easy
      var t = this.doneT - (this.done.at || 0), S = this; P.yaw = .1; P.bw = 9;
      if (this.done.at !== undefined && t < .75) {
        var r = sin(t * 26) * 5; P.w = 20; P.h = [V(S.b.x - 1, 178 + r), V(S.b.x + 7, 178 - r)]; P.look = V(S.b.x + 5, 176); return;
      }
      if (t < 1.9) { P.w = 11; P.h = [V(S.b.x - 12, 152 + 9 * ss(1.1, 1.6, t)), V(S.b.x + 14, 152 + 9 * ss(1.1, 1.6, t))]; return; }
    }
    if (!this.beat || this.beatT > this.beat.d) this.pick();
    var B = this.beat, need = min(left, B.can || (kit.hold ? 1 : 0)), k;
    P.prop = kit.prop || null;
    // put away what this beat does not want
    if (!need && (H[0].can || H[1].can)) { this.dropAll(); }
    if (need < 2 && H[1].can) this.fly(H[1].can, CRATE[H[1].can.k], 'crate', .3, 16);
    var c = this.cans[this.next];
    if (need && !H[0].can && !(B.can && this.beatT > .01)) return this.fetch(P, dt, 0, c);
    if (need > 1 && !H[1].can && this.beatT < .01) return this.fetch(P, dt, 1, this.cans[this.next + 1]);
    this.fetchT = 0; this.beatT += dt; B.f(this.beatT, P, this);
    if (this.prop !== P.prop && P.prop && !this.quiet) { // reach into the coat for the tool
      k = P.prop === 'mag' ? 1 : 0; P.h[k] = V(this.b.x + (k ? 20 : -20), 192); P.w = 12; if (!this.prop && this.propV === 0 && abs(H[k].wy - 192) > 9) { this.prop = null; this.propV = .22; }
    }
  };
  L.fetch = function (P, dt, k, c) {
    if (!c || c.at !== 'crate') return;
    if (this.fetchOf !== c) { this.fetchOf = c; this.fetchT = 0; }
    this.fetchT += dt; var t = this.fetchT, h = this.hand[k];
    P.x = c.x + (k ? 50 : 72); P.yaw = -.42; P.lean = -5; P.w = 9; P.bw = 8; P.look = V(c.x, c.y - 30);
    if (abs(this.b.x - P.x) < 34) P.h[k] = V(c.x + 3, c.y - 44 - 26 * (1 - ss(.15, .6, t))); else this.fetchT = 0;
    if (k && this.hand[0].can) P.can = V(this.b.x - 30, 176);
    if (t > .55 && abs(h.wx - c.x) < 6 && abs(h.wy - c.y + 43) < 5) { this.fetchOf = null; this.take(k, c); }
  };

  // ---- placing one can by hand
  L.carryPlan = function (A, P, dt) {
    var q = this.queue() + (A.placed ? 1 : 0), fin = this.done, T = fin ? (q > 2 ? .34 : q === 2 ? .52 : .8) : q > 2 ? .5 : q === 2 ? .74 : 1.2;
    A.T = A.T ? mix(A.T, T, 1 - exp(-12 * dt)) : T; A.t += dt / A.T; var t = A.t, s = A.s, c = A.c;
    var gx = max(c.x > 260 ? 0 : A.fx + 72, 168), px = s.x - 72;
    if (A.held) gx = A.x0;
    P.xNow = t < .26 ? mix(A.x0, gx, ss(0, .24, t)) : mix(gx, px, ss(.26, .75, t));
    P.yaw = t < .3 ? -.62 : .62; P.w = 13;
    P.look = t < .22 ? V(A.fx, A.fy - 24) : V(s.x, s.y - 24);
    var gh = t < .3 ? A.fy - 44 : s.y - 44, w = t < .3 ? (A.held ? 0 : ss(.02, .2, t)) : ss(.5, .72, t) * (1 - ss(.8, .95, t));
    P.need = max(0, gh - (FY - HIP - 48 + 58)) * w; P.lean = (t < .3 ? (A.held ? 0 : -9) : 11 * ss(.5, .7, t) - 4 * ss(.28, .36, t) * (1 - ss(.4, .5, t))) * (t > .8 ? 1 - ss(.8, .92, t) : 1);
    P.crouch = 5 * ss(.2, .28, t) * (1 - ss(.3, .4, t)); P.tip = s.r === 3 ? 7 * ss(.52, .7, t) * (1 - ss(.8, .92, t)) : 0;
  };
  L.canMove = function (A, P) {
    if (A.toss) return;
    var t = A.t, c = A.c, s = A.s, b = this.b, H = this.hand, y = this.c.yaw.v;
    if (t >= .25 && !A.placed && !A.held) { A.held = true; A.mine = true; this.putAt(c, 'held'); A.fx = c.x; A.fy = c.y; }
    if (A.bg === undefined && t >= .25) A.bg = b.x;
    if (A.held && !A.placed) {
      var q = ss(.25, .42, t), K = V(b.x + 32 * clamp(y * 1.9, -1, 1), 187), e = ss(.54, .74, t), up = max(0, 1 - ss(.74, .8, t));
      var hx = b.x + mix(A.fx - A.bg, K.x - b.x, q), hy = mix(A.fy, K.y, 1 - (1 - q) * (1 - q)), ox = c.x;
      c.x = mix(hx, s.x, e); c.y = mix(hy, s.y - 13 * up, ss(.52, .72, t)) - 10 * sin(PI * ss(.5, .74, t)); c.r = clamp((c.x - ox) * -.9, -7, 7) * (1 - e);
      if (t >= .8) { A.placed = true; this.next++; this.land(c); }
    }
    // hands on the can: left takes it from the crate, right sets it down, both carry
    P.hNow = [null, null];
    var L0 = V(c.x + mix(1, -9, ss(.28, .42, t)), c.y + mix(-43, -12, ss(.28, .42, t))), tg = s.r === 3 ? 0 : ss(.5, .64, t), R0 = V(c.x + mix(8, 0, tg), c.y + mix(-20, -43, tg));
    if (!A.placed) {
      var wl = A.mine || !A.held ? ss(.02, .22, t) : ss(.27, .36, t), wr = ss(.3, .42, t), lift = 14 * sin(PI * wl) * (A.mine || !A.held ? 1 : 0);
      if (t < .58) P.hNow[0] = V(mix(A.hx[0] + b.x - (A.bx0 || (A.bx0 = b.x)), L0.x, wl), mix(A.hy[0], L0.y, wl) - lift);
      if (wr > 0) P.hNow[1] = V(mix(H[1].wx, R0.x, wr), mix(H[1].wy, R0.y, wr));
    } else if (t < .87) { var o = 9 * ss(.81, .87, t); P.hNow[1] = s.r === 3 ? V(s.x + 8 - o * 2, s.y - 20) : V(s.x, s.y - 43 - o); }
    if (t >= (this.queue() > 0 ? .9 : 1)) this.act = null;
    
  };

  // ---- catching up: an armful per row, tossed into place
  L.tossPlan = function (A, P, dt) {
    var groups = 0, k, r = -1, fin = this.done; for (k = this.next; k < this.due; k++) if (SLOT[k].r !== r) { r = SLOT[k].r; groups++; }
    if (A.gone) groups++;
    var D = fin ? clamp(.68 / groups, .16, .3) : clamp(1.3 / groups, .3, .6), F = fin ? .32 : .46, S = this;
    this.runD = A.D = min(this.runD, D); A.t += dt / A.D; var t = A.t, b = this.b, G = A.G, m = 0;
    P.xNow = mix(b.x, t < .4 ? 216 : 262, 1 - exp(-dt / A.D * (t < .4 ? 7 : 6))); P.yaw = t < .36 ? -.6 : .55; P.lean = t < .36 ? -9 : 9; P.crouch = 8 * ss(.05, .3, t) * (1 - ss(.4, .7, t));
    P.look = t < .3 ? V(130, 215) : V(SLOT[G[0].k].x - 20, SLOT[G[0].k].y - 40);
    G.forEach(function (o, i) { m += A.from[i].x / G.length; }); m = max(m, 142);
    var sw = ss(.36, .78, t), cx = mix(m, b.x + 42, sw), cy = mix(214, 184, sw) - 9 * sin(PI * sw), N = G.length, wide = N > 1 ? 34 : 17, reach = ss(0, .32, t), thr = ss(.78, 1, t);
    if (t >= .36 && !A.gone) G.forEach(function (o, i) {
      S.putAt(o, 'held'); var two = N > 1, ox = !two ? 0 : N === 3 && i === 2 ? 0 : (i % 2 ? -18 : 18), oy = 20 - (i > 1 ? CH : 0), e = ss(.36, .5, t);
      o.x = mix(A.from[i].x, cx + ox, e); o.y = mix(A.from[i].y, cy + oy, e); o.r = 10 * sw - 5;
    });
    if (t >= .78 && !A.gone) {
      A.gone = true; this.next += N;
      G.forEach(function (o, i) { S.fly(o, SLOT[o.k], 'pile', F, 34 + 5 * i, i * (fin ? .022 : .05)); });
    }
    P.hNow = [0, 1].map(function (k) {
      var gx = cx + (k ? wide : -wide) * (1 - .3 * thr), gy = cy + 8 - 16 * thr;
      return V(mix(A.hx[k], gx, reach), mix(A.hy[k], gy, reach) - 12 * sin(PI * reach));
    });
    if (t >= 1) { var over = (t - 1) * A.D; this.act = null; if (this.queue() > 0) { this.start(); if (this.act.toss) this.act.t = over / A.D; } }
  };

  // ---- stopped: one can tips, he watches it, shoulders drop
  L.failPlan = function (P, dt) {
    var flying = this.cans.some(function (o) { return o.at === 'fly' && o.f.to === 'pile'; }), c = this.failCan;
    if (!flying) this.failT += dt; var t = this.failT; P.x = 254; P.bw = 6; P.yaw = .2; P.sag = 6 * ss(.7, 1.3, t); P.w = 7;
    if (c && !flying) {
      var s = SLOT[c.k], off = s.r === 0 || s.i === 0; if (c.at === 'pile') { c.at = 'fallen'; c.px = c.x; c.py = c.y; }
      var gx = s.r === 0 ? max(s.x - CW / 2 - 3, 309) : 309, wob = t < .42 ? sin(t * 26) * 4 * ss(0, .3, t) : 0, u = clamp((t - .4) / .22, 0, 1), a;
      if (!off || s.r === 0) { // tip over on its edge and lie down
        a = -90 * u * u + (u >= 1 ? 5 * exp(-(t - .62) * 9) * abs(sin((t - .62) * 16)) : 0) + wob * (1 - u); pivot(c, s.x - CW / 2, s.y, a);
      } else {                 // roll off the near edge to the floor
        var h = GY - s.y, fall = .16 + sqrt(h / 1500), v = clamp((t - .5) / fall, 0, 1); a = -90 * min(1, u * u * .6 + v * .5) + wob * (1 - u);
        pivot(c, s.x - CW / 2, s.y, a); var e = t - .5 - fall, hop = e > 0 && e < .22 ? 7 * sin(e / .22 * PI) : 0;
        c.x = mix(c.x, gx + 32, v * (2 - v)); c.y = mix(c.y, GY - CW / 2, v * v) - hop; if (e > 0) c.x -= 4 * ss(0, .5, e);
      }
      P.look = V(c.x - 10, c.y - 6);
    } else P.look = V(330, 270);
    P.nod = 4 * ss(.8, 1.3, t);
    if (t > 2.6 && t < 5) { P.h[1] = V(this.headX + 12, this.headY + 22); P.w = 6; P.look = V(330, 190); }
  };
  function pivot(c, px, py, a) { var r = a * PI / 180, w = CW / 2; c.x = px + w * cos(r); c.y = py + w * sin(r); c.r = a; }

  // ---- feet: planted until a step is due, so they cannot slide
  L.walk = function (dt, yaw) {
    var b = this.b, F = this.feet, k, sp = abs(b.vx), lead = clamp(b.vx * .14, -52, 52), sd = sp > 330 ? .105 : sp > 150 ? .15 : .3, worst = -1, err = 0;
    for (k = 0; k < 2; k++) {
      var f = F[k], sg = k ? 1 : -1; f.home = b.x + sg * (11.5 * cos(yaw) + 1) + this.c.hipx.v * -.3;
      if (f.t < 1) {
        f.t = min(1, f.t + dt / f.d); var u = f.t, tx = f.home + lead; f.d = min(f.d, sd);
        f.x = mix(f.sx, tx, u * u * (3 - 2 * u)); f.y = sin(PI * u) * f.up; f.rot = sin(PI * 2 * u) * f.up * 1.6 * (b.vx < 0 ? -1 : 1) * (sp > 60 ? 1 : .2);
        f.yaw += (clamp(yaw * 1.5 + sg * .28, -1, 1) - f.yaw) * (1 - exp(-18 * dt));
      } else {
        f.y = 0; f.rot = 0; var e = abs(f.home + lead * .6 - f.x) + (sp < 60 && abs(f.yaw - clamp(yaw * 1.5 + sg * .28, -1, 1)) > .42 ? 9 : 0);
        if (e > err) { err = e; worst = k; }
      }
    }
    var lim = this.act && this.act.toss ? 30 : sp > 60 ? 15 : 8;
    if (worst >= 0 && err > lim && (F[1 - worst].t >= 1 || (sp > 200 && F[1 - worst].t > (sp > 330 ? .5 : .75)))) { F[worst].t = 0; F[worst].sx = F[worst].x; F[worst].d = sd; F[worst].up = clamp(3 + err * .2, 4, 11); }
  };

  // ---- skeleton from channels
  L.pose = function () {
    var C = this.c, b = this.b, k, yaw = C.yaw.v, hy = HIP - C.crouch.v * .92 - C.sag.v * .3 + C.tip.v, m = 87.5;
    for (k = 0; k < 2; k++) { var f = this.feet[k], dx = min(56, abs(f.x - b.x - (k ? 8 : -8))); hy = min(hy, ANK + f.y + sqrt(m * m - dx * dx) + C.tip.v); }
    this.hipY = this.hipY === undefined ? hy : mix(this.hipY, hy, .35);
    var la = (C.lean.v + C.crouch.v * .16 * (yaw < 0 ? -1 : 1) * min(1, abs(yaw) * 2)) * PI / 180;
    this.hp = V(b.x + C.hipx.v - sin(la) * 9, FY - this.hipY); this.sn = sin(la); this.cs = cos(la);
    this.br = sin(this.breath) * .5 + .5; var lift = this.br * 1.1 - C.sag.v * .75;
    this.sh = [this.T(-19 * cos(yaw) + yaw * 2, 45.5 + lift), this.T(19 * cos(yaw) + yaw * 2, 45.5 + lift)]; this.lift = lift;
    var N = this.nk = this.T(yaw * 2.5, 60 + this.br * .6 - C.sag.v * .25), ha = this.ha = C.lean.v * .45 + C.roll.v + C.nod.v * .35 * clamp(C.hyaw.v * 2, -1, 1), hr = ha * PI / 180, up = 25 - max(0, C.nod.v) * .25;
    this.headX = N.x + sin(hr) * up + C.hyaw.v * 3.5; this.headY = N.y - cos(hr) * up;
  };
  L.T = function (x, h) { return h >= 0 ? V(this.hp.x + x * this.cs + h * this.sn, this.hp.y + x * this.sn - h * this.cs) : V(this.hp.x + x, this.hp.y - h); };

  // ---------------------------------------------------------------- drawing
  L.render = function () {
    var v = this.v, C = this.c, b = this.b, S = this, yaw = C.yaw.v, k, i, hp = this.hp, cosy = cos(yaw), siny = sin(yaw), P = this.P;
    var fw = 1 - .1 * abs(siny);
    // point on the torso: height, half-width there, angle round the body (0 = straight ahead)
    function X(w, a) { return w * sin(clamp(a + yaw, -1.5, 1.5)); }
    function T(h, w, a) { var p = S.T(X(w, a), h + (h > 40 ? S.lift : 0)); return [p.x, p.y]; }
    function E(h, x) { var p = S.T(x, h + (h > 40 ? S.lift : 0)); return [p.x, p.y]; }

    // legs
    var legs = [0, 1].map(function (k) {
      var f = S.feet[k], sg = k ? 1 : -1, hip = V(hp.x + sg * 8 * cosy, hp.y + 2), tip = C.tip.v;
      var an = V(f.x + f.rot * .12, FY - ANK - f.y - tip), s = ik(hip, an, TH, SH, clamp(yaw * 1.6, -1, 1) + sg * .28 * cosy, 0);
      var rot = f.rot + (tip > .5 ? tip * 2.2 * (f.yaw < 0 ? -1 : 1) : 0) + (s.e.x - an.x) * 1.5;
      return { hip: hip, knee: s.j, an: s.e, rot: rot, yaw: f.yaw };
    });
    legs.forEach(function (l, k) {
      var g = v.legs[k], a = -7 - 9 * max(0, -l.yaw), z = 7 + 9 * max(0, l.yaw), far = (k ? 1 : -1) * yaw > .15;
      D(g.leg, limb(l.hip, l.knee, V(l.an.x, l.an.y - 2.5), 10.4, 8, 6.6)); set(g.leg, 'class', far ? 'cg-leg-far' : 'cg-leg');
      D(g.shoe, 'M' + n(a) + ' 8.5C' + n(a - .5) + ' 3 ' + n(a * .55 - 2) + ' 1-5.5-3H5.5C' + n(z * .55 + 2) + ' 1 ' + n(z + .5) + ' 3 ' + n(z) + ' 8.5Z');
      D(g.sole, 'M' + n(a + .5) + ' 8.3H' + n(z - .5)); move(g.foot, l.an.x, l.an.y, l.rot);
    });

    // coat hem: hangs from the hips, follows through, and is pushed out by the thighs
    var hemH = -34 + C.crouch.v * .1, hem = [], out = [-26 * fw, 26 * fw], cut = [-.66, .66];
    for (k = 0; k < 2; k++) {
      var sg = k ? 1 : -1, sw = this.tail[k].v, hy = hp.y - hemH, leg = legs.map(function (l) { var u = clamp((hy - l.hip.y) / max(6, l.knee.y - l.hip.y), 0, 1); return mix(l.hip.x, l.knee.x, u) - hp.x; });
      var push = k ? max(leg[0], leg[1]) + 10 : min(leg[0], leg[1]) - 10, o = k ? max(out[1] + sw, min(push, 40)) : min(out[0] + sw, max(push, -40));
      var inn = X(25, cut[k]) + sw * 1.15; inn = k ? min(inn, o - 3) : max(inn, o + 3);
      hem[k] = { o: o, i: inn, y: hemH + abs(sw) * .22, sg: sg };
    }
    if (hem[0].i > hem[1].i - 2) { var mid = (hem[0].i + hem[1].i) / 2; hem[0].i = mid - 1; hem[1].i = mid + 1; }
    var lx = (hem[0].o + hem[1].o) / 2;
    D(v.lining, curve([E(6, -17), E(-8, -20 * fw), E(hem[0].y + 1, hem[0].o + 1.5)]) + 'L' + pt(E(hem[0].y + 1.5, lx - 2.2)) + 'L' + pt(E(-14, lx * .5)) + 'L' + pt(E(hem[1].y + 1.5, lx + 2.2)) + curve([E(hem[1].y + 1, hem[1].o - 1.5), E(-8, 20 * fw), E(6, 17)], 'L') + 'Z');

    // shirt and trouser top
    D(v.pelvis, curve([E(5, -17 * fw), E(-4, -18.5 * fw), E(-13, -16 * fw)]) + curve([E(-13, 16 * fw), E(-4, 18.5 * fw), E(5, 17 * fw)], 'L') + 'Z');
    var sd = curve([E(60, -7), E(54, -18 * fw), E(42, -19 * fw), E(22, -16 * fw), E(2, -17 * fw)]) + curve([E(2, 17 * fw), E(22, 16 * fw), E(42, 19 * fw), E(54, 18 * fw), E(60, 7)], 'L') + 'Z';
    D(v.shirt, sd); D(v.shirtTint, sd);
    D(v.placket, curve([T(56, 10, 0), T(40, 19, 0), T(22, 17, 0), T(3, 17, 0)]));
    D(v.belt, curve([E(2.5, -17 * fw), E(1.5, 0), E(2.5, 17 * fw)]));
    var nb = this.nk, hx = this.headX, hyy = this.headY;
    D(v.neck, limb(V(hx - C.hyaw.v * 3, hyy + 8), V(mix(hx, nb.x, .5) - C.hyaw.v * 1.5, mix(hyy + 8, nb.y, .5)), V(nb.x, nb.y - 4), 6.8, 6.8, 6.6));
    D(v.shirtCollar, 'M' + [T(63, 8.5, -1), T(54, 14, -.45), T(56, 10, 0), T(54, 14, .45), T(63, 8.5, 1), T(57, 8, 0)].map(pt).join('L') + 'Z');

    // coat fronts
    for (k = 0; k < 2; k++) {
      sg = k ? 1 : -1; var pn = v.panels[k], H = hem[k], q = function (h, w, a) { var e = w * fw, x = X(w, sg * a); x = sg > 0 ? min(x, e - 1.5) : max(x, -e + 1.5); return E(h, x); };
      var top = [E(63, sg * 7.5), E(58.5, sg * 14 * fw), E(53, sg * 22 * fw), E(42, sg * 21.5 * fw), E(22, sg * 18.5 * fw), E(4, sg * 20.5 * fw), E(-14, mix(sg * 22.5 * fw, H.o, .35)), E(H.y, H.o)];
      var inner = [E(H.y - .5, H.i), q(-14, 23, .53), q(4, 21, .45), q(22, 19, .39), q(42, 21.5, .34), q(58, 12, .4), E(63, sg * 7.5)];
      D(pn.shape, curve(top) + 'Q' + xy(E(H.y - 2.5, (H.o + H.i) / 2)[0], E(H.y - 2.5, 0)[1]) + ' ' + pt(inner[0]) + curve(inner, 'L') + 'Z');
      var vis = abs(H.o - H.i), near = clamp((vis - 7) / 9, 0, 1);
      set(pn.fold, 'opacity', n(near * .95));
      D(pn.fold, curve([E(1, mix(sg * 20 * fw, X(21, sg * .45), .3)), E(-14, mix(H.o, H.i, .38) * .94), E(H.y + 5, mix(H.o, H.i, .36))]) + curve([E(20, sg * 15.5 * fw), E(15, sg * 11 * fw + yaw * 2)]) + curve([E(17, sg * 16 * fw), E(11, sg * 13 * fw + yaw * 2)]));
      // lower pocket
      var pa = [T(1, 21.5, sg * .72), T(1, 21.5, sg * 1.3), T(-17, 24, sg * 1.27), T(-17, 24, sg * .76)].map(function (p, i) { return i > 1 ? [p[0] + S.tail[k].v * .5, p[1]] : p; });
      show(pn.pocket, near > .15); show(pn.flap, near > .15);
      D(pn.pocket, poly(pa) + 'Z');
      D(pn.flap, 'M' + pt([mix(pa[0][0], pa[3][0], .22), mix(pa[0][1], pa[3][1], .22)]) + 'L' + pt([mix(pa[1][0], pa[2][0], .22), mix(pa[1][1], pa[2][1], .22)]));
      // lapel with notch
      var under = v.lapelU[k], lp = [E(64, sg * 6), T(56.5, 17, sg * .98), T(50.5, 19.5, sg * .72), T(49.5, 21.5, sg * .98), T(36, 21.5, sg * .72), T(21, 19, sg * .4), T(40, 21.2, sg * .33), T(56, 12.5, sg * .38)];
      D(under, 'M' + lp.slice(2, 6).map(function (p, i) { return xy(p[0] + (i < 3 ? sg * 1.6 : 0), p[1] + 2.6); }).join('L') + 'Z');
      D(v.lapels[k], poly(lp) + 'Z');
    }
    v.buttons.forEach(function (e, i) { var h = 15 - i * 11, a = -.62 - i * .02, p = T(h, h < 4 ? 21.5 : 19.5, a); set(e, 'cx', n(p[0] + (i === 2 ? S.tail[0].v * .25 : 0))); set(e, 'cy', n(p[1])); set(e, 'rx', n(.5 + 1.5 * cos(clamp(a + yaw, -1.5, 1.5)))); });
    // breast pocket and its pen (the pen leaves the pocket while he writes)
    var bp = [T(37, 21.5, .6), T(37, 21.5, 1.18), T(25.5, 19.8, 1.16), T(25.5, 19.8, .62)], seen = yaw < .32;
    show(v.breast, seen); show(v.pen, seen && !(this.prop === 'clip' && this.propV > .2));
    D(v.breast, poly(bp) + 'Z');
    var p0 = T(43, 21.8, .82), p1 = T(33, 21.5, .84); D(v.pen, 'M' + pt(p0) + 'L' + pt(p1));

    this.renderHead();

    // arms
    var far = yaw > .47 ? 1 : yaw < -.47 ? 0 : this.farArm !== undefined && abs(yaw) > .4 ? this.farArm : -1; this.farArm = far < 0 ? undefined : far;
    for (k = 0; k < 2; k++) {
      sg = k ? 1 : -1; var A = v.arms[k], h = this.hand[k], sh = this.sh[k], lay = (far === k && (abs(h.wx - b.x) < 40 || (this.act && this.act.s && this.act.s.r === 3 && this.act.t > .4))) || (k === 1 && this.hand[0].can && !h.can && yaw > .22) ? v.back : !h.can && (far >= 0 ? far !== k : k === 1) ? v.frontB : v.frontA;
      if (A.layer !== lay) { A.layer = lay; lay.appendChild(A.g); }
      var r = ik(sh, V(h.wx, h.wy), UA, FA + PALM, sg * .75 * cosy - yaw * 1.1, .85), el_ = r.j, e = r.e, l = hypot(e.x - el_.x, e.y - el_.y) || 1, ux = (e.x - el_.x) / l, uy = (e.y - el_.y) / l;
      var wr = V(e.x - ux * PALM * 1.15, e.y - uy * PALM * 1.15);
      D(A.base, limb(sh, el_, wr, 9, 7.6, 6.6, 0, 0, sg)); D(A.top, limb(sh, el_, V(wr.x - ux * 2, wr.y - uy * 2), 7.2, 5.8, 4.7, -.8, -.9));
      var bend = clamp(1 - (hypot(wr.x - sh.x, wr.y - sh.y) - 40) / 32, 0, 1), dx = (sh.x + wr.x) / 2 - el_.x, dy = (sh.y + wr.y) / 2 - el_.y, dl = hypot(dx, dy) || 1; dx /= dl; dy /= dl;
      set(A.fold, 'opacity', n(bend)); D(A.fold, 'M' + xy(el_.x + dx * 9 - dy, el_.y + dy * 9 + dx) + 'l' + xy(-dx * 4 - dy * 3, -dy * 4 + dx * 3) + 'M' + xy(el_.x + dx * 9 + dy, el_.y + dy * 9 - dx) + 'l' + xy(-dx * 4 + dy * 3, -dy * 4 - dx * 3));
      var px = -uy, py = ux, c0 = V(wr.x - ux * 4.5, wr.y - uy * 4.5), c1 = V(wr.x + ux * 1.2, wr.y + uy * 1.2);
      D(A.cuff, 'M' + xy(c0.x + px * 6.9, c0.y + py * 6.9) + 'L' + xy(c1.x + px * 7, c1.y + py * 7) + 'Q' + xy(c1.x + ux * 1.6, c1.y + uy * 1.6) + ' ' + xy(c1.x - px * 7, c1.y - py * 7) + 'L' + xy(c0.x - px * 6.9, c0.y - py * 6.9) + 'Q' + xy(c0.x + ux * 1.6, c0.y + uy * 1.6) + ' ' + xy(c0.x + px * 6.9, c0.y + py * 6.9) + 'Z');
      var ang = atan2(uy, ux) * 57.3, flip = (k ? -1 : 1) * (yaw > .3 && k ? -1 : 1);
      h.ang = h.ang === undefined ? ang : h.ang + (((ang - h.ang + 540) % 360) - 180) * .6; move(A.hand, e.x, e.y, h.ang, 1, flip);
      var pocketed = P && P.pocket[k] && abs(h.wy - hp.y - 7) < 22 && abs(h.wx - b.x) < 32; show(A.hand, !pocketed); show(A.cuff, true);
      this.hx = this.hx || []; this.hx[k] = e;
      // fingertips wrapping round a can that the arm is behind
      var can = null; if (h.can) can = h.can; else if (this.act && this.act.c && this.act.c.at === 'held' && hypot(e.x - this.act.c.x, e.y - this.act.c.y + 24) < 34) can = this.act.c;
      var tip = v.tips[k], on = can && lay !== v.frontB; show(tip, !!on);
      if (on) { var ty = clamp(e.y - can.y, -42, -4), side = clamp((e.x - can.x) / 14, -1, 1), topG = ty < -36; if (topG) move(tip, clamp(e.x, can.x - 9, can.x + 9), can.y - 36, 0, .82, .82); else move(tip, can.x + (side < 0 ? -15 : 15), can.y + ty, side < 0 ? -90 : 90, .82, .82); }
    }
    // tools
    var pv = this.propV, mg = this.prop === 'mag', cl = this.prop === 'clip', R = this.hx[1], Lh = this.hx[0];
    show(v.mag, mg); show(v.clip, cl); show(v.stylus, cl);
    if (mg) move(v.mag, R.x, R.y, -24, pv, pv);
    if (cl) { move(v.clip, Lh.x + 17, Lh.y - 7, -5, pv, pv * .62); move(v.stylus, R.x, R.y, 0, pv, pv);
      if (P.scrib) { var tt = this.beatT * 2.1, ln = floor(tt) % 4, d = ''; for (i = 0; i <= ln; i++) d += 'M-10 ' + (-11 + i * 6) + 'q3-3 5 0t5 0' + (i < ln || tt % 1 > .5 ? 't5 0' : ''); D(v.scrib, d); } }

    // cans, shadows
    var row = 0; this.cans.forEach(function (c) {
      var z = c.sq * 1; move(c.e, c.x + c.rx, c.y, c.r + (c.at === 'pile' ? c.rx * .5 : 0), 1 - z * .5, 1 + z); set(c.e._spin, 'transform', 'translate(' + n(((c.spin % 52) + 52) % 52) + ')');
      if (c.at === 'pile' && SLOT[c.k].r === 0) row++;
    });
    set(v.pileShadow, 'cx', n(490 - row * 19)); set(v.pileShadow, 'rx', n(row ? row * 19 + 7 : 0));
    set(v.manShadow, 'cx', n((this.feet[0].x + this.feet[1].x) / 2)); set(v.manShadow, 'rx', n(24 + abs(this.feet[0].x - this.feet[1].x) * .35));
    if (this.nudge) for (k = 0; k < 3; k++) if (this.cans[k].at === 'crate') move(this.cans[k].e, this.cans[k].x + (130 - this.cans[k].x) / 35 * this.nudge * 1.5, this.cans[k].y, 0, 1, 1);
  };

  L.renderHead = function () {
    var v = this.v, C = this.c, hy = C.hyaw.v * .95, nod = C.nod.v, sy = sin(hy), cy = cos(hy), py = nod * .32, k, tf = this.tuft.v;
    function F(r, a) { return r * sin(clamp(a + hy, -1.55, 1.55)); }
    move(v.head, this.headX, this.headY, this.ha);
    var bk = -3.4 * sy;
    D(v.hairBack, curve([[bk + 1, 15], [bk - 11 + tf * .25, 13], [bk - 18.8, 4], [bk - 19.4, -9], [bk - 11, -22], [bk + 2, -25], [bk + 13, -21], [bk + 19.4, -8], [bk + 18.6, 4], [bk + 11 + tf * .25, 13], [bk - 1, 15]]) + 'Z');
    move(v.face, 3 * sy, 0, 0, 1 - .05 * abs(sy), 1);
    for (k = 0; k < 2; k++) {
      var s = k ? 1 : -1, nr = clamp(-s * hy * 2.6 + .12, 0, 1); move(v.earB[k], s * 16 * cy + 1.5 * sy, 1 - py * .5, 0, 1, 1);
      show(v.earF[k], nr > .12); move(v.earF[k], s * 15.8 * cy + 1.2 * sy, 1 - py * .5, 0, s * max(.3, nr), 1);
    }
    var y0 = -1.5 + py, op = this.blink > 0 ? abs(this.blink / .075 - 1) : 1, gx = C.gx.v * 2 * (1 - .6 * abs(sy)), gy = C.gy.v * 1.7;
    for (k = 0; k < 2; k++) {
      s = k ? 1 : -1; var ex = F(14.8, s * .46), nar = clamp(cos(s * .46 + hy) * 1.15, .5, 1);
      move(v.eyes[k], ex + gx, y0 + gy, 0, nar, max(.12, op)); var by = y0 - 8.2 + gy * .35;
      var q = C.sag.v * .16 * s; D(v.brows[k], 'M' + xy(ex - 3.6 * nar, by + .6 + q) + 'Q' + xy(ex, by - 1.3) + ' ' + xy(ex + 3.6 * nar, by + .6 - q));
    }
    var nx = F(15.6, 0) * 1.05; D(v.nose, 'M' + xy(nx - .4, y0 + 2.5) + 'q' + n(1 + 2 * (sy > -.1 ? 1 : -1)) + ' 3.2 ' + n(sy > -.1 ? -1.2 : 1.2) + ' 3.9');
    var mx = F(11, 0), mw = 4.1 * (1 - .18 * abs(sy)), sm = 1.7 - C.sag.v * .28, my = 11.2 + py; D(v.mouth, 'M' + xy(mx - mw, my) + 'Q' + xy(mx, my + sm * 1.6) + ' ' + xy(mx + mw, my));
    // wrap-round safety glasses
    var a = F(16.4, -.98), z = F(16.4, .98), m = F(16.6, 0), t = y0 - 5.4, d = y0 + 4.6;
    D(v.lens, 'M' + xy(a, t + .6) + 'Q' + xy(m, t - 1) + ' ' + xy(z, t + .6) + 'Q' + xy(z + .5, d) + ' ' + xy(mix(m, z, .52), d + .3) + 'Q' + xy(m, d - 3.4) + ' ' + xy(mix(m, a, .52), d + .3) + 'Q' + xy(a - .5, d) + ' ' + xy(a, t + .6) + 'Z');
    D(v.glint, 'M' + xy(mix(a, m, .16), t + 4.6) + 'L' + xy(mix(a, m, .36), t + 2.2));
    var tl = ''; if (hy > .06) tl = 'M' + xy(a, t + 2) + 'L' + xy(-15.8 * cy + 1.2 * sy, y0 - 2); if (hy < -.06) tl = 'M' + xy(z, t + 2) + 'L' + xy(15.8 * cy + 1.2 * sy, y0 - 2);
    D(v.temple, tl || 'M0 0');
    // swept fringe
    var hl = function (a, y) { return [clamp(F(16.8, a) + 1.5 * sy, -15.7, 15.7), y + py * .6]; }, L1 = bk * .4;
    D(v.hairFront, curve([hl(-1.25, 0), [L1 - 18.6, -7], [L1 - 15.6, -18.5], [L1 - 5 + tf * .2, -26.6], [L1 + 7 + tf * .35, -26.8], [L1 + 16.5, -18.5], [L1 + 18.4, -7], hl(1.25, 0)]) + curve([hl(1.25, 0), hl(1.05, -7), hl(.62, -13.2), hl(.2, -14.6)], 'L') + curve([hl(.2, -14.6), hl(-.35, -10.6), hl(-.85, -8.6), hl(-1.1, -6), hl(-1.25, 0)], 'L') + 'Z');
D(v.hairLine, curve([[L1 + 5 * cy + 5 * sy, -17.5], [L1 - 2 + 4 * sy, -21.5], [L1 - 9 + 3 * sy, -20.5]]));
  };

  window.VMLoader = {
    mount: function (element, options) {
      var l = new Loader(element, options || {}), api = {};
      ['setStage', 'progress', 'finish', 'fail', 'reset', 'destroy'].forEach(function (m) { api[m] = function (a, b) { return l[m](a, b); }; });
      if (options && options._debug) api._ = l;
      return api;
    }
  };
})();
