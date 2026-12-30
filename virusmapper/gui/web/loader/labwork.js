/* VirusMAPPER progress loader: a lab scientist at work, in short shuffled scenes, with a rack of ten
   tubes that fills as the real work gets done. Original artwork and animation.
   Plain script, no dependencies, no network. See README.md. */
(function () {
  'use strict';
  var NS = 'http://www.w3.org/2000/svg';
  var STAGES = ['collapse', 'search', 'score', 'write'], ROWS = [4, 3, 2, 1], START = [0, 4, 7, 9], TOTAL = 10;
  var FY = 285;                    // ground line of his feet
  var BK = 211, FR = 219;          // bench: where things in the back and in the front row stand
  var HOME = 178, VW = 420;        // where he idles inside a scene, width of the view
  var HIP = 96.5, UA = 38, FA = 36, PALM = 7, TH = 45, SH = 44.5, ANK = 9;
  var uid = 0;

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
  var HAND = '<path class="cg-skin" d="M-7-4.6C-3-5.2 0-6 4-5.6C9-5.2 13.5-4 14-1.5C14.4 1 13 4 9 5C4 6-3 5.4-7 4.6Z"/>' +
    '<path class="cg-skin" d="M-1-4C1-8.5 5-10.5 7.2-9.3C9-8 6.5-5.5 4.5-3Z"/>' +
    '<path class="cg-skin-line" d="M6.5-2.2L12.8-1.7M6.3 1L12.6 1.5" opacity=".75"/>';
  var TIPS = '<path class="cg-skin" d="M-7.5-3.5h14a1.9 1.9 0 0 1 1.8 2L8 3a1.9 1.9 0 0 1-3.7.5A1.9 1.9 0 0 1 .6 4 1.9 1.9 0 0 1-3.2 3.5 1.9 1.9 0 0 1-7 2Z"/>' +
    '<path class="cg-skin-line" d="M4.2-1V2.5M.5-1V3M-3.2-1V2.5" stroke-width=".8"/>';
  var FIST = '<path class="cg-skin" d="M-7-4.6C-4-6 1-6.6 5-5.2C8.4-3.6 8.6 3 5.4 5.2C1 6.8-4 6-7 4.6Z"/>';

  function build(root, id) {
    var svg = el('svg', 'cg-svg'), v = { svg: svg, lay: {}, id: id }, i;
    svg.setAttribute('viewBox', '0 58 420 240');
    svg.setAttribute('role', 'img');
    svg.setAttribute('aria-label', 'Progress illustration: a scientist in a lab coat works at a laboratory bench. A rack of ten tubes beside the bench fills as the analysis advances');
    svg.setAttribute('focusable', 'false');
    function grad(name, stops, attrs, tag) {
      tag = tag || 'linearGradient';
      return '<' + tag + ' id="' + id + name + '" ' + (attrs || '') + '>' + stops.map(function (s) {
        return '<stop offset="' + s[0] + '" style="stop-color:' + s[1] + ';stop-opacity:' + (s[2] === undefined ? 1 : s[2]) + '"/>';
      }).join('') + '</' + tag + '>';
    }
    var down = 'x1="0" y1="0" x2="0" y2="1"';
    el('defs', '', svg).innerHTML =
      grad('panelL', [[0, 'var(--_coat-shade)'], [.28, 'var(--_coat)'], [.8, 'var(--_coat)'], [1, 'var(--_coat-mid)']]) +
      grad('panelR', [[0, 'var(--_coat)'], [.45, 'var(--_coat-mid)'], [1, 'var(--_coat-shade)']]) +
      grad('eq', [[0, 'var(--_eq)'], [1, 'var(--_eq-2)']], down) +
      grad('cone', [[0, '#dcebff', .34], [1, '#dcebff', 0]], down) +
      grad('fog', [[0, '#eaf4ff', .5], [.5, '#dcebff', .22], [1, '#dcebff', 0]], '', 'radialGradient') +
      '<clipPath id="' + id + 'view"><path d="M0 40H420V300H0Z"/></clipPath>';
    group('<path class="cg-ground" d="M4 291.5H416"/>', svg);
    var clip = el('g', '', svg); clip.setAttribute('clip-path', 'url(#' + id + 'view)');
    v.world = el('g', '', clip);
    v.lay.w = el('g', 'cg-wall', v.world);
    v.manShadow = el('ellipse', 'cg-shadow', v.world); set(v.manShadow, 'cy', 288); set(v.manShadow, 'ry', 3.6);
    var man = el('g', '', v.world);
    // ---- the scientist, body layer (behind trolley and pile)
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
    v.lapelU = [0, 1].map(() => el('path', 'cg-lapel-shadow', man));
    v.lapels = [0, 1].map(function () { var l = el('path', 'cg-coat', man); l.setAttribute('fill', 'var(--_coat)'); return l; });

    // ---- head
    var h = v.head = el('g', '', man);
    v.hairBack = el('path', 'cg-hair', h);
    v.earB = [0, 1].map(() => group('<ellipse class="cg-skin-2" rx="3.4" ry="4.8"/>', h));
    v.face = group('<path class="cg-skin" d="M-15.5-8C-15.5-20 15.5-20 15.5-8C15.7 1 14.5 8 10.5 13C7.5 16.7 4 18.5 0 18.5S-7.5 16.7-10.5 13C-14.5 8-15.7 1-15.5-8Z"/>', h);
    v.earF = [0, 1].map(() => group('<ellipse class="cg-skin" rx="3.6" ry="5"/><path class="cg-skin-line" d="M-1-2.2C1.5-2.5 1.5 1.5-.5 2"/>', h));
    v.temple = el('path', 'cg-temple', h);
    v.nose = el('path', 'cg-skin-line', h);
    v.mouth = el('path', 'cg-mouth', h);
    v.eyes = [0, 1].map(() => group('<ellipse class="cg-eye" rx="2.1" ry="2.9"/><circle r=".75" cx=".7" cy="-1" fill="#fff"/>', h));
    v.lens = el('path', 'cg-lens', h);
    v.glint = el('path', 'cg-glint', h);
    v.brows = [0, 1].map(() => el('path', 'cg-brow', h));
    v.hairFront = el('path', 'cg-hair', h);
    v.hairLine = el('path', 'cg-hair-line', h);

    // ---- bench, then what stands on it, his arms, what he holds, and what stands in front of that
    v.bench = group('<path class="cg-top" d="M-30 204H450V223H-30Z"/><path class="cg-top-hi" d="M-30 204.6H450"/>' +
      '<path class="cg-edge" d="M-30 222.5H450V229.5H-30Z"/><path class="cg-under" d="M-30 229.5H450V234H-30Z"/>', v.world);
    ['b', 'm', 'a', 'h', 'n', 't', 'f'].forEach(function (k) { v.lay[k] = el('g', '', v.world); });
    v.arms = [0, 1].map(function () {
      var g = el('g', '', v.back), a = { g: g, layer: v.back };
      a.hand = group('<g>' + HAND + '</g><g>' + FIST + '</g>', g); a.open = a.hand.childNodes[0]; a.fist = a.hand.childNodes[1];
      a.base = el('path', 'cg-sleeve-base', g);
      a.top = el('path', 'cg-sleeve-top', g);
      a.fold = el('path', 'cg-fold', g);
      a.cuff = el('path', 'cg-coat', g); a.cuff.setAttribute('fill', 'var(--_coat-mid)');
      return a;
    });
    v.tips = [0, 1].map(() => group(TIPS, v.lay.n));

    // ---- the progress rack, on a small trolley that rolls along with him
    v.cart = group('<ellipse class="cg-shadow" cy="293" rx="34" ry="3.4"/><path class="cg-metal-line" d="M-27 229V286M27 229V286"/>' +
      '<path class="cg-wood-2" d="M-29 262H29V266H-29Z"/><g opacity=".85">' + BOX(-14, 262) + '</g>' +
      '<path class="cg-wood" d="M-33 226H33a2 2 0 0 1 2 2V230a2 2 0 0 1-2 2H-33a2 2 0 0 1-2-2V228a2 2 0 0 1 2-2Z"/>', svg);
    v.wheels = [-26, 26].map(function (x) { var w = group('<circle class="cg-wheel" r="4.6"/><path class="cg-spoke" d="M-3 0H3M0-3V3"/>', v.cart); w._x = x; return w; });
    v.tubes = [];
    for (i = 0; i < TOTAL; i++) { // two steps of five, the back one higher
      if (i % 5 === 0) group('<rect class="cg-rack-2" x="-30" y="' + (i ? 215 : 194) + '" width="60" height="' + (i ? 11 : 32) + '" rx="2"/>', v.cart);
      var t = group('<path class="cg-glass" d="' + TUBE + '"/><path class="cg-liquid"/><path class="cg-cap" d="M-5.4-26.5H5.4V-23.5H-5.4Z"/>', v.cart);
      move(t, -22.4 + 11.2 * (i % 5), i < 5 ? 203 : 224.5, 0, .9, .82); v.tubes.push(t.childNodes[1]);
      if (i % 5 === 4) group('<rect class="cg-rack" x="-30" y="' + (i > 5 ? 220 : 199) + '" width="60" height="6" rx="1.5"/>', v.cart);
    }
    root.appendChild(svg);
    return v;
  }
  var TUBE = 'M-4.5-24V-9L-1.7-1.2Q0 .8 1.7-1.2L4.5-9V-24Z';
  function BOX(x, y) { return '<path class="cg-l1" d="M' + x + ' ' + y + 'v-11h28v11Z"/><path class="cg-mark" d="M' + (x + 6) + ' ' + (y - 5.5) + 'h9"/>'; }
  function liquid(lv) { // inside of a tube, filled to lv (0 to 1)
    if (lv <= .01) return 'M0 0';
    var h = 19 * lv, w = h > 8 ? 3.7 : mix(1.3, 3.7, h / 8);
    return 'M' + n(-w) + ' ' + n(-h - .6) + (h > 8 ? 'L-3.7-8.6' : '') + 'L-1.3-1.2Q0 .2 1.3-1.2' + (h > 8 ? 'L3.7-8.6' : '') + 'L' + n(w) + ' ' + n(-h - .6) + 'Z';
  }

  // ---------------------------------------------------------------- scenes: the small language they are written in
  // An item is a drawing with a place; a held item leads and the hand follows its grip, so hands always meet tools.
  function Scene(L, name, X) {
    this.L = L; this.H = L.hand; this.lay = L.v.lay; this.name = name; this.made = L.stage; this.X = X; this.items = []; this.t = 0; this.w = 0; this.bx = HOME; this.lean = 0; this.yw = 0; this.roll = 0;
    this.tempo = rnd(.95, 1.12); this.len = rnd(7, 10); this.ambs = []; this.eye = null; this.used = {}; this.rest0 = [random() < .5, random() < .5];
    this.vap = null; this.gen = SCENES[name].play(this);
  }
  var S = Scene.prototype;
  S.it = function (html, x, y, o) {
    var i = { sc: this, x: x, y: y, r: 0, sx: 1, sy: 1, op: 1, g: [0, 0], l: 'm', tip: 'w' }, k;
    for (k in o) i[k] = o[k];
    i.e = group(html, this.L.v.lay[i.l]); this.items.push(i); return i;
  };
  S.q = (it, cls) => it.e.querySelector('.' + cls);
  S.kill = function (it) { if (it.e.parentNode) it.e.parentNode.removeChild(it.e); this.items.splice(this.items.indexOf(it), 1); };
  S.amb = function (f) { this.ambs.push(f); };
  S.dur = function (d, k) { return (.26 + d / 300) * this.tempo * rnd(.92, 1.1) * (k || 1); };
  S.tw = function (o, to, d, delay, arc) { this.L.tw(o, to, d, delay, arc); return d; };
  S.late = function (need) { return this.t + need > this.len; };   // is there still time for more?
  S.see = function (x, y) { this.eye = typeof x === 'number' ? { x: x, y: y } : x; this.eyeDy = typeof x === 'number' ? 0 : y || 0; };
  // move an item; the hand holding it comes along
  S.go = function (it, x, y, r, d, arc) {
    var l = hypot(x - it.x, y - it.y) + abs((r === undefined ? it.r : r) - it.r) * .5; d = d || this.dur(l);
    this.tw(it, { x: x, y: y, r: r === undefined ? it.r : r }, d, 0, arc === undefined ? min(10, abs(x - it.x) * .09) : arc);
    if (it.held) this.see(x, y + it.g[1] * .3); return d;
  };
  S.hd = function (k, x, y, d, arc, flat) {
    var h = this.H[k], l = hypot(x + this.X - h.x, y - h.y); d = d || this.dur(l); h.mode = 'act'; h.idle = false; h.flat = flat;
    if (h.low && y > 186) arc = max(arc || 0, 34);
    if (arc === undefined) { // go round the front of his own shoulder, not through it
      var c = this.L.b.x + (k ? 19 : -19), a = (c - h.x) / (x + this.X - h.x || 1), at = mix(h.y, y, a); arc = a > .1 && a < .9 && at > 112 && at < 172 ? at - 178 : min(16, l * .1);
    }
    this.tw(h, { x: x + this.X, y: y }, d, 0, arc); return d;
  };
  S.grip = function (it, g) { var a = it.r * PI / 180; g = g || it.g; return V(it.x + g[0] * it.sx * cos(a) - g[1] * sin(a), it.y + g[0] * it.sx * sin(a) + g[1] * cos(a)); };
  S.grab = function* (k, it, g, d) {
    var p = this.grip(it, g); this.see(p.x, p.y); yield this.hd(k, p.x, p.y, d); this.L.take(k, it, g); yield .05 * this.tempo;
  };
  S.grab2 = function* (it, g0, g1) {
    var p = this.grip(it, g0), q = this.grip(it, g1); this.see(it.x, it.y); yield max(this.hd(0, p.x, p.y), this.hd(1, q.x, q.y));
    this.L.take(0, it, g0); this.L.take(1, it, g1); yield .06;
  };
  S.stick = function (it, to, dx, dy) { it.on = to; it.dx = dx; it.dy = dy; };   // carried by another item
  S.put = function (k) { this.L.drop(k); };
  S.rest = function (k, x) { var d = this.hd(k, x === undefined ? this.bx + (k ? 36 : -36) + rnd(-4, 4) : x, 206 + rnd(-1, 2)); this.H[k].idle = true; return d; };
  S.hang = function (k) { this.L.hang(k, .5 * this.tempo); return .3; };
  S.off = function (k, x) { return this.rest0[k] ? this.rest(k, x) : this.hang(k); };
  // wait, but like a person: glances, a weight shift, a hand to the glasses. free: hands that may move
  S.idle = function* (d, free, at) {
    var self = this, L = this.L, end = this.t + d, k, r, a = at || this.eye, bx = this.bx, last = -1; free = free || [];
    while (this.t < end - .25) {
      r = any(free.length ? [0, 1, 1, 2, 3, 4, 5, 7, 7, 8, 8] : [0, 1, 1, 2, 3]); if (r === last) r = (r + 1) % (free.length ? 9 : 4); last = r; k = free[floor(random() * free.length)];
      var lx = L.headX - this.X, ly = L.headY;
      if (r === 0) { this.see(374, 210); yield rnd(.8, 1.3); this.see(a); }
      else if (r === 1) { this.bx = bx + rnd(-9, 9); this.see(a); yield rnd(.9, 1.5); }
      else if (r === 2) { this.see(rnd(60, 330), rnd(72, 100)); yield rnd(.5, .9); this.see(a); }
      else if (r === 3) { this.roll = rnd(-5, 5); this.see(a); yield rnd(.6, 1.1); }
      else if (r === 4) { yield this.hd(k, lx + (k ? 17 : -17), ly + 5); yield this.tw(L.hand[k], { y: ly + 1 }, .16); yield .12; yield this.off(k); }
      else if (r === 5) { yield this.hd(k, lx + (k ? 9 : -9), ly + 23, 0, 4); this.see(a); yield rnd(.7, 1.3); yield this.off(k); }
      else if (r === 7) { yield this.hd(k, bx + (k ? 27 : -27), 183); this.see(a); yield rnd(.7, 1.2); yield this.off(k); }
      else { this.see(a); yield this.off(k); yield rnd(.3, .7); }
    }
    this.roll = 0; this.bx = bx; this.see(a);
  };

  // ---------------------------------------------------------------- instance
  function Loader(element, options) {
    var self = this, id = 'cg' + (++uid) + '-';
    this.root = document.createElement('div'); this.root.className = 'cg-root';
    element.appendChild(this.root);
    this.v = build(this.root, id);
    this.only = options.scene && SCENES[options.scene] ? options.scene : null;
    this.forced = typeof options.reducedMotion === 'boolean' ? options.reducedMotion : null;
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
    var i, self = this;
    this.clear(); this.time = 0; this.stage = -1; this.stageAt = 0; this.due = 0; this.done = null; this.doneT = 0; this.sag = 0;
    this.fill = []; for (i = 0; i < TOTAL; i++) this.fill.push({ v: 0, on: 0 }); this.fillAt = 0;
    this.movers = []; this.past = []; this.seen = {}; this.pan = null; this.leave = 0; this.cam = 0; this.cart = new Ch(0); this.roll = 0;
    this.blinkAt = 1.4; this.blink = 0; this.b = { x: HOME, vx: 0 };
    this.c = {}; var s = { x: HOME, yaw: 0, hyaw: 0, lean: 0, crouch: 0, nod: 0, roll: 0, gx: 0, gy: 0, tip: 0, hipx: 0, sag: 0 };
    for (i in s) this.c[i] = new Ch(s[i]);
    this.hand = [0, 1].map(function (k) { return { k: k, x: HOME + (k ? 26 : -26), y: 221, mode: 'hang', u: 1, d: 1, fx: 0, fy: 0, low: true, it: null }; });
    this.feet = [0, 1].map(function (k) { return { x: HOME + (k ? 10 : -10), y: 0, yaw: k ? .3 : -.3, t: 1, sx: 0, d: .2, rot: 0 }; });
    this.tail = [new Sp(1.7, .3), new Sp(1.95, .3)]; this.tuft = new Sp(2.6, .28); this.pvx = 0; this.breath = 0;
    this.headX = HOME; this.headY = 102; clearTimeout(this.timer); this.timer = 0;
    this.hipY = undefined; this.hurry = 5.5; this.pose();
    this.scene = this.newScene(this.choose(), 0);
    // begin inside the action, never with an empty wait
    var k = SCENES[this.scene.name].pre * rnd(.8, 1.15); this.quiet = true; for (i = 0; i < k / .03; i++) self.update(.03); this.quiet = false; this.time = 0; this.since = 0;
    this.render();
    if (this.reduced) this.still(); else this.wake();
  };
  L.clear = function () {
    [this.scene, this.old].forEach(function (s) { if (s) while (s.items.length) s.kill(s.items[0]); });
    this.scene = this.old = null;
  };

  // ---- public contract
  L.setStage = function (name) {
    var s = STAGES.indexOf(name);
    if (s < 0 || this.dead || this.done || s <= this.stage) return;
    this.stage = s; this.stageAt = this.time; this.due = max(this.due, START[s]); if (this.reduced) this.still(true);
  };
  L.progress = function (name, f) {
    var s = STAGES.indexOf(name); f = +f;
    if (s < 0 || this.dead || this.done || f !== f) return;
    if (s > this.stage) this.setStage(name);
    var d = max(this.due, START[s] + floor(clamp(f, 0, 1) * ROWS[s] + 1e-6)); if (d !== this.due) { this.due = d; if (this.reduced) this.still(); }
  };
  L.end = function (kind) {
    var self = this;
    if (this.dead) return Promise.resolve();
    if (this.done && (this.done.kind === kind || this.done.settled)) return this.done.promise;
    var d = { kind: kind, settled: false, prev: this.done, at: performance.now() }; this.doneT = 0;
    d.promise = new Promise(function (ok) { d.ok = ok; });
    this.done = d; this.leave = 0;
    if (kind === 'finish') this.due = TOTAL;
    this.setDown(kind === 'finish' ? .34 : .6);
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
    this.stop(); this.settle(); this.dead = true; this.clear();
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
    var d = this.done; if (d && !d.settled && now - d.at > (d.kind === 'fail' ? 1450 : 1150)) { if (d.kind === 'finish') this.full(); this.settle(); }   // wall clock: a slow machine drops frames, not promises
    this.render();
  };
  L.full = function () { for (var i = 0; i < this.due; i++) { var f = this.fill[i]; f.on = f.v = 1; f.$t = {}; } };
  // Jump to a settled still: used for reduced motion, and when nobody can see the window.
  L.still = function (fresh) {
    this.stop(); this.quiet = true; var i, k;
    if (fresh && !this.done && SCENES[this.scene.name].stage !== STAGES[this.stage]) {
      this.clear(); this.movers = []; this.pan = null; this.hand.forEach(function (h) { h.it = null; h.mode = 'hang'; h.u = 1; });
      this.cam = 0; this.b.x = this.c.x.v = HOME; this.scene = this.newScene(this.choose(), 0);
      for (i = 0, k = SCENES[this.scene.name].pre / .03; i < k; i++) this.update(.03);
    }
    this.jump(); this.render(); this.quiet = false;
  };
  L.jump = function () {
    var i, q = this.quiet; this.quiet = true;
    if (this.done) for (i = 0; i < 60; i++) this.update(.03);
    this.full();
    this.quiet = q; this.blink = 0;
  };
  L.skip = function () { this.jump(); this.render(); this.settle(); };

  // ---- movement: minimum-jerk from whatever speed the thing already has, so any move can be cut short
  L.tw = function (o, to, d, delay, arc) {
    if (!o.$t) o.$t = {}; if (!o.$v) o.$v = {};
    for (var k in to) o.$t[k] = { b: to[k], d: max(.02, d), t: -(delay || 0), arc: k === 'y' ? arc || 0 : 0 };
    if (this.movers.indexOf(o) < 0) this.movers.push(o);
  };
  L.advance = function (dt) {
    for (var i = this.movers.length - 1; i >= 0; i--) {
      var o = this.movers[i], live = 0, k, w, u, e, x;
      for (k in o.$t) {
        w = o.$t[k]; w.t += dt; live = 1; if (w.t <= 0) continue;
        if (w.a === undefined) { w.a = o[k]; w.v = clamp((o.$v[k] || 0) * w.d, -30, 30); }
        u = min(1, w.t / w.d); e = u * u * u * (10 - 15 * u + 6 * u * u);
        x = u >= 1 ? w.b : w.a + (w.b - w.a) * e + w.v * (u - u * u * u * (6 - 8 * u + 3 * u * u)) - w.arc * sin(PI * e);
        o.$v[k] = u >= 1 ? 0 : (x - o[k]) / dt; o[k] = x; if (u >= 1) delete o.$t[k];
      }
      if (!live) this.movers.splice(i, 1);
    }
  };
  L.take = function (k, it, g) {
    var h = this.hand[k], p; if (!it.held) { it.held = 0; it.hx = it.x; it.hy = it.y; it.hr = it.r; if (!it.keep) this.v.lay.h.appendChild(it.e); }
    p = this.scene.grip(it, g); h.ox = h.x - p.x - it.sc.X; h.oy = h.y - p.y; if (h.$t) h.$t = {}; it.held++; h.it = it; h.g = g || it.g; h.mode = 'act';
  };
  L.drop = function (k) {
    var h = this.hand[k], it = h.it; if (!it) return; h.it = null; it.held--; if (h.$v) h.$v = {};
    if (!it.held && !it.keep && it.e.parentNode) this.v.lay[it.l].appendChild(it.e);
  };
  L.hang = function (k, d) { var h = this.hand[k]; if (h.mode === 'hang') return; h.$t = {}; h.mode = 'hang'; h.u = 0; h.d = d; h.fx = h.x - this.b.x; h.fy = h.y; h.flat = undefined; };
  // Put everything held back where it was, whatever he was doing.
  L.setDown = function (d) {
    var s = this.scene, H = this.hand, self = this, l; if (!s) return;
    H.forEach(function (h) { if (h.it && !h.it.keep) { l = hypot(h.it.x - h.it.hx, h.it.y - h.it.hy); d = max(d, min(.6, l / 300)); } });
    if (s.motor) this.tw(s.motor, { v: 0 }, .5);
    s.gen = null; s.down = d; s.roll = 0; s.lean = 0; s.yw = 0; s.vap = null;
    H.forEach(function (h) { var i = h.it; if (!i) return; if (i.keep) self.drop(h.k); else if (!i.away) { i.away = 1; self.tw(i, { x: i.hx, y: i.hy, r: i.hr }, d, 0, hypot(i.x - i.hx, i.y - i.hy) > 14 ? 10 : 0); if (i.off) i.off(i); } });
    s.bx = HOME; return d;
  };

  // ---- which scene next
  L.choose = function () {
    if (this.only) return this.only;
    var st = STAGES[max(0, this.stage)], own = [], oth = [], k, past = this.past.slice(-3), seen = this.seen, fresh;
    for (k in SCENES) if (past.indexOf(k) < 0) (SCENES[k].stage === st ? own : oth).push(k);
    fresh = own.filter(k => !seen[k]);
    var all = fresh.length ? fresh : !own.length || random() < .3 ? oth : own, low = 1e9;
    all.forEach(function (k) { low = min(low, seen[k] || 0); });
    all = all.filter(k => (seen[k] || 0) <= low + (all === oth ? 0 : 1));
    return all[floor(random() * all.length)];
  };
  L.newScene = function (name, X) {
    this.past.push(name); if (this.past.length > 12) this.past.shift(); this.seen[name] = (this.seen[name] || 0) + 1; this.since = 0;
    return new Scene(this, name, X);
  };
  L.depart = function (quick) { this.quick = quick; this.leave = this.setDown(quick ? .26 : .36); };
  L.setOff = function () {
    var dir = random() < .62 ? 1 : -1, X = this.scene.X + (dir > 0 ? 376 : -412), T = this.quick ? 1.15 : rnd(1.5, 1.95);
    this.old = this.scene; this.old.vap = null; this.scene = this.newScene(this.choose(), X);
    this.pan = { t: 0, T: T, dir: dir, b: this.b.x, c: this.cam, X: X, h: X + this.scene.bx };
    this.hang(0, .45); this.hang(1, .5);
  };

  // ---- one simulation step
  L.update = function (dt) {
    this.time += dt; this.since += dt; if (this.done) this.doneT += dt;
    var C = this.c, b = this.b, H = this.hand, k, h, p, s = this.scene, d = this.done, self = this, fail = d && d.kind === 'fail';
    var xNow, dir = 0, go = false, g;

    // the script
    if (this.pan) {
      p = this.pan; p.t += dt * (d ? 2.2 : 1); var u = min(1, p.t / p.T), e = function (u) { u = clamp(u, 0, 1); return u * u * u * (10 - 15 * u + 6 * u * u); };
      xNow = mix(p.b, p.h, e(u * 1.06)); this.cam = mix(p.c, p.X, e(u * 1.06 - .06)); dir = u < .8 ? p.dir : 0; go = u > .84;
      if (u >= 1) { this.pan = null; this.b.x = this.c.x.v = xNow; this.old && this.old.items.slice().forEach(function (i) { i.sc.kill(i); }); this.old = null; this.since = 0; if (d) this.stand(); }
    } else if (this.leave > 0) { this.leave -= dt; if (this.leave <= 0) { this.leave = 0; H.forEach(function (h) { self.drop(h.k); }); this.setOff(); } s = this.scene; }
    else go = true;
    if (s.down !== undefined) { s.down -= dt; if (s.down <= 0) { s.down = undefined; H.forEach(function (h) { self.drop(h.k); }); if (d && !this.pan) this.stand(); } }
    if (go && !d && this.leave <= 0) {
      s.t += dt; s.w -= dt;
      for (g = 0; s.gen && s.w <= 0 && g < 60; g++) { var r = s.gen.next(); if (r.done) { s.gen = s.t < 4.9 && !s.more ? s.idle(5.6 - s.t) : null; s.more = 1; } else s.w += max(0, r.value || 0); }
      if (!this.pan && !this.quiet && !this.leave) {
        if (!s.gen && s.w <= 0) this.depart(false);
        else if (this.stage >= 0 && !this.only && SCENES[s.name].stage !== STAGES[this.stage] && s.made < this.stage && this.since > 1.3 && this.time - this.stageAt > .55) this.depart(true);
      }
    }
    this.advance(dt);
    s.items.forEach(function (i) { if (i.on) { var q = s.grip(i.on, [i.dx, i.dy]); i.x = q.x; i.y = q.y; } });
    [s, this.old].forEach(function (q) { if (q) q.ambs.forEach(function (f) { f(self.time, dt); }); });

    // progress rack: tubes fill one after another, only as many as are due
    this.fillAt -= dt;
    for (k = 0; k < this.due; k++) if (!this.fill[k].on) { if (this.fillAt <= 0) { this.fill[k].on = 1; this.tw(this.fill[k], { v: 1 }, d ? .3 : .6); this.fillAt = d ? .07 : .2; } break; }

    // body
    var P = { x: s.X + s.bx, yaw: 0, roll: s.roll, lean: s.lean }, lk = s.eye, look = null, lo = -1e9, hi = 1e9, mid = 0, busy = 0;
    if (lk) look = V((lk.k !== undefined && lk.mode ? lk.x : lk.x + s.X), lk.y + (s.eyeDy || 0));
    if (this.pan && dir) look = V(b.x + 90 * dir, 125);
    if (d && !this.pan) look = fail ? V(b.x + 26, this.doneT < 1 ? 205 : 190) : V(this.cam + 382, 212);
    if (xNow === undefined) for (k = 0; k < 2; k++) {
      h = H[k]; if (h.mode === 'hang') continue;
      var tx = h.$t && h.$t.x ? h.$t.x.b : h.x, ty = h.$t && h.$t.y ? h.$t.y.b : h.y;
      if (h.it && h.it.$t && h.it.$t.x) { tx = h.it.$t.x.b + s.X + h.x - h.it.x - s.X; }
      var w = sqrt(max(400, 5000 - (ty - 148) * (ty - 148))), sg = k ? 19 : -19; lo = max(lo, tx - sg - w); hi = min(hi, tx - sg + w); mid += tx - b.x; busy++;
      if (h.it && ty < 172) P.x -= (k ? 8 : -8) * max(0, 1 - abs(tx - sg - P.x) / 34);   // room for the elbow
    }
    P.x = lo > hi ? (lo + hi) / 2 : clamp(P.x, lo, hi); if (busy) mid /= busy;
    var ox = b.x; if (xNow !== undefined) { b.x = C.x.v = xNow; C.x.d = (b.x - ox) / dt; } else b.x = C.x.to(P.x, this.hurry, dt);
    var far = 0; if (xNow === undefined) for (k = 0; k < 2; k++) if (H[k].mode !== 'hang') { // is a tool getting out of reach?
      h = H[k]; w = sqrt(max(300, 5900 - (h.y - 146) * (h.y - 146))); sg = k ? 19 : -19; if (!h.it && h.idle && !(h.$t && h.$t.x) && abs(h.x - sg - b.x) > w - 4) { this.hang(k, .5); continue; }
      far = max(far, abs(h.x - sg - b.x) - w);
    }
    this.hurry += (5.5 + clamp(far + 6, 0, 24) * .55 - this.hurry) * (1 - exp(-12 * dt));
    var vx = (b.x - ox) / dt, ax = clamp((vx - this.pvx) / dt, -5000, 5000); this.pvx = vx; b.vx = mix(b.vx, vx, 1 - exp(-30 * dt));
    P.yaw = dir ? dir * .6 : clamp(((look ? look.x - b.x : 0) * .45 + mid * .5) / 170, -.46, .46) + s.yw;
    var yaw = C.yaw.to(P.yaw, 7, dt); C.lean.to(P.lean + (dir ? dir * 5 : clamp(mid * .07, -5, 5)), 6, dt); C.sag.to(fail ? 4 * ss(.4, 1.2, this.doneT) : 0, 5, dt);

    // look: eyes first, head after, torso last
    var L0 = look || V(b.x + 60 * yaw + 6, 118), dx = L0.x - this.headX, dy = L0.y - this.headY, dl = sqrt(dx * dx + dy * dy) || 1;
    var wantY = clamp(dx / 85, -1, 1), wantP = clamp(dy / 85, -1, 1);
    C.hyaw.to(clamp(wantY * .72 + yaw * .25, -.86, .86), 8, dt); C.nod.to(clamp(wantP * 9, -7, 9), 8, dt); C.roll.to(P.roll + C.lean.v * .3, 6, dt);
    var g0 = C.gx.v; C.gx.to(clamp(dx / 45, -1, 1) * min(1, dl / 25), 34, dt); C.gy.to(clamp(dy / 45, -1, 1), 34, dt);
    if (abs(C.gx.v - g0) > .09 && this.blink <= 0 && this.time > this.blinkAt - 1.8) this.blinkAt = this.time;
    if (this.time >= this.blinkAt && !this.quiet) { this.blink = .15; this.blinkAt = this.time + (random() < .14 ? .28 : rnd(2, 5.6)); }
    this.blink = max(0, this.blink - dt);

    // bend for low targets, computed from where the hands have to be
    var low = 0; for (k = 0; k < 2; k++) if (H[k].mode !== 'hang') low = max(low, H[k].y - 200);
    C.crouch.to(clamp(low, 0, 20), 6, dt);
    this.breath += dt * (fail ? 1.5 : 1.7);
    this.tail[0].step(-ax * .55 - vx * .9, 13, dt); this.tail[1].step(-ax * .5 - vx * .8, 13, dt); this.tuft.step(-ax * .35 - C.nod.d * 3, 6, dt);
    this.walk(dt, yaw); this.pose();

    // hands
    for (k = 0; k < 2; k++) {
      h = H[k]; var sh = this.sh[k], other = this.feet[1 - k]; sg = k ? 1 : -1;
      if (h.it) { var near = exp(-14 * dt); h.ox *= near; h.oy *= near; p = s.grip(h.it, h.g); h.x = p.x + h.it.sc.X + h.ox; h.y = p.y + h.oy; }
      else if (h.mode === 'hang') {
        var sw = clamp((other.x - b.x) * .45, -20, 20) * clamp(abs(b.vx) / 120, 0, 1);
        h.u = min(1, h.u + dt / h.d); var hu = h.u * h.u * (3 - 2 * h.u);
        h.x = mix(b.x + h.fx, sh.x + sg * 7 * cos(yaw) - 3 * yaw + sw, hu); h.y = mix(h.fy, sh.y + 78.5 - abs(sw) * .25, hu) - (h.fy > 184 ? 30 : 6) * sin(PI * h.u);
      }
      // The elbow hangs from the shoulder, near the ribs, and follows the hand with some weight of its own.
      var j = ik(sh, V(h.x, h.y), UA, FA + PALM, sg * .42 * cos(yaw) - yaw * .4, .95).j, E = h.e || (h.e = [new Ch(j.x - sh.x), new Ch(j.y - sh.y)]);
      E[0].to(j.x - sh.x, 15, dt); E[1].to(j.y - sh.y, 15, dt);
      if (h.mode === 'hang' ? h.y < 202 : false) h.low = true; else if (h.mode !== 'hang' && h.y < 203) h.low = false;
    }
    this.cart.to(this.cam, 13, dt);

  };
  // at rest after finish() or fail(): both hands on the bench
  L.stand = function () { var s = this.scene; s.gen = null; s.bx = HOME; if (this.done.kind === 'finish') { this.hang(0, .5); this.hang(1, .56); } else { s.hd(0, HOME - 34, 206, .5); s.hd(1, HOME + 35, 207, .56); } };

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
        f.y = 0; f.rot = 0; var e = abs(f.home + lead * .6 - f.x) + (sp < 60 && abs(f.yaw - clamp(yaw * 1.5 + sg * .28, -1, 1)) > .8 ? 24 : 0);
        if (e > err) { err = e; worst = k; }
      }
    }
    var lim = sp > 60 ? 15 : F[0].x > F[1].x - 14 ? 5 : 17;
    // a step to the side is two steps: the other foot comes along
    if (this.other !== undefined && sp < 90 && F[1 - this.other].t >= 1) { var o = F[this.other]; if (o.t >= 1 && abs(o.home - o.x) > 5) { worst = this.other; err = 99; } this.other = undefined; }
    if (worst >= 0 && err > lim && (F[1 - worst].t >= 1 || (sp > 200 && F[1 - worst].t > (sp > 330 ? .5 : .75)))) { this.other = err < 99 && sp < 90 ? 1 - worst : undefined; F[worst].t = 0; F[worst].sx = F[worst].x; F[worst].d = sd; F[worst].up = err > 90 ? 4 : clamp(3 + err * .2, 4, 11); }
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
    var v = this.v, C = this.c, b = this.b, S = this, yaw = C.yaw.v, k, i, hp = this.hp, cosy = cos(yaw), siny = sin(yaw);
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
      var pa = [T(1, 21.5, sg * .72), T(1, 21.5, sg * 1.3), T(-17, 24, sg * 1.27), T(-17, 24, sg * .76)].map((p, i) => i > 1 ? [p[0] + S.tail[k].v * .5, p[1]] : p);
      show(pn.pocket, near > .15); show(pn.flap, near > .15);
      D(pn.pocket, poly(pa) + 'Z');
      D(pn.flap, 'M' + pt([mix(pa[0][0], pa[3][0], .22), mix(pa[0][1], pa[3][1], .22)]) + 'L' + pt([mix(pa[1][0], pa[2][0], .22), mix(pa[1][1], pa[2][1], .22)]));
      // lapel with notch
      var under = v.lapelU[k], lp = [E(64, sg * 6), T(56.5, 17, sg * .98), T(50.5, 19.5, sg * .72), T(49.5, 21.5, sg * .98), T(36, 21.5, sg * .72), T(21, 19, sg * .4), T(40, 21.2, sg * .33), T(56, 12.5, sg * .38)];
      D(under, 'M' + lp.slice(2, 6).map((p, i) => xy(p[0] + (i < 3 ? sg * 1.6 : 0), p[1] + 2.6)).join('L') + 'Z');
      D(v.lapels[k], poly(lp) + 'Z');
    }
    v.buttons.forEach(function (e, i) { var h = 15 - i * 11, a = -.62 - i * .02, p = T(h, h < 4 ? 21.5 : 19.5, a); set(e, 'cx', n(p[0] + (i === 2 ? S.tail[0].v * .25 : 0))); set(e, 'cy', n(p[1])); set(e, 'rx', n(.5 + 1.5 * cos(clamp(a + yaw, -1.5, 1.5)))); });
    // breast pocket and its pen (the pen leaves the pocket while he writes)
    var bp = [T(37, 21.5, .6), T(37, 21.5, 1.18), T(25.5, 19.8, 1.16), T(25.5, 19.8, .62)], seen = yaw < .32;
    show(v.breast, seen); show(v.pen, seen);
    D(v.breast, poly(bp) + 'Z');
    var p0 = T(43, 21.8, .82), p1 = T(33, 21.5, .84); D(v.pen, 'M' + pt(p0) + 'L' + pt(p1));

    this.renderHead();

    // arms
    for (k = 0; k < 2; k++) {
      sg = k ? 1 : -1; var A = v.arms[k], h = this.hand[k], sh = this.sh[k], lay = h.low ? v.back : v.lay.a;
      if (A.layer !== lay) { A.layer = lay; lay.appendChild(A.g); }
      var el_ = V(sh.x + h.e[0].v, sh.y + h.e[1].v), e = V(h.x, h.y), rl = hypot(e.x - sh.x, e.y - sh.y), rm = (UA + FA + PALM) * 1.12; if (rl > rm) e = V(sh.x + (e.x - sh.x) / rl * rm, sh.y + (e.y - sh.y) / rl * rm);
      var l = hypot(e.x - el_.x, e.y - el_.y) || 1, ux = (e.x - el_.x) / l, uy = (e.y - el_.y) / l;
      h.miss = hypot(e.x - h.x, e.y - h.y);
      var wr = V(e.x - ux * PALM * 1.15, e.y - uy * PALM * 1.15);
      D(A.base, limb(sh, el_, wr, 9, 7.6, 6.6, 0, 0, sg)); D(A.top, limb(sh, el_, V(wr.x - ux * 2, wr.y - uy * 2), 7.2, 5.8, 4.7, -.8, -.9));
      var bend = clamp(1 - (hypot(wr.x - sh.x, wr.y - sh.y) - 40) / 32, 0, 1), dx = (sh.x + wr.x) / 2 - el_.x, dy = (sh.y + wr.y) / 2 - el_.y, dl = hypot(dx, dy) || 1; dx /= dl; dy /= dl;
      set(A.fold, 'opacity', n(bend)); D(A.fold, 'M' + xy(el_.x + dx * 9 - dy, el_.y + dy * 9 + dx) + 'l' + xy(-dx * 4 - dy * 3, -dy * 4 + dx * 3) + 'M' + xy(el_.x + dx * 9 + dy, el_.y + dy * 9 - dx) + 'l' + xy(-dx * 4 + dy * 3, -dy * 4 - dx * 3));
      var px = -uy, py = ux, c0 = V(wr.x - ux * 4.5, wr.y - uy * 4.5), c1 = V(wr.x + ux * 1.2, wr.y + uy * 1.2);
      D(A.cuff, 'M' + xy(c0.x + px * 6.9, c0.y + py * 6.9) + 'L' + xy(c1.x + px * 7, c1.y + py * 7) + 'Q' + xy(c1.x + ux * 1.6, c1.y + uy * 1.6) + ' ' + xy(c1.x - px * 7, c1.y - py * 7) + 'L' + xy(c0.x - px * 6.9, c0.y - py * 6.9) + 'Q' + xy(c0.x + ux * 1.6, c0.y + uy * 1.6) + ' ' + xy(c0.x + px * 6.9, c0.y + py * 6.9) + 'Z');
      var ang = h.flat !== undefined && !h.it ? h.flat : atan2(uy, ux) * 57.3;
      h.ang = h.ang === undefined ? ang : h.ang + (((ang - h.ang + 540) % 360) - 180) * .4; move(A.hand, e.x, e.y, h.ang, 1, k ? -1 : 1);
      var it = h.it, tp = it && it.tip !== 'n'; show(A.open, !it || it.tip === 'n'); show(A.fist, tp); show(v.tips[k], tp && !it.keep);
      if (tp) { var side = it.tip === 'w' || it.tip === 'p'; move(v.tips[k], e.x, e.y + (side ? 0 : 1.5), side ? it.r + (k ? 90 : -90) : it.r * .5, .78, (side && !k ? 1 : 1) * .82); }
    }
    // the scene
    [this.scene, this.old].forEach(function (s) {
      if (s) s.items.forEach(function (i) {
        if (i.sx !== 1 || i.sy !== 1) move(i.e, s.X + i.x, i.y, i.r, i.sx, i.sy); else move(i.e, s.X + i.x, i.y, i.r);
        if (i.op !== 1 || i._o) { i._o = 1; set(i.e, 'opacity', n(i.op)); } if (i.draw) i.draw(i);
      });
    });
    set(v.world, 'transform', 'translate(' + n(-this.cam) + ')'); set(v.bench, 'transform', 'translate(' + n(this.cam) + ')');
    set(v.manShadow, 'cx', n((this.feet[0].x + this.feet[1].x) / 2)); set(v.manShadow, 'rx', n(24 + abs(this.feet[0].x - this.feet[1].x) * .35));
    var lag = clamp((this.cam - this.cart.v) * .22, -9, 9); move(v.cart, 382 - lag, 0);
    v.wheels.forEach(function (w) { move(w, w._x, 288, (S.cam - lag) / 4.6 * 57.3 % 360); });
    this.fill.forEach(function (f, i) { if (f.p !== f.v) { f.p = f.v; D(v.tubes[i], liquid(f.v)); fade(v.tubes[i].nextSibling, .35 + .65 * f.v); } });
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
    var hl = (a, y) => [clamp(F(16.8, a) + 1.5 * sy, -15.7, 15.7), y + py * .6], L1 = bk * .4;
    D(v.hairFront, curve([hl(-1.25, 0), [L1 - 18.6, -7], [L1 - 15.6, -18.5], [L1 - 5 + tf * .2, -26.6], [L1 + 7 + tf * .35, -26.8], [L1 + 16.5, -18.5], [L1 + 18.4, -7], hl(1.25, 0)]) + curve([hl(1.25, 0), hl(1.05, -7), hl(.62, -13.2), hl(.2, -14.6)], 'L') + curve([hl(.2, -14.6), hl(-.35, -10.6), hl(-.85, -8.6), hl(-1.1, -6), hl(-1.25, 0)], 'L') + 'Z');
D(v.hairLine, curve([[L1 + 5 * cy + 5 * sy, -17.5], [L1 - 2 + 4 * sy, -21.5], [L1 - 9 + 3 * sy, -20.5]]));
  };

  // ---------------------------------------------------------------- props
  function P(c, d, x) { return '<path class="cg-' + c + '" d="' + d + '"' + (x || '') + '/>'; }
  function R(c, x, y, w, h, r, e) { return '<rect class="cg-' + c + '" x="' + x + '" y="' + y + '" width="' + w + '" height="' + h + '" rx="' + (r || 0) + '"' + (e || '') + '/>'; }
  function O(c, x, y, a, b, e) { return '<ellipse class="cg-' + c + '" cx="' + x + '" cy="' + y + '" rx="' + a + '" ry="' + (b === undefined ? a : b) + '"' + (e || '') + '/>'; }
  function line(it, cls, u) { var e = it[cls] || (it[cls] = it.sc.q(it, cls)); show(e, u > .004); set(e, 'stroke-dashoffset', n((1 - u) * 100)); }   // draw a path up to u
  var LONG = ' pathLength="100" stroke-dasharray="100" stroke-dashoffset="100"';
  function fade(e, v) { set(e, 'opacity', round100(v)); }
  function any(a) { return a[floor(random() * a.length)]; }
  function some(a, b) { return floor(rnd(a, b + 1)); }
  function shuffle(a) { for (var i = a.length - 1; i > 0; i--) { var j = floor(random() * (i + 1)), t = a[i]; a[i] = a[j]; a[j] = t; } return a; }
  function round100(v) { return round(v * 100) / 100; }

  // things that just stand about on the bench: [width, drawing]
  var LEAF = 'M0 0C-6-3.5-7-11 0-17.5C7-11 6-3.5 0 0Z';
  function bottle(w, h, c) { return P('glass', 'M' + -w + ' 0V' + -(h - 9) + 'Q' + -w + ' ' + -(h - 4) + ' -4 ' + -(h - 1) + 'V' + -h + 'H4V' + -(h - 1) + 'Q' + w + ' ' + -(h - 4) + ' ' + w + ' ' + -(h - 9) + 'V0Z') +
    P(c, 'M' + (1 - w) + '-1V' + -h * .55 + 'H' + (w - 1) + 'V-1Z', ' opacity=".6"') + R('cap', -5, -h - 5, 10, 6, 1.5) + R('label', 1 - w, -h * .5, 2 * w - 2, h * .26, 1); }
  var DECOR = {
    bottle: [20, () => bottle(9, some(30, 40), any(['l0', 'l1', 'l2']))],
    pair: [32, () => '<g transform="translate(-7)">' + bottle(8, some(32, 40), 'l1') + '</g><g transform="translate(9)">' + bottle(6, some(20, 26), 'l2') + '</g>'],
    flask: [28, () => P('glass', 'M-4-34V-22L-13-3Q-14 0-11 0H11Q14 0 13-3L4-22V-34Z') + P('l1', 'M-9.5-10L-12-3Q-12.5-1-11-1H11Q12.5-1 12-3L9.5-10Z', ' opacity=".6"') + P('glass-line', 'M-5.5-34H5.5M3-14H8M5-9H10')],
    beaker: [26, () => P('glass', 'M-11-26V-2Q-11 0-9 0H9Q11 0 11-2V-26L13-28H-11Z') + P('glass-line', 'M4-20H9M4-15H9M4-10H9') + P('l0', 'M-10-9H10V-2Q10-1 9-1H-9Q-10-1-10-2Z', ' opacity=".5"')],
    wash: [22, () => P('eq', 'M-8 0V-22Q-8-27-3-28H3Q8-27 8-22V0Z') + P('tubeline', 'M0-30V-36Q0-38-3-38L-12-35') + R('cap', -4.5, -32, 9, 5, 1)],
    gloves: [38, () => R('l0', -18, -17, 36, 17, 2) + O('dark', 0, -13, 8, 2.6) + P('l1', 'M-5-13C-6-20-2-21-1-17C1-23 5-20 4-13Z') + R('label', -13, -7, 12, 4, 1)],
    timer: [20, () => P('eq', 'M-9 0L-7-16H7L9 0Z') + R('dark', -5.5, -13, 11, 6, 1) + P('glow-line', 'M-3-10H3') + O('btn', -3, -3.4, 1.5) + O('btn', 3, -3.4, 1.5)],
    herb: [30, function () { return '<g class="cg-sway">' + P('stem', 'M0-14C-1-22-6-26-9-30M0-14C1-24 5-28 8-33M0-14V-30') + [[-9, -28, -50], [-3, -22, -70], [8, -31, 40], [4, -22, 70], [0, -29, 0]].map(q => '<path class="cg-leaf" d="' + LEAF + '" transform="translate(' + q[0] + ' ' + q[1] + ')rotate(' + q[2] + ')scale(.8)"/>').join('') + '</g>' + P('pot', 'M-9-15H9L7 0H-7Z'); }],
    dishes: [32, function () { var s = '', i, k = some(2, 4); for (i = 0; i < k; i++) s += R('glass', -14 + i % 2, -5 - i * 5, 28, 4.4, 1.5); return s; }],
    box: [34, () => R('l2', -16, -15, 32, 15, 1.5) + R('l2', -17, -19, 34, 6, 1.5) + R('label', -10, -10, 13, 5, 1)]
  };
  S.decor = function (list) { // a different handful each time, at the given places
    var self = this, end = 0;
    list.sort((a, b) => a - b).forEach(function (x) {
      if (random() < .22) return;
      var k = any(Object.keys(DECOR)), w = DECOR[k][0] / 2; x += rnd(-5, 5); if (self.used[k] || x - w < end) return; self.used[k] = 1; end = x + w + 2;
      var i = self.it(DECOR[k][1](), x, BK); w = self.q(i, 'cg-sway'); var a = rnd(.7, 1.1), b = rnd(1.9, 2.7);
      if (w) self.amb((t) => { set(w, 'transform', 'rotate(' + n(1.6 * sin(t * a) + .9 * sin(t * b)) + ' 0 -14)'); });
    });
  };
  // wall and furniture. side: where the free wall is, 0 left, 1 right
  S.room = function (side, plain) {
    var x = side ? 285 : 72, k = plain ? 9 : some(0, 4), h = '', i, self = this, c;
    var cx = any([rnd(12, 44), rnd(250, 292)]), dr = some(2, 3);
    for (i = 0; i < dr; i++) h += R('wood-2', 4, 5 + i * 52 / dr, 60, 52 / dr - 3, 2) + P('handle', 'M27 ' + n(10 + i * 52 / dr) + 'H41');
    this.it(R('wood', 0, 0, 68, 58, 3) + h, cx, 230, { l: 'b' });
    this.it(P('metal-line', 'M0 230V290'), cx < 100 ? 338 : 8, 0, { l: 'b' });
    if (k < 2) { // shelf
      c = -44; h = ''; while (c < 40) { var w = rnd(9, 15), t = rnd(16, 32); h += any([R('l' + some(0, 3), c, -t, w, t, 2) + R('label', c + 2, -t * .6, w - 4, t * .3, 1), P('glass', 'M' + c + ' 0V' + n(-t * .7) + 'L' + n(c + w * .3) + ' ' + n(-t) + 'H' + n(c + w * .7) + 'L' + n(c + w) + ' ' + n(-t * .7) + 'V0Z') + P('l1', 'M' + n(c + 1) + '-1V' + n(-t * .4) + 'H' + n(c + w - 1) + 'V-1Z', ' opacity=".5"')]); c += w + rnd(3, 9); }
      this.it(h + R('wood', -54, 0, 108, 5, 2.5) + P('metal-line', 'M-38 5V12M38 5V12'), x + rnd(-6, 6), rnd(106, 114), { l: 'w' });
    } else if (k === 2) { // a window on the valley, in the evening
      this.it(R('sky', -46, -30, 92, 60, 4) + O('moon', rnd(-26, 28), -15, 4.5) + P('hill-2', 'M-45 6L-30-7L-17 1L0-14L17 0L30-9L45 4V28H-45Z') + P('hill', 'M-45 14L-26 6L-8 14L12 4L30 13L45 8V28H-45Z') +
        P('lights', 'M-36 20h.1M-27 17h.1M-20 23h.1M-9 19h.1M2 22h.1M9 16h.1M19 20h.1M27 23h.1M36 18h.1') + P('frame', 'M-46-30H46V30H-46ZM0-30V30') , x, rnd(100, 106), { l: 'w' });
    } else if (k === 3) { // a clock with no figures
      i = this.it(O('clock', 0, 0, 17) + P('tick', 'M0-14V-12M14 0H12M0 14V12M-14 0H-12') + '<path class="cg-hand h1" d="M0 1V-8"/><path class="cg-hand h2" d="M0 2V-12"/>', x + rnd(-20, 20), rnd(90, 98), { l: 'w' });
      var now = new Date(), m = now.getMinutes(); set(self.q(i, 'h1'), 'transform', 'rotate(' + ((now.getHours() % 12) * 30 + m / 2) + ')'); set(self.q(i, 'h2'), 'transform', 'rotate(' + m * 6 + ')');
    } else if (k === 4) { // drawing of a leaf, pinned up
      this.it(R('sheet', -20, -26, 40, 52, 2) + '<g transform="translate(0 16)scale(1.9)"><path class="cg-sketch" d="' + LEAF + 'M0 3V-15M0-5L-4-8M0-5L4-8M0-9L-3-12M0-9L3-12"/></g>', x + rnd(-24, 24), rnd(98, 106), { l: 'w', r: rnd(-2, 2) });
    }
  };
  S.lamp = function (it, cls) { // a small light that never settles into a beat
    var e = this.q(it, cls || 'cg-led'), next = 0, on = 1; if (e) this.amb((t) => { if (t > next) { on = !on; next = t + (on ? rnd(.5, 1.9) : rnd(.18, .7)); set(e, 'opacity', on ? 1 : .3); } });
  };
  S.fog = function (x, y) { // cold vapour: rolls out, drifts, thins. rate is this.vap.rate
    var self = this, pool = [], i, wait = 0; this.vap = { x: x, y: y, rate: 3 };
    for (i = 0; i < 12; i++) pool.push(this.it('<circle r="13" fill="url(#' + this.L.v.id + 'fog)"/>', 0, 0, { l: 'f', op: 0, age: 9, life: 1 }));
    this.amb((t, dt) => {
      wait -= dt;
      pool.forEach(function (p) {
        if (p.age < p.life) { p.age += dt; var u = min(1, p.age / p.life); p.x += p.vx * dt * (1 - u * .5); p.y += (p.vy + 22 * u) * dt * (p.y > 214 ? 0 : 1); p.sx = p.sy = .5 + u * 1.3; p.op = round100(sin(PI * min(1, u * 1.15)) * .9); if (p.sx > 1) p.sy = .8 + p.sx * .2; }
        else { p.op = 0; if (wait <= 0 && self.vap && self.vap.rate) { wait = rnd(.6, 1.5) / self.vap.rate; p.age = 0; p.life = rnd(1.3, 2.6); p.x = self.vap.x + rnd(-15, 15); p.y = self.vap.y; p.vx = rnd(-22, 22); p.vy = rnd(-22, -8); } }
      });
    });
  };
  // a tube; c is how far the cap is open
  S.tube = function (x, y, lv, o) {
    var i = this.it(P('glass', TUBE) + '<path class="cg-liquid"/>' + (o && o.col ? P('column', 'M-3.4-23H3.4V-12L1.6-8H-1.6L-3.4-12Z') : '') + P('cap', 'M0-2.5H10.4V.5H0Z'), x, y, { l: 't', g: [0, -19], lv: lv, c: 0, tip: 't' }), k;
    for (k in o) i[k] = o[k];
    var lq = i.e.childNodes[1], cap = i.e.lastChild;
    i.draw = function (i) { D(lq, liquid(i.lv)); move(cap, -5.2, -24, -112 * i.c); }; return i;
  };
  S.rack = function (x, k, o, gap) { // tubes in a rack; returns the tubes
    gap = gap || 13; var w = k * gap + 5, i, a = [];
    this.it(R('rack-2', -w / 2, -15, w, 13, 2), x, FR);
    for (i = 0; i < k; i++) a.push(this.tube(x + (i - (k - 1) / 2) * gap, FR - 2, o.lv === undefined ? rnd(.3, .6) : o.lv, o));
    this.it(R('rack', -w / 2, -11, w, 11, 2) + P('rack-line', 'M' + (4 - w / 2) + '-8H' + (w / 2 - 4)), x, FR, { l: 'f' });
    return a;
  };
  S.pip = function (x) { // pipette on its stand. Origin: the end of the tip
    this.it(R('metal2', -1.6, -66, 3.2, 64, 1) + R('dark', -11, -4, 22, 4, 2) + P('metal-line', 'M0-60H-7'), x + 9, BK);
    var i = this.it('<g>' + P('tip', 'M-.8 0H.8L2.7-14H-2.7Z') + '<path class="cg-liquid"/></g>' + P('metal2', 'M-1.7-12L-2.8-26H2.8L1.7-12Z') + '<g>' + P('btn', 'M-3.4-62.5H3.4V-59.5H-3.4Z') + P('metal-line2', 'M0-60V-52') + P('skin', 'M-3.6-62.6C-4.2-66 3.8-66.4 4.2-62.8Z') + '</g>' +
      P('eq', 'M-5-51Q-5-54-2-54H2Q5-54 5-51V-29Q5-25 2.8-25H-2.8Q-5-25-5-29Z') + R('dark', -2, -46, 4, 7, 1) + P('btn', 'M-5-51H5V-48.5H-5Z'), x, 205, { g: [0, -36], pl: 0, lv: 0, tp: 0, tip: 'p' }), c = i.e.childNodes;
    i.draw = function (i) { show(c[0], i.tp); set(c[2], 'transform', 'translate(0 ' + n(i.pl * 5) + ')'); show(c[2].lastChild, i.held); D(c[0].lastChild, i.lv > .02 ? 'M-.8 0H.8L' + n(.8 + 1.6 * i.lv) + ' ' + n(-12 * i.lv) + 'H' + n(-.8 - 1.6 * i.lv) + 'Z' : 'M0 0'); };
    return i;
  };
  S.tips = function (x) { this.it(R('l0', -19, -12, 38, 12, 2) + P('rack-line', 'M-15-8H15'), x, FR, { l: 'f' }); this.it(P('tipdots', 'M-15-13H15.1') + R('eq2', -18, -14, 36, 3, 1), x, FR); return { x: x, n: some(0, 3) }; };
  S.bin = function (x) { this.it(P('glass', 'M-11-22L-9 0H9L11-22Z') + P('tiplines', 'M-5-3L2-14M4-3L-3-12M0-2L6-10'), x, FR, { l: 'f' }); this.it(O('glass', 0, -22, 11, 2.4), x, FR); return { x: x }; };
  // pipette routines
  S.newTip = function* (p, box, r) { var x = box.x - 12 + 8 * (box.n++ % 4); yield this.go(p, x, 196, r * .3); yield this.go(p, x, 214, r * .3, .2); p.tp = 1; yield .07; yield this.go(p, x, 190, r, .26); };
  S.eject = function* (p, bin, r) {
    yield this.go(p, bin.x - 1, 190, r); yield this.tw(p, { pl: 1 }, .12); p.tp = 0; p.lv = 0;
    var t = this.it(P('tip', 'M-.8 0H.8L2.7-14H-2.7Z'), p.x, p.y, { l: 't', r: p.r }); this.tw(t, { y: FR - 3, r: rnd(-40, 40) }, .34); this.tw(p, { pl: 0 }, .2); yield .16;
  };
  S.suck = function* (p, tb, lv) { yield this.go(p, tb.x, tb.y - 32); this.tw(p, { pl: 1 }, .14); yield this.go(p, tb.x, tb.y - 5 - 6 * tb.lv, undefined, .24, 0); this.tw(tb, { lv: max(.12, tb.lv - .14) }, .4); this.tw(p, { lv: lv || .7 }, .4); yield this.tw(p, { pl: 0 }, .4); yield rnd(.04, .2); yield this.go(p, tb.x, tb.y - 34, undefined, .24, 0); };
  S.squirt = function* (p, tb) { yield this.go(p, tb.x, tb.y - 32); yield this.go(p, tb.x, tb.y - 12, undefined, .2, 0); this.tw(tb, { lv: min(.9, tb.lv + .2) }, .34); this.tw(p, { lv: 0 }, .3); yield this.tw(p, { pl: 1 }, .32); yield rnd(.03, .14); this.tw(p, { pl: 0 }, .3, .2); yield this.go(p, tb.x, tb.y - 34, undefined, .22, 0); };
  // a hinged lid: turns about its origin, so a hand on its free end follows the arc
  S.lid = function (html, x, y, open, g, l) { return this.it(html, x, y, { r: open, g: g, keep: 1, tip: 't', l: l || 'm' }); };
  S.shut = function* (k, lid, r, d) { yield* this.grab(k, lid); yield this.go(lid, lid.x, lid.y, r || 0, d || rnd(.45, .7), 0); yield .06; this.put(k); };
  // a screen on the wall. Everything on it is drawn in the same blues whatever the data
  S.screen = function (x, y, w, h, inner) { return this.it(P('metal-line', 'M0 ' + h / 2 + 'V' + (h / 2 + 9)) + R('bezel', -w / 2, -h / 2, w, h, 4) + R('dark', -w / 2 + 3.5, -h / 2 + 3.5, w - 7, h - 7, 2) + inner, x, y, { l: 'w' }); };
  S.plate = function (x, y, o) { // 96 wells. f: 0 lying on the bench, 1 held up to the light
    var i, h = '', it; for (i = 0; i < 8; i++) h += '<path class="cg-well" d="M-35 ' + (i * 3.4 + 2.6) + 'H35.1"/><path class="cg-well-on" d="M-35 ' + (i * 3.4 + 2.6) + 'H35.1"/>';
    it = this.it('<g>' + P('plate', 'M-38 0H38L41 29H-41Z') + h + '</g>' + P('plate2', 'M-41-6H41V-1Q41 0 40 0H-40Q-41 0-41-1Z'), x, y, { g: [-40, -5], f: 0, rows: [0, 0, 0, 0, 0, 0, 0, 0], tip: 't' });
    for (i in o) it[i] = o[i];
    var top = it.e.firstChild, side = it.e.lastChild, on = top.querySelectorAll('.cg-well-on');
    it.draw = function (it) { var s = mix(.6, 1.35, it.f); set(top, 'transform', 'translate(0 ' + n(-5.5 - 29 * s) + ')scale(1 ' + round100(s) + ')'); set(side, 'transform', 'scale(1 ' + round100(1 - .45 * it.f) + ')'); for (var k = 0; k < 8; k++) set(on[k], 'opacity', round100(it.rows[k] || it['r' + k] || 0)); };
    return it;
  };

  // ---------------------------------------------------------------- the scenes
  // stage: where the scene belongs. pre: seconds into it that make a good first picture.
  // play(s) puts the props out and returns the script, a generator that yields seconds to wait.
  var SCENES = {
    leaf: { stage: 'collapse', pre: 1.9, play(s) { // leaflets from a potted potato plant into labelled tubes
      var px = rnd(66, 76), k = some(1, 3), nodes = shuffle([[26, -62, 62], [30, -44, 88], [18, -82, 38], [33, -30, 105], [8, -92, 14], [-6, -84, -20]]), tubes, i;
      s.room(1); s.decor([330]);
      var stat = [[-26, -66, -58], [-31, -50, -84], [-20, -84, -34], [-12, -62, -40], [10, -64, 30], [-32, -36, -104], [14, -44, 66], [-12, -40, -62], [2, -74, 6], [-22, -30, -80], [18, -28, 84]];
      var plant = s.it('<g class="cg-sway">' + P('stem', 'M0-18C-2-40-4-62-6-86M0-18C4-44 6-66 8-92M-1-30C-12-44-22-54-28-66M1-30C12-42 20-52 28-62M0-24C-12-30-24-32-32-36M0-24C14-26 24-28 33-30M-3-60C-10-72-14-78-20-84M4-62C10-74 14-78 18-82') +
        stat.map(q => '<path class="cg-leaf' + (q[0] % 4 ? '' : '-2') + '" d="' + LEAF + '" transform="translate(' + q[0] + ' ' + q[1] + ')rotate(' + q[2] + ')scale(1.12)"/>').join('') +
        [[-6, -100], [3, -106], [11, -99]].map(q => '<g transform="translate(' + q + ')">' + P('petal', 'M0-5L1.7-1.7 5-1.2 2.4 1.4 3 5 0 3.2-3 5-2.4 1.4-5-1.2-1.7-1.7Z') + O('yolk', 0, .4, 1.5) + '</g>').join('') + P('stem', 'M8-92L3-101M8-92L11-96M8-92L-5-97') + '</g>' + P('pot', 'M-18-22H18L14 0H-14Z') + P('pot2', 'M-20-25H20V-19H-20Z'), px, BK + 3);
      var sway = s.q(plant, 'cg-sway'), kick = new Sp(1.6, .16), a1 = rnd(.6, .8), a2 = rnd(1.4, 1.9);
      var leaves = nodes.map(function (q) { return s.it('<path class="cg-leaf" d="' + LEAF + 'M0 0V-13"/>', px + q[0], BK + 3 + q[1], { r: q[2], r0: q[2], g: [0, -5], tip: 't', sx: 1.12, sy: 1.12 }); });
      s.amb((t, dt) => { var w = .7 * sin(t * a1) + .5 * sin(t * a2) + kick.step(0, 5, dt); set(sway, 'transform', 'rotate(' + round100(w) + ' 0 -20)'); });
      tubes = s.rack(268, 4, { lv: 0, w: 1 }, 19); tubes.forEach(function (t) { t.sx = 1.5; t.sy = 1.12; t.g = [0, -12]; s.big(t); });
      s.bx = 166;
      return function* () {
        var order = shuffle([0, 1, 2, 3]).slice(0, k), n1 = 0;
        for (i = 0; i < k; i++) {
          var tb = tubes[order[i]], reps = some(1, i ? 1 : 2);
          var tx = s.bx + rnd(38, 48), ty = rnd(196, 202);
          yield* s.grab(1, tb); var d = s.go(tb, tx, ty, -8); yield d * .45;
          var lf = leaves[n1++], p = s.grip(lf); s.see(p.x, p.y); yield s.hd(0, p.x, p.y);
          for (var j = 0; j < reps; j++) {
            if (j) { lf = leaves[n1++]; yield* s.grab(0, lf); }
            else { s.L.take(0, lf); yield .05; }
            s.see(lf); yield rnd(.1, .4); kick.d += 30; s.tw(lf, { r: lf.r + rnd(-20, 20) }, .2); yield s.go(lf, lf.x + 6, lf.y - 7, undefined, .22);
            if (random() < .35) { s.go(lf, s.bx - 26, 172, rnd(-15, 15)); yield .5; yield rnd(.4, .8); }
            yield s.go(lf, tb.x - 1, tb.y - 30, 180); s.tw(lf, { sx: .62, sy: .95 }, .2); s.put(0); lf.l = 't'; s.lay.h.insertBefore(lf.e, tb.e);
            yield s.tw(lf, { y: tb.y - 23 + j * 3, x: tb.x }, .2); s.stick(lf, tb, 0, (-23 + j * 3) / 1.12); lf.r = 180;
            if (reps > 1 && !j) s.hd(0, s.bx - 34, 180);
          }
          if (i === k - 1 || s.late(3)) { i = k; s.off(0); } else s.hd(0, 132, 176, .7);
          s.tw(tb, { c: 0 }, .3); yield s.go(tb, tb.hx, tb.hy, 0); s.put(1); yield rnd(.05, .2);
        }
        yield s.rest(1); yield* s.idle(rnd(.3, 1.6), [0, 1], { x: px + 20, y: 140 });
      }();
    } },

    grind: { stage: 'collapse', pre: 3.1, play(s) { // leaf ground under liquid nitrogen
      var mx = rnd(172, 180), dx = 262, i, g = { v: .12, p: 0 }, n0 = some(0, 1);
      s.room(some(0, 1)); s.decor([42, 326]); s.bx = mx + 8;
      var bowl = s.it(O('bowl-in', 0, -27, 27, 6.5) + '<ellipse class="cg-mash" cx="0" cy="-25" rx="20" ry="4.4"/>', mx, FR), mash = bowl.e.lastChild;
      bowl.draw = function () { fade(mash, min(1, .25 + g.v)); set(mash, 'rx', n(12 + 9 * g.v)); };
      s.it(P('bowl', 'M-27-27A27 6.5 0 0 0 27-27C27-13 19-6 13-3V0H-13V-3C-19-6-27-13-27-27Z') + P('glint2', 'M-19-15Q-16-9-11-6'), mx, FR, { l: 'f' });
      s.it(P('glass', 'M-21-5Q0 0 21-5L18-1Q0 1-18-1Z'), 104, FR, { l: 'f' });
      var lv = [0, 1, 2, 3].map(function (j) { return s.it('<path class="cg-leaf' + (j % 2 ? '-2' : '') + '" d="' + LEAF + '"/>', 92 + j * 8, FR - 3, { r: 60 + j * 14 - 30, g: [0, -9], tip: 't', l: 'm' }); });
      var pes = s.it(P('bowl', 'M-5-3Q-5 0 0 0Q5 0 5-3L3-32Q3-36 0-36Q-3-36-3-32Z'), mx + 9, FR - 21, { r: 38, g: [0, -28] });
      var dew = s.it(P('metal3', 'M-13 0V-27Q-13-32-7-34V-40H7V-34Q13-32 13-27V0Z') + P('glint2', 'M-8-5V-26') + P('btn', 'M-13-12H13V-8H-13Z') + P('lipfog', 'M-7-40H7V-43H-7Z'), dx, FR, { g: [0, -22], tip: 'w' });
      var pour = s.it(P('pour', 'M0 0'), 0, 0, { l: 'n', u: 0 });
      pour.draw = function (o) { if (o.u < .02) return D(o.e.firstChild, 'M0 0'); var a = dew.r * PI / 180, x = dew.x + 40 * sin(a) - 5 * cos(a), y = dew.y - 40 * cos(a) - 5 * sin(a), t = s.t * 19; D(o.e.firstChild, 'M' + xy(x, y) + 'Q' + xy(x - 5, y + 2) + ' ' + xy(mx + 2 + sin(t), 196)); set(o.e.firstChild, 'stroke-width', n(o.u * (3.6 + sin(t * 1.7) * .7))); };
      s.fog(mx, 190); s.vap.rate = .5;
      return function* () {
        s.off(1);
        for (i = 0; i < n0; i++) { var l = lv[i + 1]; yield* s.grab(0, l); yield s.go(l, mx - 4 + i * 6, 184, 170); s.put(0); l.l = 'm'; s.lay.m.insertBefore(l.e, bowl.e.nextSibling); yield s.tw(l, { y: FR - 26, r: 90, sx: .7, sy: .7 }, .2); }
        s.hd(0, mx - 27, 196); yield* s.grab(1, dew);
        yield s.go(dew, mx + 42, 186, -20); s.vap.rate = 3; yield s.go(dew, mx + 41, 190, -78, .5); s.tw(pour, { u: 1 }, .15); s.vap.rate = 9; s.see(mx, 194);
        yield rnd(.7, 1.3); if (random() < .4) { s.tw(pour, { u: 0 }, .15); yield s.go(dew, mx + 43, 187, -45, .3); yield s.go(dew, mx + 41, 190, -80, .3); s.tw(pour, { u: 1 }, .12); yield rnd(.4, .7); }
        s.tw(pour, { u: 0 }, .2); s.vap.rate = 5; yield s.go(dew, dew.hx, dew.hy, 0); s.put(1);
        yield* s.grab(1, pes); s.see(mx, 196);
        for (var b = some(1, 3); b-- && !s.late(1.2);) { // each bout has its own pace, direction and length
          var turns = some(3, 6), sp = rnd(.13, .2), dir = any([1, -1]), a = rnd(0, 6), e = rnd(7, 11), thump = random() < .35;
          if (thump) for (turns = some(2, 4); turns--;) { yield s.go(pes, mx + rnd(-6, 8), FR - 30, 22, .17, 0); yield s.go(pes, mx + rnd(-6, 8), FR - 19, 20, .11, 0); s.tw(g, { v: min(1, g.v + .09) }, .2); }
          else for (turns *= 2; turns--;) { a += dir * PI / 2 * rnd(.8, 1.2); yield s.tw(pes, { x: mx + 1 + e * cos(a), y: FR - 21 + 2.4 * sin(a), r: 25 + 9 * cos(a) }, sp * rnd(.85, 1.2)); if (turns % 2) { s.tw(g, { v: min(1, g.v + .06) }, .3); lv.forEach(function (q) { if (q.sx < 1) q.op = max(0, 1 - g.v * 1.5); }); } }
          if (s.vap) s.vap.rate = max(.8, s.vap.rate * .6); if (b) { s.roll = rnd(-4, 4); yield rnd(.15, .7); }
        }
        yield s.go(pes, mx + 9, FR - 21, 38, .3); s.put(1); s.off(1); yield* s.idle(rnd(.3, 1.4), [1], { x: mx, y: 190 });
      }();
    } },

    weigh: { stage: 'collapse', pre: 2.2, play(s) { // about a hundred milligrams, piece by piece
      var bx = rnd(262, 268), i, k = some(2, 4), lev = s.it('<g/>', 0, 0, { v: 0 });
      s.room(0); s.decor([44, 92]); s.bx = 188;
      s.it(P('glass', 'M-25-14V-62H25V-14Z') + R('metal3', -11, -19, 22, 3, 1.5) + R('metal2', -2, -17, 4, 6), bx, BK + 3);
      var bal = s.it(P('glass-line', 'M-25-62H25M-25-62V-14M25-62V-14M-19-56L-11-56') + P('eq', 'M-31 0L-28-14H28L31 0Z') + R('dark', -14, -10, 24, 6.5, 1.5) + R('glow', -12, -8.4, 20, 3.3, 1) + O('cg-led" fill="none', 0, 0, 0) + O('btn', 18, -6.5, 2), bx, BK + 3, { l: 'f' });
      var bar = s.q(bal, 'cg-glow'); bal.draw = function () { set(bar, 'width', n(max(.1, 20 * lev.v))); };
      s.it(P('glass', 'M-22-5Q0 0 22-5L19-1Q0 1-19-1Z'), 172, FR, { l: 'f' });
      var bits = []; for (i = 0; i < 6; i++) bits.push(s.it('<path class="cg-leaf' + (i % 2 ? '-2' : '') + '" d="M-4 0C-5-4 0-6 4-4C5-1 1 1-4 0Z"/>', 158 + i * 5.6, FR - 3 - (i % 2) * 2, { r: rnd(-40, 40) }));
      var tw = s.it(P('tong', 'M0 0L-1.5-15Q-2-30 0-34Q2-30 1.5-15Z'), 196, FR - 1, { r: 78, g: [0, -22], tip: 'p' });
      return function* () {
        s.off(0); yield* s.grab(1, tw);
        for (i = 0; i < k; i++) {
          var b = bits[i]; yield s.go(tw, b.x, b.y - 14, 24); yield s.go(tw, b.x, b.y - 1, 20, .2, 0); yield .08; s.lay.h.insertBefore(b.e, tw.e); s.stick(b, tw, 0, -1);
          var x = bx + rnd(-6, 6), y = BK + 3 - 20 - i * 1.2; yield s.go(tw, b.x + 4, 178, 10, .32);
          yield s.go(tw, bx - 2, 146, -30, .4, 0);
          yield s.go(tw, x, y - 1, -14, .36, 0); b.on = null; s.lay.m.appendChild(b.e);
          var v = min(.9, .2 + (i + 1) * .7 / k); s.tw(lev, { v: v + .09 }, .16); s.tw(lev, { v: v + .09 }, .16); yield .07;
          yield s.go(tw, bx - 4, 146, -30, .3, 0); s.tw(lev, { v: v }, .3); s.see(bx - 2, 206); yield rnd(.1, .55); if (s.late(2.4)) break; if (i < k - 1) yield s.go(tw, 196, 172, 26, .25);
        }
        s.see(bx, 206); yield s.go(tw, tw.hx, tw.hy, tw.hr); s.put(1); s.off(1); yield* s.idle(rnd(.4, 1.6), [0, 1], { x: bx, y: 200 });
      }();
    } },

    vortex: { stage: 'collapse', pre: 1.5, play(s) { // tubes shaken on a small mixer, checked at eye level
      var vx = rnd(218, 226), T = s.rack(288, 5, { lv: .5 }), k = some(2, 3), m = { v: 0 }, i;
      s.room(0); s.decor([44, 90, 130]); s.bx = 172;
      var mix_ = s.it(P('dark', 'M-10-27H10L8-22H-8Z') + P('eq', 'M-17 0Q-18-3-16-8L-12-20Q-11-23-8-23H8Q11-23 12-20L16-8Q18-3 17 0Z') + O('btn', 0, -8, 3.4) + O('led', 9, -8, 1.3), vx, FR); s.lamp(mix_); s.motor = m;
      s.amb((t) => { mix_.x = vx + (m.v ? sin(t * 97) * .5 * m.v : 0); });
      return function* () {
        s.off(0); var ord = shuffle([0, 1, 2, 3, 4]).slice(0, k);
        for (i = 0; i < k; i++) {
          var t = T[ord[i]]; yield* s.grab(1, t); s.go(t, vx + 6, 178, 6); yield .3; if (random() < .6) s.hd(0, vx - 17, 204); yield s.go(t, vx, FR - 25, 4);
          m.v = 1; var end = s.t + rnd(.8, 1.9), a = 0; s.see(vx, 188);
          while (s.t < end) { a += rnd(1.6, 2.6); yield s.tw(t, { x: vx + 1.8 * cos(a), r: 4 + 5 * sin(a), lv: .5 + .1 * sin(a * 1.7) }, .045); }
          m.v = 0; if (random() < .72) { yield s.go(t, vx + rnd(2, 10), 146, -6); s.see(t, -10); yield rnd(.3, .8); yield s.tw(t, { r: 24 }, .22); yield s.tw(t, { r: rnd(-14, -4) }, .26); yield rnd(.1, .4); }
          yield s.go(t, t.hx, t.hy - 16, 0); yield s.go(t, t.hx, t.hy, 0, .2, 0); s.put(1); if (s.late(2.6)) break;
        }
        s.off(0); s.off(1); yield* s.idle(rnd(.3, 1.3), [0, 1], { x: 280, y: 205 });
      }();
    } },

    pipette: { stage: 'search', pre: 2.6, play(s) { // tube to tube, a new tip in between
      s.room(some(0, 1)); s.decor([44]); var box = s.tips(118), bin = s.bin(156), A = s.rack(203, some(2, 3), { lv: .75, c: 1 }), B = s.rack(272, 5, { lv: .12, c: 1 }), p = s.pip(322), k = some(2, 3), i, r = rnd(6, 13);
      s.bx = 196; B.forEach(function (t) { t.lv = rnd(.05, .3); });
      return function* () {
        s.rest(0, 178); var o = shuffle([0, 1, 2, 3, 4]), src = any(A), every = some(1, 2);
        yield* s.grab(1, p); yield s.go(p, p.x - 14, 186, r); yield* s.newTip(p, box, r); if (random() < .5) s.hang(0);
        for (i = 0; i < k; i++) {
          yield* s.suck(p, src, rnd(.5, .85)); if (random() < .3) { s.go(p, p.x + 10, 166, r + 4); yield .3; s.see(p, -4); yield rnd(.3, .6); }
          yield* s.squirt(p, B[o[i]]); if (random() < .4) { p.lv = .3; yield* s.squirt(p, B[o[(i + 3) % 5]]); }
          if (s.late(3.8)) break;
          if (i < k - 1 && (i + 1) % every === 0) { yield* s.eject(p, bin, r); yield* s.newTip(p, box, r); }
        }
        yield* s.eject(p, bin, r); yield s.go(p, p.hx - 8, 188, 4); yield s.go(p, p.hx, p.hy, 0, .3); s.put(1); s.off(1); yield rnd(.2, .5);
      }();
    } },

    spin: { stage: 'search', pre: 2.2, play(s) { // spin columns, centrifuge, and the wait
      var cx = rnd(100, 106), T = s.rack(208, 5, { lv: .3, col: 1 }), k = some(1, 3), i, m = { v: 0, a: 0 };
      s.room(1); s.decor([266, 300, 334]); s.bx = 172;
      s.it(O('bowl-in', 0, -40, 37, 9) + O('rotor', 0, -38, 28, 6) + '<ellipse class="cg-slots" cx="0" cy="-38" rx="22" ry="4.2"/>' + O('metal2', 0, -39, 5, 2), cx, FR);
      var body = s.it(P('eq', 'M-46 0Q-49 0-49-4L-44-36Q-43-40-37-40A37 9 0 0 0 37-40Q43-40 44-36L55-31 57-4Q57 0 54 0Z') + R('dark', -26, -20, 34, 11, 2) + '<path class="cg-glow-line" d="M-22-14.5H3"' + LONG + '/>' + O('btn', 20, -14.5, 4) + O('led', 33, -14.5, 1.8) + P('btn', 'M45-35.5L53-31.8V-29.5L45-33Z'), cx, FR, { l: 'f' }); s.lamp(body);
      var lid = s.lid(P('lid', 'M0-3Q0-18 14-19H60Q74-18 74-3Q74 0 71 0H3Q0 0 0-3Z') + P('window', 'M18-16H56Q62-15 62-9H12Q12-15 18-16Z') + P('blur', 'M17-12.5H57'), cx - 37, FR - 32, -66, [70, -10]), blur = s.q(lid, 'cg-blur'), bar = { u: 0 };
      s.motor = m;
      s.amb((t, dt) => { m.a += m.v * dt * 60; body.x = cx + (m.v > .1 ? sin(t * 71) * .35 * m.v : 0); lid.x = body.x - 37; set(blur, 'stroke-dashoffset', n(-m.a % 26)); fade(blur, (.25 + .6 * min(1, m.v))); line(body, 'cg-glow-line', bar.u); });
      s.rest0 = [false, false]; return function* () {
        s.off(1); var o = shuffle([0, 1, 2, 3, 4]);
        for (i = 0; i < k; i++) { var t = T[o[i]]; yield* s.grab(0, t); var x = cx + [22, 8, -3, 14][i]; yield s.go(t, x, FR - 36 - 14, rnd(-6, 6)); yield s.go(t, x, FR - 25, 0, .22, 0); s.put(0); s.tw(t, { op: 0 }, .12); yield .04; }
        yield* s.shut(0, lid); yield s.hd(0, cx + 49, FR - 35); yield s.tw(s.H[0], { y: FR - 32 }, .1); yield s.tw(s.H[0], { y: FR - 38 }, .14);
        var w = rnd(1.6, 2.8); s.tw(m, { v: 1 }, 1.1); s.tw(bar, { u: 1 }, w + .4); s.off(0); s.see(cx, 180); yield .4; yield* s.idle(w, [0, 1], { x: cx, y: 180 });
        yield s.tw(m, { v: 0 }, .9); if (random() < .5) { yield* s.grab(0, lid); yield s.go(lid, lid.x, lid.y, -58, .5, 0); s.put(0); s.see(cx + 10, 180); yield s.off(0); yield rnd(.2, .6); }
      }();
    } },

    cycler: { stage: 'search', pre: 2.4, play(s) { // tube strips into the thermocycler, heated lid down
      var cx = rnd(98, 104), k = some(1, 2), i, bar = { u: 0 };
      s.room(1); s.decor([270, 304, 336]); s.bx = 172;
      s.it(P('eq2', 'M-40-30L-36-42H36L40-30Z') + P('bowl-in', 'M-33-32L-30-40H30L33-32Z') + P('holes', 'M-26-38.2H26.1M-28-34.6H28.1'), cx, FR);
      var body = s.it(P('eq', 'M-44 0Q-47 0-47-3L-44-28Q-43-31-40-31H40Q43-31 44-28L47-3Q47 0 44 0Z') + R('dark', -33, -25, 44, 19, 2) + '<path class="cg-glow-line" d="M-29-10V-21H-24V-13H-19V-17H-14V-21H-9V-13H-4V-17H1V-21H6"' + LONG + '/>' + O('btn', 21, -16, 3) + O('btn', 31, -16, 3) + O('led', 26, -7, 1.6), cx, FR, { l: 'f' }); s.lamp(body);
      var lid = s.lid(P('lid', 'M0 0H80V-6Q80-17 70-18H12Q0-17 0-6Z') + P('heat', 'M8-3H72V0H8Z') + O('btn', 40, -11, 6, 3.4), cx - 40, FR - 30, -64, [73, -10]);
      s.it(P('rack-2', 'M-34 0L-31-10H31L34 0Z') + P('holes', 'M-24-7H24.1'), 214, FR);
      var st = [0, 1].map(function (j) { return s.it('<g>' + [-19.2, -12.8, -6.4, 0, 6.4, 12.8, 19.2].map(x => P('glass', 'M' + (x - 2.7) + '-9L' + (x - 1) + ' 0H' + (x + 1) + 'L' + (x + 2.7) + '-9Z') + P('l1', 'M' + (x - 1.9) + '-5L' + (x - 1) + '-.6H' + (x + 1) + 'L' + (x + 1.9) + '-5Z')).join('') + '</g>' + R('cap', -23, -11.5, 46, 3, 1.5), 212 + j * 5, FR - 2 - (1 - j) * 5, { g: [0, -11], tip: 't' }); });
      s.amb(() => { line(body, 'cg-glow-line', bar.u); });
      s.rest0 = [false, false]; return function* () {
        s.off(1);
        for (i = 0; i < k; i++) {
          var t = st[k - 1 - i ? 1 : i]; if (k === 1) t = any(st); else t = st[1 - i]; yield* s.grab(0, t); if (random() < .5) { yield s.go(t, 168, 172, rnd(-8, 8)); s.see(t, -4); yield rnd(.3, .8); }
          if (random() < .4) { s.hd(1, s.H[0].x - s.X + 14, 168); yield .45; yield s.tw(s.H[1], { y: 173 }, .09); yield s.tw(s.H[1], { y: 166 }, .12); s.off(1); }
          var y = FR - 33 + i * 3; yield s.go(t, cx + 3, y - 14, -4); yield s.go(t, cx, y, 0, .28, 0); s.put(0); s.lay.m.insertBefore(t.e, lid.e); yield rnd(.04, .2);
        }
        yield* s.shut(0, lid); yield s.hd(0, cx + 47, FR - 42); if (random() < .6) { yield s.hd(0, cx + 24, FR - 58); yield s.tw(s.H[0], { y: FR - 54 }, .1); yield .1; }
        var w = rnd(1.8, 3.4); s.tw(bar, { u: rnd(.5, 1) }, w + .6); s.off(0); s.see(cx, 200); yield* s.idle(w, [0, 1], { x: cx, y: 200 });
      }();
    } },

    plate: { stage: 'search', pre: 2.2, play(s) { // twelve channels at a time into a 96-well plate
      var px = rnd(262, 270), tx = 160, k = some(2, 4), i, first = some(0, 3), pl = s.plate(px, FR), j;
      for (j = 0; j < first; j++) pl.rows[j] = 1;
      s.room(some(0, 1)); s.decor([48, 92]); s.bx = 196;
      s.it(P('eq2', 'M-44-13H44L41-9H-41Z') + P('l1', 'M-41-12H41L40-10H-40Z'), tx, FR); s.it(P('eq', 'M-44-10H44L41 0H-41Z'), tx, FR, { l: 'f' });
      var T = '', L_ = ''; for (j = 0; j < 12; j++) { var x = -35 + j * 6.36; T += 'M' + n(x - .6) + ' 0h1.2l1.3-10h-3.8Z'; L_ += 'M' + n(x - .6) + ' 0h1.2l.7-6h-2.6Z'; }
      var mc = s.it(P('tip', T) + P('liquid', L_) + R('eq2', -39, -20, 78, 11, 2) + R('dark', -36, -17, 72, 2.4, 1) + P('eq', 'M-7-20L-5-28V-52Q-5-55-2-55H2Q5-55 5-52V-28L7-20Z') + '<g>' + P('btn', 'M-3.4-63H3.4V-60H-3.4Z') + P('metal-line2', 'M0-60V-54') + '</g>' + P('btn', 'M-5-52H5V-49.5H-5Z'), tx, FR - 9, { g: [0, -38], lv: 0, pl: 0, tip: 'p' }), c = mc.e.childNodes;
      mc.draw = function (o) { fade(c[1], o.lv); set(c[5], 'transform', 'translate(0 ' + n(o.pl * 5) + ')'); };
      return function* () {
        s.off(0); yield* s.grab(1, mc);
        for (i = 0; i < k; i++) {
          if (i) { yield s.go(mc, tx, FR - 26, 0); s.tw(mc, { pl: 1 }, .15); yield s.go(mc, tx, FR - 9, 0, .22, 0); } else yield s.tw(mc, { pl: 1 }, .15);
          s.tw(mc, { lv: 1 }, .35); yield s.tw(mc, { pl: 0 }, .4); yield rnd(.03, .2); yield s.go(mc, tx + 2, FR - 32, 0, .3, 0);
          if (random() < .3) { s.see(mc, 0); s.roll = 5; yield rnd(.2, .5); s.roll = 0; }
          var row = first + i, y = FR - 21.5 + row * 2.05; yield s.go(mc, px, y - 16, 0); yield s.go(mc, px, y, 0, .22, 0); var up = {}; up['r' + row] = 1; s.tw(pl, up, .3); s.tw(mc, { lv: 0 }, .25); yield s.tw(mc, { pl: 1 }, .26); yield rnd(.03, .16); s.tw(mc, { pl: 0 }, .3, .2); yield s.go(mc, px - 3, y - 18, 0, .26, 0);
          if (i === 0 && random() < .6) s.hang(0); if (s.late(1.8)) break;
        }
        yield s.go(mc, tx, FR - 24, 0); yield s.go(mc, tx, FR - 9, 0, .25, 0); s.put(1); s.off(1); yield* s.idle(rnd(.3, 1), [0, 1], { x: px, y: 205 });
      }();
    } },

    sequencer: { stage: 'search', pre: 2.0, play(s) { // a cartridge in, the hatch down, the run begins
      var cx = rnd(66, 74), i, run = { u: 0 }, rowsY = [-64, -58.5, -53, -47.5, -42], h = '';
      s.room(1); s.decor([262, 296, 332]); s.bx = 176;
      rowsY.forEach(function (y, j) { h += '<path class="cg-reads cg-r' + j % 3 + '" d="M-24 ' + y + 'H24" stroke-dasharray="' + any(['7 2 3 2 5 2', '4 2 8 2 3 2', '3 2 3 2 9 2']) + '"/>'; });
      var tow = s.it(P('eq2', 'M30-37H88V-30H30Z') + P('bowl-in', 'M37-36H81L79-31H39Z') + P('eq', 'M-36 0Q-38 0-38-3V-76Q-38-82-32-82H26Q33-82 33-75V0Z') + R('dark', -28, -71, 56, 35, 3) + '<g class="cg-rows">' + h + '</g>' + R('strip', -28, -27, 56, 3, 1.5) + P('vent', 'M-26-14H-4M-26-9H-4'), cx, FR), rs = tow.e.querySelectorAll('.cg-reads'), strip = s.q(tow, 'cg-strip'), sp = [rnd(9, 13), rnd(12, 17), rnd(7, 11), rnd(14, 19), rnd(10, 13)];
      var deck = s.it(P('eq', 'M33 0V-30H86Q91-30 91-26L93-3Q93 0 90 0Z') + R('dark', 42, -19, 26, 5, 2) + O('led', 80, -16.5, 2), cx, FR, { l: 'f' }); s.lamp(deck);
      s.amb((t) => { rs.forEach(function (e, j) { set(e, 'stroke-dashoffset', n(-t * sp[j] % 63)); fade(e, run.u); }); fade(strip, .45 + .35 * sin(t * 1.3) * sin(t * .37)); });
      var lid = s.lid(P('lid', 'M0 0H56V-4Q56-9 50-9H6Q0-9 0-4Z') + P('window', 'M9-6.5H45V-3H9Z'), cx + 33, FR - 30, -78, [50, -5]);
      s.it(P('eq2', 'M-27 0L-24-6H24L27 0Z'), 226, FR);
      var car = s.it(R('l0', -17, -15, 34, 15, 2) + R('l1', -13, -12, 17, 5, 1) + R('label', 7, -12, 7, 9, 1) + P('mark-thin', 'M-13-4H3'), 226, FR - 5, { g: [4, -14], tip: 't' });
      s.rest0 = [false, false]; return function* () {
        s.off(1); if (random() < .5) { yield* s.grab(0, car); } else { yield* s.grab(0, car); yield s.go(car, 180, 180, rnd(-10, 10)); s.see(car, -6); yield rnd(.3, .9); if (random() < .5) { yield s.tw(car, { r: rnd(8, 16) }, .25); yield s.tw(car, { r: 0 }, .25); } }
        yield s.go(car, cx + 60, FR - 50, 0); yield s.go(car, cx + 60, FR - 21, 0, rnd(.35, .6), 0); s.put(0); s.lay.m.insertBefore(car.e, lid.e); s.see(cx + 60, 185); yield .1;
        yield* s.shut(0, lid); var y = FR - 50;
        for (i = some(1, 3); i--;) { var x = cx + rnd(6, 20); yield s.hd(0, x + 4, y + rnd(-6, 6), .3); yield s.tw(s.H[0], { x: x + s.X }, .09); yield s.tw(s.H[0], { x: x + s.X + 5 }, .12); yield rnd(.05, .3); if (!i) s.tw(run, { u: 1 }, .6); }
        s.off(0); s.see(cx, 160); yield* s.idle(rnd(2, 3.6), [0, 1], { x: cx, y: 160 });
      }();
    } },

    drop: { stage: 'score', pre: 3.4, play(s) { // one drop on the pedestal of the small spectrophotometer
      var dx = rnd(262, 268), box = s.tips(104), T = s.rack(158, 4, { lv: .5, c: 1 }), p = s.pip(326), u = { u: 0 }, r = rnd(6, 12), k = some(1, 2), i;
      s.room(1, 1); s.bx = 196;
      var pk = some(-3, 3), scr = s.screen(70, 100, 88, 58, P('axis', 'M-34-19V19H36') + '<path class="cg-curve c0" d="M-33 12C-25 8-22 10-16 8C-8 4-8 ' + (-12 + pk) + ' 0 ' + (-12 + pk) + 'C9 ' + (-12 + pk) + ' 8 14 17 16C24 17 28 17 34 17"' + LONG + '/>');
      s.it(P('eq', 'M-17 0Q-19 0-19-3L-17-12Q-16-14-13-14H15Q18-14 19-11L21-3Q21 0 18 0Z') + R('metal2', -8, -18, 6, 5, 1) + O('led', 12, -7, 1.6), dx, FR);
      var arm = s.lid(P('lid', 'M0-3H-26Q-30-3-30 1V4H-24L-22 2H0Z'), dx + 15, FR - 18, 58, [-26, -1]), dro = s.it(O('drop', 0, 0, 2.3), dx - 5, FR - 19.5, { op: 0 });
      s.amb(() => { line(scr, 'c0', u.u); });
      return function* () {
        s.off(0); yield* s.grab(1, p); yield s.go(p, p.x - 14, 186, r); yield* s.newTip(p, box, r);
        for (i = 0; i < k; i++) {
          yield* s.suck(p, T[(i * 2 + pk + 4) % 4], .35); yield s.go(p, dx - 6, FR - 34); yield s.go(p, dx - 5, FR - 21, undefined, .3, 0); s.tw(p, { pl: 1, lv: 0 }, .3); yield .12; dro.op = 1; yield .25; s.tw(p, { pl: 0 }, .2);
          s.go(p, dx + 34, 180, 14); if (i) s.tw(u, { u: 0 }, .3); yield .2; yield* s.grab(0, arm); yield s.go(arm, arm.x, arm.y, 0, .5, 0); dro.op = 0; s.put(0); s.hd(0, 196, 186); s.tw(u, { u: 1 }, rnd(1, 1.6)); s.see(70, 100); yield rnd(1.2, 2);
          if (s.late(4)) break;
          if (i < k - 1) { yield* s.grab(0, arm); yield s.go(arm, arm.x, arm.y, 58, .4, 0); s.put(0); s.off(0); }
        }
        s.off(0); yield s.go(p, p.hx - 8, 188, 4); p.tp = 0; yield s.go(p, p.hx, p.hy, 0, .3); s.put(1); s.off(1); yield* s.idle(rnd(.2, 1), [0, 1], { x: 70, y: 100 });
      }();
    } },

    reader: { stage: 'score', pre: 2.4, play(s) { // plate into the reader, then up against the light
      var bx = 76, out = bx + 100, i, sw = { x: 0, v: 0 }, k = some(1, 2), L_ = rnd(266, 274);
      s.room(1, 1); s.decor([330]); s.bx = 196;
      s.it(P('cone', 'M-9 0H9L46 92H-46Z', ' fill="url(#' + s.L.v.id + 'cone)"') + P('metal-line', 'M0-26V-10') + P('shade', 'M-6-11H6L15 1H-15Z') + O('bulb', 0, 1, 9, 2.4), L_, 80, { l: 'w' });
      var tray = s.it(R('metal3', -48, -5, 96, 4, 1.5) + R('dark', -48, -1, 40, 1.5), out, FR - 5), pl = s.plate(268, FR, { rows: [1, 1, 1, 1, 1, 1, 1, 1] });
      var body = s.it(P('eq', 'M-50 0Q-53 0-53-4V-44Q-53-50-47-50H42Q50-50 51-42L53-4Q53 0 50 0Z') + R('dark', -42, -42, 70, 13, 3) + R('beam', -5, -40, 10, 9, 2) + P('vent', 'M-40-8H-18M-40-12H-18') + O('btn', 38, -36, 3.2) + O('led', 38, -27, 1.6), bx, FR, { l: 'f' }), beam = s.q(body, 'cg-beam'); s.lamp(body); s.motor = sw;
      s.amb((t) => { fade(beam, sw.v); set(beam, 'transform', 'translate(' + n(-7 + 27 * sin(sw.x)) + ')'); });
      return function* () {
        var gl = [-40, -4], gr = [40, -4], both;
        yield* s.grab2(pl, gl, gr); if (random() < .4) { s.tw(pl, { f: .5 }, .4); yield s.go(pl, 212, 180, rnd(-6, 6)); yield rnd(.3, .7); s.tw(pl, { f: 0 }, .4); }
        yield s.go(pl, out + 2, FR - 30, 0); yield s.go(pl, out, FR - 9, 0, .35, 0); s.put(0); s.put(1); pl.l = 'm'; s.off(0); s.off(1); yield .3;
        var d = rnd(.8, 1.1); s.tw(tray, { x: bx }, d); s.tw(pl, { x: bx }, d); s.see(bx + 20, 200); yield d; sw.v = .8; var w = rnd(.9, 1.7); s.tw(sw, { x: sw.x + w * rnd(3, 4.4) }, w); yield* s.idle(w, [0, 1], { x: bx, y: 180 }); sw.v = 0;
        d = rnd(.7, 1); s.tw(tray, { x: out }, d); s.tw(pl, { x: out }, d); yield d; if (random() < .8) {
          yield* s.grab2(pl, gl, gr); s.tw(pl, { f: 1 }, .8); yield s.go(pl, L_, 154, rnd(-4, 4), .8); s.see(pl, -24);
          for (i = 0; i < k + 1; i++) { yield s.tw(pl, { r: rnd(-9, 9), y: 153 + rnd(-5, 5), f: rnd(.75, 1.05) }, rnd(.35, .6)); yield rnd(.2, .7); if (s.late(1.4)) break; }
          s.tw(pl, { f: 0 }, .7); yield s.go(pl, 262, FR, 0, .8); s.put(0); s.put(1);
        }
        s.off(0); s.off(1); yield rnd(.3, .6);
      }();
    } },

    qpcr: { stage: 'score', pre: 4.2, play(s) { // round rotor on the bench, curves drawing on the wall screen
      var cx = rnd(98, 104), T = s.rack(176, 3, { lv: .3 }, 12), k = some(1, 2), i, m = { v: 0, a: 0 }, u = { u: 0 }, h = '', off = rnd(-4, 4), mx = 292;
      s.room(1, 1); s.decor([252, 330]); s.bx = 178;
      for (i = 0; i < 5; i++) { var x = -30 + i * 8 + off; h += '<path class="cg-curve c' + i + '" d="M-50 24H' + n(x) + 'C' + n(x + 14) + ' 24 ' + n(x + 12) + ' ' + (-17 + i * 2) + ' ' + n(x + 28) + ' ' + (-18 + i * 2) + 'H52"' + LONG + '/>'; }
      var scr = s.screen(mx, 104, 122, 72, P('axis', 'M-51-28V27H53') + P('grid', 'M-51 12H53M-51-3H53M-51-18H53') + h), lag = [0, 1, 2, 3, 4].map(() => rnd(0, .16));
      s.it(O('bowl-in', 0, -38, 36, 9) + O('rotor', 0, -36, 27, 6) + '<ellipse class="cg-slots" cx="0" cy="-36" rx="22" ry="4.4"/>', cx, FR);
      var body = s.it(P('eq', 'M-40-38A40 10 0 0 0 40-38L43-5Q43 0 38 0H-38Q-43 0-43-5Z') + O('window', 0, -13, 9, 7) + O('beam', 0, -13, 5, 4) + O('led', 26, -12, 1.8), cx, FR, { l: 'f' }), beam = s.q(body, 'cg-beam'); s.lamp(body);
      var lid = s.lid(P('lid2', 'M0 0Q2-17 36-18Q70-17 72 0Q36 9 0 0Z') + P('blur', 'M14-7Q36-1 58-7'), cx - 36, FR - 39, -66, [68, -5]), blur = s.q(lid, 'cg-blur');
      s.motor = m;
      s.amb((t, dt) => { m.a += m.v * dt * 60; set(blur, 'stroke-dashoffset', n(-m.a % 26)); fade(blur, .2 + .6 * m.v); fade(beam, m.v * (.5 + .3 * sin(t * 2.3) * sin(t * 5.1))); for (var j = 0; j < 5; j++) line(scr, 'c' + j, clamp((u.u - lag[j]) / .84, 0, 1)); });
      s.rest0 = [false, false]; return function* () {
        s.off(1);
        for (i = 0; i < k; i++) { var t = T[(i * 2 + k) % 3]; yield* s.grab(0, t); var x = cx + 20 - i * 14; yield s.go(t, x, FR - 48, rnd(-6, 6)); yield s.go(t, x, FR - 24, 0, .22, 0); s.put(0); s.tw(t, { op: 0 }, .12); }
        yield* s.shut(0, lid); s.tw(m, { v: 1 }, .9); s.off(0); s.see(mx - 20, 104); var w = rnd(3, 4.6); s.tw(u, { u: 1 }, w); yield rnd(.4, .9);
        var z = some(0, 2); if (z) { yield s.hd(1, mx - 48 + rnd(0, 8), 126); s.see(mx - 40, 108); for (i = z; i--;) { yield s.tw(s.H[1], { x: mx + rnd(-52, -34) + s.X, y: rnd(112, 130) }, rnd(.4, .7)); yield rnd(.2, .5); } s.off(1); }
        yield* s.idle(max(.5, w - 2 - z * .5), [0, 1], { x: mx, y: 104 });
      }();
    } },

    type: { stage: 'write', pre: 1.4, play(s) { // typing, with the lines coming up on the screen
      var mx = 290, h = '', i, u = {}, ln = [], kx = rnd(184, 190), H = s.H;
      for (i = 0; i < 7; i++) { ln.push(rnd(40, 88)); h += '<path class="cg-text t' + i + '" d="M-48 ' + (-22 + i * 7.6) + 'h' + n(ln[i]) + '"' + LONG + '/>'; u['l' + i] = 0; }
      s.room(1, 1); s.decor([40, 84, 124]); s.bx = kx; var scr = s.screen(mx, 104, 122, 72, h + P('caret', 'M0-3V3')), car = scr.e.lastChild, cur = some(0, 3); for (i = 0; i < cur; i++) u['l' + i] = 1;
      s.it(P('eq2', 'M-39 0L-34-11H34L39 0Z') + P('keys', 'M-31-8.4H31.1M-33-5H33.1M-35-1.9H35.1'), kx, FR);
      var mouse = s.it(P('eq', 'M-6 0Q-7-8 0-8.5Q7-8 6 0Z'), 252, FR, { g: [0, -8], keep: 1, tip: 'n' });
      s.amb((t) => { for (var j = 0; j < 7; j++) line(scr, 't' + j, u['l' + j]); var c = min(cur, 6); move(car, -46 + ln[c] * u['l' + c], -22 + c * 7.6); set(car, 'opacity', t % 1.13 < .7 ? 1 : .15); });
      function* burst(k) { var a = 0; while (k--) { var q = random() < .8 ? a = 1 - a : a, x = kx + (q ? rnd(8, 26) : rnd(-26, -8)), d = rnd(.06, .1); s.hd(q, x, 199, d, 0, q ? 118 : 62); yield d; yield s.hd(q, x, 204, .05, 0, q ? 118 : 62); if (random() < .14) yield rnd(.08, .3); } }
      return function* () {
        s.see(kx, 205); s.hd(0, kx - 16, 200, .45, undefined, 62); yield s.hd(1, kx + 16, 200, .5, undefined, 118);
        for (var b = some(2, 5); b-- && !s.late(1);) {
          var k = some(6, 13), up = {}, c = min(cur, 6); up['l' + c] = 1; s.tw(u, up, k * .135); s.see(random() < .55 ? { x: mx - 20, y: 104 } : { x: kx, y: 205 }); yield* burst(k); yield s.tw(u, up, .12); if (cur < 6) cur++;
          var z = random(); if (z < .3) { s.see(mx - 10, 100); yield rnd(.4, 1); } else if (z < .5) { yield* s.grab(1, mouse); s.see(mx, 104); yield s.go(mouse, 252 + rnd(-8, 9), FR + rnd(-3, 1), 0, .35, 0); yield rnd(.2, .5); s.put(1); yield s.hd(1, kx + 16, 200, 0, undefined, 118); } else if (z < .62) { s.see(mx, 100); yield s.hd(1, s.L.headX - s.X + 9, s.L.headY + 23); yield rnd(.4, 1); yield s.hd(1, kx + 16, 200, 0, undefined, 118); }
        }
        s.off(0); s.off(1); yield* s.idle(rnd(.3, 1.4), [0, 1], { x: mx, y: 104 });
      }();
    } },

    notebook: { stage: 'write', pre: 1.8, play(s) { // notes by hand, with a look at the tubes now and then
      var nx = rnd(196, 204), T = s.rack(110, some(3, 5), {}), i, u = {}, h = '', fl = { a: 0 }, w = [];
      s.room(some(0, 1)); s.decor([42, 296, 332]); s.bx = nx - 18;
      for (i = 0; i < 5; i++) { w.push(rnd(16, 27)); h += '<path class="cg-ink t' + i + '" d="M' + (5 + i * .3) + ' ' + (-13 + i * 2.7) + 'q2-1.6 4 0t4 0t4 0t4 0t4 0' + (w[i] > 22 ? 't4 0' : '') + '"' + LONG + '/>'; u['l' + i] = 0; }
      var bk = s.it(P('cover', 'M-40 1L-36-17H36L40 1Z') + P('page', 'M-37-1L-33.5-16Q-14-19 0-15.5Q14-19 33.5-16L37-1Q15-4 0 0Q-15-4-37-1Z') + P('fold2', 'M0-15.5V0') + '<g transform="translate(-18-4)scale(.62 .5)"><path class="cg-sketch2" d="' + LEAF + 'M0 3V-14"/></g>' + P('ink', 'M-31-12H-25M-31.5-9H-26M-12-12H-4M-12-9H-5M-13-6H-5') + h + '<path class="cg-page fl" d="M0 0"/>', nx, FR), flip = s.q(bk, 'fl');
      bk.draw = function () { for (var j = 0; j < 5; j++) line(bk, 't' + j, u['l' + j]); D(flip, fl.a > .01 && fl.a < .99 ? (function () { var a = PI * fl.a, x = 35 * cos(a), y = -26 * sin(a); return 'M0 0Q' + xy(x * .4, y * .7 - 3) + ' ' + xy(x, y - 1) + 'L' + xy(x * .94, y - 15) + 'Q' + xy(x * .4, y * .7 - 18) + ' 0-15.5Z'; })() : 'M0 0'); };
      var pen = s.it(P('btn', 'M-1.6-5L-1.8-27H1.8L1.6-5Z') + P('dark', 'M0 0L-1.6-5H1.6Z'), nx + 54, FR - 1, { r: 82, g: [0, -11], tip: 't' });
      return function* () {
        s.rest(0, nx - 38); yield* s.grab(1, pen); var ln = 0, left = some(3, 6);
        while (left-- && !s.late(1)) {
          var y = FR - 13 + ln * 2.7, up = {}, d = rnd(.7, 1.1), end = s.t + d, x0 = nx + 6; up['l' + ln] = 1; yield s.go(pen, x0, y, 30, .28); s.tw(u, up, d); s.see(nx + 16, y);
          while (s.t < end) { var q = 1 - (end - s.t) / d; yield s.tw(pen, { x: x0 + w[ln] * q, y: y + rnd(-1.6, 1.2), r: 30 + rnd(-3, 3) }, .06); }
          s.tw(u, up, .1); ln++; var z = random();
          if (left && ln > 4 || (left > 1 && ln > 2 && z < .18)) { yield s.go(pen, nx + 44, 190, 30); yield s.hd(0, nx + 32, 203); s.tw(fl, { a: 1 }, .7); yield s.hd(0, nx - 32, 203, .7, 24); var no = {}; for (i = 0; i < 5; i++) no['l' + i] = 0; Object.assign(u, no); u.$t = {}; fl.a = 0; ln = 0; }
          else if (z < .55) { yield s.go(pen, nx + 28, 188, 36); s.see(110, 195); yield rnd(.4, .9); if (random() < .4) { yield* s.grab(0, any(T)); var t = s.H[0].it; yield s.go(t, nx - 70, 160, 6); s.see(t, -10); yield rnd(.4, .8); yield s.go(t, t.hx, t.hy, 0); s.put(0); s.rest(0, nx - 38); } }
          else if (z < .7) { yield s.go(pen, s.L.headX - s.X + 14, s.L.headY + 32, 60); s.see(rnd(240, 320), 90); yield rnd(.5, 1); }
          if (left > 0 && ln > 4) ln = 4;
        }
        yield s.go(pen, pen.hx, pen.hy, pen.hr); s.put(1); s.off(1); s.off(0); yield rnd(.2, .7);
      }();
    } },

    store: { stage: 'write', pre: 1.6, play(s) { // the labelled tubes go into a freezer box
      var T = s.rack(142, 5, { lv: .4 }), bx = rnd(226, 231), k = some(2, 4), i;
      s.room(some(0, 1)); s.decor([42, 88]); s.bx = 194;
      s.it(P('box-in', 'M-33-15L-29-25H29L33-15Z') + P('grid2', 'M-31-20H31M-15-25L-17-15M0-25V-15M15-25L17-15'), bx, FR);
      s.it(P('l0', 'M-34-17H34V-2Q34 0 32 0H-32Q-34 0-34-2Z') + R('label', -13, -12, 26, 7, 1) + P('mark-dark', 'M-9-8.5H5'), bx, FR, { l: 'f' });
      var lid = s.it(P('l0', 'M-36 0V-10L-31-17H31L36-10V0Z') + P('hi', 'M-36-10H36L31-17H-31Z'), 304, FR, { g: [0, -14], tip: 't' }); s.fog(bx, 196); s.vap.rate = .7;
      return function* () {
        var o = shuffle([0, 1, 2, 3, 4]), slots = shuffle([-23, -8, 8, 23]);
        for (i = 0; i < k; i++) {
          var t = T[o[i]], kk = 0, dx = bx + slots[i]; yield* s.grab(0, t); if (random() < .4) { yield s.go(t, 178, 168, rnd(-10, 10)); s.see(t, -10); yield rnd(.25, .6); }
          if (i === 0) s.off(1); yield s.go(t, 198, 172, 4); // from one hand to the other
          var g = s.grip(t, [0, -10]); yield s.hd(1, g.x, g.y, .35); s.L.take(1, t, [0, -10]); yield .06; s.put(0); s.hd(0, i < k - 1 ? T[o[i + 1]].x : 160, i < k - 1 ? 186 : 200, .8);
          yield s.go(t, dx, FR - 24, 0); yield s.go(t, dx, FR - 4, 0, .24, 0); t.l = 't'; s.put(1); t.hx = dx; if (s.late(2.4)) break;
        }
        s.off(0); yield* s.grab(1, lid); yield s.go(lid, bx, FR - 40, 0); s.vap.rate = 0; lid.l = 'f'; yield s.go(lid, bx, FR - 13, 0, .35, 0); s.put(1); yield s.tw(s.H[1], { y: 196 }, .15); s.off(1); yield* s.idle(rnd(.3, 1.2), [0, 1], { x: bx, y: 200 });
      }();
    } }
  };
  S.big = function (t) { // sampling tube: wide, empty, with a blank label
    t.e.insertBefore(group(R('label', -3.6, -12, 7.2, 7, 1), null), t.e.childNodes[1]);
  };

  window.VMLoader = {
    mount: function (element, options) {
      var l = new Loader(element, options || {}), api = {};
      ['setStage', 'progress', 'finish', 'fail', 'reset', 'destroy'].forEach(function (m) { api[m] = (a, b) => l[m](a, b); });
      if (options && options._debug) api._ = l;
      return api;
    }
  };
})();
