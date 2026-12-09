/* Obsidian brain: a glass brain built as a neural network, with gold
   signals firing along its connections. Shared by the startup loader
   and the in-app "working" overlay.  window.NeuralBrain(canvas) -> {start, stop} */
(function (global) {
  'use strict';

  var GOLD = '236,180,40';      // logo gold #ECB428
  var BONE = '237,234,227';
  var ASH  = '142,140,147';

  // Cloud-like brain (echoes the logo): union of circles, normalised 0..1
  var LOBES = [
    [0.24, 0.47, 0.17], [0.33, 0.33, 0.17],                       // frontal
    [0.50, 0.27, 0.19], [0.66, 0.30, 0.17],                       // parietal
    [0.79, 0.43, 0.14],                                           // occipital
    [0.50, 0.45, 0.22], [0.36, 0.52, 0.17], [0.65, 0.50, 0.18],   // core
    [0.42, 0.63, 0.14], [0.57, 0.63, 0.13],                       // temporal
    [0.76, 0.64, 0.10],                                           // cerebellum
    [0.640, 0.720, 0.050], [0.637, 0.745, 0.047], [0.634, 0.770, 0.044],   // brainstem:
    [0.631, 0.795, 0.041], [0.628, 0.820, 0.038], [0.625, 0.845, 0.035]    // closely spaced = smooth taper
  ];

  // faint sulci so the shape reads as a brain: lateral fissure, central sulcus
  var SULCI = [
    [[0.30, 0.57], [0.42, 0.50], [0.52, 0.53], [0.63, 0.48]],
    [[0.55, 0.11], [0.52, 0.22], [0.56, 0.31], [0.52, 0.42]]
  ];

  function bounds() {
    var b = { x0: 1, x1: 0, y0: 1, y1: 0 };
    for (var i = 0; i < LOBES.length; i++) {
      var l = LOBES[i];
      b.x0 = Math.min(b.x0, l[0] - l[2]); b.x1 = Math.max(b.x1, l[0] + l[2]);
      b.y0 = Math.min(b.y0, l[1] - l[2]); b.y1 = Math.max(b.y1, l[1] + l[2]);
    }
    return b;
  }

  function inBrain(x, y) {
    for (var i = 0; i < LOBES.length; i++) {
      var dx = x - LOBES[i][0], dy = y - LOBES[i][1];
      if (dx * dx + dy * dy < LOBES[i][2] * LOBES[i][2] * 0.92) return true;
    }
    return false;
  }

  function NeuralBrain(canvas, opts) {
    opts = opts || {};
    var ctx = canvas.getContext('2d');
    var reduce = global.matchMedia && global.matchMedia('(prefers-reduced-motion: reduce)').matches;
    var nodes = [], edges = [], adj = [], pulses = [];
    var W = 0, H = 0, box = null, raf = null, last = 0, spawnAcc = 0, running = false;

    function P(nx, ny) { return [box.x + nx * box.s, box.y + ny * box.s]; }

    function build() {
      nodes = []; edges = []; adj = []; pulses = [];
      var target = opts.nodes || 150, minD2 = 0.034 * 0.034, tries = 0;
      while (nodes.length < target && tries < 30000) {
        tries++;
        var x = Math.random(), y = Math.random();
        if (!inBrain(x, y)) continue;
        var ok = true;
        for (var i = 0; i < nodes.length; i++) {
          var dx = nodes[i].x - x, dy = nodes[i].y - y;
          if (dx * dx + dy * dy < minD2) { ok = false; break; }
        }
        if (ok) nodes.push({ x: x, y: y, glow: 0, r: 1 + Math.random() * 1.3 });
      }
      for (var a = 0; a < nodes.length; a++) adj.push([]);
      for (var i2 = 0; i2 < nodes.length; i2++) {
        var d = [];
        for (var j = 0; j < nodes.length; j++) {
          if (j === i2) continue;
          var ex = nodes[j].x - nodes[i2].x, ey = nodes[j].y - nodes[i2].y;
          d.push([ex * ex + ey * ey, j]);
        }
        d.sort(function (p, q) { return p[0] - q[0]; });
        for (var m = 0; m < 3 && m < d.length; m++) {
          if (d[m][0] > 0.012) break;
          var k = d[m][1];
          if (adj[i2].indexOf(k) < 0) { edges.push([i2, k]); adj[i2].push(k); adj[k].push(i2); }
        }
      }
    }

    function layout() {
      var dpr = Math.min(global.devicePixelRatio || 1, 2);
      var rect = canvas.getBoundingClientRect();
      W = Math.max(1, rect.width); H = Math.max(1, rect.height);
      canvas.width = Math.round(W * dpr); canvas.height = Math.round(H * dpr);
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      var bb = bounds(), bw = bb.x1 - bb.x0, bh = bb.y1 - bb.y0;
      var s = Math.min(W * 0.94 / bw, H * 0.94 / bh) * (opts.scale || 1);
      box = { s: s, x: W / 2 - (bb.x0 + bw / 2) * s, y: H / 2 - (bb.y0 + bh / 2) * s };
      if (!nodes.length) build();
    }

    function lobePath() {
      ctx.beginPath();
      for (var i = 0; i < LOBES.length; i++) {
        var p = P(LOBES[i][0], LOBES[i][1]), r = LOBES[i][2] * box.s;
        ctx.moveTo(p[0] + r, p[1]); ctx.arc(p[0], p[1], r, 0, Math.PI * 2);
      }
    }

    function drawBrain(t) {
      // outer contour: stroke every lobe, then cover the inner strokes with the glass fill
      lobePath();
      ctx.lineWidth = 2; ctx.strokeStyle = 'rgba(' + BONE + ',0.16)'; ctx.stroke();
      var c = P(0.40, 0.30);
      var g = ctx.createRadialGradient(c[0], c[1], box.s * 0.02, c[0], c[1], box.s * 0.75);
      g.addColorStop(0, '#2b2930'); g.addColorStop(0.45, '#151419'); g.addColorStop(1, '#09080b');
      lobePath(); ctx.fillStyle = g; ctx.fill();

      // slow gold sheen drifting across the glass
      ctx.save(); lobePath(); ctx.clip();
      var phase = ((t || 0) / 9000) % 1, sx = box.x - box.s + phase * box.s * 3;
      var sg = ctx.createLinearGradient(sx, box.y, sx + box.s * 0.6, box.y + box.s);
      sg.addColorStop(0, 'rgba(' + GOLD + ',0)');
      sg.addColorStop(0.5, 'rgba(' + GOLD + ',0.07)');
      sg.addColorStop(1, 'rgba(' + GOLD + ',0)');
      ctx.fillStyle = sg; ctx.fillRect(box.x, box.y, box.s, box.s);

      ctx.lineWidth = 1.6; ctx.strokeStyle = 'rgba(' + BONE + ',0.07)'; ctx.lineCap = 'round';
      for (var k = 0; k < SULCI.length; k++) {
        var c0 = P(SULCI[k][0][0], SULCI[k][0][1]), c1 = P(SULCI[k][1][0], SULCI[k][1][1]),
            c2 = P(SULCI[k][2][0], SULCI[k][2][1]), c3 = P(SULCI[k][3][0], SULCI[k][3][1]);
        ctx.beginPath(); ctx.moveTo(c0[0], c0[1]); ctx.bezierCurveTo(c1[0], c1[1], c2[0], c2[1], c3[0], c3[1]); ctx.stroke();
      }
      ctx.restore();
    }

    function fire(from, depth, exclude) {
      var nb = adj[from]; if (!nb || !nb.length) return;
      var choices = nb.filter(function (n) { return n !== exclude; });
      if (!choices.length) choices = nb;
      var to = choices[Math.floor(Math.random() * choices.length)];
      pulses.push({ from: from, to: to, t: 0, dur: 420 + Math.random() * 480, depth: depth });
    }

    function drawStatic(t) {
      ctx.clearRect(0, 0, W, H);
      drawBrain(t);
      ctx.lineWidth = 0.7; ctx.strokeStyle = 'rgba(' + BONE + ',0.09)'; ctx.beginPath();
      for (var e = 0; e < edges.length; e++) {
        var a = P(nodes[edges[e][0]].x, nodes[edges[e][0]].y), b = P(nodes[edges[e][1]].x, nodes[edges[e][1]].y);
        ctx.moveTo(a[0], a[1]); ctx.lineTo(b[0], b[1]);
      }
      ctx.stroke();
    }

    function drawNodes() {
      for (var i = 0; i < nodes.length; i++) {
        var n = nodes[i], p = P(n.x, n.y);
        ctx.fillStyle = 'rgba(' + ASH + ',0.55)';
        ctx.beginPath(); ctx.arc(p[0], p[1], n.r, 0, Math.PI * 2); ctx.fill();
        if (n.glow > 0.02) {
          ctx.fillStyle = 'rgba(' + GOLD + ',' + (0.16 * n.glow).toFixed(3) + ')';
          ctx.beginPath(); ctx.arc(p[0], p[1], n.r + 7 * n.glow, 0, Math.PI * 2); ctx.fill();
          ctx.fillStyle = 'rgba(' + GOLD + ',' + n.glow.toFixed(3) + ')';
          ctx.beginPath(); ctx.arc(p[0], p[1], n.r + 0.8, 0, Math.PI * 2); ctx.fill();
        }
      }
    }

    function frame(t) {
      if (!running) return;
      var dt = last ? Math.min(t - last, 50) : 16; last = t;
      drawStatic(t);

      spawnAcc += dt;
      while (spawnAcc > 150) {
        spawnAcc -= 150;
        if (pulses.length < 70 && nodes.length) fire(Math.floor(Math.random() * nodes.length), 0, -1);
      }

      for (var i = pulses.length - 1; i >= 0; i--) {
        var q = pulses[i]; q.t += dt / q.dur;
        var A = nodes[q.from], B = nodes[q.to];
        if (q.t >= 1) {
          B.glow = 1;
          if (q.depth < 6 && Math.random() < 0.55) fire(q.to, q.depth + 1, q.from);
          pulses.splice(i, 1); continue;
        }
        var t0 = Math.max(0, q.t - 0.3);
        var a = P(A.x + (B.x - A.x) * t0, A.y + (B.y - A.y) * t0);
        var h = P(A.x + (B.x - A.x) * q.t, A.y + (B.y - A.y) * q.t);
        var tg = ctx.createLinearGradient(a[0], a[1], h[0], h[1]);
        tg.addColorStop(0, 'rgba(' + GOLD + ',0)'); tg.addColorStop(1, 'rgba(' + GOLD + ',0.85)');
        ctx.strokeStyle = tg; ctx.lineWidth = 1.4;
        ctx.beginPath(); ctx.moveTo(a[0], a[1]); ctx.lineTo(h[0], h[1]); ctx.stroke();
        ctx.fillStyle = 'rgba(' + GOLD + ',0.25)';
        ctx.beginPath(); ctx.arc(h[0], h[1], 4, 0, Math.PI * 2); ctx.fill();
        ctx.fillStyle = 'rgba(' + BONE + ',0.95)';
        ctx.beginPath(); ctx.arc(h[0], h[1], 1.4, 0, Math.PI * 2); ctx.fill();
      }

      for (var k = 0; k < nodes.length; k++) nodes[k].glow = Math.max(0, nodes[k].glow - dt / 650);
      drawNodes();
      raf = global.requestAnimationFrame(frame);
    }

    function start() {
      layout();
      if (reduce) {                                  // still image, a few lit nodes
        drawStatic(0);
        for (var i = 0; i < nodes.length; i += 9) nodes[i].glow = 0.8;
        drawNodes();
        return;
      }
      if (running) return;
      running = true; last = 0; raf = global.requestAnimationFrame(frame);
    }

    function stop() {
      running = false;
      if (raf) global.cancelAnimationFrame(raf);
      raf = null;
    }

    var resizeTimer = null;
    global.addEventListener('resize', function () {
      clearTimeout(resizeTimer);
      resizeTimer = setTimeout(function () { layout(); if (reduce) start(); }, 150);
    });

    return { start: start, stop: stop };
  }

  global.NeuralBrain = NeuralBrain;
})(window);