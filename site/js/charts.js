/* ==========================================================================
   Minimal SVG chart primitives. No dependencies and no build step, so the
   site is a static deploy and the charts stay readable in source.

   Every chart is drawn from measured data passed in by app.js. There is no
   synthetic or placeholder series anywhere in this file.
   ========================================================================== */

const NS = "http://www.w3.org/2000/svg";

function el(name, attrs = {}, parent = null) {
  const node = document.createElementNS(NS, name);
  for (const [k, v] of Object.entries(attrs)) {
    if (v !== null && v !== undefined) node.setAttribute(k, String(v));
  }
  if (parent) parent.appendChild(node);
  return node;
}

function svgRoot(box, w, h) {
  box.innerHTML = "";
  const svg = el("svg", {
    viewBox: `0 0 ${w} ${h}`,
    preserveAspectRatio: "xMidYMid meet",
    role: "img",
  }, box);
  return svg;
}

/* Nice round tick values covering [lo, hi]. */
function ticks(lo, hi, count = 5) {
  if (hi === lo) return [lo];
  const raw = (hi - lo) / count;
  const mag = Math.pow(10, Math.floor(Math.log10(raw)));
  const norm = raw / mag;
  const step = (norm >= 7.5 ? 10 : norm >= 3 ? 5 : norm >= 1.5 ? 2 : 1) * mag;
  const start = Math.ceil(lo / step) * step;
  const out = [];
  for (let v = start; v <= hi + step * 1e-9; v += step) {
    out.push(Math.abs(v) < 1e-12 ? 0 : +v.toFixed(10));
  }
  return out;
}

function fmt(v, dp) {
  if (dp !== undefined) return v.toFixed(dp);
  if (Math.abs(v) >= 1000) return v.toLocaleString();
  if (Number.isInteger(v)) return String(v);
  return String(+v.toFixed(3));
}

/* -------------------------------------------------------------------------
   Line chart. series: [{name, color, points: [[x,y],...], dashed}]
   ------------------------------------------------------------------------- */
export function lineChart(box, opts) {
  const {
    series, xLabel = "", yLabel = "", yMin = 0, yMax = 1,
    xMin, xMax, yTicks = 5, xTicks = 6, threshold = null,
    thresholdLabel = "", yFormat, xFormat, logX = false, xTickValues = null,
  } = opts;

  const W = 720, H = 360;
  const m = { t: 18, r: 20, b: 52, l: 58 };
  const iw = W - m.l - m.r, ih = H - m.t - m.b;
  const svg = svgRoot(box, W, H);

  const allX = series.flatMap(s => s.points.map(p => p[0]));
  const x0 = xMin !== undefined ? xMin : Math.min(...allX);
  const x1 = xMax !== undefined ? xMax : Math.max(...allX);

  const tx = logX
    ? v => m.l + (Math.log10(Math.max(v, 1e-9)) - Math.log10(Math.max(x0, 1e-9)))
            / (Math.log10(x1) - Math.log10(Math.max(x0, 1e-9))) * iw
    : v => m.l + (v - x0) / (x1 - x0 || 1) * iw;
  const ty = v => m.t + ih - (v - yMin) / (yMax - yMin || 1) * ih;

  // grid + y axis
  for (const v of ticks(yMin, yMax, yTicks)) {
    const y = ty(v);
    el("line", { x1: m.l, y1: y, x2: m.l + iw, y2: y, class: "ax-grid" }, svg);
    const t = el("text", {
      x: m.l - 9, y: y + 3.5, class: "ax-text", "text-anchor": "end",
    }, svg);
    t.textContent = yFormat ? yFormat(v) : fmt(v);
  }

  // x axis
  const xs = xTickValues || ticks(x0, x1, xTicks);
  for (const v of xs) {
    const x = tx(v);
    if (x < m.l - 1 || x > m.l + iw + 1) continue;
    const t = el("text", {
      x, y: m.t + ih + 20, class: "ax-text", "text-anchor": "middle",
    }, svg);
    t.textContent = xFormat ? xFormat(v) : fmt(v);
  }

  el("line", {
    x1: m.l, y1: m.t + ih, x2: m.l + iw, y2: m.t + ih, class: "ax-line",
  }, svg);

  if (threshold !== null) {
    const y = ty(threshold);
    el("line", { x1: m.l, y1: y, x2: m.l + iw, y2: y, class: "thresh" }, svg);
    if (thresholdLabel) {
      const t = el("text", {
        x: m.l + iw, y: y - 7, class: "thresh-text", "text-anchor": "end",
      }, svg);
      t.textContent = thresholdLabel;
    }
  }

  for (const s of series) {
    if (!s.points.length) continue;
    const d = s.points
      .map((p, i) => `${i ? "L" : "M"}${tx(p[0]).toFixed(2)},${ty(p[1]).toFixed(2)}`)
      .join(" ");
    el("path", {
      d, class: "mark-line", stroke: s.color,
      "stroke-dasharray": s.dashed ? "6 5" : null,
      opacity: s.faded ? 0.5 : 1,
    }, svg);
    for (const p of s.points) {
      const c = el("circle", {
        cx: tx(p[0]), cy: ty(p[1]), r: 4, fill: s.color, class: "mark-dot",
        opacity: s.faded ? 0.5 : 1,
      }, svg);
      const title = el("title", {}, c);
      title.textContent =
        `${s.name}: ${yFormat ? yFormat(p[1]) : fmt(p[1])} at ` +
        `${xFormat ? xFormat(p[0]) : fmt(p[0])}`;
    }
  }

  if (yLabel) {
    const t = el("text", {
      x: -(m.t + ih / 2), y: 15, class: "ax-label",
      "text-anchor": "middle", transform: "rotate(-90)",
    }, svg);
    t.textContent = yLabel;
  }
  if (xLabel) {
    const t = el("text", {
      x: m.l + iw / 2, y: H - 6, class: "ax-label", "text-anchor": "middle",
    }, svg);
    t.textContent = xLabel;
  }
  return svg;
}

/* -------------------------------------------------------------------------
   Grouped bars. groups: [{label, bars: [{name, value, color}]}]
   ------------------------------------------------------------------------- */
export function barChart(box, opts) {
  const {
    groups, yMin = 0, yMax = 1, yLabel = "", threshold = null,
    thresholdLabel = "", yFormat, valueLabels = true, dp,
  } = opts;

  const W = 720, H = 340;
  const m = { t: 20, r: 20, b: 58, l: 58 };
  const iw = W - m.l - m.r, ih = H - m.t - m.b;
  const svg = svgRoot(box, W, H);
  const ty = v => m.t + ih - (v - yMin) / (yMax - yMin || 1) * ih;

  for (const v of ticks(yMin, yMax, 5)) {
    const y = ty(v);
    el("line", { x1: m.l, y1: y, x2: m.l + iw, y2: y, class: "ax-grid" }, svg);
    const t = el("text", {
      x: m.l - 9, y: y + 3.5, class: "ax-text", "text-anchor": "end",
    }, svg);
    t.textContent = yFormat ? yFormat(v) : fmt(v);
  }
  el("line", {
    x1: m.l, y1: m.t + ih, x2: m.l + iw, y2: m.t + ih, class: "ax-line",
  }, svg);

  if (threshold !== null) {
    const y = ty(threshold);
    el("line", { x1: m.l, y1: y, x2: m.l + iw, y2: y, class: "thresh" }, svg);
    if (thresholdLabel) {
      const t = el("text", {
        x: m.l + iw, y: y - 7, class: "thresh-text", "text-anchor": "end",
      }, svg);
      t.textContent = thresholdLabel;
    }
  }

  const gw = iw / groups.length;
  groups.forEach((g, gi) => {
    const n = g.bars.length;
    const pad = gw * 0.22;
    const bw = Math.min((gw - pad) / n, 56);
    const left = m.l + gi * gw + (gw - bw * n) / 2;
    g.bars.forEach((b, bi) => {
      const x = left + bi * bw;
      const y = ty(Math.max(b.value, yMin));
      const h = Math.max(m.t + ih - y, 1);
      const r = el("rect", {
        x: x + 2, y, width: Math.max(bw - 4, 2), height: h,
        fill: b.color, rx: 3, opacity: 0.92,
      }, svg);
      const title = el("title", {}, r);
      title.textContent = `${g.label} — ${b.name}: ` +
        `${yFormat ? yFormat(b.value) : fmt(b.value, dp)}`;
      if (valueLabels && bw > 26) {
        const t = el("text", {
          x: x + bw / 2, y: y - 6, class: "ax-text", "text-anchor": "middle",
        }, svg);
        t.textContent = fmt(b.value, dp);
      }
    });
    const t = el("text", {
      x: m.l + gi * gw + gw / 2, y: m.t + ih + 20,
      class: "ax-text", "text-anchor": "middle",
    }, svg);
    t.textContent = g.label;
  });

  if (yLabel) {
    const t = el("text", {
      x: -(m.t + ih / 2), y: 15, class: "ax-label",
      "text-anchor": "middle", transform: "rotate(-90)",
    }, svg);
    t.textContent = yLabel;
  }
  return svg;
}

/* -------------------------------------------------------------------------
   Histogram from precomputed counts + edges.
   ------------------------------------------------------------------------- */
export function histogram(box, opts) {
  const { counts, edges, color = "#2dd4bf", xLabel = "", yLabel = "",
          markers = [] } = opts;
  const W = 720, H = 300;
  const m = { t: 18, r: 20, b: 50, l: 58 };
  const iw = W - m.l - m.r, ih = H - m.t - m.b;
  const svg = svgRoot(box, W, H);

  const yMax = Math.max(...counts) * 1.08;
  const x0 = edges[0], x1 = edges[edges.length - 1];
  const tx = v => m.l + (v - x0) / (x1 - x0) * iw;
  const ty = v => m.t + ih - v / yMax * ih;

  for (const v of ticks(0, yMax, 4)) {
    const y = ty(v);
    el("line", { x1: m.l, y1: y, x2: m.l + iw, y2: y, class: "ax-grid" }, svg);
    const t = el("text", {
      x: m.l - 9, y: y + 3.5, class: "ax-text", "text-anchor": "end",
    }, svg);
    t.textContent = fmt(Math.round(v));
  }

  counts.forEach((c, i) => {
    const xa = tx(edges[i]), xb = tx(edges[i + 1]);
    const y = ty(c);
    const r = el("rect", {
      x: xa, y, width: Math.max(xb - xa - 1, 1),
      height: Math.max(m.t + ih - y, 0), fill: color, opacity: 0.8, rx: 1.5,
    }, svg);
    const title = el("title", {}, r);
    title.textContent =
      `${c} lineages with ${Math.round(edges[i])}-${Math.round(edges[i + 1])} mutations`;
  });

  el("line", {
    x1: m.l, y1: m.t + ih, x2: m.l + iw, y2: m.t + ih, class: "ax-line",
  }, svg);
  for (const v of ticks(x0, x1, 7)) {
    const t = el("text", {
      x: tx(v), y: m.t + ih + 19, class: "ax-text", "text-anchor": "middle",
    }, svg);
    t.textContent = fmt(v);
  }

  for (const mk of markers) {
    const x = tx(mk.value);
    el("line", {
      x1: x, y1: m.t, x2: x, y2: m.t + ih, class: "thresh",
      stroke: mk.color || "#fbbf24",
    }, svg);
    const t = el("text", {
      x: x + 5, y: m.t + 12, class: "thresh-text", fill: mk.color || "#fbbf24",
    }, svg);
    t.textContent = mk.label;
  }

  if (xLabel) {
    const t = el("text", {
      x: m.l + iw / 2, y: H - 5, class: "ax-label", "text-anchor": "middle",
    }, svg);
    t.textContent = xLabel;
  }
  if (yLabel) {
    const t = el("text", {
      x: -(m.t + ih / 2), y: 15, class: "ax-label",
      "text-anchor": "middle", transform: "rotate(-90)",
    }, svg);
    t.textContent = yLabel;
  }
  return svg;
}

/* -------------------------------------------------------------------------
   Dot plot with error bars, for the conformal intervals.
   rows: [{label, value, lo, hi, color, naiveLo, naiveHi}]
   ------------------------------------------------------------------------- */
export function intervalPlot(box, opts) {
  const { rows, xMin = 0, xMax = 0.2, target = null, xLabel = "" } = opts;
  const rowH = 74;
  const W = 720, H = rows.length * rowH + 66;
  const m = { t: 16, r: 24, b: 46, l: 150 };
  const iw = W - m.l - m.r;
  const svg = svgRoot(box, W, H);
  const tx = v => m.l + (v - xMin) / (xMax - xMin) * iw;

  for (const v of ticks(xMin, xMax, 5)) {
    const x = tx(v);
    el("line", {
      x1: x, y1: m.t, x2: x, y2: H - m.b + 6, class: "ax-grid",
    }, svg);
    const t = el("text", {
      x, y: H - m.b + 22, class: "ax-text", "text-anchor": "middle",
    }, svg);
    t.textContent = v.toFixed(2);
  }

  if (target !== null) {
    const x = tx(target);
    el("line", { x1: x, y1: m.t - 4, x2: x, y2: H - m.b + 6, class: "thresh" }, svg);
    const t = el("text", { x: x + 6, y: m.t + 6, class: "thresh-text" }, svg);
    t.textContent = `alpha = ${target}`;
  }

  rows.forEach((r, i) => {
    const y = m.t + i * rowH + rowH / 2 - 6;
    const lab = el("text", {
      x: m.l - 14, y: y + 4, class: "ax-text", "text-anchor": "end",
      fill: "var(--text-dim)",
    }, svg);
    lab.textContent = r.label;

    if (r.naiveLo !== undefined) {
      el("line", {
        x1: tx(r.naiveLo), y1: y + 20, x2: tx(r.naiveHi), y2: y + 20,
        stroke: "var(--red)", "stroke-width": 2, opacity: 0.55,
      }, svg);
      el("line", {
        x1: tx(r.naiveLo), y1: y + 15, x2: tx(r.naiveLo), y2: y + 25,
        stroke: "var(--red)", "stroke-width": 2, opacity: 0.55,
      }, svg);
      el("line", {
        x1: tx(r.naiveHi), y1: y + 15, x2: tx(r.naiveHi), y2: y + 25,
        stroke: "var(--red)", "stroke-width": 2, opacity: 0.55,
      }, svg);
      const nt = el("text", {
        x: tx(r.naiveHi) + 8, y: y + 24, class: "ax-text", fill: "var(--red)",
      }, svg);
      nt.textContent = "naive (too narrow)";
    }

    el("line", {
      x1: tx(r.lo), y1: y, x2: tx(r.hi), y2: y,
      stroke: r.color, "stroke-width": 3, "stroke-linecap": "round",
    }, svg);
    el("line", {
      x1: tx(r.lo), y1: y - 6, x2: tx(r.lo), y2: y + 6,
      stroke: r.color, "stroke-width": 2.5,
    }, svg);
    el("line", {
      x1: tx(r.hi), y1: y - 6, x2: tx(r.hi), y2: y + 6,
      stroke: r.color, "stroke-width": 2.5,
    }, svg);
    const dot = el("circle", {
      cx: tx(r.value), cy: y, r: 6, fill: r.color, class: "mark-dot",
    }, svg);
    const title = el("title", {}, dot);
    title.textContent =
      `${r.label}: ${r.value.toFixed(4)} [${r.lo.toFixed(4)}, ${r.hi.toFixed(4)}]`;
  });

  if (xLabel) {
    const t = el("text", {
      x: m.l + iw / 2, y: H - 6, class: "ax-label", "text-anchor": "middle",
    }, svg);
    t.textContent = xLabel;
  }
  return svg;
}

/* -------------------------------------------------------------------------
   Horizontal bars, for feature importance.
   ------------------------------------------------------------------------- */
export function hbarChart(box, opts) {
  const { rows, color = "#2dd4bf", xLabel = "" } = opts;
  const rowH = 32;
  const W = 720, H = rows.length * rowH + 48;
  const m = { t: 10, r: 60, b: 34, l: 210 };
  const iw = W - m.l - m.r;
  const svg = svgRoot(box, W, H);
  const xMax = Math.max(...rows.map(r => r.value)) * 1.1 || 1;
  const tx = v => m.l + v / xMax * iw;

  for (const v of ticks(0, xMax, 4)) {
    const x = tx(v);
    el("line", { x1: x, y1: m.t, x2: x, y2: H - m.b + 4, class: "ax-grid" }, svg);
    const t = el("text", {
      x, y: H - m.b + 20, class: "ax-text", "text-anchor": "middle",
    }, svg);
    t.textContent = v.toFixed(2);
  }

  rows.forEach((r, i) => {
    const y = m.t + i * rowH;
    const lab = el("text", {
      x: m.l - 12, y: y + rowH / 2 + 4, class: "ax-text",
      "text-anchor": "end", fill: "var(--text-dim)",
    }, svg);
    lab.textContent = r.name;
    const w = Math.max(tx(r.value) - m.l, 1);
    const rect = el("rect", {
      x: m.l, y: y + 6, width: w, height: rowH - 14,
      fill: r.value === 0 ? "var(--border-bright)" : color, rx: 3, opacity: 0.9,
    }, svg);
    const title = el("title", {}, rect);
    title.textContent = `${r.name}: ${r.value.toFixed(4)}`;
    const vt = el("text", {
      x: m.l + w + 8, y: y + rowH / 2 + 4, class: "ax-text",
    }, svg);
    vt.textContent = r.value === 0 ? "0.0000" : `+${r.value.toFixed(4)}`;
  });

  if (xLabel) {
    const t = el("text", {
      x: m.l + iw / 2, y: H - 4, class: "ax-label", "text-anchor": "middle",
    }, svg);
    t.textContent = xLabel;
  }
  return svg;
}

/* -------------------------------------------------------------------------
   Barcode matrix view. Draws REAL cells exported from the matrix by
   scripts/export_site_data.py -- an earlier version of this function
   generated a plausible-looking matrix from a density parameter, which is
   exactly the kind of thing this project exists to catch. It draws what is
   in the data file and nothing else.
   ------------------------------------------------------------------------- */
export function matrixView(box, opts) {
  const { block, color = "#2dd4bf", cell = 5, gap = 1 } = opts;
  const { n_rows: rows, n_cols: cols, cells } = block;
  const W = cols * (cell + gap) + 2;
  const H = rows * (cell + gap) + 2;
  const svg = svgRoot(box, W, H);

  el("rect", {
    x: 0, y: 0, width: W, height: H, fill: "var(--surface-2)", rx: 4,
  }, svg);

  const frag = document.createDocumentFragment();
  for (const [r, c] of cells) {
    const rect = document.createElementNS(NS, "rect");
    rect.setAttribute("x", 1 + c * (cell + gap));
    rect.setAttribute("y", 1 + r * (cell + gap));
    rect.setAttribute("width", cell);
    rect.setAttribute("height", cell);
    rect.setAttribute("fill", color);
    rect.setAttribute("rx", 1);
    frag.appendChild(rect);
  }
  svg.appendChild(frag);
  return svg;
}

export { ticks, fmt };
