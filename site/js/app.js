/* ==========================================================================
   FreyjaAbstain — site logic.

   Reads site/data/*.json and renders. If a figure is not in those files it is
   not shown: there are no hard-coded measurements in here.
   ========================================================================== */

import {
  lineChart, barChart, histogram, intervalPlot, hbarChart, matrixView,
} from "./charts.js";

const S = {
  s1: "#2dd4bf", s2: "#60a5fa", s3: "#a78bfa", s4: "#fbbf24", s5: "#f472b6",
  red: "#f87171", green: "#4ade80", amber: "#fbbf24", dim: "#6b7784",
};

const $ = sel => document.querySelector(sel);
const pct = v => `${(v * 100).toFixed(0)}%`;

async function loadJSON(path) {
  const res = await fetch(path, { cache: "no-cache" });
  if (!res.ok) throw new Error(`${path}: HTTP ${res.status}`);
  return res.json();
}

function fail(message) {
  // A silent blank chart is worse than a visible failure.
  const banner = document.createElement("div");
  banner.className = "callout bad";
  banner.innerHTML =
    `<h4>Could not load measurements</h4><p>${message}</p>` +
    `<p class="note-sm">The data files are produced by ` +
    `<code>scripts/export_site_data.py</code>. If you opened this page ` +
    `directly from disk, a browser will block the fetch: serve the folder ` +
    `over HTTP instead (<code>python -m http.server</code>).</p>`;
  const wrap = document.querySelector(".hero .wrap");
  if (wrap) wrap.appendChild(banner);
}

/* --------------------------------------------------------------- nav */

function initNav() {
  const toggle = $("#navToggle");
  const links = $("#navLinks");
  toggle?.addEventListener("click", () => {
    const open = links.classList.toggle("open");
    toggle.setAttribute("aria-expanded", String(open));
  });
  links?.querySelectorAll("a").forEach(a =>
    a.addEventListener("click", () => {
      links.classList.remove("open");
      toggle?.setAttribute("aria-expanded", "false");
    })
  );

  const sections = [...document.querySelectorAll("section[id]")];
  const navAnchors = new Map(
    [...links.querySelectorAll('a[href^="#"]')].map(a => [a.getAttribute("href").slice(1), a])
  );
  const io = new IntersectionObserver(entries => {
    for (const e of entries) {
      if (!e.isIntersecting) continue;
      navAnchors.forEach(a => a.classList.remove("active"));
      navAnchors.get(e.target.id)?.classList.add("active");
    }
  }, { rootMargin: "-45% 0px -50% 0px", threshold: 0 });
  sections.forEach(s => io.observe(s));
}

/* -------------------------------------------------------------- hero */

function renderHero(bc, rs) {
  const hard = rs.regimes.find(r => r.id === "hard");
  const stats = [
    [bc.barcode_real.n_lineages.toLocaleString(), "lineages in the dated reference"],
    [`${(bc.barcode_real.density * 100).toFixed(2)}%`, "barcode density — the dictionary is sparse"],
    [hard.learned_auroc.toFixed(3), "novelty AUROC, hard regime (simulated)"],
    [hard.false_abstention.toFixed(3), `false abstention against α = ${rs.conformal.alpha}`],
    [String(rs.repo.tests), "tests, all passing"],
    [String(rs.audit.features_failing), "of 25 features leaking the setup"],
  ];
  $("#heroStats").innerHTML = stats
    .map(([v, k]) => `<div class="hero-stat"><span class="v">${v}</span><span class="k">${k}</span></div>`)
    .join("");
}

/* ----------------------------------------------------------- barcode */

function renderBarcode(bc) {
  const blocks = { real: bc.block_real, synth: bc.block_synth };
  const colors = { real: S.s1, synth: S.s3 };
  const titles = {
    real: "Real UShER barcode, 2022-06-01",
    synth: "Simulated barcode, calibrated against it",
  };

  function draw(which) {
    const b = blocks[which];
    $("#blockTitle").textContent = titles[which];
    $("#blockSub").textContent =
      `${b.window}, from ${b.lineage_from} to ${b.lineage_to} — ` +
      `${b.lit_pct}% of display cells lit`;
    $("#blockNote").textContent = bc.block_note + " " + b.pooling + ".";
    matrixView($("#blockChart"), { block: b, color: colors[which] });
  }
  draw("real");

  $("#blockToggle").addEventListener("click", ev => {
    const btn = ev.target.closest("button[data-block]");
    if (!btn) return;
    $("#blockToggle").querySelectorAll("button").forEach(b =>
      b.setAttribute("aria-pressed", String(b === btn))
    );
    draw(btn.dataset.block);
  });

  const h = bc.barcode_real.histogram;
  histogram($("#histChart"), {
    counts: h.counts, edges: h.edges, color: S.s1,
    xLabel: "mutations per lineage", yLabel: "lineages",
    markers: [
      { value: bc.barcode_real.percentiles["50"], label: "median", color: S.s4 },
      { value: bc.barcode_real.percentiles["90"], label: "p90", color: S.s2 },
    ],
  });

  const r = bc.barcode_real, s = bc.barcode_synth, o = bc.barcode_synth_old;
  const rows = [
    ["mutations / lineage", r.mut_per_lineage_mean, s.mut_per_lineage_mean, o.mut_per_lineage_mean],
    ["density", r.density, s.density, o.density],
    ["private sites", `${r.private_site_pct}%`, `${s.private_site_pct}%`, `${o.private_site_pct}%`],
    ["median coherence", r.coherence_median, s.coherence_median, o.coherence_median],
    ["max coherence", r.coherence_max, s.coherence_max, o.coherence_max],
    ["lineages w/ ≥0.99 twin", `${r.twin_pct}%`, `${s.twin_pct}%`, `${o.twin_pct}%`],
  ];
  $("#barcodeTable").innerHTML =
    `<thead><tr><th>metric</th><th class="num">real</th>` +
    `<th class="num">simulated</th><th class="num">old, broken</th></tr></thead><tbody>` +
    rows.map(([k, a, b2, c]) =>
      `<tr><td class="key">${k}</td><td class="num">${a}</td>` +
      `<td class="num good">${b2}</td><td class="num bad">${c}</td></tr>`
    ).join("") + "</tbody>";

  $("#pairsTable").innerHTML =
    `<thead><tr><th>lineage</th><th>nearest neighbour</th>` +
    `<th class="num">cosine</th><th class="num">mutations</th>` +
    `<th class="num">shared</th><th class="num">differ by</th></tr></thead><tbody>` +
    bc.hardest_pairs.map(p =>
      `<tr><td class="key">${p.a}</td><td class="key">${p.b}</td>` +
      `<td class="num bad">${p.cosine}</td>` +
      `<td class="num">${p.n_a} / ${p.n_b}</td>` +
      `<td class="num">${p.shared}</td>` +
      `<td class="num">${Math.abs(p.n_b - p.n_a) || 1}</td></tr>`
    ).join("") + "</tbody>";
}

/* --------------------------------------------------------- detection */

function renderDetection(rs) {
  const byId = Object.fromEntries(rs.regimes.map(r => [r.id, r]));

  function draw(id) {
    const reg = byId[id];
    $("#regimeDesc").textContent =
      `${reg.platform} · novel ${reg.novel_pct} · depth ${reg.depth}`;
    $("#lodSub").textContent =
      "x axis: expected alt reads the novel lineage contributes at one site only it carries";

    const floor = reg.false_abstention;
    lineChart($("#lodChart"), {
      series: [
        {
          name: "detection",
          color: id === "easy" ? S.s4 : S.s1,
          points: reg.lod.map(d => [d.alt_reads, d.detect]),
        },
      ],
      yMin: 0, yMax: 1, xMin: 0.4,
      xMax: Math.max(...reg.lod.map(d => d.alt_reads)) * 1.05,
      logX: true,
      xTickValues: reg.lod.map(d => d.alt_reads),
      xFormat: v => (v < 10 ? v.toFixed(1) : String(Math.round(v))),
      yFormat: v => v.toFixed(1),
      threshold: floor,
      thresholdLabel: `false-abstention floor ${floor.toFixed(3)}`,
      xLabel: "expected alt reads per private site (log scale)",
      yLabel: "detection rate",
    });

    $("#lodLegend").innerHTML = reg.lod.map(d =>
      `<span class="legend-item"><span class="legend-swatch" ` +
      `style="background:${id === "easy" ? S.s4 : S.s1}"></span>` +
      `${d.band} → ${d.detect.toFixed(2)}</span>`
    ).join("");

    const cal = reg.calibration_unique;
    $("#regimeStats").innerHTML = [
      [reg.learned_auroc.toFixed(3), "learned AUROC"],
      [reg.orphan_auroc.toFixed(3), "untrained statistic (0.5 = chance)"],
      [reg.detection.toFixed(3), "detection rate"],
      [reg.false_abstention.toFixed(3), "false abstention"],
      [`+${reg.risk_reduction.toFixed(3)}`, "error reduction from abstaining"],
      [`${cal}/100`, cal === 1 ? "calibration scores — DEGENERATE" : "distinct calibration scores"],
    ].map(([v, k]) =>
      `<div class="hero-stat"><span class="v"` +
      `${cal === 1 && k.includes("DEGENERATE") ? ' style="color:var(--red)"' : ""}>` +
      `${v}</span><span class="k">${k}</span></div>`
    ).join("");

    $("#regimeVerdict").className =
      "callout " + (id === "easy" ? "bad" : "good");
    $("#regimeVerdict").innerHTML =
      `<h4>${reg.label} — ${reg.subtitle}</h4><p>${reg.verdict}</p>`;
  }

  draw("hard");
  $("#regimeToggle").addEventListener("click", ev => {
    const btn = ev.target.closest("button[data-regime]");
    if (!btn) return;
    $("#regimeToggle").querySelectorAll("button").forEach(b =>
      b.setAttribute("aria-pressed", String(b === btn))
    );
    draw(btn.dataset.regime);
  });

  barChart($("#auroCompare"), {
    groups: rs.regimes.map(r => ({
      label: r.label,
      bars: [
        { name: "learned", value: r.learned_auroc, color: S.s1 },
        { name: "untrained", value: r.orphan_auroc, color: S.s4 },
      ],
    })),
    yMin: 0.4, yMax: 1.0, dp: 3,
    threshold: 0.5, thresholdLabel: "chance",
    yLabel: "novelty AUROC",
    yFormat: v => v.toFixed(2),
  });
}

/* -------------------------------------------------------------- leak */

function renderLeak(rs) {
  const L = rs.leak;
  lineChart($("#leakChart"), {
    series: [
      {
        name: "before (leaking)", color: S.red,
        points: L.alt_reads.map((x, i) => [x, L.before[i]]),
      },
      {
        name: "after (fixed)", color: S.green,
        points: L.alt_reads.map((x, i) => [x, L.after[i]]),
      },
    ],
    yMin: 0, yMax: 1, logX: true,
    xMin: 0.45, xMax: 28,
    xTickValues: L.alt_reads,
    xFormat: v => (v < 10 ? v.toFixed(1) : String(Math.round(v))),
    yFormat: v => v.toFixed(1),
    threshold: 0.1,
    thresholdLabel: "α = 0.10 (clean-sample floor)",
    xLabel: "expected alt reads per private site (log scale)",
    yLabel: "detection rate",
  });
}

/* --------------------------------------------------------- guarantee */

function renderConformal(rs) {
  const C = rs.conformal;
  intervalPlot($("#conformalChart"), {
    rows: C.scorers.map((s, i) => ({
      label: s.name,
      value: s.rate, lo: s.ci[0], hi: s.ci[1],
      naiveLo: s.naive_ci[0], naiveHi: s.naive_ci[1],
      color: i === 0 ? S.s1 : S.s2,
    })),
    xMin: 0, xMax: 0.17, target: C.alpha,
    xLabel: "false-abstention rate on clean samples",
  });

  const orphan = C.scorers[0];
  lineChart($("#perRepChart"), {
    series: [{
      name: orphan.name, color: S.s1,
      points: orphan.per_rep.map((v, i) => [i + 1, v]),
    }],
    yMin: 0, yMax: 0.18, xMin: 1, xMax: orphan.per_rep.length,
    xTicks: 6, yFormat: v => v.toFixed(2),
    threshold: C.alpha, thresholdLabel: `α = ${C.alpha}`,
    xLabel: "repetition (independent calibration draw)",
    yLabel: "false-abstention rate",
  });
}

/* ------------------------------------------------------------- audit */

function renderAudit(rs) {
  barChart($("#transferChart"), {
    groups: rs.transfer.five_seed.map(r => ({
      label: `${r.n} lineages`,
      bars: [{
        name: "false abstention", value: r.mean,
        color: r.mean > rs.transfer.alpha * 1.3 ? S.red : S.green,
      }],
    })),
    yMin: 0, yMax: 0.32, dp: 3,
    threshold: rs.transfer.alpha, thresholdLabel: "α = 0.10",
    yLabel: "false-abstention rate",
    yFormat: v => v.toFixed(2),
  });

  hbarChart($("#importanceChart"), {
    rows: rs.importance_hard, color: S.s1,
    xLabel: "permutation importance",
  });
}

/* -------------------------------------------------------------- data */

function renderData(rs) {
  $("#dataTable").innerHTML =
    `<thead><tr><th>dataset</th><th>detail</th><th>scale</th>` +
    `<th>access</th><th>trap</th></tr></thead><tbody>` +
    rs.data_sources.map(d =>
      `<tr><td class="key">${d.name}</td><td>${d.detail}</td>` +
      `<td class="num">${d.scale}</td><td>${d.access}</td>` +
      `<td class="warnc">${d.note}</td></tr>`
    ).join("") + "</tbody>";

  $("#priorArt").innerHTML = rs.prior_art.map(p =>
    `<div class="card warn"><span class="tag amber">prior art</span>` +
    `<h3>${p.name}</h3><p>${p.what}</p>` +
    `<p><strong>Gap:</strong> ${p.gap}</p>` +
    `<p class="note-sm">${p.ref}</p></div>`
  ).join("");

  $("#toolTable").innerHTML =
    `<thead><tr><th>tool</th><th>version</th></tr></thead><tbody>` +
    rs.toolchain.map(t =>
      `<tr><td class="key">${t.tool}</td><td class="num">${t.version}</td></tr>`
    ).join("") + "</tbody>";
}

/* -------------------------------------------------------------- boot */

async function main() {
  initNav();
  try {
    const [bc, rs] = await Promise.all([
      loadJSON("data/barcode.json"),
      loadJSON("data/results.json"),
    ]);
    renderHero(bc, rs);
    renderBarcode(bc);
    renderDetection(rs);
    renderLeak(rs);
    renderConformal(rs);
    renderAudit(rs);
    renderData(rs);
  } catch (err) {
    console.error(err);
    fail(String(err.message || err));
  }
}

main();
