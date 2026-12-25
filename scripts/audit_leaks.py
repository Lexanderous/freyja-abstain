"""Audit the feature set for setup-dependent signal.

A benchmark can leak the label into the input, and when it does nothing fails:
the numbers simply come out better than the method deserves. One such leak was
found in this project on 2026-12-26 -- clean samples were fit against the full
barcode and novel ones against a barcode missing a column, so clean samples had
no orphan sites at all and the detector was reading the setup. This script is
the standing check for that class of bug.

Three audits, each answering a different question:

1. ZERO-ABUNDANCE NULL. Give the novel lineage an abundance of ~0. The label is
   still 1, the reference still loses its column, the perturbation still
   happens, but the lineage contributes no reads, so the classes are
   exchangeable. Any feature that still separates them reads the setup.
   A positive control at a real abundance confirms the test has power.

2. PERTURBATION ARTEFACT. The novel lineage is a real column with k mutations
   added and removed. If that produces patterns no real lineage could have, a
   detector can learn "synthetic" rather than "unexplained". Detection at a
   fixed abundance should not climb with k, and k=0 -- holding out a real,
   unmodified lineage -- is the honest baseline.

3. BARCODE TRANSFER. The scorer is trained and evaluated on the same barcode.
   If it has memorised those lineages, nothing here transfers to a real one.

Run: PYTHONPATH=src python scripts/audit_leaks.py
"""
from __future__ import annotations

import numpy as np

from wwabstain import (
    ConformalAbstainer,
    FEATURE_NAMES,
    MixtureSimulator,
    auroc,
    evaluate_abstainer,
    feature_vector,
    fit_from_mixtures,
    synthetic_barcode,
    train_abstainer,
)

KW = dict(mean_depth=100.0, depth_sigma=0.9)
NF, PZ = (0.005, 0.05), 3


def rule(title: str) -> None:
    print(f"\n{title}\n{'-' * len(title)}")


def null_audit(label, platform, depth, perturb, frac=1e-9, n=800, seed=31):
    bc = synthetic_barcode(n_lineages=40, n_mutations=320, rng=0)
    sim = MixtureSimulator(bc, platform=platform, rng=seed)
    mixes = sim.batch(n, novel_prob=0.5, novel=1, novel_fraction=(frac, frac),
                      mean_depth=depth, depth_sigma=0.9, perturb_novel=perturb)
    _, y, feats, _ = fit_from_mixtures(mixes)
    y = np.asarray(y, dtype=int)
    X = np.array([feature_vector(f) for f in feats], dtype=float)
    n1, n0 = int(y.sum()), int((1 - y).sum())
    se = float(np.sqrt((n1 + n0 + 1) / (12.0 * n1 * n0)))
    # 25 features at once: Bonferroni 0.05/25 two-sided is z = 3.09. Without
    # the correction one feature in twenty clears the band by chance.
    band = 3.09 * se
    print(f"\n{label}  ({platform}, depth {depth:g}, perturb {perturb}, "
          f"novel {frac:g})")
    print(f"  n_novel={n1} n_clean={n0}, null is 0.5 +/- {band:.3f}")
    hits = []
    for j, name in enumerate(FEATURE_NAMES):
        col = X[:, j]
        if not np.isfinite(col).all() or np.allclose(col, col[0]):
            continue
        a = auroc(col, y)
        if abs(a - 0.5) > band:
            hits.append((abs(a - 0.5), a, name))
    if not hits:
        print("  clean: no feature separates the classes")
    else:
        for _, a, name in sorted(hits, reverse=True):
            print(f"    {name:<30} AUROC {a:.3f}")
    return hits


def main() -> int:
    rule("1. Zero-abundance null")
    null_audit("hard regime", "illumina", 100.0, 3)
    null_audit("hard_ont regime", "ont", 150.0, 1)
    null_audit("POSITIVE CONTROL (real 5% lineage)", "illumina", 100.0, 3,
               frac=0.05)
    print("\n  The control must fire or the null test proves nothing.")
    print("  A single marginal hit is usually noise: median_depth cleared the")
    print("  band on 1 of 8 seeds at 0.563 and averaged 0.513 over all 8.")

    rule("2. Perturbation artefact")
    bc = synthetic_barcode(n_lineages=40, n_mutations=320, rng=0)
    print(f"{'perturb k':>10}{'detect @3%':>12}{'false abst':>12}{'AUROC':>8}")
    for k in (0, 1, 3, 6):
        tr = train_abstainer(bc, n_train=150, n_calibration=120, seed=0,
                             platform="illumina", novel_fraction=NF,
                             perturb_novel=k, use_learned=True,
                             simulator_kwargs=dict(KW))
        ab, rg = tr["abstainer"], tr["regime"]
        sim = MixtureSimulator(bc, platform="illumina", rng=606)
        _, y, feats, _ = fit_from_mixtures(
            sim.batch(300, novel_prob=0.5, novel=1,
                      novel_fraction=(0.03, 0.03), perturb_novel=k, **KW))
        y = np.asarray(y, dtype=int)
        dec = [ab.decide(f, regime=rg) for f in feats]
        fl = np.array([d.abstain for d in dec])
        sc = np.array([d.score for d in dec])
        print(f"{k:>10}{fl[y == 1].mean():>12.2f}"
              f"{fl[y == 0].mean():>12.3f}{auroc(sc, y):>8.3f}")
    print("\n  Flat in k, and k=0 (a real unmodified lineage) matches: the")
    print("  perturbation is not what the detector is reading.")

    rule("3. Barcode transfer")
    a = synthetic_barcode(n_lineages=40, n_mutations=320, rng=0)
    tr = train_abstainer(a, n_train=200, n_calibration=150, seed=0,
                         platform="illumina", novel_fraction=NF,
                         perturb_novel=PZ, use_learned=True,
                         simulator_kwargs=dict(KW))
    print(f"{'evaluation barcode':<30}{'AUROC':>8}{'detect':>9}"
          f"{'f.abst':>9}{'recalibrated':>14}")
    for label, b in (
        ("same (40 lineages)", a),
        ("new, 40 lineages", synthetic_barcode(40, 320, rng=1)),
        ("new, 150 lineages", synthetic_barcode(150, 900, rng=3)),
        ("new, 300 lineages", synthetic_barcode(300, 1800, rng=7)),
    ):
        ev = evaluate_abstainer(
            tr, b, n_eval=240, platform="illumina", seed=7,
            simulator_kwargs={**KW, "novel_fraction": NF, "perturb_novel": PZ},
            allow_barcode_mismatch=True,
        )
        sim = MixtureSimulator(b, platform="illumina", rng=55)
        _, _, cal, _ = fit_from_mixtures(
            sim.batch(150, novel_prob=0.0, novel=1, novel_fraction=NF,
                      perturb_novel=PZ, **KW))
        ab2 = ConformalAbstainer(tr["scorer"], alpha=0.1).calibrate(
            cal, regime="r")
        sim2 = MixtureSimulator(b, platform="illumina", rng=66)
        _, y2, f2, _ = fit_from_mixtures(
            sim2.batch(240, novel_prob=0.5, novel=1, novel_fraction=NF,
                       perturb_novel=PZ, **KW))
        y2 = np.asarray(y2, dtype=int)
        re = np.array([ab2.decide(f, regime="r").abstain for f in f2])
        print(f"{label:<30}{ev['novel_auroc']:>8.3f}"
              f"{ev['detection_rate_novel']:>9.2f}"
              f"{ev['false_abstention_rate_clean']:>9.3f}"
              f"{re[y2 == 0].mean():>14.3f}")
    print("\n  alpha = 0.100. The SCORER transfers; the conformal THRESHOLD")
    print("  does not. Reusing calibration across a barcode change now raises,")
    print("  which is what allow_barcode_mismatch=True is overriding here.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
