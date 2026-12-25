"""Is the false-abstention rate really within alpha, or did the demo see noise?

Runs the conformal layer over many independent repetitions at a larger sample
size and reports the realised false-abstention rate with a binomial confidence
interval. This is the single most important check in the project: if the rate
sits above alpha systematically, the central claim is false.

Usage:  PYTHONPATH=src python scripts/check_conformal.py
"""

from __future__ import annotations

import numpy as np

from wwabstain import (
    ConformalAbstainer,
    LearnedScorer,
    MixtureSimulator,
    OrphanScorer,
    fit_from_mixtures,
    synthetic_barcode,
)


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """Wilson score interval, which behaves near 0 where the normal one does not."""
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    denom = 1 + z**2 / n
    centre = (p + z**2 / (2 * n)) / denom
    half = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / denom
    return (max(0.0, centre - half), min(1.0, centre + half))


def run(scorer_name: str, n_rep: int = 12, n_cal: int = 300, n_test: int = 150,
        alpha: float = 0.10, seed0: int = 0) -> None:
    bc = synthetic_barcode(n_lineages=40, n_mutations=320, rng=1)
    flagged = 0
    total = 0
    per_rep = []

    for rep in range(n_rep):
        seed = seed0 + rep * 97

        scorer = OrphanScorer()
        if scorer_name == "learned":
            sim_tr = MixtureSimulator(bc, rng=seed + 1)
            tr = sim_tr.batch(200, novel_prob=0.5, novel=1, perturb_novel=3)
            X, y, _, _ = fit_from_mixtures(tr)
            scorer = LearnedScorer().fit(X, y)

        sim_cal = MixtureSimulator(bc, rng=seed + 2)
        _, _, cal_feats, _ = fit_from_mixtures(
            sim_cal.batch(n_cal, novel_prob=0.0)
        )
        ab = ConformalAbstainer(scorer, alpha=alpha).calibrate(
            cal_feats, regime="r"
        )

        sim_te = MixtureSimulator(bc, rng=seed + 3)
        _, _, te_feats, _ = fit_from_mixtures(
            sim_te.batch(n_test, novel_prob=0.0)
        )
        flags = [ab.decide(f, regime="r").abstain for f in te_feats]
        flagged += int(np.sum(flags))
        total += len(flags)
        per_rep.append(float(np.mean(flags)))

    lo, hi = wilson(flagged, total)
    print(f"\nscorer                : {scorer_name}")
    print(f"repetitions           : {n_rep}  (calibration {n_cal}, test {n_test})")
    print(f"clean samples total   : {total}")
    print(f"false abstentions     : {flagged}")
    print(f"realised rate         : {flagged / total:.4f}")
    print(f"95% Wilson interval   : [{lo:.4f}, {hi:.4f}]")
    print(f"conformal target      : <= {alpha}")
    verdict = (
        "WITHIN target" if hi <= alpha + 1e-9
        else "ABOVE target" if lo > alpha
        else "indistinguishable from target at this sample size"
    )
    print(f"verdict               : {verdict}")
    print(f"per-repetition rates  : "
          f"{', '.join(f'{r:.3f}' for r in per_rep)}")


if __name__ == "__main__":
    print("Checking the conformal false-abstention guarantee.")
    print("Clean samples only; calibration and test use independent seeds.")
    run("orphan")
    run("learned")
