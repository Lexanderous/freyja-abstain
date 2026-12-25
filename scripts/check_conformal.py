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

    # The observations are CLUSTERED: all n_test samples in a repetition share
    # one calibration set, so they are not independent and a Wilson interval on
    # the pooled count understates the uncertainty badly. An earlier version of
    # this script did exactly that and reported [0.1002, 0.1220] around 0.1106,
    # an interval that appeared to exclude alpha; accounting for the clustering
    # gives [0.094, 0.127], which does not.
    #
    # The guarantee is marginal over calibration draws, so the right unit of
    # replication is the repetition, not the sample. The interval below uses
    # the spread BETWEEN repetitions.
    rep = np.asarray(per_rep, dtype=float)
    mean_rate = float(rep.mean())
    if len(rep) > 1:
        se = float(rep.std(ddof=1) / np.sqrt(len(rep)))
        # t critical value, 95%, for the small number of repetitions used here.
        tcrit = {2: 12.71, 3: 4.30, 4: 3.18, 5: 2.78, 6: 2.57, 7: 2.45,
                 8: 2.36, 9: 2.31, 10: 2.26, 11: 2.23, 12: 2.20}.get(
                     len(rep) - 1, 2.09)
        lo, hi = mean_rate - tcrit * se, mean_rate + tcrit * se
    else:
        se, lo, hi = float("nan"), *wilson(flagged, total)
    naive_lo, naive_hi = wilson(flagged, total)

    print(f"\nscorer                : {scorer_name}")
    print(f"repetitions           : {n_rep}  (calibration {n_cal}, test {n_test})")
    print(f"clean samples total   : {total}")
    print(f"false abstentions     : {flagged}")
    print(f"realised rate         : {mean_rate:.4f}")
    print(f"95% CI (between-rep)  : [{max(lo, 0.0):.4f}, {hi:.4f}]"
          f"   <- the honest one")
    print(f"   naive pooled Wilson: [{naive_lo:.4f}, {naive_hi:.4f}]"
          f"   (too narrow: ignores clustering)")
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
