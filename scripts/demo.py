"""Run the whole method on simulated data and print the headline numbers.

This is the smoke test for the scientific claim, not just the code. It trains
an abstainer, evaluates it once on a fresh seed, and prints:

* novelty-detection AUROC and average precision,
* the realised false-abstention rate against the conformal alpha,
* how much abstention reduces error on the samples it still reports,
* the limit-of-detection curve by novel-lineage abundance,
* the learned scorer's feature importances,
* the untrained orphan baseline, for comparison.

Every number here comes from a simulator, so none of it is evidence about real
wastewater. It is evidence that the method is implemented correctly and that
the claim is measurable.

Usage:  PYTHONPATH=src python scripts/demo.py [--fast]
"""

from __future__ import annotations

import argparse
import sys

import numpy as np

from wwabstain import (
    BENCHMARK_REGIMES,
    ConformalAbstainer,
    LearnedScorer,
    MixtureSimulator,
    OrphanScorer,
    analyse_sample,
    detection_by_abundance,
    evaluate_abstainer,
    fit_from_mixtures,
    synthetic_barcode,
    train_abstainer,
)


def rule(title: str) -> None:
    print(f"\n{title}")
    print("-" * len(title))


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fast", action="store_true", help="smaller batches")
    ap.add_argument("--alpha", type=float, default=0.10)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument(
        "--regime", default="hard", choices=sorted(BENCHMARK_REGIMES),
        help="benchmark difficulty; 'easy' saturates and is kept only "
             "for comparison with the numbers published before "
             "2026-12-26",
    )
    args = ap.parse_args(argv)

    reg = dict(BENCHMARK_REGIMES[args.regime])
    platform = reg.pop("platform")
    novel_fraction = reg.pop("novel_fraction")
    perturb = reg.pop("perturb_novel")
    sim_kw = dict(reg)  # whatever is left is passed straight to the simulator

    n_train = 150 if args.fast else 500
    n_cal = 100 if args.fast else 300
    n_eval = 120 if args.fast else 400
    n_band = 40 if args.fast else 100

    rule("Reference barcode")
    bc = synthetic_barcode(n_lineages=40, n_mutations=320, rng=args.seed)
    print(f"lineages           : {bc.n_lineages}")
    print(f"mutation sites     : {bc.n_mutations}")
    print(f"mutual coherence   : {bc.coherence():.4f}")
    worst = bc.nearest_neighbours(3)
    print("most confusable    :")
    for a, b, sim in worst:
        print(f"  {a} vs {b}: cosine {sim:.4f}")
    print(
        "\nNote: coherence near 1 means some abundance splits are close to\n"
        "unidentifiable from any single sample. That is a property of real\n"
        "lineage barcodes too, and it is why this package reports\n"
        "identifiability ranges rather than point estimates alone."
    )

    rule(f"Training (regime={args.regime}, train={n_train}, "
         f"calibration={n_cal}, alpha={args.alpha})")
    print(f"conditions         : {platform}, novel {novel_fraction[0]:.1%}"
          f"-{novel_fraction[1]:.1%}, depth {sim_kw.get('mean_depth', 500):g}, "
          f"perturb {perturb}")
    trained = train_abstainer(
        bc,
        n_train=n_train,
        n_calibration=n_cal,
        alpha=args.alpha,
        seed=args.seed,
        platform=platform,
        novel_fraction=novel_fraction,
        perturb_novel=perturb,
        simulator_kwargs=dict(sim_kw),
    )
    print(f"scorer             : {type(trained['scorer']).__name__}")
    print(f"regime             : {trained['regime']}")
    print(
        f"calibration points : "
        f"{len(trained['abstainer'].calibration_[trained['regime']])}"
    )
    print(
        f"score threshold    : "
        f"{trained['abstainer'].threshold(trained['regime']):.4f}"
    )

    rule(f"Evaluation on a fresh seed (n={n_eval})")
    # The evaluation MUST run under the same conditions as training. A
    # sweep script that passed these to training only left every
    # evaluation at the default abundance, and the AUROC column then did
    # not move with the regime it was labelled with.
    result = evaluate_abstainer(
        trained, bc, n_eval=n_eval, seed=args.seed + 77, platform=platform,
        simulator_kwargs={
            **sim_kw, "novel_fraction": novel_fraction,
            "perturb_novel": perturb,
        },
    )
    print(f"novelty AUROC                 : {result['novel_auroc']:.3f}")
    print(f"novelty average precision     : {result['novel_average_precision']:.3f}")
    print(
        f"detection rate (novel present): {result['detection_rate_novel']:.3f}"
    )
    print(
        f"false abstention (clean)      : "
        f"{result['false_abstention_rate_clean']:.3f}  "
        f"(conformal target <= {args.alpha})"
    )
    sel = result["selective"]
    print(f"coverage                      : {sel['coverage']:.3f}")
    print(f"RRMSE, all samples            : {sel['risk_full']:.3f}")
    print(f"RRMSE, reported samples only  : {sel['risk_selective']:.3f}")
    print(f"error reduction from abstaining: {sel['risk_reduction']:+.3f}")
    print(f"area under risk-coverage curve : {result['aurc']:.3f}")

    rel = (
        sel["risk_reduction"] / sel["risk_full"]
        if sel["risk_full"] > 0 else 0.0
    )
    if sel["risk_reduction"] <= 0:
        print(
            "\n  WARNING: abstention did not reduce error on reported samples.\n"
            "  The detector is flagging the wrong samples. A high AUROC does\n"
            "  not rescue this; it is the number that decides whether the\n"
            "  method is useful."
        )
    elif sel["risk_reduction"] < 0.01:
        # A threshold of <= 0 was too lax to catch this: under the hard regime
        # the reduction is +0.004, which is "no reduction" in any practical
        # sense while still passing a > 0 test.
        print(
            f"\n  NOTE: abstention reduces error by only "
            f"{sel['risk_reduction']:+.3f} ({rel:.0%} of baseline risk).\n"
            "  This is not a failure of the detector, it is a property of the\n"
            "  regime: a lineage at 0.5-5% barely perturbs the fit, so there is\n"
            "  little error available to remove. Under the easy regime the same\n"
            "  machinery showed +0.110, because a lineage at 30% wrecks the fit.\n"
            "  It means the value of abstaining here is FLAGGING a novel lineage\n"
            "  for an analyst, not improving the abundance estimates of the\n"
            "  samples it keeps. Those are different claims and the paper should\n"
            "  not use the second to argue the first."
        )

    rule("Limit of detection: can it see a small unseen lineage?")
    curve = detection_by_abundance(
        trained, bc, n_per_band=n_band, seed=args.seed + 11,
        platform=platform, perturb_novel=perturb,
        simulator_kwargs=dict(sim_kw),
    )
    print(f"{'novel share':>12} {'detected':>10} {'RRMSE':>8} "
          f"{'orphan mass':>12} {'alt reads':>11}")
    for row in curve:
        print(
            f"{row['band']:>12} {row['detection_rate']:>10.2f} "
            f"{row['mean_rrmse']:>8.3f} {row['mean_orphan_mass']:>12.4f} "
            f"{row['mean_expected_alt_reads']:>11.1f}"
        )
    print(
        "\nThe 'alt reads' column is the expected number of reads the novel\n"
        "lineage contributes AT ONE SITE only it carries. A lineage with ~20\n"
        "private sites carries roughly 20 times this in total, and pooling\n"
        "across sites is the whole point: a lineage at 1% produces no striking\n"
        "site, only many slightly-elevated ones. So detection well above the\n"
        "false-abstention floor at under one read per site is expected and\n"
        "legitimate.\n\n"
        "What is NOT legitimate is a detection rate that does not FALL as this\n"
        "column falls. Flat at 0.90 across a 50x abundance range is how the\n"
        "reference-column leak was found on 2026-12-26: clean samples were fit\n"
        "against the full barcode and novel ones against a barcode missing a\n"
        "column, so the detector read the setup, not the sample.\n"
    )
    print(
        "The top-left cell is the one that matters. Detecting a novel lineage\n"
        "once it holds a third of the sample is easy and late; detecting it at\n"
        "2 per cent is the surveillance problem."
    )

    rule("Learned scorer vs untrained orphan baseline")
    scorer = trained["scorer"]
    if isinstance(scorer, LearnedScorer):
        importances = scorer.importances(
            trained["train_X"], trained["train_y"], n_repeats=5
        )
        print("permutation importance (top 6):")
        for name, val in list(importances.items())[:6]:
            print(f"  {name:<28} {val:+.4f}")

    sim = MixtureSimulator(bc, rng=args.seed + 999)
    mixes = sim.batch(n_eval // 2, novel_prob=0.5, novel=1,
                      perturb_novel=perturb, novel_fraction=novel_fraction,
                      **sim_kw)
    _, y, feats, _ = fit_from_mixtures(mixes)
    from wwabstain import auroc

    baseline = OrphanScorer()
    base_scores = baseline.score_batch(feats)
    learned_scores = scorer.score_batch(feats)
    print(f"\n  orphan baseline AUROC : {auroc(base_scores, y):.3f}")
    print(f"  learned scorer AUROC  : {auroc(learned_scores, y):.3f}")
    print(
        "\n  If the learned scorer does not clearly beat the untrained\n"
        "  baseline, report the baseline as the method. A one-line statistic\n"
        "  that works is a better result than a model that matches it."
    )

    rule("One sample, end to end")
    sim2 = MixtureSimulator(bc, rng=args.seed + 4242)
    mix = sim2.sample(n_lineages=4, novel=1, novel_fraction=(0.12, 0.12),
                      perturb_novel=4)
    report = analyse_sample(
        mix.freqs,
        mix.reference,
        depths=mix.depths,
        abstainer=trained["abstainer"],
        interval_model=trained["interval_model"],
        regime=trained["regime"],
    )
    print(f"truth (held out)   : {mix.novel_lineages[0]} at "
          f"{mix.novel_fraction:.1%}")
    print(f"decision           : {'ABSTAIN' if report.abstained else 'REPORT'}")
    print(f"explanation        : {report.explanation}")
    print("top abundances     :")
    for lin, val in sorted(
        report.abundances.items(), key=lambda kv: -kv[1]
    )[:4]:
        lo, hi = report.intervals.get(lin, (float("nan"), float("nan")))
        truth_val = mix.true_abundances.get(lin, 0.0)
        print(
            f"  {lin:<10} {val:6.3f}  interval [{lo:.3f}, {hi:.3f}]  "
            f"true {truth_val:.3f}"
        )
    if report.unexplained_sites:
        print("worst-explained sites:")
        for site in report.unexplained_sites[:5]:
            tag = " ORPHAN" if site["orphan"] else ""
            print(
                f"  {site['mutation']:<10} observed {site['observed_freq']:.2f} "
                f"fitted {site['fitted_freq']:.2f} "
                f"max-in-ref {site['max_in_reference']:.2f}{tag}"
            )

    rule("Caveats this demo cannot escape")
    print(
        "1. Every number above comes from a simulator whose error model is an\n"
        "   assumption, not a measurement. Dropout rate, depth dispersion and\n"
        "   platform error rates all need calibrating against real runs.\n"
        "2. The barcode is synthetic. Real barcodes are larger, sparser and\n"
        "   more degenerate, and must be built from a dated phylogeny.\n"
        "3. The scorer is trained on the same simulator it is evaluated on.\n"
        "   Only real reads test whether the residual features generalise."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
