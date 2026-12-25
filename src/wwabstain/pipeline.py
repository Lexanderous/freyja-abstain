"""End-to-end: fit, score, decide — plus the training loop over simulations.

This module is the only place the other five are wired together, which keeps
the research components independently testable and lets the paper's ablations
swap any one of them.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .barcode import Barcode, depth_weights
from .deconvolve import Deconvolution, abundance_identifiability, deconvolve_lad
from .evaluate import (
    auroc,
    average_precision,
    detection_scores,
    l1_error,
    risk_coverage,
    rrmse,
    selective_summary,
)
from .ood import (
    ConformalAbstainer,
    ConformalAbundanceInterval,
    LearnedScorer,
    OrphanScorer,
    difficulty_from_features,
)
from .residual import feature_vector, residual_features, top_unexplained_mutations
from .simulate import Mixture, MixtureSimulator


@dataclass
class SampleReport:
    """What the service returns for one sample."""

    abundances: dict[str, float]
    abstained: bool
    novelty_score: float
    p_value: float
    explanation: str
    unexplained_sites: list[dict]
    features: dict[str, float]
    intervals: dict[str, tuple[float, float]] = field(default_factory=dict)
    identifiability: dict[str, tuple[float, float]] = field(default_factory=dict)
    fit: Deconvolution | None = None


def analyse_sample(
    freqs: np.ndarray,
    barcode: Barcode,
    depths: np.ndarray | None = None,
    abstainer: ConformalAbstainer | None = None,
    interval_model: ConformalAbundanceInterval | None = None,
    regime: str = "default",
    min_depth: int = 10,
    weighting: str = "sqrt",
    report_identifiability: bool = False,
) -> SampleReport:
    """Run the full pipeline on one sample's frequency table."""
    w = (
        depth_weights(depths, scheme=weighting, min_depth=min_depth)
        if depths is not None
        else None
    )
    fit = deconvolve_lad(freqs, barcode, weights=w)
    feats = residual_features(fit, barcode, depths=depths)
    reason = top_unexplained_mutations(fit, barcode, k=12)

    if abstainer is not None:
        decision = abstainer.decide(feats, regime=regime, reason=reason)
        abstained, score, p_value = (
            decision.abstain,
            decision.score,
            decision.p_value,
        )
        explanation = decision.explain()
    else:
        score = OrphanScorer().score(feats)
        abstained, p_value = False, float("nan")
        explanation = (
            f"Uncalibrated. Novelty score {score:.3f}; no abstention "
            "threshold is available without a calibration set."
        )

    intervals: dict[str, tuple[float, float]] = {}
    if interval_model is not None:
        difficulty = difficulty_from_features(feats)
        for lin, val in zip(fit.lineages, fit.abundances):
            if val > 1e-3:
                intervals[lin] = interval_model.interval(
                    float(val), difficulty=difficulty
                )

    ident: dict[str, tuple[float, float]] = {}
    if report_identifiability:
        ident = abundance_identifiability(fit, barcode)

    return SampleReport(
        abundances=fit.as_dict(),
        abstained=abstained,
        novelty_score=score,
        p_value=p_value,
        explanation=explanation,
        unexplained_sites=reason,
        features=feats,
        intervals=intervals,
        identifiability=ident,
        fit=fit,
    )


def fit_from_mixtures(
    mixtures: list[Mixture],
    weighting: str = "sqrt",
    min_depth: int = 10,
) -> tuple[np.ndarray, np.ndarray, list[dict], list[dict]]:
    """Deconvolve a batch of simulated mixtures and extract training data.

    Returns ``(X, y, feature_dicts, per_sample_records)`` where ``y`` marks
    whether a held-out lineage was present. The per-sample records carry the
    losses needed for risk-coverage analysis.
    """
    X, y, feats_list, records = [], [], [], []
    for mix in mixtures:
        w = depth_weights(mix.depths, scheme=weighting, min_depth=min_depth)
        fit = deconvolve_lad(mix.freqs, mix.reference, weights=w)
        feats = residual_features(fit, mix.reference, depths=mix.depths)
        truth = mix.truth_vector(fit.lineages)

        X.append(feature_vector(feats))
        y.append(int(mix.has_novel))
        feats_list.append(feats)
        records.append(
            {
                "rrmse": rrmse(fit.abundances, truth),
                "l1": l1_error(fit.abundances, truth),
                "detection": detection_scores(fit.abundances, truth),
                "novel_fraction": mix.novel_fraction,
                "has_novel": bool(mix.has_novel),
                "platform": mix.meta.get("platform"),
                "abundances": fit.abundances,
                "truth": truth,
                "features": feats,
            }
        )
    return np.array(X, dtype=float), np.array(y, dtype=int), feats_list, records


def train_abstainer(
    barcode: Barcode,
    n_train: int = 400,
    n_calibration: int = 200,
    alpha: float = 0.1,
    platform: str = "illumina",
    novel_fraction: tuple[float, float] = (0.02, 0.30),
    perturb_novel: int = 3,
    seed: int = 0,
    use_learned: bool = True,
    simulator_kwargs: dict | None = None,
) -> dict:
    """Train a scorer and calibrate an abstainer end to end on simulations.

    The three splits are kept strictly separate and drawn from independent
    simulator seeds: training fits the scorer, calibration contains **clean
    samples only** and sets the conformal threshold, and evaluation is touched
    once. Reusing calibration data for training is the single easiest way to
    destroy the guarantee, so the splits are built here rather than left to the
    caller.
    """
    kwargs = dict(simulator_kwargs or {})
    kwargs.setdefault("perturb_novel", perturb_novel)
    kwargs.setdefault("novel_fraction", novel_fraction)

    sim_train = MixtureSimulator(barcode, platform=platform, rng=seed)
    sim_cal = MixtureSimulator(barcode, platform=platform, rng=seed + 1000)

    train_mixes = sim_train.batch(n_train, novel_prob=0.5, novel=1, **kwargs)
    X, y, _, train_records = fit_from_mixtures(train_mixes)

    # Calibration: clean samples only, by construction rather than by filtering.
    cal_mixes = sim_cal.batch(n_calibration, novel_prob=0.0, **kwargs)
    _, _, cal_feats, cal_records = fit_from_mixtures(cal_mixes)

    scorer = OrphanScorer()
    if use_learned:
        try:
            scorer = LearnedScorer().fit(X, y)
        except ImportError:  # pragma: no cover
            scorer = OrphanScorer()

    abstainer = ConformalAbstainer(scorer, alpha=alpha).calibrate(
        cal_feats, regime=f"{platform}:sim:{barcode.fingerprint}"
    )

    errors, difficulty = [], []
    for rec in cal_records:
        est, truth = rec["abundances"], rec["truth"]
        d = difficulty_from_features(rec["features"])
        for e, t in zip(est, truth):
            if t > 1e-3 or e > 1e-3:
                errors.append(abs(e - t))
                difficulty.append(d)
    interval_model = ConformalAbundanceInterval(alpha=alpha, scaled=True)
    if len(errors) >= 20:
        interval_model.calibrate(np.array(errors), np.array(difficulty))

    return {
        "scorer": scorer,
        "abstainer": abstainer,
        "interval_model": interval_model,
        # The barcode is PART of the regime. Keying it in means reusing a
        # calibration set across a barcode change fails loudly as an
        # unknown regime, instead of quietly running at 2-3x the
        # false-abstention budget.
        "regime": f"{platform}:sim:{barcode.fingerprint}",
        "barcode_fingerprint": barcode.fingerprint,
        "train_X": X,
        "train_y": y,
        "train_records": train_records,
        "calibration_records": cal_records,
    }


def _check_barcode(trained: dict, barcode: Barcode, allow_mismatch: bool) -> None:
    """Refuse to reuse a calibration set on a barcode it was not measured on.

    Measured at alpha = 0.10, scorer fixed, only the evaluation barcode swapped
    (5 seeds each): 40 lineages 0.094, 150 lineages 0.196, 300 lineages 0.288.
    The scorer transfers fine; the conformal threshold does not. Since the real
    barcode is rebuilt on every phylogeny update, this is a live operational
    hazard rather than a theoretical one.
    """
    want = trained.get("barcode_fingerprint")
    if want is None or allow_mismatch or want == barcode.fingerprint:
        return
    raise ValueError(
        f"calibration was measured on barcode {want}, not "
        f"{barcode.fingerprint}. The conformal threshold does not transfer "
        f"across barcodes: measured false abstention rises to about 0.20 on a "
        f"150-lineage barcode and 0.29 on a 300-lineage one, against an alpha "
        f"of 0.10. Recalibrate with train_abstainer on this barcode, or pass "
        f"allow_barcode_mismatch=True if you are deliberately auditing the "
        f"transfer."
    )


def evaluate_abstainer(
    trained: dict,
    barcode: Barcode,
    n_eval: int = 300,
    platform: str = "illumina",
    seed: int = 7,
    novel_prob: float = 0.5,
    simulator_kwargs: dict | None = None,
    allow_barcode_mismatch: bool = False,
) -> dict:
    """Evaluate once, on a fresh simulator seed, and return every headline number."""
    _check_barcode(trained, barcode, allow_barcode_mismatch)
    kwargs = dict(simulator_kwargs or {})
    sim = MixtureSimulator(barcode, platform=platform, rng=seed)
    mixes = sim.batch(n_eval, novel_prob=novel_prob, novel=1, **kwargs)
    _, y, feats_list, records = fit_from_mixtures(mixes)

    abstainer: ConformalAbstainer = trained["abstainer"]
    regime = trained["regime"]

    scores, p_values, abstained = [], [], []
    for feats in feats_list:
        decision = abstainer.decide(feats, regime=regime)
        scores.append(decision.score)
        p_values.append(decision.p_value)
        abstained.append(decision.abstain)
    scores = np.array(scores)
    abstained = np.array(abstained, dtype=bool)

    losses = np.array([rec["rrmse"] for rec in records], dtype=float)
    rc = risk_coverage(losses, scores, higher_score_means_reject=True)

    clean = y == 0
    return {
        "n_eval": n_eval,
        "novel_auroc": auroc(scores, y),
        "novel_average_precision": average_precision(scores, y),
        "false_abstention_rate_clean": float(abstained[clean].mean())
        if clean.any()
        else float("nan"),
        "alpha": abstainer.alpha,
        "detection_rate_novel": float(abstained[y == 1].mean())
        if (y == 1).any()
        else float("nan"),
        "selective": selective_summary(losses, scores, abstained),
        "aurc": rc.aurc,
        "risk_at_80_coverage": rc.risk_at_coverage(0.8),
        "mean_rrmse": float(np.nanmean(losses)),
        "mean_l1": float(np.nanmean([rec["l1"] for rec in records])),
        "risk_coverage": rc,
        "scores": scores,
        "labels": y,
        "abstained": abstained,
        "records": records,
    }


def detection_by_abundance(
    trained: dict,
    barcode: Barcode,
    bands: tuple[tuple[float, float], ...] = (
        (0.01, 0.02),
        (0.02, 0.05),
        (0.05, 0.10),
        (0.10, 0.20),
        (0.20, 0.40),
    ),
    n_per_band: int = 60,
    platform: str = "illumina",
    seed: int = 11,
    perturb_novel: int = 3,
    simulator_kwargs: dict | None = None,
    allow_barcode_mismatch: bool = False,
) -> list[dict]:
    """Detection rate as a function of how abundant the unseen lineage is.

    This is the limit-of-detection curve, and it is the figure a reviewer will
    look for first. A detector that only fires when the novel lineage is a
    third of the sample has not solved the surveillance problem, because by
    then clinical sequencing has already found it.
    """
    _check_barcode(trained, barcode, allow_barcode_mismatch)
    abstainer: ConformalAbstainer = trained["abstainer"]
    regime = trained["regime"]
    # Conditions must match the ones the abstainer was calibrated under.
    # Hard-coding depth and perturb_novel here made this table report the old
    # easy regime whatever the caller ran: every band read 1.00 while the
    # headline detection rate for the same model was 0.789.
    kwargs = dict(simulator_kwargs or {})
    kwargs.pop("novel_fraction", None)  # set per band below
    kwargs.setdefault("perturb_novel", perturb_novel)
    out = []
    for lo, hi in bands:
        sim = MixtureSimulator(
            barcode, platform=platform, rng=seed + int(lo * 1000)
        )
        mixes = [
            sim.sample(novel=1, novel_fraction=(lo, hi), **kwargs)
            for _ in range(n_per_band)
        ]
        _, _, feats_list, records = fit_from_mixtures(mixes)
        flags = [
            abstainer.decide(f, regime=regime).abstain for f in feats_list
        ]
        out.append(
            {
                "band": f"{lo:.0%}-{hi:.0%}",
                "low": lo,
                "high": hi,
                "n": len(mixes),
                "detection_rate": float(np.mean(flags)),
                "mean_rrmse": float(
                    np.nanmean([r["rrmse"] for r in records])
                ),
                "mean_orphan_mass": float(
                    np.mean([r["features"]["orphan_mass"] for r in records])
                ),
                # Expected alt reads the novel lineage itself contributes at a
                # site only it carries. Below about 1 there is nothing to read,
                # and a detection rate well above the false-abstention floor
                # there means the benchmark is leaking, not that the detector
                # is good.
                "mean_expected_alt_reads": float(
                    np.mean([
                        r["novel_fraction"] * np.median(m.depths[m.depths > 0])
                        for r, m in zip(records, mixes)
                        if (m.depths > 0).any()
                    ])
                ),
            }
        )
    return out
