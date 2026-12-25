"""wwabstain — abstention-aware wastewater lineage deconvolution.

A deconvolution method that reports *when it cannot answer*. The reference
implementation and simulator for the FreyjaAbstain project.

Quick start
-----------
>>> from wwabstain import synthetic_barcode, train_abstainer, evaluate_abstainer
>>> bc = synthetic_barcode(n_lineages=30, n_mutations=250, rng=0)
>>> trained = train_abstainer(bc, n_train=120, n_calibration=80, seed=0)
>>> report = evaluate_abstainer(trained, bc, n_eval=80, seed=7)
>>> report["novel_auroc"] > 0.5
True

Nothing in this package reads a real barcode or real reads yet: the loaders in
``wwabstain.io`` are stubs that document the exact file formats they need,
because those formats must be confirmed against the real tools before being
relied upon. Everything else — the solver, the simulator, the residual
features, the conformal layer and the metrics — runs today on synthetic data
and is what the research contribution actually rests on.
"""

from .barcode import Barcode, align_sample_to_barcode, depth_weights
from .deconvolve import (
    Deconvolution,
    abundance_identifiability,
    deconvolve_lad,
    deconvolve_nnls,
    deconvolve_ridge_lad,
)
from .evaluate import (
    RiskCoverage,
    auroc,
    average_precision,
    brier_score,
    detection_scores,
    expected_calibration_error,
    l1_error,
    lead_time_days,
    risk_coverage,
    rrmse,
    selective_summary,
)
from .excess import (
    EXCESS_FEATURE_NAMES,
    benjamini_hochberg,
    estimate_error_rate,
    excess_sites_detail,
    excess_statistics,
)
from .ood import (
    AbstentionDecision,
    ConformalAbstainer,
    ConformalAbundanceInterval,
    ExcessScorer,
    LearnedScorer,
    OrphanScorer,
    difficulty_from_features,
)
from .pipeline import (
    SampleReport,
    analyse_sample,
    detection_by_abundance,
    evaluate_abstainer,
    fit_from_mixtures,
    train_abstainer,
)
from .residual import (
    FEATURE_NAMES,
    RESIDUAL_FEATURE_NAMES,
    feature_vector,
    residual_features,
    top_unexplained_mutations,
)
from .simulate import (
    AmpliconScheme,
    Mixture,
    MixtureSimulator,
    synthetic_barcode,
)

__version__ = "0.1.0"

__all__ = [
    "AbstentionDecision",
    "AmpliconScheme",
    "Barcode",
    "ConformalAbstainer",
    "ConformalAbundanceInterval",
    "Deconvolution",
    "FEATURE_NAMES",
    "LearnedScorer",
    "Mixture",
    "MixtureSimulator",
    "OrphanScorer",
    "RiskCoverage",
    "SampleReport",
    "abundance_identifiability",
    "align_sample_to_barcode",
    "analyse_sample",
    "auroc",
    "average_precision",
    "brier_score",
    "deconvolve_lad",
    "deconvolve_nnls",
    "deconvolve_ridge_lad",
    "depth_weights",
    "detection_by_abundance",
    "detection_scores",
    "difficulty_from_features",
    "evaluate_abstainer",
    "expected_calibration_error",
    "feature_vector",
    "fit_from_mixtures",
    "l1_error",
    "lead_time_days",
    "residual_features",
    "risk_coverage",
    "rrmse",
    "selective_summary",
    "synthetic_barcode",
    "top_unexplained_mutations",
    "train_abstainer",
]
