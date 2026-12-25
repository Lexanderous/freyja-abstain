"""Metrics for abundance accuracy, novelty detection, and selective prediction.

Two conventions are fixed here and should not be changed later without saying
so in the paper, because both are places where a generous choice would inflate
the numbers:

* **Truth vectors are not renormalised.** When a held-out lineage holds 10% of
  a sample, the known-lineage truth sums to 0.90. Renormalising to 1 would mean
  grading the method on a question it was not asked and would hide the very
  error being studied.

* **Abundance error is measured over the union of reported and true support.**
  Scoring only the lineages a method reports rewards a method for reporting
  less, and scoring only true lineages ignores false positives entirely.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def rrmse(estimate: np.ndarray, truth: np.ndarray, eps: float = 1e-12) -> float:
    """Relative root mean squared error, ``||x - t|| / ||t||``.

    This is the convention used by the published wastewater deconvolution
    comparisons, which makes results comparable to them. It is scale-free in
    the truth, which also means it is unstable when the truth is nearly zero,
    so report it alongside the L1 error rather than on its own.
    """
    estimate = np.asarray(estimate, dtype=float)
    truth = np.asarray(truth, dtype=float)
    denom = np.sqrt((truth**2).sum())
    if denom < eps:
        return float("nan")
    return float(np.sqrt(((estimate - truth) ** 2).sum()) / denom)


def l1_error(estimate: np.ndarray, truth: np.ndarray) -> float:
    """Total absolute abundance error.

    Interpretable in the units a user cares about: an L1 error of 0.2 means a
    fifth of the sample was assigned to the wrong lineages. Half of this is the
    total variation distance.
    """
    return float(np.abs(np.asarray(estimate) - np.asarray(truth)).sum())


def detection_scores(
    estimate: np.ndarray,
    truth: np.ndarray,
    threshold: float = 0.01,
) -> dict[str, float]:
    """Precision, recall and F1 for "is this lineage present at all".

    The threshold is the detection limit being claimed. 1% is a defensible
    default for amplicon wastewater data; anything below the sequencing error
    floor is not a detection, it is a rounding artefact.
    """
    est = np.asarray(estimate, dtype=float) >= threshold
    tru = np.asarray(truth, dtype=float) >= threshold
    tp = int((est & tru).sum())
    fp = int((est & ~tru).sum())
    fn = int((~est & tru).sum())
    precision = tp / (tp + fp) if (tp + fp) else 0.0
    recall = tp / (tp + fn) if (tp + fn) else 0.0
    f1 = (
        2 * precision * recall / (precision + recall)
        if (precision + recall)
        else 0.0
    )
    return {
        "precision": float(precision),
        "recall": float(recall),
        "f1": float(f1),
        "tp": float(tp),
        "fp": float(fp),
        "fn": float(fn),
    }


def auroc(scores: np.ndarray, labels: np.ndarray) -> float:
    """Area under the ROC curve, computed from ranks.

    Implemented directly so the package has no hard scikit-learn dependency for
    its headline metric, and so ties are handled explicitly: tied scores get
    averaged ranks, which is what makes AUROC equal the probability that a
    random positive outranks a random negative.
    """
    scores = np.asarray(scores, dtype=float)
    labels = np.asarray(labels, dtype=int)
    n_pos = int((labels == 1).sum())
    n_neg = int((labels == 0).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    order = np.argsort(scores)
    ranks = np.empty(len(scores), dtype=float)
    ranks[order] = np.arange(1, len(scores) + 1, dtype=float)
    # Average ranks within tied groups.
    sorted_scores = scores[order]
    i = 0
    while i < len(sorted_scores):
        j = i
        while j + 1 < len(sorted_scores) and sorted_scores[j + 1] == sorted_scores[i]:
            j += 1
        if j > i:
            avg = (i + j + 2) / 2.0
            ranks[order[i : j + 1]] = avg
        i = j + 1
    sum_pos = ranks[labels == 1].sum()
    return float((sum_pos - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg))


def average_precision(scores: np.ndarray, labels: np.ndarray) -> float:
    """Area under the precision-recall curve.

    Reported alongside AUROC because novelty events are rare in deployment, and
    AUROC flatters a detector when negatives dominate.
    """
    scores = np.asarray(scores, dtype=float)
    labels = np.asarray(labels, dtype=int)
    if labels.sum() == 0:
        return float("nan")
    order = np.argsort(scores)[::-1]
    y = labels[order]
    tp = np.cumsum(y)
    precision = tp / np.arange(1, len(y) + 1)
    return float((precision * y).sum() / y.sum())


def expected_calibration_error(
    probabilities: np.ndarray, labels: np.ndarray, n_bins: int = 10
) -> float:
    """Equal-width-bin expected calibration error."""
    p = np.asarray(probabilities, dtype=float)
    y = np.asarray(labels, dtype=int)
    edges = np.linspace(0.0, 1.0, n_bins + 1)
    total = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        mask = (p > lo) & (p <= hi) if lo > 0 else (p >= lo) & (p <= hi)
        if not mask.any():
            continue
        total += mask.mean() * abs(y[mask].mean() - p[mask].mean())
    return float(total)


def brier_score(probabilities: np.ndarray, labels: np.ndarray) -> float:
    p = np.asarray(probabilities, dtype=float)
    y = np.asarray(labels, dtype=float)
    return float(((p - y) ** 2).mean())


@dataclass
class RiskCoverage:
    """A risk-coverage curve and its summary numbers."""

    coverage: np.ndarray
    risk: np.ndarray
    thresholds: np.ndarray
    aurc: float
    full_risk: float

    def risk_at_coverage(self, target: float) -> float:
        """Risk when accepting the ``target`` fraction of samples."""
        if len(self.coverage) == 0:
            return float("nan")
        idx = int(np.argmin(np.abs(self.coverage - target)))
        return float(self.risk[idx])

    def coverage_at_risk(self, target: float) -> float:
        """Largest coverage whose risk stays at or below ``target``."""
        ok = self.risk <= target
        if not ok.any():
            return 0.0
        return float(self.coverage[ok].max())


def risk_coverage(
    losses: np.ndarray,
    scores: np.ndarray,
    higher_score_means_reject: bool = True,
) -> RiskCoverage:
    """Build a risk-coverage curve.

    Samples are sorted by how confidently they should be *kept*, then the mean
    loss over the kept set is traced as the kept fraction grows. The area under
    this curve summarises a selective predictor in one number that cannot be
    gamed by moving a threshold, which is why it, not accuracy at one operating
    point, is the right headline metric for an abstention method.
    """
    losses = np.asarray(losses, dtype=float)
    scores = np.asarray(scores, dtype=float)
    if len(losses) != len(scores):
        raise ValueError("losses and scores must be the same length")
    keep_order = np.argsort(scores if higher_score_means_reject else -scores)
    ordered_loss = losses[keep_order]
    ordered_score = scores[keep_order]
    valid = ~np.isnan(ordered_loss)
    ordered_loss = ordered_loss[valid]
    ordered_score = ordered_score[valid]
    n = len(ordered_loss)
    if n == 0:
        empty = np.array([])
        return RiskCoverage(empty, empty, empty, float("nan"), float("nan"))
    cum = np.cumsum(ordered_loss)
    counts = np.arange(1, n + 1)
    risk = cum / counts
    coverage = counts / n
    return RiskCoverage(
        coverage=coverage,
        risk=risk,
        thresholds=ordered_score,
        aurc=float(np.trapezoid(risk, coverage)),
        full_risk=float(risk[-1]),
    )


def selective_summary(
    losses: np.ndarray,
    scores: np.ndarray,
    abstained: np.ndarray,
) -> dict[str, float]:
    """Headline numbers for one operating point.

    ``risk_reduction`` is the quantity that justifies the whole project: how
    much the error on reported samples falls once the flagged ones are held
    back. If it is near zero, the detector is flagging the wrong samples, and
    no amount of AUROC makes up for that.
    """
    losses = np.asarray(losses, dtype=float)
    abstained = np.asarray(abstained, dtype=bool)
    kept = ~abstained & ~np.isnan(losses)
    all_valid = ~np.isnan(losses)
    full = float(np.mean(losses[all_valid])) if all_valid.any() else float("nan")
    selective = float(np.mean(losses[kept])) if kept.any() else float("nan")
    return {
        "coverage": float(kept.sum() / max(all_valid.sum(), 1)),
        "abstention_rate": float(abstained.mean()),
        "risk_full": full,
        "risk_selective": selective,
        "risk_reduction": float(full - selective)
        if not (np.isnan(full) or np.isnan(selective))
        else float("nan"),
    }


def lead_time_days(
    flag_dates: list, designation_date, only_first: bool = True
) -> float | None:
    """Days between the first novelty flag and a lineage's designation date.

    The metric that matters operationally. Accuracy on synthetic mixtures
    persuades a reviewer; "the flag fired 24 days before this lineage had a
    name" persuades a public-health lab. Returns ``None`` when no flag precedes
    the designation, which is itself a result and should be reported as such
    rather than dropped from the average.
    """
    import datetime as _dt

    def _d(v):
        if isinstance(v, _dt.datetime):
            return v.date()
        if isinstance(v, _dt.date):
            return v
        return _dt.date.fromisoformat(str(v))

    designation = _d(designation_date)
    earlier = [_d(f) for f in flag_dates if _d(f) <= designation]
    if not earlier:
        return None
    reference = min(earlier) if only_first else max(earlier)
    return float((designation - reference).days)
