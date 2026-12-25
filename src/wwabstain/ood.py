"""Novelty scoring, conformal calibration, and the abstention decision.

Three layers, deliberately separated so that each can be defended on its own:

1. **A score.** Either a single interpretable statistic (the orphan-mass
   feature, which needs no training at all) or a small supervised model over
   the residual feature vector. The untrained statistic is the baseline that
   any learned scorer must beat, and reporting both is what stops the project
   from being "we trained a classifier on our own simulator".

2. **A calibration.** Split-conformal novelty detection converts a raw score
   into a p-value against a calibration set of samples known to contain no
   unseen lineage. Under exchangeability this bounds the false-abstention rate
   at the chosen level in finite samples, with no distributional assumption —
   which is the only honest way to set a threshold when the training data are
   simulated and the deployment data are not.

3. **A decision.** Abstain when the conformal p-value falls at or below alpha.
   Alpha is chosen from a risk-coverage curve, not picked to look good.

The guarantee is worth stating precisely, including its limits. If calibration
samples and test samples are exchangeable, then for a sample with no unseen
lineage, P(p <= alpha) <= alpha. Real deployment breaks exchangeability: a new
sewershed, a new primer scheme or a new platform all shift the residual
distribution. The guarantee therefore holds *within a regime*, and
:class:`ConformalAbstainer` keeps calibration sets per regime rather than
pooling them, which is the practical form of that caveat.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .residual import FEATURE_NAMES, feature_vector

try:  # scikit-learn is optional; the untrained scorer works without it.
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.inspection import permutation_importance

    _HAVE_SKLEARN = True
except ImportError:  # pragma: no cover
    _HAVE_SKLEARN = False


@dataclass
class AbstentionDecision:
    """One decision, carrying everything needed to audit it."""

    abstain: bool
    score: float
    p_value: float
    alpha: float
    regime: str
    reason: list[dict] = field(default_factory=list)
    features: dict[str, float] = field(default_factory=dict)

    def explain(self) -> str:
        if not self.abstain:
            return (
                f"Reported. Novelty score {self.score:.3f}, "
                f"conformal p = {self.p_value:.3f} > alpha = {self.alpha:.3f}."
            )
        orphans = [m for m in self.reason if m.get("orphan")]
        head = (
            f"Abstained. Novelty score {self.score:.3f}, "
            f"conformal p = {self.p_value:.3f} <= alpha = {self.alpha:.3f}."
        )
        if orphans:
            sites = ", ".join(
                f"{m['mutation']} at {m['observed_freq']:.0%}"
                for m in orphans[:6]
            )
            return (
                f"{head} {len(orphans)} site(s) carried by no reference "
                f"lineage: {sites}."
            )
        return f"{head} Residual structure is inconsistent with the reference."


class OrphanScorer:
    """The naive untrained baseline: fixed-threshold orphan mass plus residual.

    Kept because it is the obvious first thing anyone would write, and because
    measurement showed it blind to novel lineages below roughly 10% abundance:
    a lineage at 2% contributes about 2% frequency at its private sites, and a
    fixed 20% frequency cut can never see that. Reporting its
    limit-of-detection curve next to :class:`ExcessScorer` is what turns "we
    used a statistical test" from a design choice into a result.
    """

    def __init__(self, orphan_weight: float = 3.0) -> None:
        self.orphan_weight = orphan_weight
        self.fitted_ = True

    def fit(self, X, y=None):  # noqa: D401 - interface compatibility
        return self

    def score(self, features: dict[str, float] | np.ndarray) -> float:
        feats = _as_feature_dict(features)
        return float(
            self.orphan_weight * feats.get("orphan_mass", 0.0)
            + feats.get("unexplained_l1_weighted", 0.0)
        )

    def score_batch(self, rows) -> np.ndarray:
        return np.array([self.score(r) for r in rows], dtype=float)


class ExcessScorer:
    """An untrained, statistically principled novelty score.

    The score is the combined evidence, as a negative log10 p-value, that the
    sites no reference lineage explains carry more alt reads than the fit
    predicts. It has no fitted parameters. It needs no training data. It is
    derived rather than tuned, and it is the baseline the learned model has to
    beat for the learned model to deserve a place in the paper.

    The reason it works at low abundance where a frequency threshold cannot is
    that it aggregates. A lineage at 2% does not produce one striking site; it
    produces twenty mildly surprising ones, all at the sites nothing in the
    reference covers. Fisher's method adds that evidence up, and depth decides
    how much each site is worth.
    """

    def __init__(self, use_combined: bool = True) -> None:
        self.use_combined = use_combined
        self.fitted_ = True

    def fit(self, X, y=None):  # noqa: D401 - interface compatibility
        return self

    def score(self, features: dict[str, float] | np.ndarray) -> float:
        feats = _as_feature_dict(features)
        if self.use_combined:
            return float(feats.get("orphan_combined_log10p", 0.0))
        return float(feats.get("fisher_orphan_statistic", 0.0))

    def score_batch(self, rows) -> np.ndarray:
        return np.array([self.score(r) for r in rows], dtype=float)


def _as_feature_dict(features) -> dict[str, float]:
    if isinstance(features, dict):
        return features
    vec = np.asarray(features, dtype=float)
    return {name: float(vec[i]) for i, name in enumerate(FEATURE_NAMES)}


class LearnedScorer:
    """Gradient-boosted novelty score over the residual feature vector.

    Kept small on purpose. The training signal comes from a simulator, so a
    high-capacity model would learn the simulator's quirks and then fail on
    real reads in a way no internal validation would reveal. A shallow
    gradient-boosting model over sixteen interpretable features is about the
    largest model this evidence base can support.
    """

    def __init__(
        self,
        max_depth: int = 3,
        max_iter: int = 150,
        learning_rate: float = 0.08,
        random_state: int = 0,
    ) -> None:
        if not _HAVE_SKLEARN:  # pragma: no cover
            raise ImportError("scikit-learn is required for LearnedScorer")
        self.model = HistGradientBoostingClassifier(
            max_depth=max_depth,
            max_iter=max_iter,
            learning_rate=learning_rate,
            random_state=random_state,
        )
        self.fitted_ = False

    def fit(self, X: np.ndarray, y: np.ndarray) -> "LearnedScorer":
        self.model.fit(np.asarray(X, dtype=float), np.asarray(y, dtype=int))
        self.fitted_ = True
        return self

    def score(self, features: dict[str, float] | np.ndarray) -> float:
        vec = (
            feature_vector(features)
            if isinstance(features, dict)
            else np.asarray(features, dtype=float)
        )
        return self._raw(vec.reshape(1, -1))[0]

    @staticmethod
    def _sigmoid(z: np.ndarray) -> np.ndarray:
        return 1.0 / (1.0 + np.exp(-z))

    def _raw(self, X: np.ndarray) -> np.ndarray:
        """Score on the decision-function (logit) scale, not the probability.

        MEASURED, and not what was first assumed. On the calibrated simulator
        all 100 clean calibration samples receive an identical score. The first
        guess was that ``predict_proba`` underflowed to exactly 0.0; switching
        to the logit scale disproved it, because the scores are still identical,
        merely at -11.282 instead of 0.0.

        The real cause is that the task became separable once the barcode was
        made realistic, and a depth-3 boosted ensemble on a separable problem
        routes every clean sample to the same terminal leaf. The model is
        *constant* on clean data, so no monotone rescaling can recover a
        ranking that is not there.

        This matters because it quietly destroys the conformal layer. With all
        calibration scores tied, a clean sample at that same value gets
        ``p = (1 + 100) / 101 = 1.0`` and never abstains, while anything else
        gets ``p ~ 0.0099`` and always does. The procedure degenerates into a
        hard threshold, ``alpha`` stops having any effect, and the measured
        false-abstention rate collapses to 0.0017 against a 0.1 budget: valid,
        but vacuous, and spending ~2% of the error budget it was given.

        The logit scale is kept because it is still the right choice -- it
        avoids a real underflow risk and costs nothing -- but it is NOT a fix
        for the tie problem. For a conformal score that actually grades, use
        :class:`ExcessScorer`, whose statistic is continuous by construction;
        its realised rate is 0.0950 against the same 0.1 target.
        """
        if hasattr(self.model, "decision_function"):
            return np.asarray(
                self.model.decision_function(X), dtype=float
            ).ravel()
        return np.asarray(
            self.model.predict_proba(X)[:, 1], dtype=float
        ).ravel()

    def probability(self, features: dict[str, float] | np.ndarray) -> float:
        """The calibrated-looking probability, for display only.

        Never use this for the conformal layer: see :meth:`_raw`.
        """
        vec = (
            feature_vector(features)
            if isinstance(features, dict)
            else np.asarray(features, dtype=float)
        )
        return float(self._sigmoid(self._raw(vec.reshape(1, -1)))[0])

    def score_batch(self, rows) -> np.ndarray:
        X = np.array(
            [
                feature_vector(r) if isinstance(r, dict) else np.asarray(r)
                for r in rows
            ],
            dtype=float,
        )
        # Must use the same scale as score(); a batch path on the probability
        # scale and a single-sample path on the logit scale would silently
        # disagree, and the conformal calibration set is built in batch.
        return self._raw(X)

    def importances(
        self, X: np.ndarray, y: np.ndarray, n_repeats: int = 10
    ) -> dict[str, float]:
        """Permutation importance, for the paper's interpretability section."""
        result = permutation_importance(
            self.model,
            np.asarray(X, dtype=float),
            np.asarray(y, dtype=int),
            n_repeats=n_repeats,
            random_state=0,
        )
        return dict(
            sorted(
                zip(FEATURE_NAMES, result.importances_mean.tolist()),
                key=lambda kv: kv[1],
                reverse=True,
            )
        )


class ConformalAbstainer:
    """Split-conformal novelty detection with per-regime calibration.

    Calibration uses only samples that contain **no** unseen lineage. For a
    test score ``s`` the p-value is

        p = (1 + #{calibration scores >= s}) / (n + 1)

    and the decision is to abstain when ``p <= alpha``. The ``1 +`` in the
    numerator is not cosmetic: it is what makes the finite-sample bound hold
    rather than hold asymptotically.

    Regimes exist because exchangeability is the assumption most likely to
    break in deployment. A calibration set built from Illumina amplicon data at
    one site says little about ONT data from another, so scores are calibrated
    within a named regime and a request for an uncalibrated regime fails loudly
    instead of silently borrowing the wrong reference distribution.
    """

    def __init__(self, scorer, alpha: float = 0.1) -> None:
        self.scorer = scorer
        self.alpha = alpha
        self.calibration_: dict[str, np.ndarray] = {}

    def calibrate(
        self,
        features_rows,
        regime: str = "default",
        labels: np.ndarray | None = None,
    ) -> "ConformalAbstainer":
        """Store the score distribution for clean samples in ``regime``.

        If ``labels`` is given, rows labelled 1 (novel present) are dropped,
        because a calibration set contaminated with novel samples inflates the
        threshold and quietly destroys the guarantee.
        """
        rows = list(features_rows)
        if labels is not None:
            labels = np.asarray(labels, dtype=int)
            if len(labels) != len(rows):
                raise ValueError("labels must match the number of rows")
            rows = [r for r, y in zip(rows, labels) if y == 0]
        if len(rows) < 20:
            raise ValueError(
                f"only {len(rows)} clean calibration samples for regime "
                f"{regime!r}; the p-value grid is too coarse to be useful "
                "below about 20, and a 0.05 threshold needs at least 19"
            )
        self.calibration_[regime] = np.sort(self.scorer.score_batch(rows))
        return self

    def p_value(self, score: float, regime: str = "default") -> float:
        if regime not in self.calibration_:
            raise KeyError(
                f"no calibration set for regime {regime!r}; "
                f"available: {sorted(self.calibration_)}"
            )
        cal = self.calibration_[regime]
        n_ge = int(np.searchsorted(cal, score, side="left"))
        n_ge = len(cal) - n_ge
        return float((1 + n_ge) / (len(cal) + 1))

    def decide(
        self,
        features: dict[str, float],
        regime: str = "default",
        reason: list[dict] | None = None,
        alpha: float | None = None,
    ) -> AbstentionDecision:
        alpha = self.alpha if alpha is None else alpha
        score = self.scorer.score(features)
        p = self.p_value(score, regime=regime)
        return AbstentionDecision(
            abstain=bool(p <= alpha),
            score=score,
            p_value=p,
            alpha=alpha,
            regime=regime,
            reason=reason or [],
            features=dict(features),
        )

    def threshold(self, regime: str = "default", alpha: float | None = None):
        """The score cut-off corresponding to ``alpha``, for reporting."""
        alpha = self.alpha if alpha is None else alpha
        cal = self.calibration_[regime]
        k = int(np.ceil((1 - alpha) * (len(cal) + 1))) - 1
        k = min(max(k, 0), len(cal) - 1)
        return float(cal[k])


class ConformalAbundanceInterval:
    """Split-conformal intervals for individual lineage abundances.

    Calibrated on absolute errors from simulated mixtures, optionally scaled by
    a difficulty estimate so that intervals widen where the fit is poorly
    conditioned. The scaled variant is the one worth shipping: a fixed-width
    interval that is right on average is wrong in both directions at once, too
    wide on clean deep samples and too narrow on exactly the degenerate cases
    where a user would be misled.
    """

    def __init__(self, alpha: float = 0.1, scaled: bool = True) -> None:
        self.alpha = alpha
        self.scaled = scaled
        self.quantile_: float | None = None

    def calibrate(
        self,
        errors: np.ndarray,
        difficulty: np.ndarray | None = None,
    ) -> "ConformalAbundanceInterval":
        errors = np.asarray(errors, dtype=float).ravel()
        if self.scaled:
            if difficulty is None:
                raise ValueError("scaled intervals need a difficulty estimate")
            scale = np.asarray(difficulty, dtype=float).ravel()
            scale = np.maximum(scale, 1e-6)
            scores = errors / scale
        else:
            scores = errors
        n = len(scores)
        if n < 20:
            raise ValueError("need at least 20 calibration residuals")
        q = int(np.ceil((n + 1) * (1 - self.alpha))) - 1
        q = min(max(q, 0), n - 1)
        self.quantile_ = float(np.sort(scores)[q])
        return self

    def interval(
        self, estimate: float, difficulty: float | None = None
    ) -> tuple[float, float]:
        if self.quantile_ is None:
            raise RuntimeError("calibrate() first")
        half = self.quantile_
        if self.scaled:
            if difficulty is None:
                raise ValueError("scaled intervals need a difficulty estimate")
            half = self.quantile_ * max(float(difficulty), 1e-6)
        return (
            float(max(0.0, estimate - half)),
            float(min(1.0, estimate + half)),
        )


def difficulty_from_features(features: dict[str, float]) -> float:
    """A scalar difficulty estimate used to scale conformal intervals.

    Combines the three things that genuinely make an abundance estimate
    unreliable: a near-degenerate support, shallow or patchy coverage, and a
    residual the fit could not absorb. Deliberately simple and monotone, so
    that a reader can see why an interval widened.
    """
    coherence = float(features.get("support_coherence", 0.0))
    covered = float(features.get("covered_fraction", 1.0))
    depth = float(features.get("median_depth", 0.0))
    unexplained = float(features.get("unexplained_l1_weighted", 0.0))

    degeneracy = 1.0 / max(1e-3, 1.0 - min(coherence, 0.999))
    coverage_penalty = 1.0 / max(0.05, covered)
    depth_penalty = 1.0 / np.sqrt(max(depth, 1.0))
    return float(
        np.sqrt(degeneracy) * coverage_penalty * (depth_penalty + unexplained)
    )
