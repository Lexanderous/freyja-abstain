"""Residual features: the evidence that something is missing from the reference.

After a constrained fit, the residual ``r = f - B x`` is not noise. Its
structure says which failure happened:

* **Pure sampling noise** scatters symmetrically around zero, is spatially
  unstructured, and shrinks with depth.
* **Amplicon dropout** produces zero-depth blocks, which are excluded by
  weighting and so should not enter the residual at all.
* **A lineage outside the reference** produces a specific, recognisable
  signature: a set of sites at appreciable frequency that *no reference column
  carries*, plus correlated positive residuals at sites the unseen lineage
  shares with nothing in the dictionary.

The single most discriminative feature is the last one, and it needs no model
to understand: a mutation observed at 40% frequency that every reference
lineage lacks cannot be explained by any non-negative combination of those
lineages. Everything else here is a refinement of that observation.

All features are computed from quantities a deployment already has, so none of
them requires extra sequencing or extra passes over the reads.
"""

from __future__ import annotations

import numpy as np

from .barcode import Barcode
from .deconvolve import Deconvolution
from .excess import (
    EXCESS_FEATURE_NAMES,
    estimate_error_rate,
    excess_statistics,
)

RESIDUAL_FEATURE_NAMES: tuple[str, ...] = (
    "unexplained_l1",
    "unexplained_l1_weighted",
    "unexplained_l1_unnormalised",
    "residual_max_positive",
    "residual_p95_positive",
    "orphan_count",
    "orphan_mass",
    "orphan_max_freq",
    "residual_concentration",
    "residual_positive_share",
    "residual_autocorr",
    "support_size",
    "abundance_entropy",
    "support_coherence",
    "fit_mass_deficit",
    "covered_fraction",
    "median_depth",
)

#: The full feature vector: residual geometry plus the depth-aware count tests.
FEATURE_NAMES: tuple[str, ...] = RESIDUAL_FEATURE_NAMES + EXCESS_FEATURE_NAMES


def residual_features(
    fit: Deconvolution,
    barcode: Barcode | np.ndarray,
    depths: np.ndarray | None = None,
    orphan_freq_threshold: float = 0.2,
    orphan_barcode_threshold: float = 0.1,
    support_threshold: float = 1e-3,
    autocorr_lag: int = 1,
    positions: np.ndarray | None = None,
    error_rate: float | None = None,
    include_excess: bool = True,
) -> dict[str, float]:
    """Compute the full feature vector for one fit.

    Parameters
    ----------
    orphan_freq_threshold:
        A site must exceed this observed frequency to count as a *fixed
        threshold* orphan. Retained only as the naive baseline: measurement
        showed it blind below roughly 10% novel abundance, which is why the
        depth-aware tests in :mod:`wwabstain.excess` exist. Keep it in the
        vector so the paper can show the gap rather than assert it.
    orphan_barcode_threshold:
        A site counts as an orphan only if *every* reference lineage carries it
        below this value.
    error_rate:
        Per-base sequencing error floor passed to the depth-aware tests.
    include_excess:
        Compute the binomial excess tests. Requires ``depths``; silently
        skipped without them, which is why ``depths`` should essentially always
        be supplied.
    """
    B = barcode.matrix if isinstance(barcode, Barcode) else np.asarray(barcode)
    if positions is None:
        positions = (
            barcode.positions
            if isinstance(barcode, Barcode)
            else np.arange(B.shape[0])
        )
    positions = np.asarray(positions)

    f = fit.observed
    r = fit.residual
    w = fit.weights
    used = w > 0

    f_used, r_used, w_used = f[used], r[used], w[used]
    pos_used = positions[used] if len(positions) == len(f) else None

    f_norm = np.abs(f_used).sum()
    out: dict[str, float] = {}

    out["unexplained_l1"] = float(
        np.abs(r_used).sum() / f_norm if f_norm > 0 else 0.0
    )
    wf_norm = float((w_used * np.abs(f_used)).sum())
    out["unexplained_l1_weighted"] = float(
        (w_used * np.abs(r_used)).sum() / wf_norm if wf_norm > 0 else 0.0
    )
    # Freyja's own `resid` is this quantity without the denominator. It is kept
    # here purely so the paper can demonstrate, rather than assert, that an
    # unnormalised depth-weighted residual is not comparable across samples:
    # it scales with depth and with the number of covered sites, so a single
    # threshold on it cannot work across a real surveillance programme.
    out["unexplained_l1_unnormalised"] = float((w_used * np.abs(r_used)).sum())

    positive = np.clip(r_used, 0.0, None)
    out["residual_max_positive"] = float(positive.max() if positive.size else 0.0)
    out["residual_p95_positive"] = float(
        np.percentile(positive, 95) if positive.size else 0.0
    )

    # Orphan sites: observed high, unexplainable by any reference column.
    max_per_site = B.max(axis=1) if B.size else np.zeros_like(f)
    orphan = (
        (f > orphan_freq_threshold)
        & (max_per_site < orphan_barcode_threshold)
        & used
    )
    out["orphan_count"] = float(orphan.sum())
    out["orphan_mass"] = float(f[orphan].sum())
    out["orphan_max_freq"] = float(f[orphan].max() if orphan.any() else 0.0)

    # How concentrated is the residual? A few big misses look like a missing
    # component; many small ones look like noise.
    abs_r = np.abs(r_used)
    total_r = abs_r.sum()
    if total_r > 0 and abs_r.size >= 5:
        top5 = np.sort(abs_r)[-5:].sum()
        out["residual_concentration"] = float(top5 / total_r)
        out["residual_positive_share"] = float(positive.sum() / total_r)
    else:
        out["residual_concentration"] = 0.0
        out["residual_positive_share"] = 0.0

    out["residual_autocorr"] = _positional_autocorr(
        r_used, pos_used, lag=autocorr_lag
    )

    support = fit.support(support_threshold)
    out["support_size"] = float(len(support))
    x = fit.abundances
    mass = x.sum()
    if mass > 0:
        p = x[x > 0] / mass
        out["abundance_entropy"] = float(-(p * np.log(p)).sum())
    else:
        out["abundance_entropy"] = 0.0

    out["support_coherence"] = _support_coherence(B, support)
    out["fit_mass_deficit"] = float(max(0.0, 1.0 - mass))

    out["covered_fraction"] = float(used.mean())
    if depths is not None:
        d = np.asarray(depths, dtype=float)
        covered = d[d > 0]
        out["median_depth"] = float(np.median(covered)) if covered.size else 0.0
    else:
        out["median_depth"] = 0.0

    if include_excess and depths is not None:
        # A fixed error floor is wrong for anything but Illumina, and getting it
        # wrong in this direction manufactures detections. Measured: with the
        # old hard-coded 0.002 against ONT's true 0.02, every orphan site with
        # any coverage looked like overwhelming excess, and novel samples were
        # "detected" at 0.90 while the lineage contributed 0.5 expected alt
        # reads -- flat across a 50x abundance range, which is the signature of
        # a detector reading an artefact rather than a lineage.
        #
        # estimate_error_rate existed for this and was never called: exported,
        # documented as adapting per sample, and dead. None now means estimate.
        eff_error = (
            estimate_error_rate(
                fit.observed, depths, barcode, fitted=fit.fitted
            )
            if error_rate is None
            else error_rate
        )
        out["estimated_error_rate"] = float(eff_error)
        out.update(
            excess_statistics(
                fit,
                barcode,
                depths,
                error_rate=eff_error,
                orphan_barcode_threshold=orphan_barcode_threshold,
            )
        )
    else:
        out.setdefault("estimated_error_rate", float(error_rate or 0.002))
        for name in EXCESS_FEATURE_NAMES:
            out.setdefault(name, 0.0)

    return out


def feature_vector(features: dict[str, float]) -> np.ndarray:
    """Order a feature dict into the canonical vector."""
    return np.array(
        [float(features.get(name, 0.0)) for name in FEATURE_NAMES],
        dtype=float,
    )


def top_unexplained_mutations(
    fit: Deconvolution,
    barcode: Barcode | np.ndarray,
    k: int = 10,
    mutations: list[str] | None = None,
) -> list[dict]:
    """The sites the fit explains worst, as a human-readable reason string.

    This is the abstention output a public-health user actually acts on. "I am
    not confident" is not useful on its own; "these eleven mutations are at
    high frequency and no lineage in my reference carries them" tells a lab
    exactly which sample to sequence deeply.
    """
    B = barcode.matrix if isinstance(barcode, Barcode) else np.asarray(barcode)
    if mutations is None:
        mutations = (
            list(barcode.mutations)
            if isinstance(barcode, Barcode)
            else [f"site_{i}" for i in range(B.shape[0])]
        )
    f, r, w = fit.observed, fit.residual, fit.weights
    max_per_site = B.max(axis=1) if B.size else np.zeros_like(f)
    score = np.where(w > 0, np.clip(r, 0.0, None), 0.0)
    order = np.argsort(score)[::-1][:k]
    return [
        {
            "mutation": mutations[i],
            "observed_freq": float(f[i]),
            "fitted_freq": float(fit.fitted[i]),
            "residual": float(r[i]),
            "max_in_reference": float(max_per_site[i]),
            "orphan": bool(f[i] > 0.2 and max_per_site[i] < 0.1),
        }
        for i in order
        if score[i] > 0
    ]


def _positional_autocorr(
    r: np.ndarray, positions: np.ndarray | None, lag: int = 1
) -> float:
    """Lag-``lag`` autocorrelation of the residual along the genome.

    Adjacent sites carried by the same unmodelled lineage tend to be missed
    together, so positive autocorrelation is weak evidence of a structural
    miss rather than noise. Computed on position-sorted residuals; returns 0
    when there is nothing to correlate.
    """
    if r.size <= lag + 2:
        return 0.0
    if positions is not None and len(positions) == len(r):
        order = np.argsort(positions)
        seq = r[order]
    else:
        seq = r
    a, b = seq[:-lag], seq[lag:]
    a = a - a.mean()
    b = b - b.mean()
    denom = np.sqrt((a @ a) * (b @ b))
    if denom <= 0:
        return 0.0
    return float((a @ b) / denom)


def _support_coherence(B: np.ndarray, support: np.ndarray) -> float:
    """Worst pairwise cosine similarity among the lineages actually used.

    High values mean the reported split between two lineages is arbitrary.
    This belongs in the feature vector because a near-degenerate support also
    makes the residual less informative: the fit can absorb a missing lineage
    by trading mass between two nearly identical columns.
    """
    if B.size == 0 or len(support) < 2:
        return 0.0
    sub = B[:, support]
    norms = np.linalg.norm(sub, axis=0)
    norms[norms == 0] = np.inf
    unit = sub / norms
    gram = np.abs(unit.T @ unit)
    np.fill_diagonal(gram, 0.0)
    return float(gram.max())
