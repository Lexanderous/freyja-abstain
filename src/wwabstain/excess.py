"""Depth-aware tests for alt-allele counts the fit cannot explain.

Why this module exists
----------------------
The first version of this project scored novelty with a fixed-threshold
"orphan" rule: count sites whose observed frequency exceeds 20% and which no
reference lineage carries. Running the limit-of-detection curve showed that
rule to be dead weight below about 10% novel abundance, and for an obvious
reason. A lineage present at 2% contributes roughly 2% frequency at the sites
only it carries. A fixed 20% threshold can never see it. Yet 2% is exactly the
abundance at which surveillance is worth doing, because by the time a lineage
is a third of the sample, clinical sequencing has already named it.

The fix is to stop thresholding frequencies and start testing counts. At depth
500 with a 0.2% error floor, 10 alt reads where the fit predicts 1 is a
one-in-ten-thousand event. The same 2% frequency at depth 30 is one read and
means nothing. Depth decides whether a small frequency is evidence, so depth
belongs inside the test rather than in a preprocessing gate.

The test
--------
For each site ``i`` with depth ``d_i`` and alt count ``a_i``, under the null
"the fit explains this site" the count is binomial with success probability
``max(fitted_i, error_rate)``. The one-sided p-value is ``P(X >= a_i)``. The
error floor matters: without it, a site the fit sets to exactly zero makes
every single alt read infinitely surprising, and sequencing error alone would
trigger on most of the genome.

Multiplicity is handled with Benjamini-Hochberg, because with a few hundred
sites per sample an uncorrected 0.05 produces a handful of hits on every clean
sample. Controlling the false discovery rate, rather than the family-wise error
rate, is the right choice here: the statistic feeds a downstream conformal
layer that re-calibrates it anyway, so being slightly liberal costs nothing
while being very conservative throws away the low-abundance signal this module
exists to recover.
"""

from __future__ import annotations

import numpy as np
from scipy import stats

from .barcode import Barcode
from .deconvolve import Deconvolution

EXCESS_FEATURE_NAMES: tuple[str, ...] = (
    "n_excess_sites",
    "n_excess_orphan_sites",
    "excess_orphan_fraction",
    "max_excess_zscore",
    "fisher_orphan_statistic",
    "min_orphan_log10p",
    "excess_read_mass",
    "orphan_combined_log10p",
)


def benjamini_hochberg(pvalues: np.ndarray, fdr: float = 0.05) -> np.ndarray:
    """Return a boolean mask of discoveries at the given false discovery rate."""
    p = np.asarray(pvalues, dtype=float)
    n = len(p)
    if n == 0:
        return np.zeros(0, dtype=bool)
    order = np.argsort(p)
    ranked = p[order]
    thresholds = fdr * np.arange(1, n + 1) / n
    passed = ranked <= thresholds
    mask = np.zeros(n, dtype=bool)
    if passed.any():
        cutoff = int(np.flatnonzero(passed).max())
        mask[order[: cutoff + 1]] = True
    return mask


def excess_statistics(
    fit: Deconvolution,
    barcode: Barcode | np.ndarray,
    depths: np.ndarray,
    error_rate: float = 0.002,
    fdr: float = 0.05,
    orphan_barcode_threshold: float = 0.1,
    min_depth: int = 20,
    min_alt_reads: int = 3,
) -> dict[str, float]:
    """Count and score sites whose alt reads exceed what the fit predicts.

    Parameters
    ----------
    error_rate:
        Per-base sequencing error floor. Set this from the platform, and treat
        it as the single most consequential nuisance parameter in the method:
        too low and every clean sample looks novel, too high and a real
        low-abundance lineage is dismissed as noise. It should be estimated
        empirically from sites that are invariant across the whole reference,
        not taken from a datasheet.
    min_alt_reads:
        A site needs at least this many alt reads to be considered at all. Two
        reads can reach statistical significance at great depth while still
        being a plausible index-hopping or contamination artefact.

    Returns
    -------
    dict
        Named features, all finite, suitable for concatenation with the
        residual feature vector.
    """
    B = barcode.matrix if isinstance(barcode, Barcode) else np.asarray(barcode)
    depths = np.asarray(depths, dtype=float)
    f = fit.observed
    fitted = np.clip(fit.fitted, 0.0, 1.0)

    usable = (depths >= min_depth) & (fit.weights > 0)
    out = {name: 0.0 for name in EXCESS_FEATURE_NAMES}
    out["min_orphan_log10p"] = 0.0
    if not usable.any():
        return out

    d = depths[usable]
    alt = np.rint(f[usable] * d).astype(int)
    p_null = np.maximum(fitted[usable], error_rate)
    p_null = np.clip(p_null, error_rate, 1.0 - 1e-12)

    # One-sided binomial tail: P(X >= alt) = sf(alt - 1).
    pvals = stats.binom.sf(alt - 1, np.rint(d).astype(int), p_null)
    pvals = np.clip(pvals, 1e-300, 1.0)

    eligible = alt >= min_alt_reads
    pvals_eff = np.where(eligible, pvals, 1.0)
    discoveries = benjamini_hochberg(pvals_eff, fdr=fdr)

    # Orphan sites: no reference lineage carries them at appreciable frequency.
    max_in_ref = (
        B.max(axis=1) if B.size else np.zeros(len(f), dtype=float)
    )[usable]
    is_orphan = max_in_ref < orphan_barcode_threshold

    n_excess = int(discoveries.sum())
    n_orphan_excess = int((discoveries & is_orphan).sum())

    out["n_excess_sites"] = float(n_excess)
    out["n_excess_orphan_sites"] = float(n_orphan_excess)
    out["excess_orphan_fraction"] = float(
        n_orphan_excess / n_excess if n_excess else 0.0
    )

    # Standardised excess, which is comparable across depths in a way that a
    # raw frequency difference is not.
    expected = d * p_null
    sd = np.sqrt(np.maximum(d * p_null * (1.0 - p_null), 1e-12))
    z = (alt - expected) / sd
    out["max_excess_zscore"] = float(np.max(z)) if len(z) else 0.0

    # Fisher's method over orphan sites only. Summing evidence across the sites
    # a hypothetical unseen lineage would mark is far more sensitive than any
    # single site, which is the whole reason a lineage at 2% is detectable at
    # all: it is not one improbable site, it is twenty mildly improbable ones
    # that happen to be the sites nothing in the reference explains.
    if is_orphan.any():
        orphan_p = pvals_eff[is_orphan]
        stat = float(-2.0 * np.sum(np.log(orphan_p)))
        out["fisher_orphan_statistic"] = stat
        out["min_orphan_log10p"] = float(-np.log10(orphan_p.min()))
        # Fisher's statistic is chi-square with 2k degrees of freedom under the
        # null, so it converts to a single combined p-value. That conversion is
        # what makes the number comparable between samples with different
        # numbers of testable orphan sites, which the raw statistic is not.
        dof = 2 * int(is_orphan.sum())
        combined_p = float(stats.chi2.sf(stat, dof))
        out["orphan_combined_log10p"] = float(
            -np.log10(max(combined_p, 1e-300))
        )
    else:
        out["fisher_orphan_statistic"] = 0.0
        out["min_orphan_log10p"] = 0.0
        out["orphan_combined_log10p"] = 0.0

    # Total alt reads in excess of the fit, in reads rather than frequency.
    excess_reads = np.clip(alt - expected, 0.0, None)
    total_reads = float(d.sum())
    out["excess_read_mass"] = float(
        excess_reads[discoveries].sum() / total_reads if total_reads else 0.0
    )
    return out


def excess_sites_detail(
    fit: Deconvolution,
    barcode: Barcode,
    depths: np.ndarray,
    error_rate: float = 0.002,
    fdr: float = 0.05,
    orphan_barcode_threshold: float = 0.1,
    min_depth: int = 20,
    min_alt_reads: int = 3,
    k: int = 15,
) -> list[dict]:
    """Per-site detail for the sites driving a novelty call.

    This is the artefact a wet lab acts on. "Abstained" is not actionable;
    "these fourteen positions carry significantly more alt reads than any
    combination of known lineages can produce, here are their depths and
    p-values" tells someone exactly which sample to pull off the shelf and
    sequence deeply.
    """
    B = barcode.matrix
    depths = np.asarray(depths, dtype=float)
    f, fitted = fit.observed, np.clip(fit.fitted, 0.0, 1.0)
    usable = (depths >= min_depth) & (fit.weights > 0)
    idx = np.flatnonzero(usable)
    if idx.size == 0:
        return []

    d = depths[idx]
    alt = np.rint(f[idx] * d).astype(int)
    p_null = np.clip(np.maximum(fitted[idx], error_rate), error_rate, 1 - 1e-12)
    pvals = np.clip(
        stats.binom.sf(alt - 1, np.rint(d).astype(int), p_null), 1e-300, 1.0
    )
    eligible = alt >= min_alt_reads
    pvals_eff = np.where(eligible, pvals, 1.0)
    discoveries = benjamini_hochberg(pvals_eff, fdr=fdr)
    max_in_ref = B.max(axis=1)[idx] if B.size else np.zeros(len(idx))

    rows = []
    for j in np.argsort(pvals_eff):
        if not discoveries[j]:
            continue
        rows.append(
            {
                "mutation": barcode.mutations[idx[j]],
                "depth": int(d[j]),
                "alt_reads": int(alt[j]),
                "expected_reads": float(d[j] * p_null[j]),
                "observed_freq": float(f[idx[j]]),
                "fitted_freq": float(fitted[idx[j]]),
                "p_value": float(pvals_eff[j]),
                "max_in_reference": float(max_in_ref[j]),
                "orphan": bool(max_in_ref[j] < orphan_barcode_threshold),
            }
        )
        if len(rows) >= k:
            break
    return rows


def estimate_error_rate(
    freqs: np.ndarray,
    depths: np.ndarray,
    barcode: Barcode | np.ndarray,
    quantile: float = 0.95,
    min_depth: int = 50,
    fitted: np.ndarray | None = None,
    max_freq: float = 0.05,
) -> float:
    """Estimate the per-base error floor from invariant sites in this sample.

    Sites that no reference lineage carries *and* where the observed frequency
    is low are, between them, the best available picture of what this run's
    noise looks like. Taking a high quantile of their frequencies gives a
    conservative floor that adapts to platform and run quality, instead of
    hard-coding a number that will be wrong for ONT data.

    This is deliberately a crude estimator. It is biased upward when a genuine
    unseen lineage is present at low abundance, which makes the downstream test
    conservative in exactly the case it is meant to detect. That trade is worth
    stating in the paper rather than hiding: a self-calibrating floor that errs
    towards silence is safer in surveillance than a fixed floor that errs
    towards crying wolf, but it does cap sensitivity.
    """
    B = barcode.matrix if isinstance(barcode, Barcode) else np.asarray(barcode)
    freqs = np.asarray(freqs, dtype=float)
    depths = np.asarray(depths, dtype=float)
    usable = (depths >= min_depth) & (freqs < max_freq)

    # Preferred: sites no reference lineage carries at all. Rarely available --
    # a barcode row exists because some lineage defines it, so this set is
    # usually EMPTY, and on a simulated barcode it is empty by construction.
    # It is also circular, being exactly the orphan set the excess test scores.
    max_in_ref = B.max(axis=1) if B.size else np.zeros_like(freqs)
    candidate = (max_in_ref < 1e-9) & usable

    # Fallback: sites this fit predicts absent. A mixture holds a handful of
    # lineages, so most barcode sites are predicted ~0 and observe nothing but
    # noise. Abundant, and not the sites under test.
    #
    # A low-abundance novel lineage does contribute at some of them, biasing
    # the floor up and the test towards silence. That is the safe direction and
    # the original docstring already accepted the trade.
    if candidate.sum() < 20 and fitted is not None:
        candidate = (np.asarray(fitted, dtype=float) < 1e-3) & usable

    # Last resort: every low-frequency covered site.
    if candidate.sum() < 20:
        candidate = usable

    if candidate.sum() < 20:
        return 0.002
    return float(max(np.quantile(freqs[candidate], quantile), 1e-4))
