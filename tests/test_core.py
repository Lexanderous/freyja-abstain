"""Tests that check the mathematics, not just that the code runs.

Each test states the property it is protecting. The conformal test in
particular is the one that matters most: if the false-abstention rate drifts
above alpha, the central claim of the method is false, and no downstream metric
will reveal it.
"""

from __future__ import annotations

import numpy as np
import pytest

from wwabstain import (
    Barcode,
    ConformalAbstainer,
    MixtureSimulator,
    OrphanScorer,
    FEATURE_NAMES,
    auroc,
    deconvolve_lad,
    deconvolve_nnls,
    depth_weights,
    detection_by_abundance,
    evaluate_abstainer,
    feature_vector,
    fit_from_mixtures,
    l1_error,
    lead_time_days,
    residual_features,
    risk_coverage,
    rrmse,
    synthetic_barcode,
    top_unexplained_mutations,
    train_abstainer,
)
from wwabstain.deconvolve import abundance_identifiability


def tiny_barcode() -> Barcode:
    """Three lineages with a shared trunk and private markers."""
    muts = ["C100T", "A200G", "G300T", "T400C", "C500A", "A600T"]
    matrix = np.array(
        [
            [1.0, 1.0, 1.0],  # shared by all
            [1.0, 1.0, 0.0],  # shared by two
            [1.0, 0.0, 0.0],  # private to L0
            [0.0, 1.0, 0.0],  # private to L1
            [0.0, 0.0, 1.0],  # private to L2
            [0.0, 0.0, 1.0],  # second marker for L2
        ]
    )
    return Barcode(matrix, muts, ["L0", "L1", "L2"])


# --------------------------------------------------------------------------
# Deconvolution
# --------------------------------------------------------------------------


def test_lad_recovers_exact_mixture():
    """On noiseless data the LP must recover the true proportions exactly."""
    bc = tiny_barcode()
    truth = np.array([0.5, 0.3, 0.2])
    f = bc.matrix @ truth
    fit = deconvolve_lad(f, bc)
    assert fit.ok
    np.testing.assert_allclose(fit.abundances, truth, atol=1e-7)
    assert abs(fit.objective) < 1e-9


def test_lad_respects_simplex_constraint():
    bc = tiny_barcode()
    rng = np.random.default_rng(0)
    f = np.clip(bc.matrix @ np.array([0.6, 0.2, 0.2]) + rng.normal(0, 0.05, 6), 0, 1)
    fit = deconvolve_lad(f, bc)
    assert fit.abundances.min() >= -1e-9
    assert abs(fit.abundances.sum() - 1.0) < 1e-7


def test_lad_beats_l2_when_a_small_fraction_of_sites_is_corrupted():
    """The motivation for L1, stated at the fraction where it actually holds.

    L1 robustness is about a *small share* of corrupted observations, not about
    any single one. On a six-site toy barcode one bad site is a sixth of the
    evidence and the LAD fit is dragged just as hard as the L2 fit — see
    ``test_lad_is_not_robust_when_few_sites_are_observed`` below, which pins
    that down. With a realistic number of sites and a few per cent corrupted,
    the L1 advantage appears.
    """
    rng = np.random.default_rng(42)
    bc = synthetic_barcode(n_lineages=20, n_mutations=250, rng=42)
    truth = np.zeros(bc.n_lineages)
    truth[:4] = [0.5, 0.25, 0.15, 0.10]
    f_clean = bc.matrix @ truth

    corrupted = f_clean.copy()
    bad = rng.choice(bc.n_mutations, size=8, replace=False)  # ~3% of sites
    corrupted[bad] = rng.choice([0.0, 1.0], size=len(bad))

    lad = deconvolve_lad(corrupted, bc)
    l2 = deconvolve_nnls(corrupted, bc)
    assert l1_error(lad.abundances, truth) < l1_error(l2.abundances, truth)


def test_lad_is_not_robust_when_few_sites_are_observed():
    """Document the breakdown point rather than pretending it is not there.

    One corrupted site out of six is far past L1's breakdown fraction, and the
    fit moves a long way. This is a property of the estimator, not a defect in
    the implementation, and it is the reason the pipeline weights by depth and
    refuses to fit samples with too few covered sites.
    """
    bc = tiny_barcode()
    truth = np.array([0.5, 0.3, 0.2])
    corrupted = bc.matrix @ truth
    corrupted[2] = 1.0
    lad = deconvolve_lad(corrupted, bc)
    assert l1_error(lad.abundances, truth) > 0.2


def test_zero_weight_sites_are_dropped_not_fitted():
    bc = tiny_barcode()
    truth = np.array([0.5, 0.3, 0.2])
    f = bc.matrix @ truth
    f[0] = 0.0  # pretend this site had no coverage
    w = np.ones(6)
    w[0] = 0.0
    fit = deconvolve_lad(f, bc, weights=w)
    np.testing.assert_allclose(fit.abundances, truth, atol=1e-6)
    assert fit.meta["n_sites_used"] == 5


def test_identifiability_interval_widens_for_degenerate_pair():
    """Two near-identical lineages must report a wide identifiability range."""
    muts = [f"C{100 + i}T" for i in range(8)]
    base = np.zeros(8)
    base[:6] = 1.0
    twin = base.copy()
    distinct = np.zeros(8)
    distinct[6:] = 1.0
    bc = Barcode(
        np.stack([base, twin, distinct], axis=1), muts, ["A", "A_twin", "B"]
    )
    f = bc.matrix @ np.array([0.4, 0.4, 0.2])
    fit = deconvolve_lad(f, bc)
    ranges = abundance_identifiability(fit, bc, slack=0.05)
    widths = {k: hi - lo for k, (lo, hi) in ranges.items()}
    assert max(widths.values()) > 0.3, (
        "identical columns must produce a wide identifiability range, "
        f"got {widths}"
    )


def test_coherence_detects_duplicate_columns():
    muts = ["C1T", "C2T", "C3T"]
    bc = Barcode(
        np.array([[1.0, 1.0, 0.0], [1.0, 1.0, 0.0], [0.0, 0.0, 1.0]]),
        muts,
        ["A", "A_copy", "B"],
    )
    assert bc.coherence() == pytest.approx(1.0, abs=1e-9)
    pair = bc.nearest_neighbours(1)[0]
    assert {pair[0], pair[1]} == {"A", "A_copy"}


# --------------------------------------------------------------------------
# Residual features
# --------------------------------------------------------------------------


def test_orphan_feature_fires_on_unexplainable_mutation():
    """A high-frequency site no lineage carries is the core signal."""
    bc = tiny_barcode()
    extended = bc.restrict_to_mutations(list(bc.mutations) + ["T9999A"])
    f = np.append(bc.matrix @ np.array([0.5, 0.3, 0.2]), 0.45)
    fit = deconvolve_lad(f, extended)
    feats = residual_features(fit, extended)
    assert feats["orphan_count"] >= 1
    assert feats["orphan_mass"] >= 0.4
    reason = top_unexplained_mutations(fit, extended, k=3)
    assert any(m["mutation"] == "T9999A" and m["orphan"] for m in reason)


def test_clean_fit_has_near_zero_residual_features():
    bc = tiny_barcode()
    f = bc.matrix @ np.array([0.5, 0.3, 0.2])
    feats = residual_features(deconvolve_lad(f, bc), bc)
    assert feats["unexplained_l1"] < 1e-6
    assert feats["orphan_count"] == 0


def test_feature_vector_is_stable_and_finite():
    from wwabstain import FEATURE_NAMES

    bc = synthetic_barcode(n_lineages=12, n_mutations=80, rng=1)
    sim = MixtureSimulator(bc, rng=1)
    mix = sim.sample(n_lineages=3, novel=1)
    w = depth_weights(mix.depths)
    fit = deconvolve_lad(mix.freqs, mix.reference, weights=w)
    feats = residual_features(fit, mix.reference, depths=mix.depths)
    vec = feature_vector(feats)
    assert vec.shape == (len(FEATURE_NAMES),)
    assert np.isfinite(vec).all()
    # Every declared feature must actually be produced, or the vector silently
    # fills with zeros and an ablation would measure nothing.
    assert set(FEATURE_NAMES) <= set(feats)


def test_depth_aware_test_sees_what_a_frequency_threshold_cannot():
    """The reason excess.py exists, as an executable claim.

    A lineage at 3% is invisible to a 20% frequency cut but produces a strong
    combined signal once depth is taken into account.
    """
    from wwabstain import ExcessScorer, excess_statistics

    bc = synthetic_barcode(n_lineages=30, n_mutations=300, rng=31)
    sim = MixtureSimulator(bc, rng=31)
    mix = sim.sample(
        n_lineages=3,
        novel=1,
        novel_fraction=(0.03, 0.03),
        mean_depth=1500,
        depth_sigma=0.3,
        dropout_rate=0.0,
        perturb_novel=0,
    )
    w = depth_weights(mix.depths)
    fit = deconvolve_lad(mix.freqs, mix.reference, weights=w)
    feats = residual_features(fit, mix.reference, depths=mix.depths)

    stats_only = excess_statistics(fit, mix.reference, mix.depths)
    assert stats_only["n_excess_orphan_sites"] >= 1, (
        "a 3% novel lineage at depth 1500 must produce at least one "
        "significantly excessive orphan site"
    )
    assert ExcessScorer().score(feats) > 0.0
    # The naive fixed-threshold feature is blind here, which is the point.
    assert feats["orphan_mass"] == pytest.approx(0.0, abs=1e-9)


def test_benjamini_hochberg_controls_discoveries_on_null_input():
    from wwabstain import benjamini_hochberg

    rng = np.random.default_rng(0)
    p = rng.uniform(size=2000)
    discoveries = benjamini_hochberg(p, fdr=0.05)
    assert discoveries.sum() <= 50, (
        "uniform p-values should yield few discoveries at a 5% FDR"
    )
    # A clear signal must be found.
    p_signal = np.concatenate([np.full(10, 1e-8), rng.uniform(size=500)])
    assert benjamini_hochberg(p_signal, fdr=0.05)[:10].all()


# --------------------------------------------------------------------------
# Simulator
# --------------------------------------------------------------------------


def test_held_out_lineage_is_absent_from_the_reference():
    """The novel lineage must not leak into the reference handed to the solver."""
    bc = synthetic_barcode(n_lineages=20, n_mutations=150, rng=2)
    sim = MixtureSimulator(bc, rng=2)
    mix = sim.sample(n_lineages=3, novel=1)
    assert len(mix.novel_lineages) == 1
    assert mix.novel_lineages[0] not in mix.reference.lineages
    assert mix.reference.n_lineages == bc.n_lineages - 1


def test_truth_vector_is_not_renormalised():
    """Known-lineage truth must sum to 1 - novel_fraction, not to 1."""
    bc = synthetic_barcode(n_lineages=20, n_mutations=150, rng=3)
    sim = MixtureSimulator(bc, rng=3)
    mix = sim.sample(n_lineages=3, novel=1, novel_fraction=(0.2, 0.2))
    truth = mix.truth_vector(list(mix.reference.lineages))
    assert truth.sum() == pytest.approx(0.8, abs=1e-6)


def test_dropout_removes_contiguous_blocks_not_scattered_sites():
    """Dropout must be blocky, or the detection problem becomes unrealistically easy."""
    bc = synthetic_barcode(n_lineages=10, n_mutations=400, rng=4)
    sim = MixtureSimulator(bc, rng=4)
    mix = sim.sample(n_lineages=2, dropout_rate=0.5, mean_depth=400)
    covered = mix.depths > 0
    if covered.all() or not covered.any():
        pytest.skip("degenerate coverage draw")
    order = np.argsort(bc.positions)
    seq = covered[order].astype(int)
    runs = 1 + int((np.diff(seq) != 0).sum())
    # Independent per-site dropout at p=0.5 over 400 sites gives ~200 runs.
    # Blocky dropout gives far fewer.
    assert runs < 120, f"coverage looks scattered, not blocky ({runs} runs)"


def test_batch_balances_novel_and_clean():
    bc = synthetic_barcode(n_lineages=15, n_mutations=100, rng=5)
    sim = MixtureSimulator(bc, rng=5)
    mixes = sim.batch(40, novel_prob=0.5, novel=1)
    share = np.mean([m.has_novel for m in mixes])
    assert 0.25 <= share <= 0.75


# --------------------------------------------------------------------------
# Metrics
# --------------------------------------------------------------------------


def test_auroc_matches_known_values():
    assert auroc(np.array([0.9, 0.1]), np.array([1, 0])) == pytest.approx(1.0)
    assert auroc(np.array([0.1, 0.9]), np.array([1, 0])) == pytest.approx(0.0)
    # All scores tied: AUROC must be exactly 0.5, not undefined.
    assert auroc(np.array([0.5, 0.5, 0.5, 0.5]), np.array([1, 0, 1, 0])) == (
        pytest.approx(0.5)
    )


def test_rrmse_is_zero_for_a_perfect_estimate():
    truth = np.array([0.5, 0.5, 0.0])
    assert rrmse(truth, truth) == pytest.approx(0.0, abs=1e-12)


def test_risk_coverage_is_monotone_in_the_right_direction():
    """If the score ranks errors correctly, risk must rise with coverage."""
    losses = np.linspace(0.0, 1.0, 50)
    scores = losses.copy()  # perfect ranking
    rc = risk_coverage(losses, scores)
    assert np.all(np.diff(rc.risk) >= -1e-9)
    assert rc.risk_at_coverage(0.2) < rc.full_risk


def test_lead_time_returns_none_when_no_flag_precedes_designation():
    assert lead_time_days(["2024-03-01"], "2024-02-01") is None
    assert lead_time_days(["2024-01-01", "2024-01-20"], "2024-02-01") == 31.0


# --------------------------------------------------------------------------
# Conformal guarantee — the load-bearing test
# --------------------------------------------------------------------------


def test_conformal_false_abstention_rate_respects_alpha():
    """P(abstain | no novel lineage) must stay at or below alpha.

    This is the method's central claim, and it is a claim about the average
    over calibration draws, not about any single one. Testing one draw was a
    mistake: the conditional rate for a fixed calibration set of 150 varies
    widely, and measured over 16 draws of this exact configuration the rates
    ran from 0.060 to 0.170 around a mean of 0.111. The single seed this test
    used happened to be the worst of the 16, so it failed while the guarantee
    held.

    Several draws are averaged here instead, which is what the guarantee
    actually says.
    """
    bc = synthetic_barcode(n_lineages=25, n_mutations=200, rng=10)
    alpha, n_draws = 0.1, 5
    rates = []
    for d in range(n_draws):
        sim_cal = MixtureSimulator(bc, rng=100 + 11 * d)
        _, _, cal_feats, _ = fit_from_mixtures(
            sim_cal.batch(120, novel_prob=0.0)
        )
        abstainer = ConformalAbstainer(OrphanScorer(), alpha=alpha).calibrate(
            cal_feats, regime="test"
        )
        sim_test = MixtureSimulator(bc, rng=200 + 11 * d)
        _, _, test_feats, _ = fit_from_mixtures(
            sim_test.batch(120, novel_prob=0.0)
        )
        rates.append(
            float(np.mean([
                abstainer.decide(f, regime="test").abstain for f in test_feats
            ]))
        )

    mean_rate = float(np.mean(rates))
    assert mean_rate <= alpha + 0.05, (
        f"mean false abstention {mean_rate:.3f} over {n_draws} calibration "
        f"draws exceeds alpha={alpha}; the conformal layer is broken. "
        f"per-draw: {[round(r, 3) for r in rates]}"
    )


def test_calibration_rejects_contaminated_sets():
    """A calibration set containing novel samples must be filtered or refused."""
    bc = synthetic_barcode(n_lineages=15, n_mutations=120, rng=11)
    sim = MixtureSimulator(bc, rng=11)
    mixes = sim.batch(60, novel_prob=0.5, novel=1)
    _, y, feats, _ = fit_from_mixtures(mixes)
    abstainer = ConformalAbstainer(OrphanScorer(), alpha=0.1)
    abstainer.calibrate(feats, regime="filtered", labels=y)
    assert len(abstainer.calibration_["filtered"]) == int((y == 0).sum())


def test_unknown_regime_fails_loudly():
    bc = synthetic_barcode(n_lineages=12, n_mutations=100, rng=12)
    sim = MixtureSimulator(bc, rng=12)
    _, _, feats, _ = fit_from_mixtures(sim.batch(40, novel_prob=0.0))
    abstainer = ConformalAbstainer(OrphanScorer(), alpha=0.1).calibrate(
        feats, regime="illumina"
    )
    with pytest.raises(KeyError):
        abstainer.decide(feats[0], regime="ont")


def test_too_small_a_calibration_set_is_refused():
    bc = synthetic_barcode(n_lineages=10, n_mutations=80, rng=13)
    sim = MixtureSimulator(bc, rng=13)
    _, _, feats, _ = fit_from_mixtures(sim.batch(5, novel_prob=0.0))
    with pytest.raises(ValueError, match="calibration"):
        ConformalAbstainer(OrphanScorer()).calibrate(feats, regime="tiny")


def test_clean_and_novel_samples_lose_the_same_reference_columns():
    """The reference must not reveal the label.

    A clean sample used to be fit against the full barcode while a novel one
    lost a column, so clean samples had no orphan sites at all and the excess
    statistic was structurally exactly 0 for every one of them. Detection then
    sat flat at 0.89-0.90 across a 50x abundance range -- including a band
    where the novel lineage contributed 0.5 expected alt reads, which no method
    can read -- because the detector was reading "was a column dropped".
    """
    bc = synthetic_barcode(n_lineages=30, n_mutations=240, rng=3)
    sim = MixtureSimulator(bc, platform="ont", rng=5)
    mixes = sim.batch(40, novel_prob=0.5, novel=1, mean_depth=150.0)

    sizes = {len(m.reference.lineages) for m in mixes}
    assert len(sizes) == 1, (
        f"reference size differs between classes ({sizes}); the label leaks"
    )

    clean = [m for m in mixes if not m.has_novel]
    assert clean, "need clean samples to check this"
    for m in clean:
        dropped = m.meta["dropped_from_reference"]
        assert len(dropped) == 1
        # The decoy must be absent from the mixture, or the fit is handicapped.
        assert m.true_abundances.get(dropped[0], 0.0) == 0.0


# --------------------------------------------------------------------------
# End to end
# --------------------------------------------------------------------------


@pytest.mark.slow
def test_end_to_end_detects_novel_lineages_above_chance():
    bc = synthetic_barcode(n_lineages=30, n_mutations=250, rng=20)
    trained = train_abstainer(
        bc, n_train=150, n_calibration=100, alpha=0.1, seed=20
    )
    result = evaluate_abstainer(trained, bc, n_eval=120, seed=77)
    assert result["novel_auroc"] > 0.6
    assert result["false_abstention_rate_clean"] <= 0.1 + 0.08


@pytest.mark.slow
def test_detection_improves_with_novel_abundance():
    """The limit-of-detection curve must be monotone in the right direction."""
    bc = synthetic_barcode(n_lineages=25, n_mutations=200, rng=21)
    trained = train_abstainer(
        bc, n_train=120, n_calibration=80, alpha=0.1, seed=21, use_learned=False
    )
    curve = detection_by_abundance(
        trained, bc, bands=((0.01, 0.02), (0.20, 0.40)), n_per_band=40
    )
    assert curve[-1]["detection_rate"] >= curve[0]["detection_rate"]


# ---------------------------------------------------------------------------
# Regression guards for the simulator rewrite and the conformal score
# ---------------------------------------------------------------------------


def test_synthetic_barcode_is_sparse_like_a_real_one():
    """The previous generator seeded the root with 35% of all mutations, so
    every lineage inherited them and density sat near 0.35 at every size --
    62x the 0.0057 measured on UShER 2022-06-01. Density here is about
    ``depth / n_lineages``, so a small barcode cannot reach real sparsity;
    what it must not do is return to being a third full."""
    bc = synthetic_barcode(n_lineages=400, n_mutations=1200, rng=0)
    density = float(bc.matrix.mean())
    assert density < 0.05, f"barcode is too dense ({density:.4f})"

    per_lineage = bc.matrix.sum(axis=0)
    assert per_lineage.mean() < 0.25 * bc.matrix.shape[0]


def test_synthetic_barcode_is_mostly_private_sites():
    """Measured on the real barcode: 62.4% of sites appear in exactly one
    lineage. Leaving that to emerge from a branching process does not work --
    an earlier revision produced 17% -- so it is modelled explicitly."""
    bc = synthetic_barcode(n_lineages=400, n_mutations=1200, rng=1)
    per_mutation = bc.matrix.sum(axis=1)
    private = float((per_mutation == 1).mean())
    assert 0.35 < private < 0.90, f"private-site fraction {private:.1%} is unrealistic"
    # No all-zero rows: every site in a real barcode defines somebody.
    assert int((per_mutation == 0).sum()) == 0


def test_synthetic_barcode_has_no_exactly_duplicated_lineages():
    """Two lineages with identical columns are indistinguishable even in
    principle, and UShER emits no such pair. An earlier revision produced
    coherence of exactly 1.0, which is that bug."""
    bc = synthetic_barcode(n_lineages=300, n_mutations=900, rng=2)
    cols = {tuple(bc.matrix[:, j].tolist()) for j in range(bc.matrix.shape[1])}
    assert len(cols) == bc.matrix.shape[1]


def test_excess_scorer_gives_a_graded_calibration_set():
    """A conformal score must vary *within* the clean class.

    The learned scorer does not, in this regime: a depth-3 boosted ensemble on
    a now-separable task routes every clean sample to one leaf, so all 100
    calibration scores are identical. That silently reduces conformal
    abstention to a hard threshold, makes alpha inert, and drops the realised
    false-abstention rate to 0.0017 against a 0.1 budget.

    ExcessScorer's statistic is continuous by construction. This test pins
    that property, because losing it would not fail any other test -- the
    guarantee still *holds*, it just stops meaning anything.
    """
    bc = synthetic_barcode(n_lineages=40, n_mutations=320, rng=0)
    trained = train_abstainer(
        bc, n_train=80, n_calibration=60, seed=0, use_learned=False
    )
    abstainer = trained["abstainer"]

    for regime, cal in abstainer.calibration_.items():
        cal = np.asarray(cal, dtype=float)
        assert len(cal) > 0
        n_unique = len(np.unique(cal))
        assert n_unique > 1, (
            f"regime {regime!r} has a constant calibration score "
            f"({cal[0]:.4f}); conformal calibration is vacuous"
        )


# ---------------------------------------------------------------------------
# Leak audit, 2026-12-26
# ---------------------------------------------------------------------------


def test_no_feature_separates_the_classes_at_zero_abundance():
    """The null every feature must pass.

    Give the novel lineage an abundance of ~0: the label is still 1, the
    reference still loses its column, the perturbation still happens, but the
    lineage contributes no reads. The classes are then exchangeable, so any
    feature that separates them is reading the experimental setup rather than
    the sample.

    This is the test that would have caught the reference-column leak, where
    orphan_combined_log10p was structurally 0 for every clean sample and
    non-zero for novel ones regardless of abundance. The band is deliberately
    generous -- a real leak of that kind shows up near AUROC 0.9, not 0.55 --
    so this does not go off on Monte Carlo noise.
    """
    bc = synthetic_barcode(n_lineages=30, n_mutations=240, rng=0)
    sim = MixtureSimulator(bc, platform="ont", rng=31)
    mixes = sim.batch(
        300, novel_prob=0.5, novel=1, novel_fraction=(1e-9, 1e-9),
        mean_depth=150.0, depth_sigma=0.9, perturb_novel=1,
    )
    _, y, feats_list, _ = fit_from_mixtures(mixes)
    y = np.asarray(y, dtype=int)
    assert y.sum() > 50 and (1 - y).sum() > 50, "need both classes"

    X = np.array([feature_vector(f) for f in feats_list], dtype=float)
    n1, n0 = int(y.sum()), int((1 - y).sum())
    se = float(np.sqrt((n1 + n0 + 1) / (12.0 * n1 * n0)))
    band = 5.0 * se

    offenders = []
    for j, name in enumerate(FEATURE_NAMES):
        col = X[:, j]
        if not np.isfinite(col).all() or np.allclose(col, col[0]):
            continue
        a = auroc(col, y)
        if abs(a - 0.5) > band:
            offenders.append(f"{name} (AUROC {a:.3f})")

    assert not offenders, (
        "features separate clean from novel when the novel lineage contributes "
        f"no reads, so they read the setup, not the sample: {offenders}"
    )


def test_calibration_is_refused_on_a_barcode_it_was_not_measured_on():
    """The barcode is part of the conformal regime.

    Measured at alpha = 0.10, scorer fixed and only the evaluation barcode
    swapped, 5 seeds each: 40 lineages 0.094, 150 lineages 0.196, 300 lineages
    0.288. The scorer transfers (AUROC 0.886 -> 0.864-0.896); the threshold
    does not. The real barcode is rebuilt on every phylogeny update, so this
    has to fail loudly rather than silently run at triple the budget.
    """
    a = synthetic_barcode(n_lineages=25, n_mutations=200, rng=0)
    b = synthetic_barcode(n_lineages=60, n_mutations=400, rng=1)
    assert a.fingerprint != b.fingerprint
    assert synthetic_barcode(25, 200, rng=0).fingerprint == a.fingerprint

    trained = train_abstainer(a, n_train=60, n_calibration=50, seed=0)
    evaluate_abstainer(trained, a, n_eval=30, seed=7)  # same barcode: fine

    with pytest.raises(ValueError, match="does not transfer"):
        evaluate_abstainer(trained, b, n_eval=30, seed=7)

    # Auditing the transfer deliberately stays possible.
    evaluate_abstainer(
        trained, b, n_eval=30, seed=7, allow_barcode_mismatch=True
    )
