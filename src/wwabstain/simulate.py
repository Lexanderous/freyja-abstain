"""Synthetic wastewater mixtures, including mixtures with unseen lineages.

This module is the project's main reusable asset. Everything else can be
re-derived; a simulator that produces mixtures with a *held-out* lineage, with
realistic sequencing artefacts, is what makes the novelty-detection claim
measurable at all.

Design notes, since each choice here is a modelling claim that a reviewer will
question:

* **Held-out lineages, not random noise.** A novel lineage is simulated by
  taking a real lineage's mutation profile, optionally perturbing it, mixing it
  into the sample, and then removing its column from the reference given to the
  solver. This is harder and more realistic than injecting random mutations,
  because a real emerging lineage shares most of its profile with its parent,
  so the unexplained residual is small and correlated rather than large and
  diffuse.
* **Amplicon dropout is modelled at amplicon granularity.** Dropout is the
  dominant artefact in real wastewater amplicon data, and it is spatially
  blocky. Simulating independent per-site missingness would make the problem
  far easier than it is and would flatter any residual-based detector.
* **Depth is over-dispersed.** Per-amplicon depth in real runs varies by orders
  of magnitude, so depth is drawn from a log-normal per amplicon rather than
  being uniform.
* **Platform error rates differ.** Published work reports Freyja performing
  better on Illumina than on ONT data, so the simulator exposes a platform
  switch and a per-site error rate rather than assuming one regime.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .barcode import Barcode


BENCHMARK_REGIMES: dict[str, dict] = {
    # The conditions a benchmark runs under decide what it can tell you.
    #
    # "easy" was the default until 2026-12-26. Measured on it, novelty AUROC
    # reaches 0.989 and detection 0.98 -- but perfect separation means the
    # benchmark has stopped distinguishing methods, and it hides two things.
    # The untrained orphan statistic scores 0.933 there, so a one-line
    # statistic looks nearly as good as anything else; and a boosted model
    # separates the classes so completely that all 100 clean calibration
    # scores collapse to a single value, which silently reduces conformal
    # abstention to a hard threshold and makes alpha inert.
    #
    # "hard" is the default now. The novel lineage holds 0.5-5% instead of
    # 2-30%, and depth is 100 rather than 500. Measured: learned AUROC 0.898,
    # orphan 0.566 -- near chance, so the hard problem defeats the simple
    # statistic and the comparison means something again -- detection 0.77,
    # false abstention 0.090 against an alpha of 0.10, and 100 distinct
    # calibration scores, so the conformal layer grades rather than switches.
    #
    # "hard_ont" is the same at ONT error and dropout rates, which is what the
    # Indian wastewater runs this project targets mostly are.
    #
    # Do not tune these to make a method look good. The limit-of-detection
    # curve, not the aggregate AUROC, says whether a regime is fair: detection
    # must RISE with the expected number of alt reads the novel lineage
    # contributes, and must sit at the false-abstention floor below about one
    # read, where there is nothing for any method to read. A flat curve means
    # the benchmark is leaking, not that the detector is good.
    "easy": {
        "platform": "illumina",
        "novel_fraction": (0.02, 0.30),
        "mean_depth": 500.0,
        "perturb_novel": 3,
    },
    "hard": {
        "platform": "illumina",
        "novel_fraction": (0.005, 0.05),
        "mean_depth": 100.0,
        "perturb_novel": 3,
    },
    "hard_ont": {
        "platform": "ont",
        "novel_fraction": (0.005, 0.05),
        "mean_depth": 150.0,
        "perturb_novel": 1,
    },
}


@dataclass
class Mixture:
    """One simulated sample, with everything needed to grade a method."""

    freqs: np.ndarray
    depths: np.ndarray
    true_abundances: dict[str, float]
    novel_lineages: list[str]
    novel_fraction: float
    mutations: list[str]
    reference: Barcode
    meta: dict = field(default_factory=dict)

    @property
    def has_novel(self) -> bool:
        return self.novel_fraction > 0

    def truth_vector(self, lineages: list[str]) -> np.ndarray:
        """True abundances aligned to a given lineage ordering.

        Mass belonging to held-out lineages is not redistributed. It simply
        does not appear, so the vector sums to ``1 - novel_fraction``. Grading
        against a renormalised vector would hide exactly the error being
        studied.
        """
        return np.array(
            [self.true_abundances.get(lin, 0.0) for lin in lineages],
            dtype=float,
        )


@dataclass
class AmpliconScheme:
    """A minimal amplicon layout: start/end coordinates per amplicon."""

    starts: np.ndarray
    ends: np.ndarray

    @classmethod
    def tiled(
        cls,
        genome_length: int = 29903,
        amplicon_length: int = 400,
        overlap: int = 40,
    ) -> "AmpliconScheme":
        """A generic tiled scheme.

        The defaults are in the right region for a 400 bp tiled protocol. This
        is a stand-in, not a specific published primer set: for real data the
        scheme's own BED file should be loaded instead, because dropout
        patterns are scheme-specific and that is the whole point of modelling
        them.
        """
        step = amplicon_length - overlap
        starts = np.arange(1, genome_length - amplicon_length, step)
        ends = starts + amplicon_length
        return cls(starts=starts, ends=ends)

    @property
    def n_amplicons(self) -> int:
        return len(self.starts)

    def assign(self, positions: np.ndarray) -> np.ndarray:
        """Map each genome position to an amplicon index, or ``-1``."""
        positions = np.asarray(positions)
        out = np.full(len(positions), -1, dtype=int)
        for a, (s, e) in enumerate(zip(self.starts, self.ends)):
            hit = (positions >= s) & (positions < e) & (out < 0)
            out[hit] = a
        return out


class MixtureSimulator:
    """Generate mixtures from a barcode matrix.

    Parameters
    ----------
    barcode:
        The full reference. Lineages chosen as "novel" are drawn from here and
        then removed from the reference returned with each mixture.
    scheme:
        Amplicon layout used for dropout and depth structure.
    platform:
        ``"illumina"`` or ``"ont"``. Only changes the default error rate and
        dropout propensity; both numbers are tunable and neither is calibrated
        against a specific published measurement, so they should be treated as
        assumptions to vary in a sensitivity analysis, not as facts.
    """

    PLATFORM_DEFAULTS = {
        "illumina": {"error_rate": 0.002, "dropout_rate": 0.08},
        "ont": {"error_rate": 0.02, "dropout_rate": 0.15},
    }

    def __init__(
        self,
        barcode: Barcode,
        scheme: AmpliconScheme | None = None,
        platform: str = "illumina",
        rng: np.random.Generator | int | None = None,
    ) -> None:
        if platform not in self.PLATFORM_DEFAULTS:
            raise ValueError(f"unknown platform: {platform!r}")
        self.barcode = barcode
        self.scheme = scheme or AmpliconScheme.tiled()
        self.platform = platform
        self.rng = np.random.default_rng(rng)
        self._amplicon_of = self.scheme.assign(barcode.positions)

    def sample(
        self,
        n_lineages: int = 4,
        novel: int | list[str] = 0,
        novel_fraction: tuple[float, float] = (0.02, 0.3),
        dirichlet_alpha: float = 0.6,
        mean_depth: float = 500.0,
        depth_sigma: float = 0.9,
        dropout_rate: float | None = None,
        error_rate: float | None = None,
        perturb_novel: int = 0,
        min_depth: int = 10,
        decoy_drop: int = 1,
    ) -> Mixture:
        """Draw one mixture.

        Parameters
        ----------
        n_lineages:
            How many *known* lineages to include.
        novel:
            Either a count of lineages to hold out, or explicit lineage names.
            Held-out lineages are present in the sample and absent from the
            reference.
        novel_fraction:
            Range for the total abundance of held-out lineages. The low end
            matters most: catching a novel lineage at 2% is the hard case and
            the one surveillance actually needs.
        dirichlet_alpha:
            Concentration for known-lineage proportions. Values below 1 give
            the skewed mixtures seen in practice, where one lineage dominates.
        perturb_novel:
            Number of mutations to add to and remove from each held-out
            profile, simulating a descendant rather than an exact copy.
        """
        defaults = self.PLATFORM_DEFAULTS[self.platform]
        dropout_rate = (
            defaults["dropout_rate"] if dropout_rate is None else dropout_rate
        )
        error_rate = (
            defaults["error_rate"] if error_rate is None else error_rate
        )

        all_lineages = list(self.barcode.lineages)
        if isinstance(novel, int):
            n_novel = novel
            novel_names: list[str] = []
            if n_novel > 0:
                novel_names = list(
                    self.rng.choice(all_lineages, size=n_novel, replace=False)
                )
        else:
            novel_names = list(novel)
            n_novel = len(novel_names)

        pool = [lin for lin in all_lineages if lin not in novel_names]
        if n_lineages > len(pool):
            raise ValueError("not enough known lineages left in the pool")
        known_names = list(
            self.rng.choice(pool, size=n_lineages, replace=False)
        )

        # Abundances: known lineages share (1 - novel_total).
        novel_total = (
            float(self.rng.uniform(*novel_fraction)) if n_novel else 0.0
        )
        known_props = self.rng.dirichlet(
            np.full(n_lineages, dirichlet_alpha)
        ) * (1.0 - novel_total)
        novel_props = (
            self.rng.dirichlet(np.full(n_novel, 1.0)) * novel_total
            if n_novel
            else np.array([])
        )

        # Build the true expected frequency vector from the FULL barcode, then
        # hand the solver a reference with the novel columns removed.
        expected = np.zeros(self.barcode.n_mutations, dtype=float)
        for name, p in zip(known_names, known_props):
            expected += p * self.barcode.matrix[:, self.barcode.index_of(name)]
        novel_profiles = {}
        for name, p in zip(novel_names, novel_props):
            col = self.barcode.matrix[
                :, self.barcode.index_of(name)
            ].copy()
            if perturb_novel:
                col = self._perturb(col, perturb_novel)
            novel_profiles[name] = col
            expected += p * col

        freqs, depths = self._observe(
            expected,
            mean_depth=mean_depth,
            depth_sigma=depth_sigma,
            dropout_rate=dropout_rate,
            error_rate=error_rate,
            min_depth=min_depth,
        )

        truth = {
            name: float(p) for name, p in zip(known_names, known_props)
        }
        truth.update(
            {name: float(p) for name, p in zip(novel_names, novel_props)}
        )

        # The reference must look the same whether or not a novel lineage is
        # present, or the label leaks into the input.
        #
        # Previously a clean sample was fit against the FULL barcode and a novel
        # sample against one with the novel column removed. Every barcode site
        # then belonged to some reference lineage in a clean sample, so it had
        # no orphan sites at all and orphan_combined_log10p was *structurally*
        # exactly 0 -- while a novel sample had orphan sites regardless of
        # whether its lineage was abundant enough to see.
        #
        # The detector read "was a column dropped", a property of the setup and
        # not of the sample. Measured: detection sat flat at 0.89-0.90 across a
        # 50x abundance range, including a band where the novel lineage
        # contributed 0.5 expected alt reads, and it leaked hardest on ONT,
        # where sequencing error puts the most spurious reads on those sites.
        #
        # A clean sample now also loses a column: a decoy drawn from lineages
        # absent from the mixture, so its true abundance is 0 and the fit is
        # unaffected, but the orphan-site structure matches.
        reference = self.barcode
        dropped_names = list(novel_names)
        if novel_names:
            reference = reference.drop_lineages(novel_names)
        elif decoy_drop > 0:
            absent = [lin for lin in all_lineages if lin not in known_names]
            k = min(int(decoy_drop), len(absent))
            if k > 0:
                dropped_names = [
                    str(x) for x in self.rng.choice(absent, size=k, replace=False)
                ]
                reference = reference.drop_lineages(dropped_names)

        return Mixture(
            freqs=freqs,
            depths=depths,
            true_abundances=truth,
            novel_lineages=novel_names,
            novel_fraction=novel_total,
            mutations=list(self.barcode.mutations),
            reference=reference,
            meta={
                "platform": self.platform,
                "dropout_rate": dropout_rate,
                "error_rate": error_rate,
                "mean_depth": mean_depth,
                "perturb_novel": perturb_novel,
                "dropped_from_reference": dropped_names,
                "known_lineages": known_names,
                "novel_profiles": novel_profiles,
            },
        )

    def batch(self, n: int, novel_prob: float = 0.5, **kwargs) -> list[Mixture]:
        """Draw ``n`` mixtures, a ``novel_prob`` share of which hold a lineage out.

        ``novel`` passed in ``kwargs`` is used as the count when the coin comes
        up novel, so ``batch(100, novel_prob=0.5, novel=1)`` gives a balanced
        detection dataset.
        """
        novel_count = kwargs.pop("novel", 1)
        # Clean samples lose as many reference columns as novel ones, so the
        # two classes are indistinguishable from the reference's shape alone.
        kwargs.setdefault("decoy_drop", novel_count if novel_count else 1)
        out = []
        for _ in range(n):
            draw_novel = self.rng.random() < novel_prob
            out.append(
                self.sample(novel=novel_count if draw_novel else 0, **kwargs)
            )
        return out

    def _perturb(self, col: np.ndarray, k: int) -> np.ndarray:
        """Add and remove ``k`` mutations, making a descendant-like profile."""
        col = col.copy()
        present = np.flatnonzero(col > 0.5)
        absent = np.flatnonzero(col <= 0.5)
        if len(present) >= k:
            col[self.rng.choice(present, size=k, replace=False)] = 0.0
        if len(absent) >= k:
            col[self.rng.choice(absent, size=k, replace=False)] = 1.0
        return col

    def _observe(
        self,
        expected: np.ndarray,
        mean_depth: float,
        depth_sigma: float,
        dropout_rate: float,
        error_rate: float,
        min_depth: int,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Turn expected frequencies into observed counts.

        Order of operations matters and mirrors the real protocol: amplicons
        drop out first, surviving amplicons get an over-dispersed depth, then
        alt counts are drawn binomially with an error floor and ceiling.
        """
        n_sites = len(expected)
        n_amp = max(self.scheme.n_amplicons, 1)

        dropped = self.rng.random(n_amp) < dropout_rate
        amp_depth = self.rng.lognormal(
            mean=np.log(max(mean_depth, 1.0)) - 0.5 * depth_sigma**2,
            sigma=depth_sigma,
            size=n_amp,
        )
        amp_depth[dropped] = 0.0

        depths = np.zeros(n_sites, dtype=int)
        for i, a in enumerate(self._amplicon_of):
            if a >= 0:
                depths[i] = int(amp_depth[a])
            else:
                # Sites outside every amplicon: treat as not covered.
                depths[i] = 0

        p = np.clip(
            expected * (1.0 - error_rate) + (1.0 - expected) * error_rate,
            0.0,
            1.0,
        )
        alt = np.zeros(n_sites, dtype=int)
        covered = depths > 0
        alt[covered] = self.rng.binomial(depths[covered], p[covered])

        freqs = np.zeros(n_sites, dtype=float)
        usable = depths >= min_depth
        freqs[usable] = alt[usable] / depths[usable]
        return freqs, depths


def synthetic_barcode(
    n_lineages: int = 40,
    n_mutations: int = 300,
    genome_length: int = 29903,
    mean_new_per_edge: float | None = None,
    private_fraction: float = 0.62,
    extend_tip_prob: float = 0.30,
    burst_prob: float = 0.02,
    burst_scale: float = 7.0,
    n_saltations: int = 2,
    saltation_size: tuple[int, int] = (30, 46),
    reversion_prob: float = 0.06,
    homoplasy_prob: float = 0.03,
    twin_prob: float = 0.012,
    rng: np.random.Generator | int | None = None,
) -> Barcode:
    """A toy barcode whose structure is calibrated against a real one.

    Calibration target
    ------------------
    Measured from UShER ``public-2022-06-01`` (3,812 mutations x 1,487
    lineages), via ``scripts/compare_real_vs_synthetic.py``:

    =========================================  ==========
    mutations per lineage (mean / median)       21.7 / 14
    density                                     0.0057
    sites private to exactly one lineage        62.4%
    sites present in >50% of lineages           4
    lineages that are a strict subset of another 15.1%
    ... of those, differing by exactly 1 mutation 61
    median pairwise coherence                   0.2578
    =========================================  ==========

    What the previous generator got wrong
    -------------------------------------
    It seeded the root with ``shared_fraction`` (0.35) of **all** mutations and
    every descendant inherited them, which pinned density near 0.35 at every
    size — 62x the real 0.0057 — and made essentially every lineage a
    near-duplicate of every other (median coherence 0.99 against a real 0.26).
    A real root carries *no* mutations; lineages accumulate roughly 20 along a
    path, and most sites are private to a single lineage.

    An honest limit on what any small barcode can do
    ------------------------------------------------
    Density here is approximately ``median_depth / n_lineages``: a lineage
    carries about ``mean_new_per_edge * depth`` of the ``n_lineages *
    mean_new_per_edge`` sites in play. Real data reaches 0.0057 by having 1,487
    lineages at median depth ~5.5. A 40-lineage barcode at the same depth sits
    near 0.125 and **cannot** be made as sparse as a real one without making it
    implausibly shallow. So:

    * **Scale-free structure is matched** — private-site fraction, subset
      nesting, one-mutation parent/child twins, the shape of the coherence
      distribution.
    * **Density is not, at small sizes**, and no parameter choice fixes that.
      Ask for a few hundred lineages when density matters, or use a real
      barcode via :func:`wwabstain.io.read_barcode`, which is now the
      better option for anything being reported.

    Parameters
    ----------
    mean_new_per_edge:
        New mutations introduced on each tree edge. Defaults to
        ``n_mutations / n_lineages`` so the site pool is consumed about once,
        mirroring the real 3812/1487 = 2.56.
    extend_tip_prob:
        Probability a new lineage descends from the most recent node rather
        than a node drawn from the whole tree. Higher values produce longer
        unbranched chains, which is what creates parent/child pairs.
    twin_prob:
        Probability of deliberately emitting a child that adds exactly one
        mutation to its parent. This reproduces the real hard tail
        (``BA.4``/``BA.4.1``: 68 and 69 mutations, 68 shared) rather than
        leaving it to chance.
    """
    rng = np.random.default_rng(rng)
    if n_lineages < 1 or n_mutations < 1:
        raise ValueError("n_lineages and n_mutations must both be >= 1")

    positions = np.sort(
        rng.choice(np.arange(1, genome_length), size=n_mutations, replace=False)
    )
    bases = np.array(list("ACGT"))
    muts = []
    for pos in positions:
        ref, alt = rng.choice(bases, size=2, replace=False)
        muts.append(f"{ref}{pos}{alt}")

    # The site pool splits in two, because the real barcode does. Measured on
    # UShER 2022-06-01: 2,377 of 3,812 sites (62.4%) appear in exactly ONE
    # lineage, while the remaining 1,435 shared sites appear in ~21 lineages
    # each. Leaving the private fraction to emerge by chance from a branching
    # process does not reproduce it -- an earlier revision of this function
    # produced 17% private against a real 62%.
    n_private = int(round(private_fraction * n_mutations))
    n_private = min(max(n_private, 0), n_mutations - 1) if n_mutations > 1 else 0
    shared_pool = list(rng.permutation(n_mutations))
    private_pool = shared_pool[:n_private]
    shared_pool = shared_pool[n_private:]

    if mean_new_per_edge is None:
        # 1.55x the naive shared-pool share: the sweep in the module notes
        # shows this reproduces the real mean of 21.7 mutations per lineage.
        mean_new_per_edge = max(0.5, 1.55 * len(shared_pool) / max(n_lineages, 1))

    shared_at = 0

    def take_shared(k: int) -> list[int]:
        nonlocal shared_at
        k = max(0, int(k))
        got = shared_pool[shared_at:shared_at + k]
        shared_at += len(got)
        if len(got) < k and shared_pool:
            # Pool exhausted. Reusing a site is homoplasy, which real barcodes
            # do show, so degrade rather than fail.
            extra = rng.choice(shared_pool, size=k - len(got), replace=True)
            got = list(got) + [int(v) for v in extra]
        return [int(v) for v in got]

    root: set[int] = set()
    nodes: list[set[int]] = [root]
    columns: list[set[int]] = []
    twin_idx: set[int] = set()

    # Saltation points. The real barcode is bimodal in mutations per lineage
    # (p25 = 9, p50 = 14, p90 = 55, max = 76) because Omicron arrived as a
    # single large jump and everything descended from it inherited ~50
    # mutations at once. A pure incremental branching process cannot produce
    # that shape, and without the deep clade there is nowhere for a >= 0.99
    # twin to live: a twin on a 20-mutation parent reaches only
    # 20 / sqrt(20 * 21) = 0.976, whereas BA.4 / BA.4.1 at 68 and 69 mutations
    # reach 0.9927.
    salt_at = set()
    if n_saltations > 0 and n_lineages > 10:
        salt_at = {
            int(n_lineages * f)
            for f in np.linspace(0.12, 0.45, num=max(1, n_saltations))
        }

    for step in range(n_lineages):
        if len(nodes) > 1 and rng.random() < extend_tip_prob:
            parent = nodes[-1]
        else:
            parent = nodes[int(rng.integers(len(nodes)))]

        if step in salt_at:
            lo, hi = saltation_size
            jump = int(rng.integers(lo, max(lo + 1, hi)))
            child = set(parent) | set(take_shared(jump))
            columns.append(child)
            nodes.append(child)
            continue

        # Twins must sit on a DEEP lineage to reach real coherence, so the
        # parent is the largest node seen so far rather than an arbitrary one.
        if rng.random() < twin_prob and len(nodes) > 1:
            deepest = max(nodes, key=len)
            if deepest:
                child = set(deepest) | set(take_shared(1))
                twin_idx.add(len(columns))
                columns.append(child)
                nodes.append(child)
                continue

        if True:
            k = rng.poisson(mean_new_per_edge)
            if rng.random() < burst_prob:
                k = int(k + rng.poisson(max(mean_new_per_edge, 1.0) * burst_scale))
            child = set(parent) | set(take_shared(max(1, int(k))))
            if rng.random() < reversion_prob and child:
                child.discard(int(rng.choice(sorted(child))))

        columns.append(child)
        nodes.append(child)

    # Private sites, spread over lineages. This is what pushes most pairwise
    # coherences down and keeps parent/child pairs off exactly 1.0.
    if private_pool and columns:
        # Deliberate twins are excluded: handing them a private site is exactly
        # what stops them being twins, and the real barcode's hard tail is made
        # of parent/child pairs that differ by a single mutation and nothing
        # else (BA.4/BA.4.1, 68 and 69 mutations, 68 shared).
        eligible = [j for j in range(len(columns)) if j not in twin_idx]
        if not eligible:
            eligible = list(range(len(columns)))
        owners = rng.choice(eligible, size=len(private_pool), replace=True)
        for idx, owner in zip(private_pool, owners):
            columns[int(owner)].add(int(idx))

    # Any site still unused becomes private too: a real barcode has no
    # all-zero rows, since every site in it defines somebody.
    used = set().union(*columns) if columns else set()
    leftover_targets = [j for j in range(len(columns)) if j not in twin_idx] or list(
        range(len(columns))
    )
    for idx in range(n_mutations):
        if idx not in used and columns:
            columns[int(rng.choice(leftover_targets))].add(idx)

    # Exact duplicate columns are an artefact, not a feature: two lineages with
    # identical barcodes are indistinguishable even in principle, and UShER
    # emits no such pair. Break ties by moving a private site onto the
    # duplicate, or by minting one if the pool is spent.
    seen: dict[frozenset, int] = {}
    for j, col in enumerate(columns):
        key = frozenset(col)
        if key not in seen:
            seen[key] = j
            continue
        donor = [i for i in range(n_mutations) if i not in col]
        # (a duplicate is broken on whichever column is later; twins are
        #  near-duplicates, never exact ones, so this does not undo them)
        if donor:
            col.add(int(rng.choice(donor)))
        elif col:
            col.discard(int(rng.choice(sorted(col))))
        seen[frozenset(col)] = j

    matrix = np.zeros((n_mutations, n_lineages), dtype=float)
    for j, col in enumerate(columns):
        for i in col:
            matrix[i, j] = 1.0

    lineages = [f"SIM.{i}" for i in range(n_lineages)]
    return Barcode(
        matrix=matrix,
        mutations=muts,
        lineages=lineages,
        positions=positions,
    )
