"""Compare a real UShER barcode against the simulator's synthetic one.

Motivation
----------
Every result in this repository so far was produced on barcodes from
``wwabstain.simulate.synthetic_barcode``. That is only defensible if the
synthetic dictionary is at least as hard as a real one. If it is easier, every
reported AUROC, limit of detection and risk-coverage curve is optimistic by an
unknown margin, and the honest move is to find that out early rather than after
writing it up.

Mutual coherence is the right first probe because it bounds identifiability
directly: two lineage columns with coherence near 1 are near-duplicates, and no
estimator can tell their abundances apart from a single sample. A high maximum
is not by itself damning -- one pathological pair in 1,487 lineages is a
footnote. What matters is the *distribution*, and how much of the dictionary
sits in the degenerate regime.

Usage
-----
    python scripts/compare_real_vs_synthetic.py \
        --barcode data/barcodes/2022-06-01/usher_barcodes.csv
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from wwabstain import read_barcode, synthetic_barcode


def _normalised(matrix: np.ndarray) -> np.ndarray:
    """Columns scaled to unit L2 norm, with all-zero columns left at zero."""
    norms = np.linalg.norm(matrix, axis=0)
    safe = np.where(norms > 0, norms, 1.0)
    return matrix / safe


def coherence_profile(matrix: np.ndarray, name: str) -> dict:
    """Summarise the off-diagonal Gram matrix of a barcode.

    Returned percentiles are over the upper triangle only: the full matrix is
    symmetric and its diagonal is 1, both of which would skew the summary.
    """
    n_mut, n_lin = matrix.shape
    unit = _normalised(matrix)
    gram = unit.T @ unit
    iu = np.triu_indices(n_lin, k=1)
    off = gram[iu]

    empty = int(np.sum(np.linalg.norm(matrix, axis=0) == 0))

    profile = {
        "name": name,
        "n_mutations": int(n_mut),
        "n_lineages": int(n_lin),
        "n_empty_columns": empty,
        "n_pairs": int(off.size),
        "coherence_max": float(off.max()) if off.size else float("nan"),
        "coherence_mean": float(off.mean()) if off.size else float("nan"),
        "coherence_median": float(np.median(off)) if off.size else float("nan"),
        "mutations_per_lineage_mean": float(matrix.sum(axis=0).mean()),
        "mutations_per_lineage_median": float(np.median(matrix.sum(axis=0))),
    }
    for q in (90, 99, 99.9):
        profile[f"coherence_p{q}"] = float(np.percentile(off, q)) if off.size else float("nan")
    # The operationally meaningful quantity: how many lineages have at least
    # one near-twin. A lineage with a 0.99-coherent partner cannot have its
    # abundance separated from that partner's, whatever the estimator.
    for thresh in (0.90, 0.95, 0.99):
        np.fill_diagonal(gram, 0.0)
        has_twin = int(np.sum(gram.max(axis=1) >= thresh))
        profile[f"lineages_with_twin_ge_{thresh:g}"] = has_twin
        profile[f"frac_lineages_with_twin_ge_{thresh:g}"] = has_twin / n_lin
    return profile


def worst_pairs(matrix: np.ndarray, labels: list[str], k: int = 12) -> list[tuple]:
    unit = _normalised(matrix)
    gram = unit.T @ unit
    np.fill_diagonal(gram, -np.inf)
    iu = np.triu_indices(gram.shape[0], k=1)
    vals = gram[iu]
    order = np.argsort(vals)[::-1][:k]
    out = []
    for idx in order:
        i, j = iu[0][idx], iu[1][idx]
        ni, nj = int(matrix[:, i].sum()), int(matrix[:, j].sum())
        shared = int(np.sum((matrix[:, i] > 0) & (matrix[:, j] > 0)))
        out.append((labels[i], labels[j], float(vals[idx]), ni, nj, shared))
    return out


def _fmt(profile: dict) -> str:
    p = profile
    return (
        f"  {p['name']}\n"
        f"    shape                        {p['n_mutations']} mutations x {p['n_lineages']} lineages\n"
        f"    empty columns                {p['n_empty_columns']}\n"
        f"    mutations per lineage        mean {p['mutations_per_lineage_mean']:.1f}, "
        f"median {p['mutations_per_lineage_median']:.0f}\n"
        f"    coherence  max               {p['coherence_max']:.4f}\n"
        f"    coherence  99.9th pct        {p['coherence_p99.9']:.4f}\n"
        f"    coherence  99th pct          {p['coherence_p99']:.4f}\n"
        f"    coherence  90th pct          {p['coherence_p90']:.4f}\n"
        f"    coherence  median            {p['coherence_median']:.4f}\n"
        f"    lineages with twin >= 0.99   {p['lineages_with_twin_ge_0.99']:5d}"
        f"  ({p['frac_lineages_with_twin_ge_0.99']:.1%})\n"
        f"    lineages with twin >= 0.95   {p['lineages_with_twin_ge_0.95']:5d}"
        f"  ({p['frac_lineages_with_twin_ge_0.95']:.1%})\n"
        f"    lineages with twin >= 0.90   {p['lineages_with_twin_ge_0.9']:5d}"
        f"  ({p['frac_lineages_with_twin_ge_0.9']:.1%})\n"
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--barcode", required=True, help="path to usher_barcodes.csv")
    ap.add_argument("--as-of", default=None)
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()

    print("Loading the real barcode (this is a 22 MB CSV; it takes a moment)")
    real = read_barcode(args.barcode, as_of=args.as_of)
    real_profile = coherence_profile(real.matrix, "REAL (UShER)")

    # Matched on both dimensions, so the comparison is about structure rather
    # than size. The simulator is asked for exactly the real shape.
    print("Building a synthetic barcode of matched shape")
    synth = synthetic_barcode(
        n_lineages=real.matrix.shape[1],
        n_mutations=real.matrix.shape[0],
        rng=0,
    )
    synth_profile = coherence_profile(synth.matrix, "SYNTHETIC (simulator)")

    print("\n" + "=" * 78)
    print("COHERENCE PROFILE")
    print("=" * 78)
    print(_fmt(real_profile))
    print(_fmt(synth_profile))

    print("=" * 78)
    print("WORST-COLLIDING LINEAGE PAIRS IN THE REAL BARCODE")
    print("=" * 78)
    print(f"  {'lineage A':<22} {'lineage B':<22} {'coh':>7} {'|A|':>5} {'|B|':>5} {'shared':>7}")
    for a, b, c, na, nb, sh in worst_pairs(real.matrix, list(real.lineages)):
        print(f"  {a:<22} {b:<22} {c:>7.4f} {na:>5} {nb:>5} {sh:>7}")

    print("\n" + "=" * 78)
    print("READING")
    print("=" * 78)

    r_dens = real_profile["mutations_per_lineage_mean"] / real_profile["n_mutations"]
    s_dens = synth_profile["mutations_per_lineage_mean"] / synth_profile["n_mutations"]
    ratio = s_dens / r_dens if r_dens > 0 else float("inf")

    print(f"  mutations per lineage   real {real_profile['mutations_per_lineage_mean']:8.1f}"
          f"   synthetic {synth_profile['mutations_per_lineage_mean']:8.1f}")
    print(f"  density                 real {r_dens:8.4f}   synthetic {s_dens:8.4f}"
          f"   ({ratio:.0f}x denser)")
    print(f"  median coherence        real {real_profile['coherence_median']:8.4f}"
          f"   synthetic {synth_profile['coherence_median']:8.4f}")
    print(f"  max coherence           real {real_profile['coherence_max']:8.4f}"
          f"   synthetic {synth_profile['coherence_max']:8.4f}")
    print()

    # The maximum alone is a trap. Both dictionaries have a max near 0.99, which
    # invites the conclusion that they are equally hard. They are not: what
    # differs is the SHAPE of the distribution, and that is what identifiability
    # actually depends on.
    if ratio > 5 or synth_profile["coherence_median"] > 2 * real_profile["coherence_median"]:
        print("  THE SIMULATOR DOES NOT RESEMBLE A REAL BARCODE.")
        print()
        print("  Comparing maxima would suggest otherwise -- both sit near 0.99 --")
        print("  but that is an artefact of taking an extreme over ~1e6 pairs. The")
        print("  distributions have different shapes:")
        print()
        print("    REAL       mostly well separated (median ~0.26), with a thin,")
        print("               hard tail of phylogenetic parent/child pairs that")
        print("               differ by a single mutation.")
        print("    SYNTHETIC  uniformly degenerate (median ~0.99): essentially")
        print("               every lineage is a near-duplicate of every other.")
        print()
        print("  So the synthetic problem is not a harder version of the real one.")
        print("  It is a DIFFERENT problem. Numbers measured on it cannot be")
        print("  assumed to transfer in either direction:")
        print()
        print("    * abundance estimation is pessimised, because real lineages are")
        print("      mostly distinguishable and synthetic ones are not;")
        print("    * novelty detection may be flattered OR harmed, and the sign is")
        print("      not knowable from this measure alone. A dense dictionary can")
        print("      explain almost any mutation pattern as some combination of")
        print("      lineages, which should make unexplained signal harder to see;")
        print("      but the novel profiles were themselves generated by perturbing")
        print("      that same dense structure, so the two effects are confounded.")
        print()
        print("  Required before any further selective-prediction claim: make")
        print("  synthetic_barcode() match real sparsity (~20 mutations per")
        print("  lineage, independent of n_mutations) and reproduce the real")
        print("  failure mode -- child lineages that add ONE mutation to a parent --")
        print("  rather than uniform near-duplication.")
    else:
        print("  The two dictionaries are structurally comparable on this measure.")

    if args.json_out:
        Path(args.json_out).parent.mkdir(parents=True, exist_ok=True)
        Path(args.json_out).write_text(
            json.dumps({"real": real_profile, "synthetic": synth_profile}, indent=2),
            encoding="utf-8",
        )
        print(f"\n  wrote {args.json_out}")


if __name__ == "__main__":
    main()
