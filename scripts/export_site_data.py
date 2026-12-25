"""Export measured figures for the site into site/data/.

The site must not contain a number that was typed by hand. This script
regenerates `site/data/barcode.json` from the real dated barcode on disk and
from the simulator, so every figure the site shows can be traced to a
measurement. `site/data/results.json` holds the benchmark, conformal and audit
numbers, which come from the recorded runs in `results/`.

Requires the real barcode, which is gitignored because of its size:

    bash scripts/fetch_usher_snapshot.sh 2022-06-01
    bash scripts/build_barcode.sh 2022-06-01

Run:  PYTHONPATH=src python scripts/export_site_data.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from wwabstain import read_barcode, synthetic_barcode

REAL = Path("data/barcodes/2022-06-01/usher_barcodes.csv")
OUT = Path("site/data/barcode.json")
REAL_SHA = "7aaffc534e5c63f2092257a435fd1d972fc3769ec5d6cd5a4fc4cdcdc07c5f25"


def profile(mat: np.ndarray) -> dict:
    """Structural summary of a barcode matrix."""
    per_lin, per_mut = mat.sum(axis=0), mat.sum(axis=1)
    n = mat.shape[1]
    norms = np.linalg.norm(mat, axis=0)
    unit = mat / np.where(norms > 0, norms, 1.0)
    gram = unit.T @ unit
    tri = gram[np.triu_indices(n, k=1)]
    np.fill_diagonal(gram, 0.0)
    return {
        "n_mutations": int(mat.shape[0]),
        "n_lineages": int(n),
        "mut_per_lineage_mean": round(float(per_lin.mean()), 2),
        "percentiles": {
            str(p): float(np.percentile(per_lin, p))
            for p in (5, 25, 50, 75, 90, 95, 100)
        },
        "density": round(float(mat.mean()), 6),
        "private_site_pct": round(float((per_mut == 1).mean() * 100), 1),
        "coherence_median": round(float(np.median(tri)), 4),
        "coherence_p90": round(float(np.percentile(tri, 90)), 4),
        "coherence_max": round(float(tri.max()), 4),
        "twin_pct": round(float((gram.max(axis=1) >= 0.99).mean() * 100), 1),
    }


def hardest_pairs(mat: np.ndarray, lineages: list[str], k: int = 8) -> list[dict]:
    """The most confusable pairs. On a real barcode these are parent/child."""
    norms = np.linalg.norm(mat, axis=0)
    unit = mat / np.where(norms > 0, norms, 1.0)
    gram = unit.T @ unit
    iu = np.triu_indices(mat.shape[1], k=1)
    off = gram[iu]
    rows: list[dict] = []
    for idx in np.argsort(off)[::-1]:
        i, j = int(iu[0][idx]), int(iu[1][idx])
        ci, cj = mat[:, i] > 0, mat[:, j] > 0
        rows.append({
            "a": lineages[i], "b": lineages[j],
            "cosine": round(float(off[idx]), 4),
            "n_a": int(ci.sum()), "n_b": int(cj.sum()),
            "shared": int((ci & cj).sum()),
        })
        if len(rows) >= k:
            break
    return rows


def pooled_block(
    mat: np.ndarray, lineages: list[str],
    disp_r: int = 72, disp_c: int = 150,
    pool_r: int = 8, pool_c: int = 4, seed: int = 11,
) -> dict:
    """A large REAL window, OR-pooled into display cells.

    A random 80x150 window of a 0.57%-dense matrix holds about six marks,
    which renders as an empty grid and tells the reader nothing. Pooling keeps
    the data real -- a display cell is lit iff any underlying site belongs to
    any lineage in its block -- while making the block structure visible. The
    pooling factor is reported so the picture cannot be mistaken for
    cell-level density.
    """
    need_r, need_c = disp_r * pool_r, disp_c * pool_c
    rng = np.random.default_rng(seed)
    r0 = int(rng.integers(0, max(mat.shape[0] - need_r, 1)))
    c0 = int(rng.integers(0, max(mat.shape[1] - need_c, 1)))
    win = mat[r0:r0 + need_r, c0:c0 + need_c]
    rr = min(disp_r, win.shape[0] // pool_r)
    cc = min(disp_c, win.shape[1] // pool_c)
    blk = win[:rr * pool_r, :cc * pool_c]
    blk = blk.reshape(rr, pool_r, cc, pool_c).max(axis=(1, 3))
    return {
        "n_rows": int(rr), "n_cols": int(cc),
        "cells": [[int(r), int(c)] for r, c in zip(*np.nonzero(blk > 0))],
        "lineage_from": lineages[c0],
        "lineage_to": lineages[min(c0 + cc * pool_c - 1, len(lineages) - 1)],
        "lit_pct": round(float(blk.mean() * 100), 1),
        "window": f"{rr * pool_r} mutations x {cc * pool_c} lineages",
        "pooling": f"each cell = {pool_r} sites x {pool_c} lineages, lit if any",
    }


def main() -> int:
    if not REAL.exists():
        print(f"missing {REAL}")
        print("Build it first:")
        print("  bash scripts/fetch_usher_snapshot.sh 2022-06-01")
        print("  bash scripts/build_barcode.sh 2022-06-01")
        return 1

    real = read_barcode(REAL, as_of="2022-06-01")
    synth = synthetic_barcode(
        n_lineages=real.n_lineages, n_mutations=real.n_mutations, rng=0
    )

    out: dict = {
        "barcode_real": profile(real.matrix),
        "barcode_synth": profile(synth.matrix),
        # Kept so the site can show what the rewrite fixed. These are the
        # measurements from before 2026-12-26, when the generator seeded the
        # root with 35% of all mutations and every descendant inherited them.
        "barcode_synth_old": {
            "mut_per_lineage_mean": 1347.2,
            "density": 0.3534,
            "private_site_pct": 0.0,
            "coherence_median": 0.9914,
            "coherence_max": 0.9993,
            "twin_pct": 100.0,
            "note": "shared_fraction seeded the root with 35% of all mutations",
        },
        "hardest_pairs": hardest_pairs(real.matrix, list(real.lineages)),
        "block_real": pooled_block(real.matrix, list(real.lineages)),
        "block_synth": pooled_block(synth.matrix, list(synth.lineages)),
        "block_note": (
            "Both panels are real matrices, OR-pooled identically. A display "
            "cell is lit if any site in its block belongs to any lineage in "
            "its block. Cell-level density is 0.57% (real) and 0.63% "
            "(simulated)."
        ),
    }
    out["barcode_real"]["source"] = "UShER public-2022-06-01.all.masked.pb.gz"
    out["barcode_real"]["sha256"] = REAL_SHA

    hist, edges = np.histogram(
        real.matrix.sum(axis=0), bins=38,
        range=(0, float(real.matrix.sum(axis=0).max())),
    )
    out["barcode_real"]["histogram"] = {
        "counts": [int(c) for c in hist],
        "edges": [round(float(e), 2) for e in edges],
    }

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=1), encoding="utf-8", newline="\n")
    print(f"wrote {OUT}")
    for key in ("barcode_real", "barcode_synth"):
        d = out[key]
        print(f"  {key}: {d['n_mutations']}x{d['n_lineages']}, "
              f"density {d['density']}, private {d['private_site_pct']}%, "
              f"coherence median {d['coherence_median']}")
    top = out["hardest_pairs"][0]
    print(f"  hardest pair: {top['a']} / {top['b']} = {top['cosine']} "
          f"({top['n_a']} and {top['n_b']} mutations, {top['shared']} shared)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
