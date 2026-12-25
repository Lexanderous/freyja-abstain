"""Lineage barcode matrices and time-truncated reference construction.

A *barcode matrix* B has shape (n_mutations, n_lineages). Entry B[i, j] is the
fraction of genomes of lineage j that carry mutation i. In practice entries are
close to binary, but fractional entries occur for lineages with internal
diversity, so nothing here assumes binary.

The central object for this project is the *time-truncated* barcode: a matrix
built only from lineages that existed, and sequences that had been collected,
at or before a given date. Evaluating a sample from time t against a barcode
built at time t is the only honest retrospective protocol, because a barcode
built today already contains every lineage that was later designated.
"""

from __future__ import annotations

import datetime as _dt
from dataclasses import dataclass, replace
from typing import Iterable, Sequence

import hashlib as _hashlib

import numpy as np


def _as_date(value) -> _dt.date:
    if isinstance(value, _dt.datetime):
        return value.date()
    if isinstance(value, _dt.date):
        return value
    return _dt.date.fromisoformat(str(value))


@dataclass(frozen=True)
class Barcode:
    """A lineage barcode matrix with mutation and lineage labels.

    Attributes
    ----------
    matrix:
        Array of shape ``(n_mutations, n_lineages)`` with entries in ``[0, 1]``.
    mutations:
        Mutation labels, one per row, in a notation such as ``"C14408T"``.
    lineages:
        Lineage names, one per column, such as ``"BA.2.86"``.
    positions:
        Genome coordinate for each row. Derived from ``mutations`` when not
        supplied. Used by residual features that look for spatial structure.
    as_of:
        The snapshot date this barcode represents, when known. Carrying it on
        the object is what makes a leakage check possible at all.
    """

    matrix: np.ndarray
    mutations: Sequence[str]
    lineages: Sequence[str]
    positions: np.ndarray | None = None
    as_of: _dt.date | None = None

    def __post_init__(self) -> None:
        m, n = self.matrix.shape
        if len(self.mutations) != m:
            raise ValueError(
                f"{len(self.mutations)} mutation labels for {m} rows"
            )
        if len(self.lineages) != n:
            raise ValueError(
                f"{len(self.lineages)} lineage labels for {n} columns"
            )
        if self.matrix.size and (
            self.matrix.min() < -1e-9 or self.matrix.max() > 1 + 1e-9
        ):
            raise ValueError("barcode entries must lie in [0, 1]")
        if self.positions is None:
            object.__setattr__(
                self, "positions", parse_positions(self.mutations)
            )
        elif len(self.positions) != m:
            raise ValueError("positions must have one entry per mutation row")
        if self.as_of is not None:
            object.__setattr__(self, "as_of", _as_date(self.as_of))

    @property
    def n_mutations(self) -> int:
        return self.matrix.shape[0]

    @property
    def fingerprint(self) -> str:
        """A short, stable id for this exact reference.

        Used to key conformal calibration. A calibration set is only valid for
        the barcode it was measured on: reusing one across a barcode change
        breaks the guarantee silently, and the damage scales with the size of
        the change. Measured at alpha = 0.10, with the scorer held fixed and
        only the evaluation barcode swapped (5 seeds each):

            calibrated on 40 lineages, applied to  40 ->  0.094   on target
            calibrated on 40 lineages, applied to 150 ->  0.196   2x budget
            calibrated on 40 lineages, applied to 300 ->  0.288   3x budget

        The scorer itself transfers (AUROC 0.886 -> 0.864-0.896 across unseen
        barcodes), so this is specifically the threshold, not the features.
        That matters operationally: the real barcode is rebuilt whenever the
        phylogeny is updated, and every rebuild invalidates calibration.
        """
        h = _hashlib.sha256()
        h.update(repr(tuple(self.lineages)).encode("utf-8"))
        h.update(repr(tuple(self.mutations)).encode("utf-8"))
        h.update(str(self.as_of).encode("utf-8"))
        return h.hexdigest()[:12]

    @property
    def n_lineages(self) -> int:
        return self.matrix.shape[1]

    def index_of(self, lineage: str) -> int:
        return list(self.lineages).index(lineage)

    def drop_lineages(self, names: Iterable[str]) -> "Barcode":
        """Return a copy without the named lineages.

        This is how a "novel" lineage is created for evaluation: the lineage is
        present in the simulated sample but absent from the reference given to
        the solver.
        """
        drop = set(names)
        missing = drop - set(self.lineages)
        if missing:
            raise KeyError(f"not in barcode: {sorted(missing)}")
        keep = [j for j, lin in enumerate(self.lineages) if lin not in drop]
        return replace(
            self,
            matrix=self.matrix[:, keep],
            lineages=[self.lineages[j] for j in keep],
        )

    def restrict_to_mutations(self, mutations: Sequence[str]) -> "Barcode":
        """Reindex rows onto ``mutations``, filling absent rows with zeros.

        Observed samples and references rarely agree on which sites they list.
        Aligning both onto one mutation axis, with absent sites treated as
        "this lineage does not carry it", is the standard convention.
        """
        lookup = {mut: i for i, mut in enumerate(self.mutations)}
        out = np.zeros((len(mutations), self.n_lineages), dtype=float)
        for new_i, mut in enumerate(mutations):
            old_i = lookup.get(mut)
            if old_i is not None:
                out[new_i] = self.matrix[old_i]
        return replace(
            self,
            matrix=out,
            mutations=list(mutations),
            positions=parse_positions(mutations),
        )

    def drop_empty_rows(self) -> "Barcode":
        """Drop mutation rows that no remaining lineage carries."""
        keep = np.flatnonzero(self.matrix.max(axis=1) > 0)
        return replace(
            self,
            matrix=self.matrix[keep],
            mutations=[self.mutations[i] for i in keep],
            positions=np.asarray(self.positions)[keep],
        )

    def coherence(self) -> float:
        """Maximum absolute cosine similarity between two distinct columns.

        Mutual coherence is the standard way to say how hard a dictionary is to
        unmix. A barcode in which two lineages differ by one or two mutations
        has coherence very close to 1, and abundance estimates for that pair
        are close to unidentifiable however good the solver is. Reporting this
        number alongside an abundance estimate is more informative than a
        confidence interval that assumes the dictionary is well conditioned.
        """
        if self.n_lineages < 2:
            return 0.0
        norms = np.linalg.norm(self.matrix, axis=0)
        norms[norms == 0] = np.inf
        unit = self.matrix / norms
        gram = np.abs(unit.T @ unit)
        np.fill_diagonal(gram, 0.0)
        return float(gram.max())

    def nearest_neighbours(self, k: int = 1) -> list[tuple[str, str, float]]:
        """The ``k`` most confusable lineage pairs, by cosine similarity."""
        if self.n_lineages < 2:
            return []
        norms = np.linalg.norm(self.matrix, axis=0)
        norms[norms == 0] = np.inf
        unit = self.matrix / norms
        gram = np.abs(unit.T @ unit)
        np.fill_diagonal(gram, 0.0)
        iu = np.triu_indices(self.n_lineages, k=1)
        order = np.argsort(gram[iu])[::-1][:k]
        return [
            (
                self.lineages[iu[0][o]],
                self.lineages[iu[1][o]],
                float(gram[iu][o]),
            )
            for o in order
        ]


def parse_positions(mutations: Sequence[str]) -> np.ndarray:
    """Extract integer genome coordinates from labels like ``C14408T``.

    Returns ``-1`` where no coordinate can be read, so that callers can decide
    whether to drop those rows rather than having the parse fail outright.
    """
    out = np.full(len(mutations), -1, dtype=int)
    for i, mut in enumerate(mutations):
        digits = "".join(ch for ch in str(mut) if ch.isdigit())
        if digits:
            out[i] = int(digits)
    return out


def align_sample_to_barcode(
    freqs: dict[str, float],
    barcode: Barcode,
    depths: dict[str, int] | None = None,
    default_depth: int = 0,
) -> tuple[np.ndarray, np.ndarray, Barcode]:
    """Put an observed sample and a barcode on one shared mutation axis.

    The union of observed and reference mutations is used, not the
    intersection. This matters: a mutation seen at high frequency in the sample
    and present in no reference lineage is exactly the signal this project is
    built to detect, and taking the intersection would silently discard it.

    Returns
    -------
    (f, w, aligned_barcode)
        ``f`` observed alt-allele frequencies, ``w`` per-site weights taken
        from depth, and the barcode reindexed onto the same axis.
    """
    axis = list(dict.fromkeys(list(barcode.mutations) + list(freqs)))
    aligned = barcode.restrict_to_mutations(axis)
    f = np.array([float(freqs.get(mut, 0.0)) for mut in axis], dtype=float)
    if depths is None:
        w = np.ones(len(axis), dtype=float)
    else:
        w = np.array(
            [float(depths.get(mut, default_depth)) for mut in axis],
            dtype=float,
        )
    return f, w, aligned


def depth_weights(
    depths: np.ndarray,
    scheme: str = "log2",
    min_depth: int = 10,
    normalise: bool = True,
) -> np.ndarray:
    """Turn per-site read depths into LAD weights.

    Schemes
    -------
    ``log2``
        ``log2(depth + 1)``. This is what Freyja itself uses, so it is the
        default here: reproducing the reference implementation's estimates is a
        prerequisite for claiming anything about an added abstention layer, and
        a different weighting would confound that comparison from the start.
    ``sqrt``
        The statistically motivated choice. A binomial frequency estimate has
        standard error proportional to ``1/sqrt(depth)``, so precision scales
        as ``sqrt(depth)``. Worth carrying as an ablation: it is the weighting
        the error model implies, and the gap between it and ``log2`` is a small
        publishable result in its own right.
    ``linear``
        Weight by depth directly. Lets a handful of very deep amplicons
        dominate the objective.
    ``binary``
        Depth used only as a gate, all covered sites weighted equally.

    Sites below ``min_depth`` get zero weight under every scheme, because an
    alt frequency from five reads carries almost no information yet, unweighted,
    enters the objective with the same force as one from five thousand.

    ``normalise`` rescales the weights to average one. Freyja does not do this,
    which is why its reported residual cannot be compared across samples of
    different depth. Keep it on for any statistic that crosses samples, and
    turn it off only when deliberately reproducing Freyja's raw residual.
    """
    depths = np.asarray(depths, dtype=float)
    gate = (depths >= min_depth).astype(float)
    if scheme == "log2":
        w = np.log2(np.maximum(depths, 0.0) + 1.0)
    elif scheme == "sqrt":
        w = np.sqrt(np.maximum(depths, 0.0))
    elif scheme == "linear":
        w = np.maximum(depths, 0.0)
    elif scheme == "binary":
        w = np.ones_like(depths)
    else:
        raise ValueError(f"unknown weighting scheme: {scheme!r}")
    w = w * gate
    if normalise:
        total = w.sum()
        if total > 0:
            w = w * (len(w) / total)
    return w
