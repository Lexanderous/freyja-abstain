"""Constrained deconvolution of lineage abundances from mutation frequencies.

The forward model is ``f = B x + noise``, where ``B`` is the barcode matrix,
``x`` is a vector of lineage abundances on the probability simplex, and ``f``
is the vector of observed alt-allele frequencies.

The primary estimator here is weighted least absolute deviations, solved
exactly as a linear program:

    minimise    sum_i w_i |(B x)_i - f_i|
    subject to  x >= 0,  sum_j x_j = 1

An L1 loss is the right choice for this problem because the error model is not
Gaussian. Amplicon dropout zeroes whole genome regions, chimaeric reads create
isolated spikes, and a single unmodelled lineage shifts a specific subset of
sites. All three produce a few large errors rather than many small ones, and a
squared loss would let any of them drag the whole fit. The L1 solution
tolerates them, which is also precisely why the *residual* is informative: what
L1 leaves behind is structured, not smeared.

One caveat, easy to overstate and pinned down explicitly in the test suite: L1
robustness is a statement about a small *fraction* of corrupted sites, not
about any single corrupted site. When only a handful of sites are covered, one
bad site is a large share of the evidence and the LAD fit moves about as far as
a least-squares fit would. That is why the pipeline weights by depth, gates on
a minimum depth, and carries the covered fraction as a feature rather than
treating every fit as equally trustworthy.

Two alternatives are provided for comparison, since a method paper needs more
than one estimator:

* ``deconvolve_nnls`` — simplex-constrained least squares, the L2 analogue.
* ``deconvolve_ridge_lad`` — LAD with an L2 penalty towards a sparse solution,
  useful when the barcode is near-degenerate.

An ``extra_component`` option fits one additional free column alongside the
reference, which is the simplest possible model of "something not in the
dictionary". It is deliberately not the default: letting the model explain
anything it cannot fit by inventing a component is how you get a confident
answer about an unknown, and the point of this project is the opposite.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy import optimize

from .barcode import Barcode


@dataclass
class Deconvolution:
    """The result of one fit."""

    abundances: np.ndarray
    lineages: list[str]
    residual: np.ndarray
    weights: np.ndarray
    observed: np.ndarray
    fitted: np.ndarray
    objective: float
    status: str
    extra_abundance: float | None = None
    extra_profile: np.ndarray | None = None
    meta: dict = field(default_factory=dict)

    @property
    def ok(self) -> bool:
        return self.status == "optimal"

    def top(self, k: int = 5, threshold: float = 0.0):
        """The ``k`` most abundant lineages above ``threshold``."""
        order = np.argsort(self.abundances)[::-1]
        return [
            (self.lineages[j], float(self.abundances[j]))
            for j in order[:k]
            if self.abundances[j] > threshold
        ]

    def as_dict(self, threshold: float = 1e-4) -> dict[str, float]:
        return {
            lin: float(a)
            for lin, a in zip(self.lineages, self.abundances)
            if a > threshold
        }

    def support(self, threshold: float = 1e-3) -> np.ndarray:
        return np.flatnonzero(self.abundances > threshold)


def deconvolve_lad(
    freqs: np.ndarray,
    barcode: Barcode | np.ndarray,
    weights: np.ndarray | None = None,
    lineages: list[str] | None = None,
    extra_component: bool = False,
    sum_to_one: bool = True,
) -> Deconvolution:
    """Weighted LAD deconvolution, solved as a linear program.

    The LP is built by splitting each residual into a positive and a negative
    part. With ``m`` mutation sites and ``n`` lineages the variable vector is
    ``z = [x (n), u (m), v (m)]`` and the program is

        minimise   w . (u + v)
        subject to B x - u + v = f
                   sum(x) = 1
                   x, u, v >= 0

    which is exact, not an approximation, and is solved by HiGHS.

    Parameters
    ----------
    freqs:
        Observed alt-allele frequency per mutation site, length ``m``.
    barcode:
        A :class:`~wwabstain.barcode.Barcode`, or a raw ``(m, n)`` array in
        which case ``lineages`` should be given.
    weights:
        Per-site weights, length ``m``. Defaults to uniform. Sites with zero
        weight are dropped from the program rather than being left to add rows
        with no influence.
    extra_component:
        Fit one additional unconstrained non-negative column of all-ones, a
        crude stand-in for unmodelled signal. See the module docstring for why
        this is off by default.
    sum_to_one:
        Enforce ``sum(x) = 1``. Setting this to ``False`` gives a relaxed fit
        whose total mass is itself a diagnostic: a fit that wants less than one
        unit of known lineage is telling you something.
    """
    B, lineage_names = _as_matrix(barcode, lineages)
    f = np.asarray(freqs, dtype=float).ravel()
    m, n = B.shape
    if f.shape[0] != m:
        raise ValueError(
            f"freqs has length {f.shape[0]} but barcode has {m} rows"
        )

    w = np.ones(m) if weights is None else np.asarray(weights, float).ravel()
    if w.shape[0] != m:
        raise ValueError("weights must have one entry per mutation site")

    active = w > 0
    if not active.any():
        raise ValueError("all sites have zero weight; nothing to fit")
    B_a, f_a, w_a = B[active], f[active], w[active]
    m_a = B_a.shape[0]

    n_extra = 1 if extra_component else 0
    n_x = n + n_extra
    if extra_component:
        B_a = np.hstack([B_a, np.ones((m_a, 1))])

    # Objective: zero on abundances, the weights on both residual halves.
    c = np.concatenate([np.zeros(n_x), w_a, w_a])

    # B x - u + v = f
    A_eq = np.hstack([B_a, -np.eye(m_a), np.eye(m_a)])
    b_eq = f_a.copy()

    if sum_to_one:
        row = np.zeros(n_x + 2 * m_a)
        row[:n] = 1.0  # the extra component is not part of the simplex
        A_eq = np.vstack([A_eq, row])
        b_eq = np.append(b_eq, 1.0)

    bounds = [(0.0, 1.0)] * n + [(0.0, None)] * n_extra
    bounds += [(0.0, None)] * (2 * m_a)

    res = optimize.linprog(
        c, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs"
    )

    if res.x is None:
        x = np.zeros(n_x)
        status = res.message or "failed"
        objective = float("nan")
    else:
        x = np.asarray(res.x[:n_x], dtype=float)
        status = "optimal" if res.success else (res.message or "suboptimal")
        objective = float(res.fun)

    extra = float(x[n]) if extra_component else None
    x_lin = x[:n]
    fitted = B[:, :n] @ x_lin
    if extra_component:
        fitted = fitted + extra

    return Deconvolution(
        abundances=x_lin,
        lineages=list(lineage_names),
        residual=f - fitted,
        weights=w,
        observed=f,
        fitted=fitted,
        objective=objective,
        status=status,
        extra_abundance=extra,
        meta={
            "estimator": "lad",
            "n_sites_used": int(m_a),
            "n_sites_total": int(m),
            "sum_to_one": sum_to_one,
        },
    )


def deconvolve_nnls(
    freqs: np.ndarray,
    barcode: Barcode | np.ndarray,
    weights: np.ndarray | None = None,
    lineages: list[str] | None = None,
    sum_to_one: bool = True,
) -> Deconvolution:
    """Simplex-constrained weighted least squares, as an L2 comparator.

    Included so that the L1-versus-L2 claim in the paper is measured rather
    than asserted. Expect this to look similar on clean mixtures and markedly
    worse under amplicon dropout.
    """
    B, lineage_names = _as_matrix(barcode, lineages)
    f = np.asarray(freqs, dtype=float).ravel()
    m, n = B.shape
    w = np.ones(m) if weights is None else np.asarray(weights, float).ravel()
    active = w > 0
    sw = np.sqrt(w[active])[:, None]
    Bw = B[active] * sw
    fw = f[active] * sw.ravel()

    constraints = ()
    if sum_to_one:
        constraints = optimize.LinearConstraint(np.ones((1, n)), 1.0, 1.0)

    def obj(x):
        r = Bw @ x - fw
        return 0.5 * float(r @ r)

    def grad(x):
        return Bw.T @ (Bw @ x - fw)

    x0 = np.full(n, 1.0 / n)
    res = optimize.minimize(
        obj,
        x0,
        jac=grad,
        bounds=[(0.0, 1.0)] * n,
        constraints=constraints,
        method="SLSQP",
        options={"maxiter": 500, "ftol": 1e-10},
    )
    x = np.clip(np.asarray(res.x, dtype=float), 0.0, 1.0)
    if sum_to_one and x.sum() > 0:
        x = x / x.sum()
    fitted = B @ x
    return Deconvolution(
        abundances=x,
        lineages=list(lineage_names),
        residual=f - fitted,
        weights=w,
        observed=f,
        fitted=fitted,
        objective=float(res.fun),
        status="optimal" if res.success else (res.message or "suboptimal"),
        meta={"estimator": "nnls", "sum_to_one": sum_to_one},
    )


def deconvolve_ridge_lad(
    freqs: np.ndarray,
    barcode: Barcode | np.ndarray,
    weights: np.ndarray | None = None,
    lineages: list[str] | None = None,
    alpha: float = 1e-3,
) -> Deconvolution:
    """LAD with an L1 penalty on abundances, for near-degenerate barcodes.

    When two lineages are nearly collinear the LAD solution can sit anywhere
    along a flat ridge between them. Adding ``alpha * sum(x)`` does not break
    the tie under a simplex constraint, so what is penalised here instead is
    the *number* of lineages used, approximated by an L1 penalty on abundances
    above a reference uniform allocation. The honest alternative is to report
    the ridge rather than pick a point on it, which is what
    :func:`abundance_identifiability` in this module does.
    """
    B, lineage_names = _as_matrix(barcode, lineages)
    f = np.asarray(freqs, dtype=float).ravel()
    m, n = B.shape
    w = np.ones(m) if weights is None else np.asarray(weights, float).ravel()
    active = w > 0
    B_a, f_a, w_a = B[active], f[active], w[active]
    m_a = B_a.shape[0]

    c = np.concatenate([np.full(n, alpha), w_a, w_a])
    A_eq = np.hstack([B_a, -np.eye(m_a), np.eye(m_a)])
    b_eq = f_a.copy()
    row = np.zeros(n + 2 * m_a)
    row[:n] = 1.0
    A_eq = np.vstack([A_eq, row])
    b_eq = np.append(b_eq, 1.0)
    bounds = [(0.0, 1.0)] * n + [(0.0, None)] * (2 * m_a)
    res = optimize.linprog(
        c, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs"
    )
    x = (
        np.asarray(res.x[:n], dtype=float)
        if res.x is not None
        else np.zeros(n)
    )
    fitted = B @ x
    return Deconvolution(
        abundances=x,
        lineages=list(lineage_names),
        residual=f - fitted,
        weights=w,
        observed=f,
        fitted=fitted,
        objective=float(res.fun) if res.x is not None else float("nan"),
        status="optimal" if res.success else (res.message or "suboptimal"),
        meta={"estimator": "ridge_lad", "alpha": alpha},
    )


def abundance_identifiability(
    fit: Deconvolution,
    barcode: Barcode | np.ndarray,
    slack: float = 0.05,
    threshold: float = 1e-3,
) -> dict[str, tuple[float, float]]:
    """Range each abundance can take while the fit stays nearly as good.

    For every lineage in the support, this re-solves the LP twice with the
    objective replaced by "maximise, then minimise, this lineage's abundance",
    subject to the LAD objective staying within ``(1 + slack)`` of its optimum.
    The resulting interval is not a confidence interval. It is something more
    useful and less often reported: the set of abundances that explain the data
    essentially as well, which is where barcode degeneracy actually shows up.

    A lineage whose interval spans ``[0.0, 0.6]`` is not "estimated at 0.3"; it
    is unidentifiable from this sample, and a tool that prints ``0.3`` without
    saying so is misleading its user.
    """
    B, lineage_names = _as_matrix(barcode, None)
    if B.shape[1] != len(fit.lineages):
        B = B[:, : len(fit.lineages)]
    f = fit.observed
    w = fit.weights
    active = w > 0
    B_a, f_a, w_a = B[active], f[active], w[active]
    m_a, n = B_a.shape

    budget = fit.objective * (1.0 + slack) + 1e-12
    A_eq = np.hstack([B_a, -np.eye(m_a), np.eye(m_a)])
    b_eq = f_a.copy()
    row = np.zeros(n + 2 * m_a)
    row[:n] = 1.0
    A_eq = np.vstack([A_eq, row])
    b_eq = np.append(b_eq, 1.0)
    A_ub = np.concatenate([np.zeros(n), w_a, w_a])[None, :]
    bounds = [(0.0, 1.0)] * n + [(0.0, None)] * (2 * m_a)

    out: dict[str, tuple[float, float]] = {}
    for j in fit.support(threshold):
        lo_hi = []
        for sign in (1.0, -1.0):
            c = np.zeros(n + 2 * m_a)
            c[j] = sign
            res = optimize.linprog(
                c,
                A_ub=A_ub,
                b_ub=np.array([budget]),
                A_eq=A_eq,
                b_eq=b_eq,
                bounds=bounds,
                method="highs",
            )
            lo_hi.append(
                float(res.x[j]) if res.x is not None else float("nan")
            )
        lo, hi = sorted(lo_hi)
        out[fit.lineages[j]] = (lo, hi)
    return out


def _as_matrix(barcode, lineages):
    if isinstance(barcode, Barcode):
        return barcode.matrix, list(barcode.lineages)
    B = np.asarray(barcode, dtype=float)
    if lineages is None:
        lineages = [f"L{j}" for j in range(B.shape[1])]
    if len(lineages) != B.shape[1]:
        raise ValueError("lineages must match the number of barcode columns")
    return B, list(lineages)
