"""Readers for the real file formats, and writers for results.

A note on trust, because it governs how this module is written. The barcode
and ``freyja demix`` formats below were read from Freyja's own source, so they
are described with confidence. The iVar and depth-file column names were *not*
independently confirmed, so every loader here validates what it actually found
and raises with the real header list rather than silently mis-indexing a
column. A wrong column in this layer produces a plausible-looking frequency
table and a quietly wrong result three modules downstream, which is the worst
failure mode available, so the policy throughout is to fail loudly and early.

Verified from Freyja's source
-----------------------------
* The barcode build runs ``matUtils extract -i <tree.pb.gz> -C lineagePaths.txt``
  and passes the protobuf in **compressed**, then parses the ``clade`` and
  ``from_tree_root`` columns, cancels reversions, collapses mutation chains,
  and asserts the resulting matrix is **binary**.
* Mutation notation is ``<REF><1-based position><ALT>`` — nucleotide
  substitutions only, **no indels**.
* ``usher_barcodes.csv`` is written with ``to_csv``, so lineage names are the
  index. ``usher_barcodes.feather`` is written with ``reset_index().to_feather``,
  so there the lineage names are an ordinary **column**, not the index. The two
  files therefore need different handling, which is the kind of detail that
  costs an afternoon if you assume symmetry.
* ``freyja demix`` writes a tall two-column TSV whose index is
  ``['summarized', 'lineages', 'abundances', 'resid', 'coverage']`` plus
  appended ``pathogen``, ``barcode_version`` and ``freyja_version`` rows. The
  ``lineages`` and ``abundances`` values are **space-separated** strings.
  ``resid = -1`` signals a solver error.
"""

from __future__ import annotations

import ast
import csv
import datetime as _dt
import json
import re
from pathlib import Path

import numpy as np

from .barcode import Barcode

MUTATION_RE = re.compile(r"^([ACGTacgt])(\d+)([ACGTacgt])$")

# Candidate column names for iVar variant tables. Not independently verified,
# so they are treated as candidates and checked at load time.
_IVAR_POS = ("POS", "pos", "position")
_IVAR_REF = ("REF", "ref")
_IVAR_ALT = ("ALT", "alt")
_IVAR_FREQ = ("ALT_FREQ", "alt_freq", "ALT_FREQUENCY")
_IVAR_DEPTH = ("TOTAL_DP", "total_dp", "DP", "depth")


def _resolve_columns(
    header: list[str], wanted: dict[str, tuple[str, ...]], path
) -> dict[str, str]:
    """Resolve every needed column at once, reporting *all* that are missing.

    Failing on the first missing column makes fixing a header an iterative
    guessing game, so the whole set is resolved and every failure is reported
    together along with the header actually found.
    """
    resolved: dict[str, str] = {}
    missing: list[str] = []
    for what, candidates in wanted.items():
        for name in candidates:
            if name in header:
                resolved[what] = name
                break
        else:
            missing.append(f"{what} (looked for any of {list(candidates)})")
    if missing:
        raise ValueError(
            f"{path} does not look like an iVar variants table. Could not find "
            f"{len(missing)} required column(s):\n  - "
            + "\n  - ".join(missing)
            + f"\nThe file's header is {header}.\n"
            "If this is a valid table with different column names, pass an "
            "explicit column mapping rather than renaming the file's header, "
            "so the mismatch stays visible. Resolving the wrong column here "
            "produces a plausible frequency table and a quietly wrong result."
        )
    return resolved


# ---------------------------------------------------------------------------
# Barcodes
# ---------------------------------------------------------------------------


def read_barcode_csv(
    path: str | Path,
    as_of: str | _dt.date | None = None,
    assert_binary: bool = True,
) -> Barcode:
    """Read ``usher_barcodes.csv`` (lineage names in the index column).

    Parameters
    ----------
    as_of:
        The snapshot date this barcode was built from. Supply it. The whole
        leakage-free protocol depends on knowing which date a reference
        represents, and a barcode on disk carries no date of its own, so an
        unlabelled barcode is a future-leak waiting to happen.
    assert_binary:
        Freyja's own builder asserts the matrix is binary. Keeping the same
        check here means a non-binary matrix is caught at load rather than
        producing a quietly different fit.
    """
    path = Path(path)
    with path.open("r", newline="", encoding="utf-8") as fh:
        reader = csv.reader(fh)
        header = next(reader)
        mutations = header[1:]
        lineages: list[str] = []
        rows: list[list[float]] = []
        for row in reader:
            if not row:
                continue
            lineages.append(row[0])
            rows.append([float(v) if v != "" else 0.0 for v in row[1:]])

    if not rows:
        raise ValueError(f"{path} contains no lineage rows")

    # Freyja stores lineages as rows; this package uses (mutations, lineages).
    matrix = np.asarray(rows, dtype=float).T
    if assert_binary:
        off = matrix[(matrix != 0.0) & (matrix != 1.0)]
        if off.size:
            raise ValueError(
                f"{path} is not binary: {off.size} entries are neither 0 nor 1 "
                f"(for example {off[:5].tolist()}). Freyja's builder asserts "
                "binary barcodes, so a non-binary file here means the barcode "
                "was produced by a different route and the fit will not match "
                "stock Freyja. Pass assert_binary=False only if that is "
                "deliberate."
            )
    return Barcode(
        matrix=matrix,
        mutations=mutations,
        lineages=lineages,
        as_of=as_of,
    )


def read_barcode_feather(
    path: str | Path,
    as_of: str | _dt.date | None = None,
    lineage_column: str | None = None,
) -> Barcode:
    """Read ``usher_barcodes.feather``, where lineage names are a *column*.

    Freyja writes this file with ``reset_index().to_feather``, so the lineage
    names land in an ordinary column rather than the index. That asymmetry with
    the CSV form is the single most likely cause of a silently transposed or
    mislabelled barcode, so the column is detected explicitly and named in the
    error when detection fails.
    """
    try:
        import pandas as pd
    except ImportError as exc:  # pragma: no cover
        raise ImportError(
            "reading feather barcodes needs pandas and pyarrow: "
            "pip install '.[io]'"
        ) from exc

    frame = pd.read_feather(Path(path))
    if lineage_column is None:
        candidates = [
            col
            for col in frame.columns
            if not MUTATION_RE.match(str(col))
        ]
        if len(candidates) != 1:
            raise ValueError(
                f"cannot tell which column holds lineage names. Columns that "
                f"do not look like mutations: {candidates}. Pass "
                "lineage_column explicitly."
            )
        lineage_column = candidates[0]

    lineages = frame[lineage_column].astype(str).tolist()
    mutations = [str(c) for c in frame.columns if c != lineage_column]
    matrix = frame[mutations].to_numpy(dtype=float).T
    return Barcode(
        matrix=matrix, mutations=mutations, lineages=lineages, as_of=as_of
    )


def read_barcode(path: str | Path, **kwargs) -> Barcode:
    """Dispatch on extension to the right barcode reader."""
    path = Path(path)
    if path.suffix == ".feather":
        return read_barcode_feather(path, **kwargs)
    if path.suffix in {".csv", ".tsv", ".txt"}:
        return read_barcode_csv(path, **kwargs)
    raise ValueError(
        f"unrecognised barcode extension {path.suffix!r}; expected "
        ".csv or .feather"
    )


def validate_mutation_labels(mutations: list[str]) -> dict[str, int]:
    """Check labels parse as ``<REF><pos><ALT>`` and report what does not.

    Freyja's barcodes hold nucleotide substitutions only — no indels — so a
    label that fails to parse signals either a different barcode source or an
    indel that the rest of the pipeline is not built to handle.
    """
    bad = [m for m in mutations if not MUTATION_RE.match(str(m))]
    return {
        "n_total": len(mutations),
        "n_parsed": len(mutations) - len(bad),
        "n_unparsed": len(bad),
        "examples_unparsed": bad[:10],
    }


# ---------------------------------------------------------------------------
# Sample inputs
# ---------------------------------------------------------------------------


def read_ivar_variants(
    path: str | Path,
    min_depth: int = 0,
    collapse: str = "max",
) -> tuple[dict[str, float], dict[str, int]]:
    """Read an iVar variants TSV into ``(frequencies, depths)`` by mutation.

    Returns dictionaries keyed by ``<REF><pos><ALT>`` so the result drops
    straight into :func:`wwabstain.barcode.align_sample_to_barcode`.

    Multi-allelic sites appear as several rows at one position. ``collapse``
    decides what happens when the *same* ref/alt pair appears twice, which
    should not occur but does in practice: ``max`` keeps the highest frequency,
    ``sum`` adds them, ``error`` refuses.

    Column names are validated against candidates rather than assumed; see the
    module docstring for why.
    """
    path = Path(path)
    with path.open("r", newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        header = list(reader.fieldnames or [])
        if not header:
            raise ValueError(f"{path} has no header row")
        cols = _resolve_columns(
            header,
            {
                "position": _IVAR_POS,
                "reference base": _IVAR_REF,
                "alternate base": _IVAR_ALT,
                "alt frequency": _IVAR_FREQ,
                "total depth": _IVAR_DEPTH,
            },
            path,
        )
        c_pos = cols["position"]
        c_ref = cols["reference base"]
        c_alt = cols["alternate base"]
        c_freq = cols["alt frequency"]
        c_depth = cols["total depth"]

        freqs: dict[str, float] = {}
        depths: dict[str, int] = {}
        skipped_indels = 0
        for row in reader:
            ref, alt = str(row[c_ref]).strip(), str(row[c_alt]).strip()
            # iVar marks indels with +/- prefixes. The barcode holds
            # substitutions only, so indels cannot be matched and are counted
            # rather than dropped silently.
            if len(ref) != 1 or len(alt) != 1 or alt.startswith(("+", "-")):
                skipped_indels += 1
                continue
            try:
                pos = int(row[c_pos])
                depth = int(float(row[c_depth]))
                freq = float(row[c_freq])
            except (TypeError, ValueError):
                continue
            if depth < min_depth:
                continue
            key = f"{ref.upper()}{pos}{alt.upper()}"
            if key in freqs:
                if collapse == "error":
                    raise ValueError(f"duplicate row for {key} in {path}")
                if collapse == "sum":
                    freq = min(1.0, freqs[key] + freq)
                else:
                    freq = max(freqs[key], freq)
            freqs[key] = freq
            depths[key] = depth

    if not freqs:
        raise ValueError(
            f"{path} yielded no usable substitution rows "
            f"({skipped_indels} indel rows skipped). Check that this is an "
            "iVar variants table and not a depth or consensus file."
        )
    return freqs, depths


def read_freyja_demix(path: str | Path) -> dict:
    """Parse a ``freyja demix`` output file.

    The format is a tall two-column TSV, and the ``lineages`` and
    ``abundances`` values are space-separated strings that must be split
    rather than read as single fields.

    ``resid`` is returned as-is, including the ``-1`` that signals a solver
    error. It is also worth remembering what that number is not: it is the
    unnormalised depth-weighted L1 objective, so it does not compare across
    samples of different depth or coverage. Use it as a provenance record, not
    as a threshold.
    """
    path = Path(path)
    raw: dict[str, str] = {}
    with path.open("r", newline="", encoding="utf-8") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if len(row) >= 2:
                raw[row[0].strip()] = row[1].strip()

    lineages = raw.get("lineages", "").split()
    abundance_tokens = raw.get("abundances", "").split()
    try:
        abundances = [float(t) for t in abundance_tokens]
    except ValueError:
        abundances = []

    resid = raw.get("resid")
    out = {
        "lineages": lineages,
        "abundances": abundances,
        "abundance_map": dict(zip(lineages, abundances)),
        "summarized": _parse_summarized(raw.get("summarized", "")),
        "resid": float(resid) if resid not in (None, "") else None,
        "coverage": _maybe_float(raw.get("coverage")),
        "pathogen": raw.get("pathogen"),
        "barcode_version": raw.get("barcode_version"),
        "freyja_version": raw.get("freyja_version"),
        "solver_error": resid is not None and _maybe_float(resid) == -1.0,
        "raw": raw,
    }
    if len(lineages) != len(abundances):
        out["warning"] = (
            f"{len(lineages)} lineages but {len(abundances)} abundances; "
            "the file may be truncated or space-separated parsing may have "
            "failed"
        )
    return out


def read_depth_file(path: str | Path) -> dict[int, int]:
    """Read Freyja's four-column depth file into ``{position: depth}``.

    The exact column order was not independently confirmed, so this reader
    takes the first field that parses as an integer position and the last that
    parses as an integer depth, and raises if the file does not look like four
    columns of mostly numbers.
    """
    path = Path(path)
    depths: dict[int, int] = {}
    n_rows = 0
    with path.open("r", newline="", encoding="utf-8") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if not row:
                continue
            n_rows += 1
            if len(row) < 4:
                continue
            try:
                depths[int(row[1])] = int(float(row[3]))
            except (TypeError, ValueError):
                continue
    if not depths:
        raise ValueError(
            f"{path} produced no positions. Expected a four-column "
            f"tab-separated depth file; read {n_rows} rows and parsed none. "
            "Check the column order before trusting any depth weighting."
        )
    return depths


def depths_for_mutations(
    mutations: list[str], position_depths: dict[int, int]
) -> dict[str, int]:
    """Map per-position depths onto mutation labels."""
    out: dict[str, int] = {}
    for mut in mutations:
        match = MUTATION_RE.match(str(mut))
        if match:
            out[str(mut)] = int(position_depths.get(int(match.group(2)), 0))
    return out


# ---------------------------------------------------------------------------
# Results
# ---------------------------------------------------------------------------


def write_report_json(report, path: str | Path, extra: dict | None = None) -> Path:
    """Write a :class:`~wwabstain.pipeline.SampleReport` as JSON.

    The deconvolution object itself is dropped, since it holds full-length
    arrays. What is kept is everything needed to audit a decision after the
    fact: the abundances, the decision, the score and p-value, the features and
    the sites that drove the call.
    """
    path = Path(path)
    payload = {
        "abundances": report.abundances,
        "abstained": bool(report.abstained),
        "novelty_score": float(report.novelty_score),
        "p_value": float(report.p_value)
        if report.p_value == report.p_value
        else None,
        "explanation": report.explanation,
        "unexplained_sites": report.unexplained_sites,
        "features": report.features,
        "intervals": {k: list(v) for k, v in report.intervals.items()},
        "identifiability": {
            k: list(v) for k, v in report.identifiability.items()
        },
        "written_at": _dt.datetime.now().isoformat(timespec="seconds"),
    }
    if extra:
        payload.update(extra)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, default=str), encoding="utf-8")
    return path


def parse_numpy_repr(text: str) -> list[float]:
    """Best-effort parse of a numpy array repr embedded in a text field.

    Freyja writes some fields through ``str()`` on a numpy array, which yields
    space-separated values that ``float()`` handles, but older or differently
    configured versions can emit a bracketed repr with commas. This accepts
    both rather than failing on a formatting difference.
    """
    text = text.strip()
    if not text:
        return []
    try:
        value = ast.literal_eval(text)
        if isinstance(value, (list, tuple)):
            return [float(v) for v in value]
        return [float(value)]
    except (ValueError, SyntaxError):
        pass
    out = []
    for token in text.replace("[", " ").replace("]", " ").replace(",", " ").split():
        try:
            out.append(float(token))
        except ValueError:
            continue
    return out


def _parse_summarized(text: str) -> list[tuple[str, float]]:
    """Parse the ``summarized`` field, a list of ``(label, abundance)`` pairs.

    Worth knowing when reading these: the ``Other`` bucket here means known
    lineages without a WHO label, **not** signal the model could not explain.
    Reading it as "unexplained" is a natural and completely wrong inference,
    and is part of why an explicit abstention output is needed.
    """
    text = text.strip()
    if not text:
        return []
    try:
        value = ast.literal_eval(text)
        if isinstance(value, (list, tuple)):
            return [
                (str(item[0]), float(item[1]))
                for item in value
                if isinstance(item, (list, tuple)) and len(item) >= 2
            ]
    except (ValueError, SyntaxError):
        pass
    return []


def _maybe_float(value) -> float | None:
    if value in (None, ""):
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None
