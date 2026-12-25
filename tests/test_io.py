"""Tests for the real-format loaders.

These tests deliberately construct files by hand rather than shipping
fixtures copied from a real run. The point is to pin the *contract* each
loader claims to implement, so that if a real file later disagrees, the
disagreement is visible as a failing assumption rather than absorbed
silently. Two of these tests assert that a loader *refuses* a file — those
matter most, because the failure mode this module exists to prevent is a
plausible-looking frequency table built from the wrong column.
"""

from __future__ import annotations

import datetime as dt

import numpy as np
import pytest

from wwabstain import (
    read_barcode,
    read_barcode_csv,
    read_depth_file,
    read_freyja_demix,
    read_ivar_variants,
    synthetic_barcode,
    validate_mutation_labels,
)
from wwabstain.io import depths_for_mutations, parse_numpy_repr


def _write(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


# ---------------------------------------------------------------------------
# Barcodes
# ---------------------------------------------------------------------------


def test_barcode_csv_round_trips_in_freyja_orientation(tmp_path):
    """Freyja writes lineages as *rows*; this package holds them as columns.

    A transposed barcode still produces a solvable linear program and a
    perfectly plausible abundance vector, so an orientation bug cannot be
    caught downstream. It has to be caught here.
    """
    bc = synthetic_barcode(n_lineages=8, n_mutations=40, rng=0)

    header = "," + ",".join(bc.mutations)
    rows = [header]
    for j, lineage in enumerate(bc.lineages):
        rows.append(
            lineage + "," + ",".join(str(int(v)) for v in bc.matrix[:, j])
        )
    path = _write(tmp_path, "usher_barcodes.csv", "\n".join(rows) + "\n")

    loaded = read_barcode_csv(path, as_of="2024-03-01")

    assert loaded.lineages == list(bc.lineages)
    assert loaded.mutations == list(bc.mutations)
    assert loaded.matrix.shape == bc.matrix.shape
    np.testing.assert_allclose(loaded.matrix, bc.matrix)
    assert loaded.as_of == dt.date(2024, 3, 1)


def test_read_barcode_dispatches_on_extension(tmp_path):
    bc = synthetic_barcode(n_lineages=4, n_mutations=12, rng=1)
    rows = ["," + ",".join(bc.mutations)]
    for j, lineage in enumerate(bc.lineages):
        rows.append(lineage + "," + ",".join(str(int(v)) for v in bc.matrix[:, j]))
    path = _write(tmp_path, "b.csv", "\n".join(rows) + "\n")

    assert read_barcode(path).matrix.shape == bc.matrix.shape

    with pytest.raises(ValueError, match="unrecognised barcode extension"):
        read_barcode(_write(tmp_path, "b.pb", "not a barcode"))


def test_non_binary_barcode_is_refused(tmp_path):
    """Freyja's own builder asserts binary. A non-binary file means the
    barcode came from somewhere else and will not reproduce stock Freyja."""
    path = _write(
        tmp_path,
        "bad.csv",
        "\n".join(["," + ",".join(["C100T", "A200G"]), "BA.1,1,0.5"]) + "\n",
    )
    with pytest.raises(ValueError, match="not binary"):
        read_barcode_csv(path)

    loose = read_barcode_csv(path, assert_binary=False)
    assert loose.matrix.shape == (2, 1)


def test_mutation_label_validation_flags_indels():
    report = validate_mutation_labels(
        ["C100T", "A200G", "DEL210/230", "G300A", "ins400AA"]
    )
    assert report["n_total"] == 5
    assert report["n_parsed"] == 3
    assert report["n_unparsed"] == 2
    assert "DEL210/230" in report["examples_unparsed"]


# ---------------------------------------------------------------------------
# iVar variants
# ---------------------------------------------------------------------------


_IVAR_HEADER = (
    "REGION\tPOS\tREF\tALT\tREF_DP\tREF_RV\tREF_QUAL\tALT_DP\tALT_RV\t"
    "ALT_QUAL\tALT_FREQ\tTOTAL_DP\tPVAL\tPASS\tGFF_FEATURE\tREF_CODON\t"
    "REF_AA\tALT_CODON\tALT_AA"
)


def _ivar_row(pos, ref, alt, freq, depth):
    return (
        f"NC_045512.2\t{pos}\t{ref}\t{alt}\t10\t5\t38\t90\t45\t38\t"
        f"{freq}\t{depth}\t0.0\tTRUE\tgene\tAAA\tK\tAAT\tN"
    )


def test_ivar_variants_keys_match_barcode_notation(tmp_path):
    path = _write(
        tmp_path,
        "variants.tsv",
        "\n".join(
            [
                _IVAR_HEADER,
                _ivar_row(241, "C", "T", 0.95, 1200),
                _ivar_row(3037, "C", "T", 0.88, 940),
                _ivar_row(23403, "A", "G", 0.42, 15),
            ]
        )
        + "\n",
    )
    freqs, depths = read_ivar_variants(path)

    assert freqs == {"C241T": 0.95, "C3037T": 0.88, "A23403G": 0.42}
    assert depths["C241T"] == 1200
    assert depths["A23403G"] == 15

    shallow, _ = read_ivar_variants(path, min_depth=100)
    assert "A23403G" not in shallow
    assert "C241T" in shallow


def test_ivar_indels_are_skipped_not_silently_matched(tmp_path):
    """The barcode holds substitutions only. An indel row must not become a
    key that no lineage can explain, or every sample with a real indel would
    look novel."""
    path = _write(
        tmp_path,
        "variants.tsv",
        "\n".join(
            [
                _IVAR_HEADER,
                _ivar_row(241, "C", "T", 0.95, 1200),
                _ivar_row(11288, "T", "-TCTGGTTTT", 0.80, 500),
                _ivar_row(22205, "G", "+GAGCCAGAA", 0.70, 400),
            ]
        )
        + "\n",
    )
    freqs, _ = read_ivar_variants(path)
    assert set(freqs) == {"C241T"}


def test_ivar_loader_refuses_a_file_with_unknown_columns(tmp_path):
    """The whole point of this loader is to fail loudly rather than pick the
    wrong column, so the error must name what it looked for and what it saw."""
    path = _write(
        tmp_path, "depth.tsv", "chrom\tposition\tdepth\nNC_045512.2\t241\t1200\n"
    )
    with pytest.raises(ValueError) as excinfo:
        read_ivar_variants(path)
    message = str(excinfo.value)
    # Every missing column is named in one go, not just the first one.
    for expected in ("reference base", "alternate base", "alt frequency"):
        assert expected in message, f"{expected!r} not reported: {message}"
    # "position" and "depth" happen to match candidate names, so exactly
    # three are missing. Pinning the count keeps the candidate lists honest.
    assert "3 required column(s)" in message
    assert "'chrom', 'position', 'depth'" in message  # real header reported back


def test_ivar_loader_reports_when_only_indels_survive(tmp_path):
    path = _write(
        tmp_path,
        "variants.tsv",
        "\n".join([_IVAR_HEADER, _ivar_row(11288, "T", "-TCTGG", 0.8, 500)]) + "\n",
    )
    with pytest.raises(ValueError, match="no usable substitution rows"):
        read_ivar_variants(path)


# ---------------------------------------------------------------------------
# demix output and depths
# ---------------------------------------------------------------------------


def test_demix_lineages_are_space_separated_not_single_fields(tmp_path):
    path = _write(
        tmp_path,
        "demix.tsv",
        "\n".join(
            [
                "\tsample",
                "summarized\t[('Omicron', 0.91), ('Other', 0.09)]",
                "lineages\tBA.1 BA.1.1 BA.2",
                "abundances\t0.55000000 0.30000000 0.15000000",
                "resid\t3.14",
                "coverage\t97.5",
                "pathogen\tSARS-CoV-2",
                "barcode_version\tUShER-2024-03-01",
                "freyja_version\t2.0.8",
            ]
        )
        + "\n",
    )
    out = read_freyja_demix(path)

    assert out["lineages"] == ["BA.1", "BA.1.1", "BA.2"]
    assert out["abundance_map"]["BA.1"] == pytest.approx(0.55)
    assert sum(out["abundances"]) == pytest.approx(1.0)
    assert out["coverage"] == pytest.approx(97.5)
    assert out["freyja_version"] == "2.0.8"
    assert out["solver_error"] is False
    assert "warning" not in out
    assert dict(out["summarized"])["Other"] == pytest.approx(0.09)


def test_demix_resid_minus_one_is_reported_as_a_solver_error(tmp_path):
    path = _write(
        tmp_path,
        "demix.tsv",
        "\tsample\nlineages\t\nabundances\t\nresid\t-1\ncoverage\t0.0\n",
    )
    out = read_freyja_demix(path)
    assert out["solver_error"] is True
    assert out["abundances"] == []


def test_demix_flags_a_lineage_abundance_length_mismatch(tmp_path):
    path = _write(
        tmp_path,
        "demix.tsv",
        "\tsample\nlineages\tBA.1 BA.2 BA.4\nabundances\t0.6 0.4\nresid\t1.0\n",
    )
    out = read_freyja_demix(path)
    assert "warning" in out
    assert "3 lineages but 2 abundances" in out["warning"]


def test_depth_file_maps_positions_onto_mutations(tmp_path):
    path = _write(
        tmp_path,
        "depths.tsv",
        "NC_045512.2\t241\tC\t1200\nNC_045512.2\t3037\tC\t940\n"
        "NC_045512.2\t23403\tA\t15\n",
    )
    by_position = read_depth_file(path)
    assert by_position == {241: 1200, 3037: 940, 23403: 15}

    mapped = depths_for_mutations(["C241T", "A23403G", "G99999T"], by_position)
    assert mapped["C241T"] == 1200
    assert mapped["G99999T"] == 0  # absent position means zero coverage


def test_depth_file_refuses_a_file_it_cannot_parse(tmp_path):
    path = _write(tmp_path, "notdepth.tsv", "header only\nand prose\n")
    with pytest.raises(ValueError, match="produced no positions"):
        read_depth_file(path)


def test_parse_numpy_repr_accepts_both_formats():
    assert parse_numpy_repr("0.5 0.3 0.2") == pytest.approx([0.5, 0.3, 0.2])
    assert parse_numpy_repr("[0.5, 0.3, 0.2]") == pytest.approx([0.5, 0.3, 0.2])
    assert parse_numpy_repr("[0.5 0.3 0.2]") == pytest.approx([0.5, 0.3, 0.2])
    assert parse_numpy_repr("") == []
