"""Tests for the MFASS loader and rule tests.

The MFASS variant table is gitignored, so CI cannot run the analysis end to
end. What is guarded here is everything that does not need the download: the
coordinate convention that the whole analysis rests on, the single-base QC
filter, the tie-averaged ranking that a first version of this analysis got
wrong, and the committed results table.

The coordinate test is the important one. MFASS stores construct sequences in
transcript orientation but gives ``intron1_len``/``intron2_len`` in genomic
left-to-right order, so on the minus strand the upstream intron length is
``intron2_len``. Getting that backwards silently relabels every minus-strand
variant's position within its exon, which would quietly destroy the positional
tests and leave the composition tests looking fine.
"""

from __future__ import annotations

import csv
import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "data" / "mfass" / "mfass_rule_tests.tsv"


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


mfass = _load("analyse_mfass")


HEADER = (
    "id\tensembl_id\tsub_id\tchr\tstart\tend\tstrand\tintron1_len\texon_len\t"
    "intron2_len\tref_allele\talt_allele\trel_position\tcategory\tsequence\t"
    "nat_seq\tv2_index\tnat_v2_index\tv2_dpsi\tstrong_lof"
)


def _row(**overrides: str) -> str:
    # A 24 nt construct: 6 nt upstream intron, 12 nt exon, 6 nt downstream.
    fields = {
        "id": "E1_001",
        "ensembl_id": "E1",
        "sub_id": "001",
        "chr": "chr1",
        "start": "100",
        "end": "124",
        "strand": "+",
        "intron1_len": "6",
        "exon_len": "12",
        "intron2_len": "6",
        "ref_allele": "A",
        "alt_allele": "C",
        "rel_position": "10",
        "category": "mutant",
        "sequence": "TTTTAG" + "GGGCGGGGGGGG" + "GTAAGT",
        "nat_seq": "TTTTAG" + "GGGAGGGGGGGG" + "GTAAGT",
        "v2_index": "0.5",
        "nat_v2_index": "0.6",
        "v2_dpsi": "-0.1",
        "strong_lof": "FALSE",
    }
    fields.update(overrides)
    return "\t".join(
        fields[name] for name in HEADER.split("\t")
    )


def _write(tmp_path: Path, *rows: str) -> Path:
    path = tmp_path / "mfass.tsv"
    path.write_text("\n".join([HEADER, *rows]) + "\n")
    return path


class TestCoordinates:
    def test_plus_strand_uses_intron1_as_upstream(self, tmp_path):
        variants, _ = mfass.load_variants(_write(tmp_path, _row()))
        assert len(variants) == 1
        variant = variants[0]
        assert variant["exon_start"] == 6
        assert variant["exon_end"] == 18
        assert variant["exonic"] is True
        assert variant["offset"] == 3  # index 9, exon starts at 6

    def test_minus_strand_uses_intron2_as_upstream(self, tmp_path):
        # Same construct, minus strand, with the intron lengths asymmetric so
        # the two conventions cannot coincide.
        row = _row(
            strand="-",
            intron1_len="9",
            intron2_len="3",
            sequence="TTTAG" + "GGGCGGGGGGGG" + "GTAAGTT",
            nat_seq="TTTAG" + "GGGAGGGGGGGG" + "GTAAGTT",
        )
        variants, _ = mfass.load_variants(_write(tmp_path, row))
        variant = variants[0]
        assert variant["exon_start"] == 3, "minus strand must use intron2_len"
        assert variant["offset"] == 5  # index 8, exon starts at 3

    def test_intronic_variant_is_flagged(self, tmp_path):
        row = _row(
            sequence="TTTTAC" + "GGGAGGGGGGGG" + "GTAAGT",
            nat_seq="TTTTAG" + "GGGAGGGGGGGG" + "GTAAGT",
        )
        variants, _ = mfass.load_variants(_write(tmp_path, row))
        assert variants[0]["exonic"] is False


class TestFilter:
    def test_multi_base_difference_is_dropped(self, tmp_path):
        row = _row(sequence="TTTTAG" + "CCCCGGGGGGGG" + "GTAAGT")
        variants, counts = mfass.load_variants(_write(tmp_path, row))
        assert variants == []
        assert counts["not a single base from its own control"] == 1

    def test_identical_construct_is_dropped(self, tmp_path):
        row = _row(sequence="TTTTAG" + "GGGAGGGGGGGG" + "GTAAGT")
        variants, _ = mfass.load_variants(_write(tmp_path, row))
        assert variants == []

    def test_missing_dpsi_is_dropped(self, tmp_path):
        variants, counts = mfass.load_variants(_write(tmp_path, _row(v2_dpsi="NA")))
        assert variants == []
        assert counts["no delta inclusion index"] == 1

    def test_natural_controls_are_not_variants(self, tmp_path):
        variants, counts = mfass.load_variants(
            _write(tmp_path, _row(category="natural"))
        )
        assert variants == []
        assert counts["not a mutant (natural)"] == 1

    def test_purine_change_is_signed(self, tmp_path):
        # nat A (purine) -> alt C (pyrimidine): -1.
        variants, _ = mfass.load_variants(_write(tmp_path, _row()))
        assert variants[0]["d_purine"] == -1


class TestRanking:
    def test_ties_are_averaged(self):
        # The bug this guards: breaking ties by index turns an all-equal column
        # into the identity permutation, which then correlates perfectly with
        # anything ordered the same way.
        assert mfass.ranks([0.0, 0.0, 0.0, 0.0]) == [1.5, 1.5, 1.5, 1.5]
        assert mfass.ranks([3.0, 1.0, 1.0, 9.0]) == [2.0, 0.5, 0.5, 3.0]

    def test_a_constant_column_correlates_with_nothing(self):
        constant = mfass.ranks([0.0] * 10)
        position = list(range(10))
        value = mfass.spearman(constant, [float(p) for p in position])
        assert value != value or abs(value) < 1e-9  # nan or zero, never +0.9

    def test_spearman_is_monotone_invariant(self):
        a = [1.0, 2.0, 3.0, 4.0]
        assert mfass.spearman(a, [10.0, 20.0, 30.0, 40.0]) == pytest.approx(1.0)
        assert mfass.spearman(a, [40.0, 30.0, 20.0, 10.0]) == pytest.approx(-1.0)

    def test_partial_shrinks_a_correlation_a_third_variable_drives(self):
        driver = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
        a = [1.0, 2.0, 3.0, 4.0, 6.0, 5.0]
        b = [2.0, 1.0, 3.0, 4.0, 5.0, 6.0]
        raw = mfass.spearman(a, b)
        conditioned = mfass.partial(a, b, driver)
        assert raw > 0.7
        assert conditioned < raw

    def test_partial_is_nan_when_the_control_is_perfectly_collinear(self):
        # 0/0, and it must surface rather than quietly return zero.
        shared = [1.0, 2.0, 3.0, 4.0, 5.0]
        value = mfass.partial(list(shared), list(shared), shared)
        assert value != value


class TestCommittedResults:
    """The headline numbers are committed, so they cannot drift unnoticed."""

    def test_results_table_is_present_and_well_formed(self):
        rows = list(csv.DictReader(RESULTS.open(), delimiter="\t"))
        assert len(rows) >= 25
        assert {r["test"].split()[0] for r in rows} >= {"T1", "T2", "T3", "T4", "T5"}
        for row in rows:
            float(row["value"])
            assert int(row["n"]) > 0

    def test_the_ese_term_still_points_the_right_way(self):
        rows = {
            (r["test"], r["statistic"]): float(r["value"])
            for r in csv.DictReader(RESULTS.open(), delimiter="\t")
        }
        assert rows[("T1 ESE direction", "spearman d_esr vs d_psi")] > 0.15
        partial_given_gc = rows[
            ("T1 ESE direction", "partial d_esr vs d_psi given d_gc")
        ]
        assert partial_given_gc > 0.15, "ESE must not collapse into GC"

    def test_the_acceptor_zone_result_is_recorded_as_null(self):
        rows = {
            (r["test"], r["statistic"]): float(r["value"])
            for r in csv.DictReader(RESULTS.open(), delimiter="\t")
        }
        # Recorded, not tuned away: R3 does not transfer at single-base scale.
        value = rows[("T3 acceptor zone", "spearman relative position vs d_psi")]
        assert abs(value) < 0.05

    def test_splice_sites_dominate_the_exon_body(self):
        rows = {
            (r["test"], r["statistic"]): float(r["value"])
            for r in csv.DictReader(RESULTS.open(), delimiter="\t")
        }
        acceptor = rows[("T4 splice-site zones", "SDV rate acceptor -1..-3")]
        body = rows[("T4 splice-site zones", "SDV rate exon body")]
        distal = rows[("T4 splice-site zones", "SDV rate downstream, distal")]
        assert acceptor > 5 * body > distal
