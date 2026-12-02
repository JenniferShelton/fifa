# ruff: noqa: UP006, UP045
from __future__ import annotations

import csv
import importlib.util
from math import sqrt
from pathlib import Path
from typing import Dict, List, Optional

import pysam  # type: ignore[import]
import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "src" / "ffpe_status.py"
SPEC = importlib.util.spec_from_file_location("ffpe_status", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
ffpe_status = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(ffpe_status)

VCF_HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr1,length=1000>\n"
    '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele fraction">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
)


def make_vcf(path: Path, rows: List[str], label: Optional[str] = None) -> Path:
    header = VCF_HEADER
    if label:
        header += f'##INFO=<ID={label},Number=1,Type=Integer,Description="FIFA">\n'
    header += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\tTUMOR\n"
    path.write_text(header + "\n".join(rows) + "\n", encoding="ascii")
    return path


def positions(path: Path) -> List[int]:
    with pysam.VariantFile(str(path)) as vcf:
        return [record.pos for record in vcf]


def read_report(path: Path) -> List[Dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def test_split_uses_tumor_vaf_and_traverses_unindexed_bgzip(tmp_path: Path) -> None:
    input_vcf = make_vcf(
        tmp_path / "input.vcf",
        [
            "chr1\t10\t.\tC\tT\t.\tPASS\t.\tAF:DP\t0.9:20\t0:10",
            "chr1\t11\t.\tC\tG\t.\tPASS\t.\tAF:DP\t0.9:20\t0.399:10",
            "chr1\t12\t.\tC\tT\t.\tPASS\t.\tAF:DP\t0:20\t0.40:10",
            "chr1\t13\t.\tC\tT\t.\tPASS\t.\tAF:DP\t0:20\t0.9:10",
            "chr1\t14\t.\tC\tT\t.\tPASS\t.\tAF:DP\t0:20\t.:10",
            "chr1\t15\t.\tC\tT\t.\tPASS\t.\tAF:DP\t0:20\t0.9:.",
            "chr1\t16\t.\tC\tT\t.\tPASS\t.\tAF:DP\t0:20\t0.9:0",
            "chr1\t17\t.\tC\tT\t.\tPASS\t.\tDP\t20\t10",
            "chr1\t18\t.\tAC\tA\t.\tPASS\t.\tAF:DP\t0.9:20\t0.2:10",
        ],
    )
    compressed = tmp_path / "input.vcf.gz"
    pysam.tabix_compress(str(input_vcf), str(compressed))
    low, high = tmp_path / "low.vcf", tmp_path / "high.vcf"

    assert ffpe_status.split_vcf(compressed, "TUMOR", "pre_fifa", low, high) == (2, 2)
    assert positions(low) == [10, 11, 18]
    assert positions(high) == [12, 13]
    with pysam.VariantFile(str(low)) as vcf:
        assert list(vcf.header.samples) == ["NORMAL", "TUMOR"]


@pytest.mark.parametrize("label", ["FIFA_LABEL", "FIFA_Label"])
def test_split_fifa_labels(tmp_path: Path, label: str) -> None:
    vcf = make_vcf(
        tmp_path / "input.vcf",
        [
            f"chr1\t10\t.\tC\tT\t.\tPASS\t{label}=0\tDP\t20\t10",
            f"chr1\t11\t.\tC\tT\t.\tPASS\t{label}=1\tDP\t20\t10",
            f"chr1\t12\t.\tC\tT\t.\tPASS\t{label}=.\tDP\t20\t10",
            "chr1\t13\t.\tC\tT\t.\tPASS\t.\tDP\t20\t10",
        ],
        label=label,
    )
    artifact, real = tmp_path / "artifact.vcf", tmp_path / "real.vcf"

    assert ffpe_status.split_vcf(vcf, "TUMOR", "post_fifa", artifact, real) == (1, 1)
    assert positions(artifact) == [10]
    assert positions(real) == [11]


def test_split_rejects_missing_tumor_and_multiallelic_calls(tmp_path: Path) -> None:
    vcf = make_vcf(
        tmp_path / "input.vcf",
        ["chr1\t10\t.\tC\tT,G\t.\tPASS\t.\tAF:DP\t0,0:20\t0.2,0.5:10"],
    )
    low, high = tmp_path / "low.vcf", tmp_path / "high.vcf"

    with pytest.raises(ValueError, match="Tumor sample 'MISSING' is absent"):
        ffpe_status.split_vcf(vcf, "MISSING", "pre_fifa", low, high)
    with pytest.raises(ValueError, match="Expected one ALT allele at chr1:10"):
        ffpe_status.split_vcf(vcf, "TUMOR", "pre_fifa", low, high)


def test_split_rejects_invalid_fifa_labels(tmp_path: Path) -> None:
    vcf = make_vcf(
        tmp_path / "input.vcf",
        ["chr1\t10\t.\tC\tT\t.\tPASS\tFIFA_LABEL=2\tDP\t20\t10"],
        label="FIFA_LABEL",
    )
    artifact, real = tmp_path / "artifact.vcf", tmp_path / "real.vcf"

    with pytest.raises(
        ValueError, match="Invalid or conflicting FIFA label at chr1:10"
    ):
        ffpe_status.split_vcf(vcf, "TUMOR", "post_fifa", artifact, real)


@pytest.mark.parametrize(
    (
        "comparison",
        "expected_type",
        "expected_similarity",
        "expected_fraction",
        "expected_status",
    ),
    [
        (
            "pre_fifa",
            "pre_fifa_high_vs_low_vaf",
            36 / (sqrt(50) * 13),
            "0.3",
            "non_ffpe_like",
        ),
        (
            "post_fifa",
            "post_fifa_real_vs_artifact",
            324 / sqrt(214 * 690),
            "",
            "profiles_similar",
        ),
    ],
)
def test_report_calculates_group_fractions_and_comparison_cosine(
    tmp_path: Path,
    comparison: str,
    expected_type: str,
    expected_similarity: float,
    expected_fraction: str,
    expected_status: str,
) -> None:
    first, second = tmp_path / "first.txt", tmp_path / "second.txt"
    first.write_text(
        "Sample\tSBS1\tSBS2\tSBS13\tSBS37\tSBS46\nfirst\t3\t8\t10\t4\t5\n",
        encoding="ascii",
    )
    second.write_text(
        '"SBS13"\t"SBS39"\t"SBS1"\t"SBS2"\n"second"\t20\t5\t12\t11\n',
        encoding="ascii",
    )
    output = tmp_path / "report.csv"

    ffpe_status.write_report(output, "tumor,one", comparison, 0.5, first, second)
    row = read_report(output)[0]
    assert row["sample_id"] == "tumor,one"
    assert row["comparison_type"] == expected_type
    assert float(row["cosine_similarity"]) == pytest.approx(expected_similarity)
    assert float(row["first_artifact_signature_fraction"]) == pytest.approx(9 / 30)
    assert float(row["second_artifact_signature_fraction"]) == pytest.approx(5 / 48)
    assert row["SBS37_SBS39_cosine_similarity"] == "0.0"
    assert row["ffpe_artifact_signature_fraction"] == expected_fraction
    assert row["status"] == expected_status
    expected_weights = {
        "SBS37_fraction": (0, 4),
        "SBS39_fraction": (5, 0),
        "SBS46_fraction": (0, 5),
        "artifact_signature_fraction": (5, 9),
        "SBS2_fraction": (11, 8),
        "SBS13_fraction": (20, 10),
        "apobec_signature_fraction": (31, 18),
    }
    for column, (left, right) in expected_weights.items():
        assert float(row[f"left_{column}"]) == pytest.approx(left / 48)
        assert float(row[f"right_{column}"]) == pytest.approx(right / 30)


@pytest.mark.parametrize(
    "background, expected_status",
    [(69, "ffpe_like"), (70, "non_ffpe_like"), (71, "non_ffpe_like")],
)
def test_pre_fifa_status_uses_summed_low_vaf_artifact_fraction(
    tmp_path: Path, background: int, expected_status: str
) -> None:
    low, high = tmp_path / "low.txt", tmp_path / "high.txt"
    low.write_text(
        f"Sample\tSBS1\tSBS37\tSBS39\tSBS46\nlow\t{background}\t5\t11\t14\n",
        encoding="ascii",
    )
    high.write_text("Sample\tSBS46\nhigh\t1\n", encoding="ascii")
    output = tmp_path / "report.csv"

    ffpe_status.write_report(output, "A", "pre_fifa", 0.0, low, high)
    row = read_report(output)[0]
    assert 0 < float(row["cosine_similarity"]) < 0.8
    assert float(row["ffpe_artifact_signature_fraction"]) == pytest.approx(
        30 / (background + 30)
    )
    assert row["second_artifact_signature_fraction"] == "1.0"
    assert row["status"] == expected_status


@pytest.mark.parametrize(
    "shared, other, expected_similarity, expected_status",
    [
        (3, 4, 0.6, "ffpe_like"),
        (4, 3, 0.8, "non_ffpe_like"),
        (1, 0, 1.0, "non_ffpe_like"),
    ],
)
def test_pre_fifa_status_requires_cosine_strictly_below_cutoff(
    tmp_path: Path,
    shared: int,
    other: int,
    expected_similarity: float,
    expected_status: str,
) -> None:
    low, high = tmp_path / "low.txt", tmp_path / "high.txt"
    low.write_text("Sample\tSBS37\nlow\t1\n", encoding="ascii")
    high.write_text(
        f"Sample\tSBS37\tSBS39\nhigh\t{shared}\t{other}\n", encoding="ascii"
    )
    output = tmp_path / "report.csv"

    ffpe_status.write_report(output, "A", "pre_fifa", 1.0, low, high)
    row = read_report(output)[0]
    assert float(row["cosine_similarity"]) == pytest.approx(expected_similarity)
    assert row["status"] == expected_status


def test_pre_fifa_cosine_undefined_when_only_excluded_signatures_have_weight(
    tmp_path: Path,
) -> None:
    first, second = tmp_path / "first.txt", tmp_path / "second.txt"
    first.write_text("Sample\tSBS2\tSBS13\nfirst\t3\t4\n", encoding="ascii")
    second.write_text("Sample\tSBS46\nsecond\t1\n", encoding="ascii")
    output = tmp_path / "report.csv"

    ffpe_status.write_report(output, "A", "pre_fifa", 0.5, first, second)
    row = read_report(output)[0]
    assert row["cosine_similarity"] == ""
    assert row["status"] == "non_ffpe_like"
    assert row["first_artifact_signature_fraction"] == "0.0"
    assert row["second_artifact_signature_fraction"] == "1.0"


def test_reports_handle_zero_profiles_threshold_boundary_and_merge(
    tmp_path: Path,
) -> None:
    profile, zero = tmp_path / "profile.txt", tmp_path / "zero.txt"
    profile.write_text("Sample\tSBS1\tSBS3\nprofile\t1\t1\n", encoding="ascii")
    zero.write_text("Sample\tSBS2\tSBS13\nzero\t0\t0\n", encoding="ascii")
    first, second, third = [tmp_path / f"{i}.csv" for i in range(3)]

    ffpe_status.write_report(first, "A", "pre_fifa", 1.0, profile, profile)
    ffpe_status.write_report(second, "B", "post_fifa", 0.5, profile, zero)
    ffpe_status.write_report(third, "C", "post_fifa", 0.5, None, profile)
    result = tmp_path / "cohort.csv"
    ffpe_status.merge_reports(result, [first, second, third])

    rows = read_report(result)
    assert tuple(rows[0]) == ffpe_status.REPORT_COLUMNS
    assert [row["sample_id"] for row in rows] == ["A", "B", "C"]
    assert [row["status"] for row in rows] == [
        "non_ffpe_like",
        "undetermined",
        "undetermined",
    ]
    assert [row["cosine_similarity"] for row in rows] == ["1.0", "", ""]
    assert [row["first_artifact_signature_fraction"] for row in rows] == [
        "0.0",
        "0.0",
        "",
    ]
    assert [row["second_artifact_signature_fraction"] for row in rows] == [
        "0.0",
        "",
        "0.0",
    ]
    assert [row["ffpe_artifact_signature_fraction"] for row in rows] == ["0.0", "", ""]
    assert all(row["SBS37_SBS39_cosine_similarity"] == "" for row in rows)
    assert [row["comparison_type"] for row in rows] == [
        "pre_fifa_high_vs_low_vaf",
        "post_fifa_real_vs_artifact",
        "post_fifa_real_vs_artifact",
    ]
    for row, left, right in zip(rows, ("0.0", "", "0.0"), ("0.0", "0.0", "")):
        for column in ffpe_status.SIGNATURE_FRACTION_COLUMNS:
            assert row[f"left_{column}"] == left
            assert row[f"right_{column}"] == right


@pytest.mark.parametrize("similarity_threshold", [-0.01, 1.01, float("nan")])
def test_rejects_out_of_range_threshold(
    tmp_path: Path, similarity_threshold: float
) -> None:
    with pytest.raises(ValueError, match="threshold must be between 0 and 1"):
        ffpe_status.write_report(
            tmp_path / "out.csv", "A", "pre_fifa", similarity_threshold, None, None
        )


@pytest.mark.parametrize(
    "cutoff, status", [(0.1, "profiles_distinct"), (0.0, "profiles_similar")]
)
def test_post_fifa_status_uses_full_profile_cosine(
    tmp_path: Path, cutoff: float, status: str
) -> None:
    artifact, real = tmp_path / "artifact.txt", tmp_path / "real.txt"
    artifact.write_text("Sample\tSBS2\nartifact\t1\n", encoding="ascii")
    real.write_text("Sample\tSBS13\nreal\t1\n", encoding="ascii")
    output = tmp_path / "post.csv"

    ffpe_status.write_report(output, "A", "post_fifa", cutoff, artifact, real)
    row = read_report(output)[0]
    assert row["cosine_similarity"] == "0.0"
    assert row["SBS37_SBS39_cosine_similarity"] == ""
    assert row["status"] == status
