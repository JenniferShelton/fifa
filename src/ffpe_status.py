"""Split VCFs and compare SBS signature exposures for FFPE screening."""

# ruff: noqa: UP006, UP045
from __future__ import annotations

import argparse
import csv
import json
import logging
import math
import re
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

VAF_THRESHOLD = 0.4
FIFA_LABELS = ("FIFA_LABEL", "FIFA_Label")
DNA_BASES = frozenset("ACGT")
ARTIFACT_SIGNATURES = ("SBS37", "SBS39", "SBS46")
APOBEC_SIGNATURES = ("SBS2", "SBS13")
SIGNATURE_FRACTION_COLUMNS = {
    **{f"{name}_fraction": (name,) for name in ARTIFACT_SIGNATURES},
    "artifact_signature_fraction": ARTIFACT_SIGNATURES,
    **{f"{name}_fraction": (name,) for name in APOBEC_SIGNATURES},
    "apobec_signature_fraction": APOBEC_SIGNATURES,
}
FFPE_ARTIFACT_FRACTION_CUTOFF = 0.3
FFPE_COSINE_CUTOFF = 0.8
LOGGER = logging.getLogger(__name__)
REPORT_COLUMNS = (
    "sample_id",
    "cosine_similarity",
    "first_artifact_signature_fraction",
    "second_artifact_signature_fraction",
    "SBS37_SBS39_cosine_similarity",
    "ffpe_artifact_signature_fraction",
    "status",
    "comparison_type",
) + tuple(
    f"{side}_{column}"
    for side in ("left", "right")
    for column in SIGNATURE_FRACTION_COLUMNS
)


def vaf_group(af: object, depth: object) -> Optional[int]:
    if isinstance(af, tuple):
        af = af[0] if len(af) == 1 else None
    if not isinstance(depth, int) or depth <= 0 or not isinstance(af, (float, int)):
        return None
    if not 0 <= af <= 1:
        return None
    # FORMAT/AF is already the fraction of supporting reads over depth.
    return int(af >= VAF_THRESHOLD)


def split_vcf(
    vcf_path: Path,
    tumor_id: str,
    comparison: str,
    first_path: Path,
    second_path: Path,
) -> Tuple[int, int]:
    from pysam import VariantFile  # type: ignore[import]

    sbs_counts = [0, 0]
    skipped = 0
    with VariantFile(str(vcf_path)) as vcf:
        if comparison == "pre_fifa" and tumor_id not in vcf.header.samples:
            raise ValueError(f"Tumor sample {tumor_id!r} is absent from {vcf_path}")
        label_keys = [key for key in FIFA_LABELS if key in vcf.header.info]
        if comparison == "post_fifa" and not label_keys:
            raise ValueError(f"INFO/FIFA_LABEL is absent from {vcf_path}")

        with VariantFile(str(first_path), "w", header=vcf.header) as first, VariantFile(
            str(second_path), "w", header=vcf.header
        ) as second:
            outputs = (first, second)
            for record in vcf:
                if not record.alts:
                    continue
                if len(record.alts) != 1:
                    raise ValueError(
                        f"Expected one ALT allele at {record.contig}:{record.pos} "
                        f"in {vcf_path}"
                    )
                if comparison == "pre_fifa":
                    sample = record.samples[tumor_id]
                    group = vaf_group(sample.get("AF"), sample.get("DP"))
                else:
                    labels = {
                        str(record.info[key])
                        for key in label_keys
                        if record.info.get(key) is not None
                    } - {"."}
                    if not labels:
                        group = None
                    elif len(labels) == 1 and labels <= {"0", "1"}:
                        group = int(labels.pop())
                    else:
                        raise ValueError(
                            f"Invalid or conflicting FIFA label at "
                            f"{record.contig}:{record.pos} in {vcf_path}"
                        )
                if group is None:
                    skipped += 1
                    continue

                outputs[group].write(record)
                if (
                    record.ref in DNA_BASES
                    and record.alts[0] in DNA_BASES
                    and record.ref != record.alts[0]
                ):
                    sbs_counts[group] += 1

    LOGGER.info(
        "%s: SBS counts %s, skipped %d unassigned variants",
        vcf_path,
        sbs_counts,
        skipped,
    )
    return sbs_counts[0], sbs_counts[1]


def read_profile(path: Optional[Path]) -> Dict[str, float]:
    if path is None:
        return {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        rows = [row for row in csv.reader(handle, delimiter="\t") if row]
    if len(rows) < 2:
        return {}
    if len(rows) != 2:
        raise ValueError(f"Expected one sample in signature table {path}")
    header, values = rows
    if len(values) == len(header) + 1:
        # R write.table can omit the header for the sample row names.
        header = ["Sample"] + header
    if len(header) != len(values) or len(header) != len(set(header)):
        raise ValueError(f"Invalid signature table columns in {path}")

    profile = {}
    for name, value in zip(header, values):
        if re.fullmatch(r"SBS\d+[a-z]*", name):
            exposure = float(value)
            if not math.isfinite(exposure) or exposure < 0:
                raise ValueError(f"Invalid exposure for {name} in {path}: {value!r}")
            profile[name] = exposure
    if not profile:
        raise ValueError(f"No SBS signature columns in {path}")
    return profile


def cosine_terms(
    first: Dict[str, float], second: Dict[str, float], signatures: Sequence[str]
) -> Dict[str, float]:
    """Return the contribution of each signature to the cosine on these axes."""
    first_values = [first.get(name, 0.0) for name in signatures]
    second_values = [second.get(name, 0.0) for name in signatures]
    first_norm = math.sqrt(math.fsum(value * value for value in first_values))
    second_norm = math.sqrt(math.fsum(value * value for value in second_values))
    if not first_norm or not second_norm:
        return {}
    return {
        name: (left / first_norm) * (right / second_norm)
        for name, left, right in zip(signatures, first_values, second_values)
    }


def sum_cosine(terms: Dict[str, float]) -> Optional[float]:
    if not terms:
        return None
    similarity = math.fsum(terms.values())
    return 1.0 if math.isclose(similarity, 1.0, rel_tol=1e-15) else similarity


def signature_fractions(profile: Dict[str, float]) -> Dict[str, Optional[float]]:
    """Report signature and group fractions of total fitted SBS exposure."""
    total = math.fsum(profile.values())
    if not total:
        return dict.fromkeys(SIGNATURE_FRACTION_COLUMNS)
    return {
        column: math.fsum(profile.get(name, 0.0) for name in signatures) / total
        for column, signatures in SIGNATURE_FRACTION_COLUMNS.items()
    }


def write_report(
    output: Path,
    tumor_id: str,
    comparison: str,
    threshold: float,
    first_path: Optional[Path],
    second_path: Optional[Path],
) -> None:
    """Report high/low VAF or Real/Artifact from low/high or Artifact/Real inputs."""
    if not 0 <= threshold <= 1:
        raise ValueError("Cosine similarity threshold must be between 0 and 1")

    first = read_profile(first_path)
    second = read_profile(second_path)
    signatures = first.keys() | second.keys()
    pre_fifa = comparison == "pre_fifa"
    if pre_fifa:
        signatures.difference_update(APOBEC_SIGNATURES)
    similarity = sum_cosine(cosine_terms(first, second, sorted(signatures)))
    artifact_similarity = sum_cosine(cosine_terms(first, second, ("SBS37", "SBS39")))
    left_fractions = signature_fractions(second)
    right_fractions = signature_fractions(first)
    first_artifact_fraction = right_fractions["artifact_signature_fraction"]
    second_artifact_fraction = left_fractions["artifact_signature_fraction"]
    ffpe_artifact_fraction = first_artifact_fraction if pre_fifa else None
    comparison_type = (
        "pre_fifa_high_vs_low_vaf" if pre_fifa else "post_fifa_real_vs_artifact"
    )
    if pre_fifa:
        ffpe_like = (
            ffpe_artifact_fraction is not None
            and ffpe_artifact_fraction > FFPE_ARTIFACT_FRACTION_CUTOFF
            and similarity is not None
            and similarity < FFPE_COSINE_CUTOFF
        )
        status = "ffpe_like" if ffpe_like else "non_ffpe_like"
    elif similarity is None:
        status = "undetermined"
    else:
        status = "profiles_distinct" if similarity < threshold else "profiles_similar"

    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=REPORT_COLUMNS)
        writer.writeheader()
        writer.writerow(
            {
                "sample_id": tumor_id,
                "cosine_similarity": similarity,
                "first_artifact_signature_fraction": first_artifact_fraction,
                "second_artifact_signature_fraction": second_artifact_fraction,
                "SBS37_SBS39_cosine_similarity": artifact_similarity,
                "ffpe_artifact_signature_fraction": ffpe_artifact_fraction,
                "status": status,
                "comparison_type": comparison_type,
                **{f"left_{column}": value for column, value in left_fractions.items()},
                **{
                    f"right_{column}": value
                    for column, value in right_fractions.items()
                },
            }
        )


def merge_reports(output: Path, inputs: Sequence[Path]) -> None:
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(REPORT_COLUMNS)
        for path in inputs:
            with path.open(encoding="utf-8", newline="") as source:
                reader = csv.reader(source)
                if tuple(next(reader, ())) != REPORT_COLUMNS:
                    raise ValueError(f"Unexpected report header in {path}")
                writer.writerows(reader)


def fit_musical(matrix: Path, catalog: Path, output: Path) -> None:
    import pandas as pd  # type: ignore[import]
    from musical.refit import refit  # type: ignore[import]

    counts = pd.read_csv(matrix, sep="\t", index_col=0)
    separator = "," if catalog.suffix.lower() == ".csv" else "\t"
    reference = pd.read_csv(catalog, sep=separator, index_col=0)
    if len(counts.columns) != 1:
        raise ValueError(f"Expected one sample in MuSiCal matrix {matrix}")
    if (
        len(counts.index) != 96
        or not counts.index.is_unique
        or not reference.index.is_unique
        or set(counts.index) != set(reference.index)
    ):
        raise ValueError(
            "MuSiCal counts and reference must have matching SBS96 contexts"
        )
    if not counts.to_numpy().any():
        output.write_text("", encoding="utf-8")
        return

    exposures, _ = refit(counts, reference.loc[counts.index])
    exposures.T.to_csv(output, sep="\t", index_label="Sample")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    split = commands.add_parser("split")
    split.add_argument("--vcf", type=Path, required=True)
    split.add_argument("--tumor-id-file", type=Path, required=True)
    split.add_argument("--comparison", choices=("pre_fifa", "post_fifa"), required=True)
    split.add_argument("--first", type=Path, required=True)
    split.add_argument("--second", type=Path, required=True)
    split.add_argument("--counts", type=Path, required=True)

    compare = commands.add_parser("compare")
    compare.add_argument("--tumor-id-file", type=Path, required=True)
    compare.add_argument(
        "--comparison", choices=("pre_fifa", "post_fifa"), required=True
    )
    compare.add_argument(
        "--threshold",
        type=float,
        required=True,
        help="Cosine cutoff for the post-FIFA comparison",
    )
    compare.add_argument("--first", type=Path)
    compare.add_argument("--second", type=Path)
    compare.add_argument("--output", type=Path, required=True)

    merge = commands.add_parser("merge")
    merge.add_argument("--paths-file", type=Path, required=True)
    merge.add_argument("--output", type=Path, required=True)

    musical = commands.add_parser("fit-musical")
    musical.add_argument("--matrix", type=Path, required=True)
    musical.add_argument("--catalog", type=Path, required=True)
    musical.add_argument("--output", type=Path, required=True)

    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    if args.command == "split":
        tumor_id = json.loads(args.tumor_id_file.read_text(encoding="utf-8"))
        counts = split_vcf(args.vcf, tumor_id, args.comparison, args.first, args.second)
        args.counts.write_text(json.dumps(counts), encoding="utf-8")
    elif args.command == "compare":
        tumor_id = json.loads(args.tumor_id_file.read_text(encoding="utf-8"))
        write_report(
            args.output,
            tumor_id,
            args.comparison,
            args.threshold,
            args.first,
            args.second,
        )
    elif args.command == "merge":
        paths: List[str] = json.loads(args.paths_file.read_text(encoding="utf-8"))
        merge_reports(args.output, [Path(path) for path in paths])
    else:
        fit_musical(args.matrix, args.catalog, args.output)


if __name__ == "__main__":
    main()
