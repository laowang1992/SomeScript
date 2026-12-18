#!/usr/bin/env python3
"""Filter tandem repeats matching a motif from Tandem Repeats Finder output."""

import argparse
import csv
import math
from pathlib import Path


OUTPUT_COLUMNS = [
    "chromosome",
    "start",
    "end",
    "copy_number",
    "percent_matches",
    "percent_indels",
    "score",
    "consensus_sequence",
]

REVERSE_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def cyclic_rotations(sequence):
    """Return all distinct cyclic rotations of a sequence."""
    return {
        sequence[offset:] + sequence[:offset]
        for offset in range(len(sequence))
    }


def reverse_complement(sequence):
    """Return the reverse complement of a DNA sequence."""
    return sequence.translate(REVERSE_COMPLEMENT)[::-1]


def matching_consensuses(motif):
    """Return valid rotations of motif and of motif's reverse complement."""
    motif = motif.strip().upper()
    if not motif:
        raise ValueError("motif must not be empty")
    invalid = set(motif) - set("ACGT")
    if invalid:
        raise ValueError(
            "motif contains unsupported characters: {}".format(
                "".join(sorted(invalid))
            )
        )

    accepted = cyclic_rotations(motif)
    accepted.update(cyclic_rotations(reverse_complement(motif)))
    return accepted


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Select tandem repeats from TRF .dat output whose consensus "
            "sequence is a cyclic rotation of the specified motif or its "
            "reverse complement."
        )
    )
    parser.add_argument(
        "-i", "--input", required=True, type=Path, help="Input TRF .dat file."
    )
    parser.add_argument(
        "-o", "--output", required=True, type=Path, help="Output TSV file."
    )
    parser.add_argument(
        "--motif",
        default="TTTAGGG",
        help="Repeat motif (default: TTTAGGG).",
    )
    parser.add_argument(
        "--min-copies",
        type=float,
        default=50.0,
        help="Minimum copy number (default: 50).",
    )
    parser.add_argument(
        "--min-percent-matches",
        type=float,
        default=0.0,
        help="Minimum Percent Matches (default: 0).",
    )
    parser.add_argument(
        "--max-percent-indels",
        type=float,
        default=float("inf"),
        help="Maximum Percent Indels (default: Inf).",
    )
    parser.add_argument(
        "--min-score",
        type=float,
        default=0.0,
        help="Minimum Score (default: 0).",
    )
    args = parser.parse_args()

    try:
        args.matching_consensuses = matching_consensuses(args.motif)
    except ValueError as error:
        parser.error(str(error))

    if not args.input.is_file():
        parser.error("input file does not exist: {}".format(args.input))
    if math.isnan(args.min_copies):
        parser.error("--min-copies must not be NaN")
    if math.isnan(args.min_percent_matches):
        parser.error("--min-percent-matches must not be NaN")
    if math.isnan(args.max_percent_indels):
        parser.error("--max-percent-indels must not be NaN")
    if math.isnan(args.min_score):
        parser.error("--min-score must not be NaN")

    return args


def filter_trf(input_path, output_path, args):
    """Stream a TRF file, writing matching repeat rows to a TSV file."""
    chromosome = None
    matched_rows = 0
    accepted = args.matching_consensuses

    with input_path.open("r", encoding="utf-8") as input_handle, output_path.open(
        "w", encoding="utf-8", newline=""
    ) as output_handle:
        writer = csv.writer(
            output_handle, delimiter="\t", lineterminator="\n"
        )
        writer.writerow(OUTPUT_COLUMNS)

        for line_number, line in enumerate(input_handle, start=1):
            if line.startswith("Sequence:"):
                chromosome = line[len("Sequence:") :].strip()
                continue

            fields = line.split()
            if len(fields) < 15 or not fields[0].isdigit():
                continue
            if chromosome is None:
                raise ValueError(
                    "repeat row before a Sequence header at line {}".format(
                        line_number
                    )
                )

            consensus = fields[13].upper()
            if consensus not in accepted:
                continue

            try:
                copy_number = float(fields[3])
                percent_matches = float(fields[5])
                percent_indels = float(fields[6])
                score = float(fields[7])
            except ValueError as error:
                raise ValueError(
                    "invalid numeric TRF field at line {}: {}".format(
                        line_number, error
                    )
                )

            if (
                copy_number >= args.min_copies
                and percent_matches >= args.min_percent_matches
                and percent_indels <= args.max_percent_indels
                and score >= args.min_score
            ):
                writer.writerow(
                    [
                        chromosome,
                        fields[0],
                        fields[1],
                        fields[3],
                        fields[5],
                        fields[6],
                        fields[7],
                        fields[13],
                    ]
                )
                matched_rows += 1

    return matched_rows


def main():
    args = parse_args()
    try:
        filter_trf(args.input, args.output, args)
    except (OSError, ValueError) as error:
        raise SystemExit("Error: {}".format(error))


if __name__ == "__main__":
    main()
