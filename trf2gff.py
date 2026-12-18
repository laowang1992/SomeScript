#!/usr/bin/env python3
"""Convert a Tandem Repeats Finder .dat file to GFF3 format."""

import argparse
import math
import os
import tempfile
from pathlib import Path
from urllib.parse import quote


MIN_ID_DIGITS = 5
GFF3_SAFE_CHARACTERS = (
    "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"
    ".:^*$@!+_?-|"
)


class TrfFormatError(ValueError):
    """Raised when the input is not a valid TRF .dat file."""


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Convert a TRF .dat file to GFF3. Chromosomes are written in "
            "their order of first appearance, and records within each "
            "chromosome are sorted by start."
        )
    )
    parser.add_argument(
        "-i",
        "--input",
        required=True,
        type=Path,
        metavar="DAT",
        help="Input TRF .dat file.",
    )
    parser.add_argument(
        "-o",
        "--output",
        required=True,
        type=Path,
        metavar="GFF3",
        help="Output GFF3 file.",
    )
    return parser.parse_args()


def escape_gff3(value):
    """Percent-encode characters that are unsafe in a GFF3 seqid/attribute."""
    return quote(value, safe=GFF3_SAFE_CHARACTERS)


def parse_parameters(line, line_number):
    fields = line[len("Parameters:") :].split()
    if len(fields) != 7:
        raise TrfFormatError(
            "expected 7 parameters at line {}; found {}".format(
                line_number, len(fields)
            )
        )
    try:
        values = [int(value) for value in fields]
    except ValueError as error:
        raise TrfFormatError(
            "invalid Parameters value at line {}: {}".format(line_number, error)
        ) from error
    return values


def parse_repeat_line(line, line_number):
    """Validate one TRF repeat row and return the fields needed for GFF3."""
    fields = line.split()
    if len(fields) != 15:
        raise TrfFormatError(
            "expected 15 fields for a repeat row at line {}; found {}".format(
                line_number, len(fields)
            )
        )

    try:
        start = int(fields[0])
        end = int(fields[1])
        period_size = int(fields[2])
        copy_number = float(fields[3])
        consensus_size = int(fields[4])
        percent_matches = float(fields[5])
        percent_indels = float(fields[6])
        score = float(fields[7])
        base_composition = [float(value) for value in fields[8:12]]
        entropy = float(fields[12])
    except ValueError as error:
        raise TrfFormatError(
            "invalid numeric value at line {}: {}".format(line_number, error)
        ) from error

    if start < 1 or end < start:
        raise TrfFormatError(
            "invalid coordinates ({}, {}) at line {}".format(
                start, end, line_number
            )
        )
    if period_size < 1 or consensus_size < 1:
        raise TrfFormatError(
            "period and consensus size must be positive at line {}".format(
                line_number
            )
        )
    if not all(
        math.isfinite(value)
        for value in (
            copy_number,
            percent_matches,
            percent_indels,
            score,
            entropy,
            *base_composition,
        )
    ):
        raise TrfFormatError(
            "non-finite numeric value at line {}".format(line_number)
        )

    consensus_sequence = fields[13]
    if not consensus_sequence or not fields[14]:
        raise TrfFormatError(
            "empty sequence field at line {}".format(line_number)
        )

    # Keep the original text for output fields and use numeric start for sorting.
    return (
        start,
        end,
        fields[2],
        fields[3],
        fields[4],
        fields[5],
        fields[6],
        fields[7],
        fields[12],
        consensus_sequence,
    )


def scan_trf(input_handle):
    """Validate the input and return the total number of repeat records."""
    total_records = 0
    current_chromosome = None
    seen_chromosomes = set()
    in_data_section = False

    for line_number, line in enumerate(input_handle, start=1):
        line = line.rstrip("\r\n")
        if not line.strip():
            continue

        if line.startswith("Sequence:"):
            chromosome = line[len("Sequence:") :].strip()
            if not chromosome:
                raise TrfFormatError(
                    "empty Sequence header at line {}".format(line_number)
                )
            if chromosome in seen_chromosomes:
                raise TrfFormatError(
                    "duplicate Sequence section for {} at line {}".format(
                        chromosome, line_number
                    )
                )
            seen_chromosomes.add(chromosome)
            current_chromosome = chromosome
            in_data_section = False
            continue

        if line.startswith("Parameters:"):
            if current_chromosome is None:
                raise TrfFormatError(
                    "Parameters line before a Sequence header at line {}".format(
                        line_number
                    )
                )
            parse_parameters(line, line_number)
            in_data_section = True
            continue

        if current_chromosome is None:
            # TRF banner lines precede the first Sequence header.
            continue
        if not in_data_section:
            raise TrfFormatError(
                "unexpected line between Sequence and Parameters at line {}".format(
                    line_number
                )
            )

        parse_repeat_line(line, line_number)
        total_records += 1

    return total_records


def iter_repeat_groups(input_handle):
    """Yield (chromosome, records) groups in input chromosome order."""
    current_chromosome = None
    current_records = None
    in_data_section = False

    for line_number, line in enumerate(input_handle, start=1):
        line = line.rstrip("\r\n")
        if not line.strip():
            continue

        if line.startswith("Sequence:"):
            if current_chromosome is not None:
                yield current_chromosome, current_records
            current_chromosome = line[len("Sequence:") :].strip()
            current_records = []
            in_data_section = False
            continue

        if line.startswith("Parameters:"):
            parse_parameters(line, line_number)
            in_data_section = True
            continue

        if current_chromosome is None or not in_data_section:
            continue

        current_records.append(parse_repeat_line(line, line_number))

    if current_chromosome is not None:
        yield current_chromosome, current_records


def format_gff3_record(record, chromosome, repeat_id):
    (
        start,
        end,
        period_size,
        copy_number,
        consensus_size,
        percent_matches,
        percent_indels,
        score,
        entropy,
        consensus_sequence,
    ) = record

    attributes = ";".join(
        (
            "ID={}".format(escape_gff3(repeat_id)),
            "period={}".format(escape_gff3(period_size)),
            "copy={}".format(escape_gff3(copy_number)),
            "cons_size={}".format(escape_gff3(consensus_size)),
            "pct_match={}".format(escape_gff3(percent_matches)),
            "pct_indels={}".format(escape_gff3(percent_indels)),
            "entropy={}".format(escape_gff3(entropy)),
            "cons_seq={}".format(escape_gff3(consensus_sequence)),
        )
    )
    return "\t".join(
        (
            escape_gff3(chromosome),
            "TRF",
            "tandem_repeat",
            str(start),
            str(end),
            score,
            ".",
            ".",
            attributes,
        )
    )


def write_gff3(input_handle, output_handle, total_records):
    id_digits = max(MIN_ID_DIGITS, len(str(total_records)))
    repeat_number = 0

    output_handle.write("##gff-version 3\n")
    for chromosome, records in iter_repeat_groups(input_handle):
        # Python's sort is stable, so equal-start rows retain their input order.
        records.sort(key=lambda record: record[0])
        for record in records:
            repeat_number += 1
            if repeat_number >= 10**id_digits:
                raise TrfFormatError(
                    "record count changed between input passes; "
                    "{} ID digits are insufficient".format(id_digits)
                )
            repeat_id = "TRF{:0{}d}".format(repeat_number, id_digits)
            output_handle.write(
                format_gff3_record(record, chromosome, repeat_id) + "\n"
            )


def paths_refer_to_same_file(first, second):
    try:
        return first.samefile(second)
    except OSError:
        return first.resolve() == second.resolve()


def convert(input_path, output_path):
    if not input_path.is_file():
        raise ValueError("input file does not exist: {}".format(input_path))
    if not output_path.parent.is_dir():
        raise ValueError(
            "output directory does not exist: {}".format(output_path.parent)
        )
    if paths_refer_to_same_file(input_path, output_path):
        raise ValueError("input and output must be different files")

    temporary_path = None
    try:
        with input_path.open("r", encoding="utf-8") as input_handle:
            total_records = scan_trf(input_handle)
            input_handle.seek(0)

            file_descriptor, temporary_name = tempfile.mkstemp(
                prefix=".{}.output.".format(output_path.name),
                suffix=".tmp",
                dir=str(output_path.parent),
            )
            os.close(file_descriptor)
            temporary_path = Path(temporary_name)

            with temporary_path.open(
                "w", encoding="utf-8", newline="\n"
            ) as output_handle:
                write_gff3(input_handle, output_handle, total_records)

        os.replace(str(temporary_path), str(output_path))
        temporary_path = None
    finally:
        if temporary_path is not None:
            try:
                temporary_path.unlink()
            except OSError:
                pass


def main():
    args = parse_args()
    try:
        convert(args.input, args.output)
    except (OSError, UnicodeError, ValueError) as error:
        raise SystemExit("Error: {}".format(error))


if __name__ == "__main__":
    main()
