#!/usr/bin/env python3
"""
calculate_read_stats.py
-----------------------
Calculates per-read statistics from a FASTQ file:
  • GC content (%)
  • Read length (bp)
  • Mean read quality score (Phred)

Supports plain .fastq and gzipped .fastq.gz files.
"""

import argparse
import csv
import gzip
import sys
from pathlib import Path


# ── Helpers ───────────────────────────────────────────────────

def open_fastq(path: str):
    """Return an appropriate file handle (plain or gzip)."""
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def gc_content(sequence: str) -> float:
    """Return GC percentage (0-100) for a DNA/RNA sequence."""
    if not sequence:
        return 0.0
    seq = sequence.upper()
    gc = sum(1 for base in seq if base in ("G", "C"))
    return round(gc / len(seq) * 100, 4)


def mean_quality(quality_str: str) -> float:
    """Return mean Phred quality score from a FASTQ quality string."""
    if not quality_str:
        return 0.0
    scores = [ord(c) - 33 for c in quality_str]   # Phred+33 encoding
    return round(sum(scores) / len(scores), 4)


def parse_fastq(filepath: str):
    """
    Yield (read_id, sequence, quality_str) tuples from a FASTQ file.
    FASTQ records are 4 lines each:
      @READ_ID
      SEQUENCE
      +
      QUALITY
    """
    with open_fastq(filepath) as fh:
        while True:
            header = fh.readline().strip()
            if not header:
                break                         # EOF
            if not header.startswith("@"):
                raise ValueError(f"Malformed FASTQ – expected '@', got: {header}")
            read_id  = header[1:].split()[0]  # strip '@' and take first token
            sequence = fh.readline().strip()
            fh.readline()                     # '+' line – skip
            quality  = fh.readline().strip()
            yield read_id, sequence, quality


# ── Main ──────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Compute per-read QC statistics from a FASTQ file."
    )
    parser.add_argument("--input",  required=True, help="Input FASTQ (or .fastq.gz)")
    parser.add_argument("--output", required=True, help="Output CSV file path")
    parser.add_argument("--sample", default="sample", help="Sample identifier")
    args = parser.parse_args()

    input_path = Path(args.input)
    if not input_path.exists():
        sys.exit(f"ERROR: Input file not found: {args.input}")

    fieldnames = ["sample_id", "read_id", "read_length", "gc_content_pct",
                  "mean_quality_score"]

    total_reads = 0
    print(f"[INFO] Processing: {args.input}", flush=True)

    with open(args.output, "w", newline="") as csv_fh:
        writer = csv.DictWriter(csv_fh, fieldnames=fieldnames)
        writer.writeheader()

        for read_id, seq, qual in parse_fastq(args.input):
            writer.writerow({
                "sample_id":        args.sample,
                "read_id":          read_id,
                "read_length":      len(seq),
                "gc_content_pct":   gc_content(seq),
                "mean_quality_score": mean_quality(qual),
            })
            total_reads += 1

            if total_reads % 10_000 == 0:
                print(f"[INFO]   Processed {total_reads:,} reads …", flush=True)

    print(f"[INFO] Done. Total reads processed: {total_reads:,}")
    print(f"[INFO] Output written to: {args.output}")


if __name__ == "__main__":
    main()
