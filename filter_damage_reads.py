#!/usr/bin/env python3
"""
filter_damage_reads.py

Filter a BAM file to retain only reads that show the expected post-mortem
damage (deamination) signal within the first or last n bases of the read,
as determined directly from the BAM's MD tag and CIGAR string — the same
logic used by bamdam / compute-nolca.

Library-type behaviour (--stranded):
  ss  Single-stranded library:
        C->T deamination occurs at BOTH ends of the molecule.
        A read is kept if it has C->T within the first n bases (5' end)
        OR C->T within the last n bases (3' end).

  ds  Double-stranded library:
        C->T deamination occurs at the 5' end of the sequenced strand.
        Its complement (G->A) appears at the 3' end because the other
        strand is also deaminated.  Bamdam's Damage-1 column reports G->A
        at the 3' end for ds libraries (not C->T).
        A read is kept if it has C->T within the first n bases (5' end)
        OR G->A within the last n bases (3' end).

All positions are in bamdam's strand-aware coordinate system: reverse-strand
reads are reverse-complemented before position counting, so position 1 is
always the 5' end of the original molecule.  Positions in the second half of
the read are mirrored to negative values (5' = positive, 3' = negative).

The bamdam subs file and TSV are accepted as optional inputs to identify which
tax node(s) / contigs you are working with, but the actual per-read filtering
is done by re-examining each read's alignment directly — because the subs file
only stores aggregate counts, not which individual reads carry a substitution.

Usage:
    python filter_damage_reads.py \
        --in_bam   input.bam \
        --out_bam  output_filtered.bam \
        --n        5 \
        --stranded ss

Optional (used only to restrict filtering to reads from a specific taxon/contig,
when the BAM contains reads from multiple taxa and you ran compute-nolca with
--per-contig, or when you have a standard bamdam BAM + LCA pipeline):
    --in_subs   FILE.subs.txt   # bamdam / compute-nolca subs file
    --in_tsv    FILE.tsv        # bamdam / compute-nolca TSV file
    --tax       1699513         # numeric tax ID or contig name to restrict to
    --lca_file  FILE.lca        # ngsLCA lca file (for full bamdam pipeline)

Requirements:
    pip install pysam

Notes:
- BAM must have MD tags.  Add with: samtools calmd -b in.bam ref.fa > out.bam
- BAM must be read-sorted (as required by bamdam).
- For multi-alignment reads the best alignment by AS score is used to decide
  keep/discard, but all alignments for a kept read are written to the output.
"""

import sys
import re
import argparse
from functools import lru_cache

try:
    import pysam
except ImportError:
    sys.exit("Error: pysam is required.  Install with:  pip install pysam")


# ---------------------------------------------------------------------------
# Argument parsing
# ---------------------------------------------------------------------------

def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Filter a BAM to retain reads with a C->T substitution within "
            "the first or last n bases of the read sequence."
        )
    )
    parser.add_argument("--in_bam",   required=True,
                        help="Input BAM file (must have MD tags and be read-sorted)")
    parser.add_argument("--out_bam",  required=True,
                        help="Output (filtered) BAM file")
    parser.add_argument("--n",        required=True, type=int,
                        help="Number of bases from each end within which the damage "
                             "signal must occur (e.g. 1, 3, 5). For ss: C->T at 5' "
                             "or C->T at 3'. For ds: C->T at 5' or G->A at 3'.")
    parser.add_argument("--stranded", required=True, choices=["ss", "ds"],
                        help="Library type: ss = single-stranded, ds = double-stranded")

    # Optional inputs for taxon / contig restriction
    parser.add_argument("--in_subs",  default=None,
                        help="(Optional) Subs file from bamdam compute or compute-nolca. "
                             "Used only to identify valid contig/tax names when combined "
                             "with --tax.")
    parser.add_argument("--in_tsv",   default=None,
                        help="(Optional) TSV file from bamdam compute or compute-nolca.")
    parser.add_argument("--tax",      default=None,
                        help="(Optional) Tax node ID or contig name to restrict filtering to. "
                             "Reads not assigned to this taxon/contig are written to the "
                             "output unchanged (pass-through). Requires --lca_file or "
                             "--per_contig_mode.")
    parser.add_argument("--lca_file", default=None,
                        help="(Optional) ngsLCA .lca file mapping read names to tax IDs. "
                             "Required if --tax is used with a full bamdam pipeline BAM.")
    parser.add_argument("--per_contig_mode", action="store_true",
                        help="(Optional) When set, --tax is interpreted as a reference "
                             "contig name (reference sequence ID in the BAM header) rather "
                             "than an LCA tax ID.")
    parser.add_argument("--show_progress", action="store_true",
                        help="Print progress every 100,000 reads.")
    return parser.parse_args()


# ---------------------------------------------------------------------------
# Utility: strand flag
# ---------------------------------------------------------------------------

@lru_cache(maxsize=256)
def is_reverse_strand(flagsum: int) -> bool:
    """Return True if the read is mapped to the reverse strand (FLAG bit 0x10)."""
    return bool(flagsum & 0x10)


# ---------------------------------------------------------------------------
# Core: parse CIGAR + MD to get per-read-position substitutions
# ---------------------------------------------------------------------------

def get_substitution_positions(seq: str, cigar: str, md: str, flagsum: int) -> list:
    """
    Return a list of (ref_base, read_base, position) tuples for every mismatch
    in the read, using bamdam's strand-aware coordinate system:

    - If the read is on the reverse strand, the sequence is reverse-complemented
      and positions are counted from the other end, so that position 1 always
      corresponds to the 5' end of the original molecule.
    - Positions > read_length/2 are mirrored to negative values
      (position read_length → -1, read_length-1 → -2, …).
      Positive positions = 5' side; negative positions = 3' side.

    This matches exactly the coordinate system used in the bamdam subs file.
    """
    # --- 1. Walk CIGAR to build read_seq and ref_seq (insertions expanded) ---
    cig_ops = re.findall(r"\d+\D", cigar)
    read_seq = []
    ref_seq  = []
    query_pos = 0

    for op in cig_ops:
        cat   = op[-1]
        bases = int(op[:-1])
        if cat == "H":                      # hard clip: no bases in SEQ
            continue
        elif cat == "S":                    # soft clip
            read_seq.extend(["s"] * bases)
            ref_seq.extend(["s"] * bases)
            query_pos += bases
        elif cat in ("M", "=", "X"):        # alignment match
            read_seq.extend(list(seq[query_pos:query_pos + bases]))
            ref_seq.extend(list(seq[query_pos:query_pos + bases]))  # placeholder
            query_pos += bases
        elif cat in ("D", "N"):             # deletion from reference
            read_seq.extend(["-"] * bases)
            ref_seq.extend(["N"] * bases)
        elif cat == "I":                    # insertion in read
            read_seq.extend(list(seq[query_pos:query_pos + bases]))
            ref_seq.extend(["-"] * bases)
            query_pos += bases

    read_seq_str = "".join(read_seq)

    # --- 2. Walk MD string to recover true reference bases at mismatches ---
    md_tokens = re.compile(r"\d+|\^[A-Za-z]+|[A-Za-z]").findall(md)

    # Build list of mismatches: (ref_base, read_base, aln_position_in_read_seq)
    mismatches = []   # items: [ref_base, read_base, aln_pos]
    rec_pos = 0       # current position in the alignment string (read_seq / ref_seq)

    for tok in md_tokens:
        if tok.startswith("^"):
            # Deletion block: advance rec_pos past deletions
            rec_pos += len(tok) - 1
        elif tok.isdigit():
            # Matching bases
            rec_pos += int(tok)
        else:
            # Single mismatch
            ref_base = tok
            # Find the actual read base at this alignment position, skipping
            # soft-clipped 's' sentinels
            read_base = read_seq_str[rec_pos] if rec_pos < len(read_seq_str) else "N"
            mismatches.append([ref_base, read_base, rec_pos])
            rec_pos += 1

    # --- 3. Convert alignment positions → read positions (no dashes, no soft) ---
    # Build index: alignment pos -> read position (1-based, excluding dashes)
    read_pos_index = {}
    rp = 0
    for i, ch in enumerate(read_seq_str):
        if ch != "-":
            rp += 1
            read_pos_index[i] = rp

    mismatch_read_pos = []
    for ref_base, read_base, aln_pos in mismatches:
        rp = read_pos_index.get(aln_pos)
        if rp is not None:
            mismatch_read_pos.append((ref_base, read_base, rp))

    # Total read length (excluding dashes = the query sequence length)
    read_length = len([ch for ch in read_seq_str if ch != "-"])

    # --- 4. Apply strand correction (mirror for reverse reads) ---
    COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
    backwards = is_reverse_strand(flagsum)

    corrected = []
    for ref_base, read_base, pos in mismatch_read_pos:
        if backwards:
            ref_base  = COMPLEMENT.get(ref_base,  "N")
            read_base = COMPLEMENT.get(read_base, "N")
            pos       = read_length - pos + 1
        corrected.append((ref_base, read_base, pos))

    # --- 5. Convert positions > read_length/2 to negative (bamdam convention) ---
    final = []
    for ref_base, read_base, pos in corrected:
        if pos > read_length / 2:
            pos = -(read_length - pos + 1)
        final.append((ref_base, read_base, pos))

    # --- 6. Return all mismatch substitutions as (ref, read, pos) tuples ---
    return [(ref, read, pos) for (ref, read, pos) in final]


# ---------------------------------------------------------------------------
# Core: decide whether a read passes the damage filter
# ---------------------------------------------------------------------------

def read_passes_filter(seq: str, cigar: str, md: str, flagsum: int,
                       n: int, stranded: str) -> bool:
    """
    Returns True if the read shows the expected end-damage pattern within n
    bases of either end, using bamdam's strand-aware coordinate system:

      ss (single-stranded):
        C->T deamination occurs at both molecule ends.
        Pass if: C->T at any position p where  1 <= p <= n  (5' window)
                 OR C->T at any position p where -n <= p <= -1  (3' window)

      ds (double-stranded):
        The sequenced strand shows C->T at the 5' end; the complementary
        strand's deamination appears as G->A at the 3' end of the read
        (after bamdam's strand-aware reversal).
        Pass if: C->T at any position p where  1 <= p <= n  (5' window)
                 OR G->A at any position p where -n <= p <= -1  (3' window)

    Positive positions = 5' end of the original molecule.
    Negative positions = 3' end of the original molecule.
    """
    subs = get_substitution_positions(seq, cigar, md, flagsum)

    if stranded == "ss":
        # Both ends show C->T
        for ref, read, pos in subs:
            if ref == "C" and read == "T":
                if 1 <= pos <= n:       # 5' C->T
                    return True
                if -n <= pos <= -1:     # 3' C->T
                    return True

    else:  # ds
        # 5' end: C->T; 3' end: G->A
        for ref, read, pos in subs:
            if ref == "C" and read == "T" and 1 <= pos <= n:    # 5' C->T
                return True
            if ref == "G" and read == "A" and -n <= pos <= -1:  # 3' G->A
                return True

    return False


# ---------------------------------------------------------------------------
# Optional: load LCA file for tax-based read restriction
# ---------------------------------------------------------------------------

def load_lca_read_set(lca_file: str, tax_id: str) -> set:
    """
    Parse an ngsLCA .lca file and return the set of read names assigned to
    `tax_id` (exact match on the second tab-separated field).
    """
    read_names = set()
    with open(lca_file, "r") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2 and parts[1] == tax_id:
                read_names.add(parts[0])
    if not read_names:
        print(f"Warning: No reads found for tax ID '{tax_id}' in {lca_file}")
    else:
        print(f"Loaded {len(read_names):,} read names for tax '{tax_id}' from LCA file.")
    return read_names


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    args = parse_args()

    # Validate n
    if args.n < 1:
        sys.exit("Error: --n must be a positive integer >= 1")

    # ---- Optional: build a set of read names to restrict filtering to ----
    restrict_to_reads = None  # None means: apply filter to ALL reads

    if args.tax is not None:
        if args.per_contig_mode:
            # In per-contig mode, --tax is a reference contig name.
            # We don't need an LCA file; we'll check alignment.reference_name.
            print(f"Per-contig mode: restricting filter to contig '{args.tax}'")
        elif args.lca_file is not None:
            restrict_to_reads = load_lca_read_set(args.lca_file, args.tax)
        else:
            sys.exit(
                "Error: --tax was specified but neither --lca_file nor "
                "--per_contig_mode was given.  Please provide one of these."
            )

    # ---- Open BAM files ----
    try:
        in_bam = pysam.AlignmentFile(args.in_bam, "rb", require_index=False)
    except Exception as e:
        sys.exit(f"Error opening input BAM: {e}")

    # Verify MD tags present on first alignment
    first = None
    for aln in in_bam:
        first = aln
        break
    if first is None:
        sys.exit("Error: Input BAM is empty.")
    if not first.has_tag("MD"):
        sys.exit(
            "Error: BAM alignments do not have MD tags.\n"
            "Add them with:  samtools calmd -b in.bam reference.fa > out.bam"
        )
    in_bam.reset()

    out_bam = pysam.AlignmentFile(args.out_bam, "wb", header=in_bam.header)

    # ---- Tracking ----
    total_reads        = 0
    kept_reads         = 0
    skipped_no_md      = 0
    skipped_unmapped   = 0

    # For read-sorted BAMs we process reads by name group (multiple alignments
    # per read).  We pick the *best* alignment per read (highest AS tag) — the
    # same strategy as bamdam compute mode 1 — to decide keep/discard, then
    # write ALL alignments for that read if it passes (so we don't arbitrarily
    # lose secondary alignments downstream).
    current_read_name   = None
    current_alignments  = []   # all pysam.AlignedSegment objects for current read
    best_as             = None

    def process_read_group(alignments, best_as_score):
        """Evaluate a group of alignments for one read; return (keep: bool)."""
        nonlocal total_reads, kept_reads, skipped_no_md, skipped_unmapped

        if not alignments:
            return False

        total_reads += 1

        # Find the best alignment by AS score
        best_aln = None
        for aln in alignments:
            if aln.is_unmapped:
                continue
            if not aln.has_tag("MD"):
                continue
            try:
                score = aln.get_tag("AS")
            except KeyError:
                score = 0
            if best_aln is None or score > best_as_score:
                best_aln = aln
                best_as_score = score  # noqa — outer variable not mutated

        if best_aln is None:
            # All alignments are unmapped or lack MD
            skipped_unmapped += 1
            return False

        # Taxon/contig restriction
        if args.tax is not None and args.per_contig_mode:
            if best_aln.reference_name != args.tax:
                # Not this contig — pass through without damage filter
                kept_reads += 1
                return True
        elif restrict_to_reads is not None:
            if best_aln.query_name not in restrict_to_reads:
                # Not this taxon — pass through
                kept_reads += 1
                return True

        # Damage filter
        try:
            seq    = best_aln.query_sequence
            cigar  = best_aln.cigarstring
            md     = best_aln.get_tag("MD")
            flag   = best_aln.flag
        except Exception:
            skipped_no_md += 1
            return False

        if seq is None or cigar is None or md is None:
            skipped_no_md += 1
            return False

        passes = read_passes_filter(seq, cigar, md, flag, args.n, args.stranded)
        if passes:
            kept_reads += 1
        return passes

    def flush_group():
        """Decide keep/discard for the current group; write if keeping."""
        if not current_alignments:
            return
        keep = process_read_group(current_alignments, best_as if best_as is not None else -10000)
        if keep:
            for aln in current_alignments:
                out_bam.write(aln)

    progress_interval = 100_000
    alignment_counter = 0

    for alignment in in_bam:
        rname = alignment.query_name
        alignment_counter += 1

        if args.show_progress and alignment_counter % progress_interval == 0:
            print(f"  Processed ~{alignment_counter:,} alignments | "
                  f"reads evaluated: {total_reads:,} | kept: {kept_reads:,}")

        if rname != current_read_name:
            flush_group()
            current_read_name  = rname
            current_alignments = []
            best_as            = None

        current_alignments.append(alignment)

        # Track best AS for this read
        if not alignment.is_unmapped and alignment.has_tag("AS"):
            score = alignment.get_tag("AS")
            if best_as is None or score > best_as:
                best_as = score

    # Process the final group
    flush_group()

    in_bam.close()
    out_bam.close()

    # ---- Summary ----
    three_prime_signal = "C>T" if args.stranded == "ss" else "G>A"
    print("\n=== filter_damage_reads summary ===")
    print(f"  Library type            : {args.stranded}")
    print(f"  5' window (n={args.n})        : C>T within first {args.n} base(s)")
    print(f"  3' window (n={args.n})        : {three_prime_signal} within last  {args.n} base(s)")
    print(f"  Input BAM               : {args.in_bam}")
    print(f"  Output BAM              : {args.out_bam}")
    if args.tax:
        print(f"  Taxon/contig filter     : {args.tax}")
    print(f"  Total reads evaluated   : {total_reads:,}")
    print(f"  Reads kept (pass filter): {kept_reads:,}")
    print(f"  Reads discarded         : {total_reads - kept_reads - skipped_unmapped - skipped_no_md:,}")
    if skipped_unmapped:
        print(f"  Reads skipped (unmapped): {skipped_unmapped:,}")
    if skipped_no_md:
        print(f"  Reads skipped (no MD)   : {skipped_no_md:,}")
    pct = 100.0 * kept_reads / total_reads if total_reads > 0 else 0.0
    print(f"  Retention rate          : {pct:.1f}%")
    print("Done.")


if __name__ == "__main__":
    main()
