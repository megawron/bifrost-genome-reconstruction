#!/usr/bin/env python3
#
# Constructs scaffolds from contigs using a PAF file as a guide.
# Handles overlaps and uses query coordinates to slice contig sequences.

import sys
import gzip
from collections import defaultdict

def reverse_complement(dna_seq):
    """Returns the reverse complement of a DNA sequence."""
    complement_map = str.maketrans('ATGCatgcNn', 'TACGtacgNn')
    return dna_seq.translate(complement_map)[::-1]

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(f"Usage: python3 {sys.argv[0]} <alignments.paf> <contigs.fasta>", file=sys.stderr)
        sys.exit(1)

    paf_file = sys.argv[1]
    contigs_file = sys.argv[2]

    # Read contigs into a dictionary
    print("Reading contigs...", file=sys.stderr)
    contigs = {}
    is_gzipped = contigs_file.endswith((".gz", ".gzip"))
    file_handle = gzip.open(contigs_file, 'rt') if is_gzipped else open(contigs_file, 'r')
    with file_handle:
        header, seq_parts = None, []
        for line in file_handle:
            if line.startswith(">"):
                if header:
                    contigs[header] = "".join(seq_parts)
                header, seq_parts = line.strip()[1:].split()[0], []
            else:
                seq_parts.append(line.strip())
        if header:
            contigs[header] = "".join(seq_parts)
    print(f"Successfully read {len(contigs)} contigs.", file=sys.stderr)

    # Read PAF and filter for primary alignments
    print("Processing PAF file for primary alignments...", file=sys.stderr)
    primary_alignments = []
    is_gzipped = paf_file.endswith((".gz", ".gzip"))
    paf_handle = gzip.open(paf_file, 'rt') if is_gzipped else open(paf_file, 'r')
    with paf_handle:
        for line in paf_handle:
            parts = line.strip().split('\t')
            if len(parts) < 12:
                continue
            
            is_primary = any(tag == 'tp:A:P' for tag in parts[12:])
            if is_primary:
                primary_alignments.append({
                    'contig': parts[0], 'q_start': int(parts[2]), 'q_end': int(parts[3]),
                    'strand': parts[4], 'target': parts[5], 'start': int(parts[7]), 'end': int(parts[8])
                })

    # Group alignments by target reference
    scaffold_groups = defaultdict(list)
    for aln in primary_alignments:
        scaffold_groups[aln['target']].append(aln)
    print(f"Found {len(scaffold_groups)} potential scaffolds from {len(primary_alignments)} primary alignments.", file=sys.stderr)

    # Build scaffolds
    print("Building scaffolds...", file=sys.stderr)
    scaffold_id_counter = 1
    for target_name, alignments in scaffold_groups.items():
        sorted_alignments = sorted(alignments, key=lambda aln: aln['start'])
        
        scaffold_sequence = ""
        last_pos_on_ref = 0

        for aln in sorted_alignments:
            contig_seq = contigs.get(aln['contig'])
            if not contig_seq:
                continue

            # Use only the aligned part of the contig
            contig_slice = contig_seq[aln['q_start']:aln['q_end']]
            if aln['strand'] == '-':
                contig_slice = reverse_complement(contig_slice)

            # Handle gaps or overlaps
            gap_or_overlap = aln['start'] - last_pos_on_ref
            if gap_or_overlap > 0:
                scaffold_sequence += 'N' * gap_or_overlap
                scaffold_sequence += contig_slice
            else:
                overlap = abs(gap_or_overlap)
                if overlap < len(contig_slice):
                    scaffold_sequence += contig_slice[overlap:]
            
            last_pos_on_ref = aln['end']
        
        # Print scaffold in FASTA format
        print(f">Scaffold_{scaffold_id_counter}_{target_name}")
        for i in range(0, len(scaffold_sequence), 80):
            print(scaffold_sequence[i:i+80])
        scaffold_id_counter += 1

    print("Done.", file=sys.stderr)
