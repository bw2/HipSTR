"""Simulates the reads for the end-to-end test: two samples with different genotypes at twelve repeats on a small chromosome.

Requires samtools, bgzip and tabix. Usage: simulate_reads.py <output directory>
"""

import os
import random
import subprocess
import sys

READ_LENGTH = 150
SPACING = 2000
ERROR_RATE = 0.002

# Name, motif, reference repeats, repeats of both alleles of sample A and of sample B, read pairs per 10 kb and allele, and what
# else is special about the repeat
LOCI = [
    ("homozygous", "AC", 12, (12, 12), (12, 12), 200, None),
    ("heterozygous", "AAT", 10, (10, 13), (10, 12), 200, None),
    ("many_reads", "CA", 14, (13, 16), (14, 14), 1100, None),
    ("few_reads", "AGAT", 9, (9, 11), (9, 9), 35, None),
    ("homopolymer", "A", 13, (13, 14), (13, 13), 200, None),
    ("hexamer", "AACCCT", 6, (6, 8), (4, 6), 200, None),
    ("flank_snp", "ATCT", 8, (8, 10), (9, 8), 200, "snp"),
    ("flank_deletion", "TTG", 9, (9, 9), (9, 11), 200, "deletion"),
    ("repetitive_flank", "AAAG", 9, (10, 12), (9, 9), 200, "repetitive"),
    ("pentamer", "TTTTA", 7, (7, 9), (7, 7), 200, None),
    ("interrupted", "GATA", 12, (12, 14), (11, 12), 200, "interrupted"),
    ("too_long", "TG", 60, (60, 60), (60, 60), 200, None),
]

# How far before the repeat the second allele of each sample has a SNP. Those within 15 bases aren't used to phase the repeat
SNP_DISTANCES = {"snp": 12, "phasing_snp": 30}


def random_sequence(length):
    return "".join(random.choices("ACGT", k=length))


def other_base(base):
    return "A" if base != "A" else "C"


def simulate_errors(sequence):
    return "".join(random.choice("ACGT") if random.random() < ERROR_RATE else base for base in sequence)


def make_allele(motif, reference_repeats, repeats, special):
    """Creates the sequence of an allele and its alignment to the reference allele.

    Args:
        motif: the repeated sequence
        reference_repeats: number of motifs in the reference
        repeats: number of motifs in this allele
        special: the property of the locus that needs a change of the allele, or None

    Returns:
        tuple with the sequence, and a list with the offset from the start of the reference allele for each base, or None for
        inserted bases
    """
    size = (repeats - reference_repeats) * len(motif)
    offsets = [None] * max(size, 0) + list(range(max(-size, 0), reference_repeats * len(motif)))
    sequence = motif * repeats
    if special == "interrupted":
        sequence = sequence[:-2 * len(motif)] + "GACA" + motif
    return sequence, offsets


def make_haplotype(reference, start, locus, repeats, is_second):
    """Creates the sequence of a chromosome copy around a locus, and the reference position of each base."""
    _, motif, reference_repeats, _, _, _, special = locus
    allele, offsets = make_allele(motif, reference_repeats, repeats, special)
    stop = start + reference_repeats * len(motif)
    left_start, right_stop = start - SPACING // 2 + 100, stop + SPACING // 2 - 200
    left, right = reference[left_start:start], reference[stop:right_stop]
    left_positions, right_positions = list(range(left_start, start)), list(range(stop, right_stop))
    if special in SNP_DISTANCES and is_second:
        i = len(left) - SNP_DISTANCES[special]
        left = left[:i] + other_base(left[i]) + left[i + 1:]
    if special == "deletion" and is_second:
        right = right[:8] + right[10:]
        right_positions = right_positions[:8] + right_positions[10:]
    positions = [None if offset is None else start + offset for offset in offsets]
    return left + allele + right, left_positions + positions + right_positions, len(left)


def add_stutter(sequence, positions, repeat_start, motif):
    """Removes or adds one motif at the start of the repeat in some of the reads."""
    event = random.random()
    if event < 0.04:
        stop = repeat_start + len(motif)
        return sequence[:repeat_start] + sequence[stop:], positions[:repeat_start] + positions[stop:]
    if event < 0.06:
        return (sequence[:repeat_start] + motif + sequence[repeat_start:],
                positions[:repeat_start] + [None] * len(motif) + positions[repeat_start:])
    return sequence, positions


def align(positions):
    """Returns the first reference position and the CIGAR of a read, from the reference position of each base."""
    first = next(i for i, position in enumerate(positions) if position is not None)
    last = next(i for i in reversed(range(len(positions))) if positions[i] is not None)
    operations = [("S", first)]
    previous = positions[first] - 1
    for position in positions[first:last + 1]:
        if position is None:
            operations.append(("I", 1))
            continue
        if position != previous + 1:
            operations.append(("D", position - previous - 1))
        operations.append(("M", 1))
        previous = position
    operations.append(("S", len(positions) - 1 - last))
    merged = []
    for kind, length in operations:
        if merged and merged[-1][0] == kind:
            merged[-1][1] += length
        elif length:
            merged.append([kind, length])
    return positions[first], "".join(f"{length}{kind}" for kind, length in merged)


def simulate_pair(name, sample, haplotype, motif):
    """Returns the SAM lines of a pair of reads from a random place of a chromosome copy."""
    sequence, positions = add_stutter(*haplotype, motif)
    insert = random.randint(320, 480)
    start = random.randint(0, len(sequence) - insert)
    ends = []
    for begin in (start, start + insert - READ_LENGTH):
        ends.append((*align(positions[begin:begin + READ_LENGTH]), simulate_errors(sequence[begin:begin + READ_LENGTH])))
    template_length = ends[1][0] - ends[0][0] + READ_LENGTH
    is_first_forward = random.random() < 0.5
    lines = []
    for i, (position, cigar, bases) in enumerate(ends):
        flag = 1 + 2 + (32 if i == 0 else 16) + (64 if (i == 0) == is_first_forward else 128)
        qualities = "".join(random.choices("?DFI", weights=(1, 2, 7, 30), k=READ_LENGTH))
        lines.append(f"{name}\t{flag}\tchr1\t{position + 1}\t60\t{cigar}\t=\t{ends[1 - i][0] + 1}\t"
                     f"{template_length if i == 0 else -template_length}\t{bases}\t{qualities}\tRG:Z:{sample}\n")
    return lines


def simulate_locus(reference, start, locus):
    """Returns the SAM lines of all reads of both samples at a locus."""
    name, motif, _, *genotypes, pairs, _ = locus
    lines = []
    for sample, genotype in zip("AB", genotypes):
        for i, repeats in enumerate(genotype):
            haplotype = make_haplotype(reference, start, locus, repeats, i == 1)
            for number in range(pairs * len(haplotype[0]) // 10000):
                lines += simulate_pair(f"{name}_{sample}{i}_{number}", sample, haplotype, motif)
    return lines


def main():
    output = sys.argv[1]
    random.seed(7)
    reference, starts = "", []
    for name, motif, repeats, _, _, _, special in LOCI:
        # The bases next to the repeat must not continue it
        left = random_sequence(SPACING // 2 - 1) + next(base for base in "ACGT" if base != motif[-1])
        right = next(base for base in "GTCA" if base != motif[0]) + random_sequence(SPACING // 2 - 1)
        if special == "repetitive":
            # An 18-mer that occurs twice within the 35 bases before the repeat
            left = left[:-34] + left[-17:-1] + "G" + left[-17:]
        starts.append(len(reference) + len(left))
        reference += left + make_allele(motif, repeats, repeats, special)[0] + right

    reads = [line for start, locus in zip(starts, LOCI) for line in simulate_locus(reference, start, locus)]
    # One of the loci again, with a SNP
    snp_start, snp_locus = next((start, locus) for start, locus in zip(starts, LOCI) if locus[0] == "heterozygous")
    snp_reads = simulate_locus(reference, snp_start, (*snp_locus[:-1], "phasing_snp"))

    with open(f"{output}/reference.fa", "w") as fasta:
        fasta.write(">chr1\n" + "".join(reference[i:i + 80] + "\n" for i in range(0, len(reference), 80)))
    with open(f"{output}/regions.bed", "w") as bed:
        for start, (name, motif, repeats, *_) in zip(starts, LOCI):
            bed.write(f"chr1\t{start + 1}\t{start + repeats * len(motif)}\t{len(motif)}\t{repeats}\t{name}\n")
    for name, lines in (("reads", reads), ("snp_reads", snp_reads)):
        with open(f"{output}/{name}.sam", "w") as sam:
            sam.write(f"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:{len(reference)}\n@RG\tID:A\tSM:A\tLB:A\n@RG\tID:B\tSM:B\tLB:B\n")
            sam.writelines(lines)
        subprocess.run(["samtools", "sort", "--no-PG", "-o", f"{name}.bam", f"{name}.sam"], cwd=output, check=True)
        subprocess.run(["samtools", "index", f"{name}.bam"], cwd=output, check=True)
        os.remove(f"{output}/{name}.sam")
    with open(f"{output}/snps.vcf", "w") as vcf:
        # Sample B is haploid
        snp = snp_start - SNP_DISTANCES["phasing_snp"]
        vcf.write(f"##fileformat=VCFv4.2\n##contig=<ID=chr1,length={len(reference)}>\n"
                  '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n"
                  f"chr1\t{snp + 1}\t.\t{reference[snp]}\t{other_base(reference[snp])}\t.\tPASS\t.\tGT\t0|1\t1\n")
    subprocess.run(["bgzip", "-f", "snps.vcf"], cwd=output, check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", "snps.vcf.gz"], cwd=output, check=True)
    subprocess.run(["samtools", "faidx", "reference.fa"], cwd=output, check=True)


if __name__ == "__main__":
    main()
