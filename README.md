[![Docker Build](https://github.com/bw2/HipSTR/actions/workflows/docker.yml/badge.svg)](https://github.com/bw2/HipSTR/actions/workflows/docker.yml)

Latest Docker image:

```
weisburd/hipstr-bw2@sha256:f72e8f90770f63b5cc7acbf1f7192e7c278b60117e9baa61ae4f83d75421cdad
```

# HipSTR-bw2

A tool for genotyping short tandem repeats (STRs) from Illumina sequencing data. This is a fork of
[HipSTR](https://github.com/tfwillems/HipSTR) v0.7 by Thomas Willems, rewritten in Rust.

**Compatibility:** HipSTR-bw2 takes the same options and writes the same file formats as HipSTR v0.7. With `--original-defaults`, all
of its output is byte for byte the same, except for run times in the log and the arguments in the `##command` line of the VCF. By
default, it genotypes more loci and samples than HipSTR v0.7, and marks the less reliable genotypes in the `FILTER` field of each
sample (see [below](#differences-from-hipstr-v07)). DenovoFinder and PhasingChecker, two other programs in HipSTR's repository, aren't
part of it.

**Benchmarks:** On one core, it is 2.4 to 2.8 times as fast as HipSTR v0.7, and 8 threads make it another 6.9 times as fast (see
[Speed](#speed)). At 13,501 STRs where the HG002 genome differs from the reference, it reports 22% more genotypes at 34x coverage than
HipSTR v0.7 with `--min-reads 5`, and 33% more at 10x. The genotypes that it marks as `PASS` have the right allele lengths in 89% (34x)
and 84% (10x) of the cases, compared to 88% and 76% for all genotypes of HipSTR v0.7 (see [Weak genotypes](#weak-genotypes)).

## Installation

Building requires [Rust](https://rustup.rs) 1.87 or later, a C compiler and CMake. All libraries are included.

    cargo build --release

This creates `target/release/HipSTR`. The Docker image has HipSTR, samtools and tabix:

    docker run --rm -v "$PWD:/data" -w /data weisburd/hipstr-bw2 HipSTR --bams sample1.bam ...

## Usage

    HipSTR --bams sample1.bam,sample2.bam \
           --fasta genome.fa \
           --regions str_regions.bed \
           --str-vcf str_calls.vcf.gz \
           --log log.txt \
           --threads 8

`HipSTR --help` lists all options. They are the same as in HipSTR v0.7, plus `--threads`, `--original-defaults` and
`--max-locus-width-in-read-lengths`, so its [documentation](https://hipstr-tool.github.io/HipSTR) also applies to this port,
except for the differences below. Region files for several genomes are
[available from the authors of HipSTR](https://github.com/HipSTR-Tool/HipSTR-references).

`VizAln` and `VizAlnPdf` show the alignments in a `--viz-out` file, and `scripts` has filters for HipSTR's VCFs. They are unchanged from
HipSTR v0.7.

The output is the same for any number of threads. Memory use depends mostly on the longest chromosomes. For one human genome, it is
about 500 MB with one thread and 800 MB with 10. Each thread opens all input files, so many threads with many files can exceed the
system's limit for open files (`ulimit -Hn`).

## Differences from HipSTR v0.7

`--original-defaults` turns off the changes in this table.

| | HipSTR v0.7 | HipSTR-bw2 |
|:---|:---|:---|
| Reads needed to genotype a locus (`--min-reads`) | 100 | 1 |
| Reads with an indel next to the STR (`--max-flank-indel`) | Genotypes are removed if there are more than 15% | Genotypes are kept |
| `FILTER` field of each sample | Only with `--output-filters` | Always |
| Weak genotypes | Not marked | Flagged in the `FILTER` field, see below |
| STRs that are wider than the reads (`--max-locus-width-in-read-lengths`) | Genotyped, if `--max-str-len` allows it | Skipped, as no read can span them |
| Loci with a repetitive sequence next to the STR | Skipped | Genotyped and flagged |
| Samples with an indel in the sequence that is assembled from the reads next to the STR | Not genotyped | Genotyped and flagged |
| Read groups in the headers of the `--pass-bam` and `--filt-bam` files | Only those of the first input file | Those of all input files. If files have the same ID for different read groups, they get new IDs |
| Sort order in these headers | That of the first input file | `unsorted`, because the reads aren't sorted |
| Windows line endings in the `--hap-chr-file` | The chromosomes are treated as diploid | Allowed |
| Reads with the same name in two samples | Can be treated as mates | Independent |
| Reads of samples that aren't in the `--sample-list` | They count for `--max-reads`, and are in the `--pass-bam` and `--filt-bam` files | Ignored |
| `--sample-list` without any sample of the input files | The VCF has no sample columns, and other programs can't read it | Error |
| Loci with too few reads to learn a stutter model | Skipped if fewer than `--min-reads` reads span the STR | Use the default model (the one for `--def-stutter-model`) if fewer than 100 reads span the STR |

### Weak genotypes

The `FILTER` field of a sample with a genotype is `PASS`, or one or more of these flags, separated by semicolons:

- `LOW_DEPTH`: fewer than 10 reads, or none of the locus' reads reaches more than about 10 bases past one end of the STR.
- `FLANK_INDEL_FRAC`: more than 15% of the reads have an indel next to the STR.
- `FLANK_ASSEMBLY_INDEL`: the sequence that was assembled from the sample's reads next to the STR has an indel, or one of the
  sample's haplotypes has an indel there that was found in another sample.
- `REPETITIVE_FLANK`: a sequence of 15 bases occurs twice in the 35 bases before or after the STR, in the reference or in the
  sample's reads.

With rare exceptions, HipSTR v0.7 doesn't report genotypes with one of the last three flags. If a genotype is missing, the field
has the reason, with the same names as in HipSTR v0.7. `AN`, `AC`, `REFAC` and `DP` include flagged genotypes.

`LOW_DEPTH` also marks genotypes that HipSTR v0.7 reports, because `--min-reads` counts the reads of all samples together and can be
set below 10. If you only keep `PASS` genotypes, you lose these too: 1% of the genotypes of HipSTR v0.7 in the table below at 34x,
and 43% at 10x.

This is the accuracy at 13,501 STRs on chromosome 20 where the HG002 genome differs from the reference, according to the truth set
of [str-truth-set-v2](https://github.com/broadinstitute/str-truth-set-v2). A genotype counts as exact if both allele lengths are
right. All runs used the default stutter model, `--max-str-len 1000000` and no limit in read lengths
(`--max-locus-width-in-read-lengths 0`).

| Genotypes | 34x: number | 34x: exact | 10x: number | 10x: exact |
|:---|---:|---:|---:|---:|
| HipSTR v0.7 with `--min-reads 5` | 10,678 | 88% | 9,785 | 76% |
| of these, `PASS` | 10,595 | 89% | 5,540 | 84% |
| of these, `LOW_DEPTH` | 83 | 46% | 4,245 | 66% |
| Added and flagged only `FLANK_ASSEMBLY_INDEL` | 159 | 85% | 79 | 76% |
| Added and flagged only `REPETITIVE_FLANK` | 1,120 | 67% | 416 | 60% |
| Added and flagged only `FLANK_INDEL_FRAC` | 560 | 31% | 289 | 30% |
| Added and flagged only `LOW_DEPTH` | 37 | 14% | 796 | 29% |
| Added with several flags | 480 | 28% | 1,635 | 26% |

At 28,871 other STRs, where the genome matches the reference, 99% of the genotypes that HipSTR v0.7 reports are exact at both
depths, and 96% (34x) and 97% (10x) of the added ones.

None of the genotypes that HipSTR v0.7 reports with this stutter model were lost or changed.

At these depths, the default stutter model is also better than one that is learned from the reads of a single genome: with HipSTR
v0.7, 88% instead of 76% of the genotypes that both have at 10x are exact, and 93% instead of 90% at 34x.

This is also why genotypes can differ from those of HipSTR v0.7 if `--min-reads` is below 100: HipSTR v0.7 then learns stutter
models from fewer than 100 reads. With `--min-reads 5`, 1.2% of the genotypes that both programs report at 34x have different allele
lengths, and 3.4% at 10x, at the 42,372 STRs of both groups. HipSTR-bw2 is right in 83% (34x) and 82% (10x) of these cases, and
HipSTR v0.7 in 11% and 14%.

### Differences that `--original-defaults` doesn't turn off

HipSTR v0.7 fails, crashes or reads unrelated memory in these cases:

- `--skip-genotyping` works.
- `--output-hap-fields` works if the sequence after the STR has to be shortened.
- STRs of 10 kb or more work.
- Alignments can have the CIGAR operations `=` and `X`.
- The names of mates can end with `/1` and `/2`.
- The `--snp-vcf` file can have haploid genotypes, such as those of males on chromosome X.
- The `--ref-vcf` file doesn't need genotypes.
- `--viz-out` doesn't read past the end of the reference sequence if the last read of a locus ends with an insertion.

The log can also have fewer repeated warnings about invalid characters in the reference sequence, and the messages for damaged
input files can differ, as they come from a newer version of htslib.

## Speed

CPU time for 3,378 loci of one genome on an Apple M3 Max, with one thread and only the VCF as output:

| Input | HipSTR v0.7 | HipSTR-bw2 `--original-defaults` | Ratio |
|:---|---:|---:|---:|
| 31x BAM | 21.5 s | 8.9 s | 2.4x |
| 10x BAM | 6.3 s | 2.3 s | 2.8x |
| 31x CRAM | 23.9 s | 9.6 s | 2.5x |

On 3,969 loci of chromosome 20 at 34x, 8 threads were 6.9 times as fast as one.

## How the port was tested

Both programs ran with the same arguments, and every line of the VCF (except for `##command`), the visualization, the stutter
models, the log (except for run times) and both files with filtered reads (as SAM text, without headers) was compared:

- All 37,028 loci of chromosome 20 in HipSTR's hg38 reference file, with HG002 at 34x.
- 36,210 loci of chromosome 20 in the denser [TRExplorer](https://trexplorer.broadinstitute.org) catalog.
- 6,756 loci of chromosome 22 with HG002 at 31x as BAM and as CRAM, and at 10x, with trained and with default stutter models.
- 41 combinations of options, among them phased SNPs, pedigrees, reference panels, haploid chromosomes and 10X tags. These also ran
  on x86-64 Linux. All other comparisons ran on an ARM Mac.
- 82 cases of invalid input or arguments.

There were no differences, except for those listed above. The comparison needs a build of HipSTR v0.7 without two compiler problems:
GCC 12 with `-O3` generates wrong code for the realignment of reads (`-O2` or `-fno-tree-loop-distribution` avoids it), and
compilers for ARM have to use `-ffp-contract=off`. To repeat it with your own data:

    tests/compare_with_cpp.sh path/to/cpp/HipSTR target/release/HipSTR output_directory --bams ... --fasta ... --regions ...

`cargo test` runs the unit tests, and compares the output for a small simulated dataset with that of the C++ program.

## Credits

HipSTR was written by Thomas Willems. Please cite:

> Willems T, Zielinski D, Yuan J, Gordon A, Gymrek M, Erlich Y. Genome-wide profiling of heritable and de novo STR variations.
> *Nature Methods* 14, 590–592 (2017). [doi:10.1038/nmeth.4267](https://doi.org/10.1038/nmeth.4267)

Two faster versions of the C++ program, HipSTR-MT and MG-HipSTR, showed where time could be saved.

## License

GPL v2, like HipSTR. See [LICENSE](LICENSE).
