#!/bin/bash
# Runs the C++ program and the Rust port with the same arguments, and reports how many lines differ in each output.
#
# Usage: compare_with_cpp.sh <C++ HipSTR binary> <Rust HipSTR binary> <output directory> <arguments except for output files>
# Requires samtools.
#
# Build version 0.7 of the C++ program without fused multiply-add instructions (-ffp-contract=off on ARM), and not with GCC 12
# at -O3, which generates wrong code for the realignment of reads.

set -u -o pipefail
cpp=$1
rust=$2
output=$3
shift 3
mkdir -p "$output" || exit 1
samtools --version > /dev/null || exit 1

run() { # <prefix of the output files> <program and arguments>
    local prefix=$1
    shift
    # Files of an earlier run must not be mistaken for those of this one
    rm -f "$prefix.vcf.gz" "$prefix.viz.gz" "$prefix.stutter" "$prefix.log" "$prefix.pass.bam" "$prefix.filt.bam"
    "$@" --str-vcf "$prefix.vcf.gz" --viz-out "$prefix.viz.gz" --stutter-out "$prefix.stutter" --log "$prefix.log" \
        --pass-bam "$prefix.pass.bam" --filt-bam "$prefix.filt.bam" 2> "$prefix.err"
    echo $? > "$prefix.status"
}

show() { # <kind of output> <prefix of the output files>
    case $1 in
        vcf) gzip -dc "$2.vcf.gz" | sed '/^##command=/d' ;;
        viz) gzip -dc "$2.viz.gz" ;;
        # Run times differ
        log) sed -E '/ seconds$|Total runtime/d' "$2.log" ;;
        pass | filt) samtools view "$2.$1.bam" ;;
        *) cat "$2.$1" ;;
    esac
}

run "$output/cpp" "$cpp" "$@" &
run "$output/rust" "$rust" --original-defaults "$@" &
wait

num_different=0
for kind in vcf viz stutter log pass filt err status; do
    for program in cpp rust; do
        show $kind "$output/$program" > "$output/$program.$kind.txt"
        # A program that fails doesn't write all of its files
        if [ $? -ne 0 ] && [ "$(cat "$output/$program.status")" -eq 0 ]; then
            echo "Failed to read the $kind output of the $program program"
            exit 1
        fi
    done
    different=$(diff "$output/cpp.$kind.txt" "$output/rust.$kind.txt" | grep -c '^[<>]')
    echo "$kind: $different differing lines, $(wc -l < "$output/cpp.$kind.txt" | tr -d ' ') lines from the C++ program"
    num_different=$((num_different + different))
done
[ $num_different -eq 0 ]
