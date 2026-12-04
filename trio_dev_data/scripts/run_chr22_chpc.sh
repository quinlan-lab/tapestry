#!/bin/bash
set -euo pipefail

usage() {
    echo "Usage: $0 RUN_DIR"
    echo "Load Nextflow and Apptainer before running."
}

if [[ $# -eq 1 && ( $1 == -h || $1 == --help ) ]]; then
    usage
    exit 0
fi
if [[ $# -ne 1 || -z $1 || $1 == -* ]]; then
    usage >&2
    exit 2
fi

for tool in nextflow apptainer; do
    command -v "$tool" >/dev/null || { echo "Missing prerequisite: $tool" >&2; exit 1; }
done

repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd -P)"
sif="$HOME/containers/tapestry-dev.sif"
fixture="$repo/trio_dev_data/input"
for required in "$repo/main.nf" "$repo/nextflow.config" "$sif" \
    "$fixture/chr22.fa" "$fixture/chr22.fa.fai"; do
    [[ -r "$required" && -s "$required" ]] || { echo "Missing or unreadable: $required" >&2; exit 1; }
done

mkdir -p -- "$1"
cd -- "$1"
exec nextflow run "$repo" -entry trio -profile apptainer,trio_example \
    --container "$sif" \
    --ped "$fixture/trio.ped" \
    --joint-vcf "$fixture/CEPH-1463.joint.GRCh38.deepvariant.glnexus.vcf.gz" \
    --reference-fasta "$fixture/chr22.fa" \
    --child-bam "$fixture/NA12879.GRCh38.haplotagged.bam" \
    --father-bam "$fixture/NA12877.GRCh38.haplotagged.bam" \
    --mother-bam "$fixture/NA12878.GRCh38.haplotagged.bam" \
    --region chr22:20500000-21500000 \
    --outdir "$PWD/results" \
    -work-dir "$PWD/work" \
    -resume
