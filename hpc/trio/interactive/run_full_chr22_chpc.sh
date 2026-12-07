#!/bin/bash -l
set -euo pipefail

usage() {
    echo "Usage: $0"
    echo "Loads the CHPC modules and launches in the background under the shared Tapestry directory."
    echo "Set TAPESTRY_REFERENCE_FASTA to override the shared indexed GRCh38 FASTA."
}

if [[ $# -eq 1 && ( $1 == -h || $1 == --help ) ]]; then
    usage
    exit 0
fi
if [[ $# -ne 0 ]]; then
    usage >&2
    exit 2
fi

shared_tapestry_dir=/scratch/ucgd/lustre-labs/quinlan/data-shared/tapestry
if [[ ! -d "$shared_tapestry_dir" || ! -w "$shared_tapestry_dir" ]]; then
    echo "Shared Tapestry directory is missing or not writable: $shared_tapestry_dir" >&2
    exit 1
fi

module load nextflow/24.10 apptainer

for tool in nextflow apptainer; do
    command -v "$tool" >/dev/null || { echo "Missing prerequisite: $tool" >&2; exit 1; }
done

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
repo="$(cd "$script_dir/../../.." && pwd -P)"
source "$repo/src/util/logging.sh"
source "$repo/src/util/trio_ped.sh"

ped="$script_dir/../ceph1463.ped"
read_trio_ids "$ped"
sif="$HOME/containers/tapestry-dev.sif"
palladium=/scratch/ucgd/lustre-labs/quinlan/data-shared/datasets/Palladium
reference_fasta="${TAPESTRY_REFERENCE_FASTA:-/scratch/ucgd/lustre-labs/quinlan/data-shared/constraint-tools/reference/grch38/hg38.analysisSet.fa}"
joint_vcf="${TAPESTRY_SOURCE_VCF:-$palladium/deepvariant/CEPH-1463.joint.GRCh38.deepvariant.glnexus.phased.vcf.gz}"
bam_dir="${TAPESTRY_SOURCE_BAM_DIR:-$palladium/hifi-bams/GRCh38}"
child_bam="$bam_dir/$kid_id.GRCh38.haplotagged.bam"
father_bam="$bam_dir/$dad_id.GRCh38.haplotagged.bam"
mother_bam="$bam_dir/$mom_id.GRCh38.haplotagged.bam"

for required in "$sif" "$reference_fasta" "$reference_fasta.fai" \
    "$joint_vcf" "$child_bam" "$father_bam" "$mother_bam"; do
    [[ -r "$required" && -s "$required" ]] || { echo "Missing or unreadable: $required" >&2; exit 1; }
done

run_dir="$shared_tapestry_dir/trio-chr22-full"
mkdir -p -- "$run_dir"
cd -- "$run_dir"
log="$PWD/launch.log"

nohup nextflow run "$repo" -entry trio -profile apptainer,trio_genomewide \
    --container "$sif" \
    --ped "$ped" \
    --joint-vcf "$joint_vcf" \
    --reference-fasta "$reference_fasta" \
    --child-bam "$child_bam" \
    --father-bam "$father_bam" \
    --mother-bam "$mother_bam" \
    --chromosomes chr22 \
    --outdir "$PWD/results" \
    -work-dir "$PWD/work" \
    -resume >> "$log" 2>&1 < /dev/null &
printf 'Nextflow PID %s\nWatch with: tail -f %q\n' "$!" "$log"
