#!/bin/bash

# Archived site-specific wrapper; see docs/legacy_shell/README.md.
# Run from the repository root. Current workflows use main.nf.

# Usage:
#   Production:        ./docs/legacy_shell/phase_meth_to_parent_haps.sh
#   Dev mode:          ./docs/legacy_shell/phase_meth_to_parent_haps.sh --dev-dir trio_dev_data
#   Skip methylation:  ./docs/legacy_shell/phase_meth_to_parent_haps.sh --skip-methylation
#     (produce only hap-map blocks and bit-vector mismatch sites from the
#      WhatsHap output; does not need aligned_bam_to_cpg_scores.sh to have run)

source src/util/logging.sh
source src/util/trio_ped.sh

DEV_DIR=""
SKIP_METHYLATION=""

usage() {
    cat <<EOF
Usage: $0 [--dev-dir <DEV_DATA_DIR>] [--skip-methylation]

Phase methylation to parent haplotypes for the trio defined in the ped file.

Options:
  -d, --dev-dir <DEV_DATA_DIR>  Read from and write to the given dev data dir
                                instead of the production paths.
      --skip-methylation        Produce only hap-map blocks and bit-vector
                                mismatch sites from the WhatsHap output; does
                                not need aligned_bam_to_cpg_scores.sh to have run.
  -h, --help                    Show this help message and exit.
EOF
}

# --- Argument Parsing ---
while [[ "$#" -gt 0 ]]; do
    case $1 in
        --dev-dir|-d)
            DEV_DIR="${2%/}"
            shift 2
            ;;
        --skip-methylation)
            SKIP_METHYLATION="--skip-methylation"
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            echo "Error: Unknown parameter: $1" >&2
            usage >&2
            exit 1
            ;;
    esac
done

# --- Default Configurations (Production) ---
trio_ped="trio.ped"  # production trio ped, committed to this repo

# INPUT DIRS
pedmec_phasing_dir="/scratch/ucgd/lustre-labs/quinlan/data-shared/pedmec-phasing" # output dir of run-whatshap.sh
meth_count_dir="/scratch/ucgd/lustre-labs/quinlan/data-shared/dna-methylation/CEPH1463.GRCh38.hifi.count.pedmec-phased" # output dir of aligned_bam_to_cpg_scores.sh in count mode
meth_model_dir="/scratch/ucgd/lustre-labs/quinlan/data-shared/dna-methylation/CEPH1463.GRCh38.hifi.model.pedmec-phased" # output dir of aligned_bam_to_cpg_scores.sh in model mode

# OUTPUT DIRS
output_dir="/scratch/ucgd/lustre-labs/quinlan/data-shared/dna-methylation/CEPH1463.GRCh38.hifi.parent-phased" # output dir of phase_meth_to_parent_haps.py

# --- Optional Dev Data Overrides ---
if [ -n "$DEV_DIR" ]; then
    log_info "DEV MODE ENABLED: Reading from and writing to ${DEV_DIR}"

    trio_ped="${DEV_DIR}/input/trio.ped"

    # INPUT DIRS
    pedmec_phasing_dir="${DEV_DIR}/output/pedmec-phasing" # output dir of run-whatshap.sh
    meth_dir="${DEV_DIR}/output/dna-methylation"
    meth_count_dir="${meth_dir}/CEPH1463.GRCh38.hifi.count.pedmec-phased" # output dir of aligned_bam_to_cpg_scores.sh in count mode
    meth_model_dir="${meth_dir}/CEPH1463.GRCh38.hifi.model.pedmec-phased" # output dir of aligned_bam_to_cpg_scores.sh in model mode

    # OUTPUT DIRS
    output_dir="${meth_dir}/CEPH1463.GRCh38.hifi.parent-phased" # output dir of phase_meth_to_parent_haps.py
fi

# INPUT FILES
vcf_pedmec_phased="${pedmec_phasing_dir}/CEPH-1463.joint.GRCh38.deepvariant.glnexus.phased.vcf.gz" # pedmec-phased trio VCF from run-whatshap.sh

blocks_tsv() {
    echo "${pedmec_phasing_dir}/CEPH-1463.joint.GRCh38.deepvariant.glnexus.phased.${1}.blocks.tsv" # pedmec-phasing blocks TSV from run-whatshap.sh
}

meth_bed() {
    # Usage: meth_bed <mode> <uid> <hap>
    local mode="$1" uid="$2" hap="$3"
    if [ "$mode" = "count" ]; then
        echo "${meth_count_dir}/${uid}.GRCh38.haplotagged.${hap}.bed.gz" # bed file of count-based methylation from aligned_bam_to_cpg_scores.sh
    else
        echo "${meth_model_dir}/${uid}.GRCh38.haplotagged.${hap}.bed.gz" # bed file of model-based methylation from aligned_bam_to_cpg_scores.sh
    fi
}

# --- Derive trio sample IDs from the ped file (kept in sync with the ped, not hardcoded) ---
read_trio_ids "$trio_ped"

log_info "Phasing methylation to parent haplotypes for trio: ${kid_id}, ${dad_id}, ${mom_id}"

mkdir -p "${output_dir}"

PYTHONPATH=src:src/util .venv/bin/python src/phase_meth_to_parent_haps.py \
    --kid_id "$kid_id" \
    --dad_id "$dad_id" \
    --mom_id "$mom_id" \
    --vcf_pedmec_phased "$vcf_pedmec_phased" \
    --blocks_tsv_kid "$(blocks_tsv "$kid_id")" \
    --blocks_tsv_dad "$(blocks_tsv "$dad_id")" \
    --blocks_tsv_mom "$(blocks_tsv "$mom_id")" \
    --bed_meth_count_hap1_kid "$(meth_bed count "$kid_id" hap1)" \
    --bed_meth_count_hap2_kid "$(meth_bed count "$kid_id" hap2)" \
    --bed_meth_model_hap1_kid "$(meth_bed model "$kid_id" hap1)" \
    --bed_meth_model_hap2_kid "$(meth_bed model "$kid_id" hap2)" \
    --bed_meth_count_hap1_dad "$(meth_bed count "$dad_id" hap1)" \
    --bed_meth_count_hap2_dad "$(meth_bed count "$dad_id" hap2)" \
    --bed_meth_model_hap1_dad "$(meth_bed model "$dad_id" hap1)" \
    --bed_meth_model_hap2_dad "$(meth_bed model "$dad_id" hap2)" \
    --bed_meth_count_hap1_mom "$(meth_bed count "$mom_id" hap1)" \
    --bed_meth_count_hap2_mom "$(meth_bed count "$mom_id" hap2)" \
    --bed_meth_model_hap1_mom "$(meth_bed model "$mom_id" hap1)" \
    --bed_meth_model_hap2_mom "$(meth_bed model "$mom_id" hap2)" \
    --output_dir "$output_dir" \
    ${SKIP_METHYLATION}

log_info "Done phasing methylation to parent haplotypes"
