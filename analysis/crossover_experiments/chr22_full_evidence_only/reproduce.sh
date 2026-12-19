#!/usr/bin/env bash
# Offline reproduction from the prior session's indexed caches and captures.
set -euo pipefail
code=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
repo=$(cd "$code/../../.." && pwd)
saved="$repo/trio_dev_data/output/chr22_full_evidence_only"
python="${CHR22_PYTHON:-$repo/.venv/bin/python}"

if [[ $# -lt 1 || $# -gt 2 || (${2:-} != "" && ${2:-} != --full) ]]; then
    echo "Usage: bash $0 DEC11_ARTIFACT_DIRECTORY [--full]" >&2
    exit 2
fi
dec11=$(cd "$1" && pwd)
out=$(mktemp -d "$saved/reproduction.XXXXXX")
echo "Output directory: $out"

export POLARS_MAX_THREADS=4 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH="$code:$repo/src:$repo/src/util"
cd "$repo"
"$python" "$code/exact/test_compare.py" -v >"$out/fixture-exact.log" 2>&1
"$python" "$code/test_compare.py" -v >"$out/fixture-revised.log" 2>&1
for test in audit_whatshap_crossovers_by_reads trio_hap_map infer_trio_crossovers; do
    MPLCONFIGDIR="$out/mplconfig" "$python" -m unittest discover -s tests -p "test_$test.py" -v >"$out/fixture-$test.log" 2>&1
done

(
    cd "$out"
    "$python" "$repo/src/report_whatshap_crossovers.py" --chromosome chr22 \
        --input "$saved/chr22.recombination.txt" --tsv raw-crossovers.tsv --bed raw-crossovers.bed
    "$python" "$repo/src/infer_trio_crossovers.py" \
        --paternal "$saved/paternal.hap-map.tsv" --maternal "$saved/maternal.hap-map.tsv"
    cmp raw-crossovers.tsv "$saved/chr22.crossovers.tsv"
    cmp inferred-crossovers.tsv "$saved/inferred-crossovers.tsv"
    cmp merged-hap-map.tsv "$saved/merged-hap-map.tsv"
    "$python" "$code/segdup_overlap.py" raw-crossovers.tsv inferred-crossovers.tsv \
        "$dec11/chr22-segmental-duplication-pairs.tsv" chr22-crossover-overlap.tsv
)
cmp "$out/chr22-crossover-overlap.tsv" "$dec11/chr22-crossover-overlap.tsv"

for stage in stage3 stage3_markers; do
    mkdir "$out/$stage"
    ln -s "$saved/$stage/cache" "$out/$stage/cache"
    (
        cd "$out/$stage"
        if [[ $stage == stage3 ]]; then
            export PYTHONPATH="$code/exact:$PYTHONPATH"
            scripts="$code/exact"
        else
            scripts="$code/markers"
        fi
        "$python" -m benchmark >benchmark.log 2>&1
        "$python" "$scripts/verify.py" >verify.log 2>&1
        "$python" "$scripts/metrics.py" >metrics.log 2>&1
        for file in holdout.tsv controls.tsv metrics.tsv blocks.tsv; do
            cmp "$file" "$saved/$stage/$file"
        done
        for file in runs/*/*.tsv runs/*/*/*.tsv; do
            cmp "$file" "$saved/$stage/$file"
        done
        "$python" - "$saved/$stage" <<'PYQC'
import json
from pathlib import Path
import sys


def qc(path):
    data = json.loads(path.read_text())
    inputs = data["inputs_sha256"]
    # Preserve the PED content hash while allowing the rerun's absolute path.
    ped, = [key for key in inputs if Path(key).name == "ceph1463.ped"]
    inputs["ceph1463.ped"] = inputs.pop(ped)
    return data


for path in Path("runs").glob("*/audit/filter.qc.json"):
    if qc(path) != qc(Path(sys.argv[1]) / path):
        raise SystemExit(f"Audit QC differs for {path}")
PYQC
    )
done

cd "$out/stage3_markers"
for script in tags changes check_results; do
    "$python" "$code/markers/$script.py" >"$script.log" 2>&1
done
cmp comparison.tsv "$saved/stage3_markers/comparison.tsv"
cmp tag-check.tsv "$saved/stage3_markers/tag-check.tsv"

measure_haplotags() {
    local mode=$1
    shift
    "$python" "$code/haplotags/measure.py" "$out/stage3_markers" "$saved/hp_pilot/cache" \
        "$out/haplotag-$mode" "$@" | tee "$out/haplotag-$mode.log"
    for file in sampled-markers.tsv sampled-windows.tsv; do
        cmp "$out/haplotag-$mode/$file" "$saved/hp_pilot/$file"
    done
}
measure_haplotags all
measure_haplotags pilot --pilot
grep -qx 'Candidates with disagreement: 30/42' "$out/haplotag-all.log"
grep -qx 'Unique parent-marker observations: 971/8415' "$out/haplotag-all.log"
grep -qx 'Background observations: 242/26418' "$out/haplotag-all.log"
for file in candidate-anchors.tsv candidates.tsv; do
    cmp "$out/haplotag-pilot/$file" "$saved/hp_pilot/$file"
done

mkdir "$out/phasing-marker-comparison"
(
    cd "$out/phasing-marker-comparison"
    for script in count_markers compare_density reconstruct_whatshap_counts; do
        "$python" "$code/phasing/$script.py"
    done
    for file in *.tsv; do cmp "$file" "$saved/phasing-marker-comparison/$file"; done
)

mkdir correction
for file in window.bam window.bam.bai check; do
    ln -s "$saved/stage3_markers/correction/$file" "correction/$file"
done
(
    cd correction
    "$python" "$code/markers/correction/retag.py" retagged original >retag.log 2>&1
)

# Verify the cached captures and rebuild the gallery even if Docker is unavailable.
"$python" "$code/markers/candidate_summary.py" "$out/stage3" "$out/stage3_markers" \
    "$out/stage3_markers/candidate-summary.tsv" --correction correction/check/window.tsv
cmp candidate-summary.tsv "$saved/stage3_markers/candidate-summary.tsv"

cd "$out"
ln -s "$saved/chr22.crossovers.tsv" .
mkdir -p igv_candidate_snapshots/review
(
    cd igv_candidate_snapshots
    original="$saved/igv_candidate_snapshots"
    for file in trio.xml trio.display.vcf.gz trio.display.vcf.gz.tbi; do
        ln -s "$original/$file" .
    done
    "$python" "$code/igv/prepare.py"
    cmp snapshot-index.tsv "$original/snapshot-index.tsv"
    ln -s "$original/images" .
    "$python" "$code/igv/gallery.py"
    "$python" "$code/igv/verify.py"
    for file in interpretations.tsv index.html; do cmp "$file" "$original/$file"; done
    "$python" "$code/igv/check_coordinates.py" all.batch "$original/rendered-coordinates.tsv" \
        --saved-manual-checks
    cd review
    "$python" "$code/igv/check_clusters.py"
    cmp joint-molecules.tsv "$original/review/joint-molecules.tsv"
    "$python" "$code/igv/check_deletion.py" "$out/stage3_markers/cache/mom.haplotagged.bam" >deletion.tsv
    diff -u <(printf 'deletion_at_left\t209\nright_G\t266\nstarts_after_left\t57\n') deletion.tsv
)

if [[ ${2:-} == --full ]]; then
    cd "$out/stage3_markers"
    baseline="$out/stage3_markers/correction/retagged"
    docker run --pull=never --rm --network none --platform linux/amd64 \
        -v "$baseline:/work" -w /work --entrypoint aligned_bam_to_cpg_scores \
        ghcr.io/quinlan-lab/tapestry:dev --bam original.bam --output-prefix original \
        --threads 4 --min-coverage 10 --min-mapq 1 --pileup-mode model >baseline-regeneration.log 2>&1
    "$python" "$code/full.py" >full.log 2>&1
    "$python" "$code/markers/summarize.py" >summarize.log
    cmp outcomes.tsv "$saved/stage3_markers/outcomes.tsv"
    for hap in 1 2; do
        diff -u <(gzip -dc "$baseline/original.hap$hap.bed.gz") \
            <(gzip -dc "correction/check/original.hap$hap.bed.gz")
    done
    for run in 2 4 6; do
        corrected="full/$run-evidence/correction"
        cmp "$corrected/window.tsv" correction/check/window.tsv
        for hap in 1 2; do
            diff -u <(gzip -dc "$corrected/corrected.hap$hap.bed.gz") \
                <(gzip -dc "correction/check/corrected.hap$hap.bed.gz")
        done
    done
fi
echo "Verified reproduction: $out"
