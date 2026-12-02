# Run the checked-in chr22 example

The fixture covers GRCh38 chr22:20,500,000–21,500,000. Download its reference
once, then run the trio workflow:

```bash
docker run --rm --user "$(id -u):$(id -g)" \
  -v "$PWD:/work" -w /work ghcr.io/quinlan-lab/tapestry:dev \
  bash ./trio_dev_data/scripts/trio_dev_data_get_ref.sh trio_dev_data
fixture=trio_dev_data/input
nextflow run . -entry trio -profile docker \
  --ped "$fixture/trio.ped" \
  --joint-vcf "$fixture/CEPH-1463.joint.GRCh38.deepvariant.glnexus.vcf.gz" \
  --reference-fasta "$fixture/chr22.fa" \
  --child-bam "$fixture/NA12879.GRCh38.haplotagged.bam" \
  --father-bam "$fixture/NA12877.GRCh38.haplotagged.bam" \
  --mother-bam "$fixture/NA12878.GRCh38.haplotagged.bam" \
  --chromosomes chr22 --region chr22:20500000-21500000 \
  --outdir trio_dev_data/output/nextflow-trio \
  -resume
```

Once Nextflow finishes, its session and indexed allele-specific CpG tracks are
under `trio_dev_data/output/nextflow-trio/igv/chr22/`. Start the IGV server
locally from the repository root, using the `.venv` installed from
`requirements-dev.txt` (see [development dependencies](dependencies.md)):

```bash
.venv/bin/python src/serve_data_for_igv.py \
  --data-dir trio_dev_data/output/nextflow-trio
```

Keep the server running. In IGV Desktop on the same computer, choose
**File > Load from URL** and paste the session URL printed by the server:

```text
http://127.0.0.1:8000/igv/chr22/trio.xml
```

The XML uses IGV's hg38 reference
and opens at the fixture's full 1 Mb target. To inspect the isolated paternal
crossover, enter `chr22:20950000-20970000` in IGV's locus box. For a different
server port, pass `--port PORT` and use that port in the URL. See
[View in IGV](../README.md#view-in-igv) for track
details and the remote CHPC setup.

Use the same pinned runtime when comparing phasing results. WhatsHap selects
different reads in the Linux/Python 3.11 image and the original macOS/Python
3.13 host fixture: two versus three raw crossover rows. Both retain the isolated
paternal switch at 20,959,352–20,961,970. Tests keep strict expectations for each
runtime. See the [crossover experiments](../analysis/crossover_experiments/README.md)
and [trio methylation analysis](../analysis/nextflow-trio-model/README.md).
