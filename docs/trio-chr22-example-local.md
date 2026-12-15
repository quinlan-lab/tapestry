# Run the checked-in chr22 example locally with Docker

Run from the repository root with Docker and Nextflow **24.04.2 or newer**.
CI tests Nextflow **24.04.2** with **Java 17**. Check the version your shell
picks up with `nextflow -version`.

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
  --region chr22:20500000-21500000 \
  --outdir trio_dev_data/output/nextflow-trio \
  -resume
```

To view the results, follow [View in IGV](../README.md#view-in-igv)
using `trio_dev_data/output/nextflow-trio` as the data directory. If the server
and IGV Desktop run on the same machine, skip the SSH tunnel. To inspect the
isolated paternal crossover, zoom to `chr22:20950000-20970000`.

Use the same pinned runtime when comparing phasing results. WhatsHap selects
different reads in the Linux/Python 3.11 image and the original macOS/Python
3.13 host fixture: two versus three raw crossover rows. Both retain the isolated
paternal switch at 20,959,352–20,961,970. Tests keep strict expectations for each
runtime. See the [crossover experiments](../analysis/crossover_experiments/chr22_1mb_fixture/README.md)
and [trio methylation analysis](../analysis/nextflow-trio-model/README.md).
