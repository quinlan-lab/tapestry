"""End-to-end test for the model-only founder-phasing command."""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pyBigWig
import pysam


def _bgzip(path: Path, text: str, preset: str) -> Path:
    plain = path.with_suffix("")
    plain.write_text(text, encoding="utf-8")
    pysam.tabix_compress(str(plain), str(path), force=True)
    pysam.tabix_index(str(path), preset=preset, force=True)
    plain.unlink()
    return path


class FounderPhasingCliTests(unittest.TestCase):
    def test_model_only_cli_publishes_founder_and_mismatch_outputs(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            read_vcf = _bgzip(
                root / "child.vcf.gz",
                "##fileformat=VCFv4.2\n"
                "##contig=<ID=chr1,length=20>\n"
                "##contig=<ID=chr2,length=20>\n"
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCHILD\n"
                "chr1\t2\t.\tC\tT\t50\tPASS\t.\tGT:PS\t0|1:2\n"
                "chr1\t6\t.\tA\tG\t50\tPASS\t.\tGT:PS\t0|1:2\n"
                "chr1\t8\t.\tG\tA\t50\tPASS\t.\tGT:PS\t1|0:2\n"
                "chr2\t4\t.\tG\tA\t50\tPASS\t.\tGT:PS\t1|0:2\n",
                "vcf",
            )
            inheritance_vcf = _bgzip(
                root / "inheritance.vcf.gz",
                "##fileformat=VCFv4.2\n"
                "##contig=<ID=chr1,length=20>\n"
                "##contig=<ID=chr2,length=20>\n"
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tFATHER\tMOTHER\tCHILD\n"
                "chr1\t2\t.\tC\tT\t50\tPASS\t.\tGT\t0/0\t1/1\t0|1\n"
                "chr1\t6\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t1/1\t0|1\n"
                "chr1\t8\t.\tG\tA\t50\tPASS\t.\tGT\t0/0\t1/1\t0|1\n"
                "chr2\t4\t.\tG\tA\t50\tPASS\t.\tGT\t0/0\t1/1\t0|1\n",
                "vcf",
            )
            blocks = root / "blocks.tsv"
            blocks.write_text(
                "source_block_index\tsample_name\tphase_block_id\tchrom\tstart\tend\tnum_variants\n"
                "0\tCHILD\t2\tchr1\t1\t20\t3\n"
                "1\tCHILD\t2\tchr2\t1\t20\t1\n",
                encoding="utf-8",
            )
            iht = root / "family.iht.txt"
            iht.write_text(
                "#chrom start end FATHER MOTHER CHILD marker_count len markers\n"
                "chr1 0 20 0/1 2/3 0|2 1 20 marker\n"
                "chr2 0 20 0/1 2/3 1|3 1 20 marker\n",
                encoding="utf-8",
            )
            beds = []
            for haplotype, score in (("hap1", 80), ("hap2", 20)):
                beds.append(
                    _bgzip(
                        root / f"{haplotype}.bed.gz",
                        "##pileup-mode=model\n"
                        "##min-coverage=10\n"
                        "#chrom\tbegin\tend\tmod_score\ttype\tcov\n"
                        f"chr1\t1\t2\t{score}\tCG\t12\n"
                        f"chr2\t3\t4\t{score - 10}\tCG\t12\n",
                        "bed",
                    )
                )
            fai = root / "reference.fa.fai"
            fai.write_text(
                "chr1\t20\t6\t20\t21\n"
                "chr2\t20\t32\t20\t21\n",
                encoding="utf-8",
            )
            output = root / "output"
            command = [
                sys.executable,
                str(Path(__file__).resolve().parents[1] / "src" / "phase_meth_to_founder_haps.py"),
                "--uid",
                "CHILD",
                "--vcf_read_phased",
                str(read_vcf),
                "--tsv_read_phase_blocks",
                str(blocks),
                "--vcf_iht_phased",
                str(inheritance_vcf),
                "--txt_iht_blocks",
                str(iht),
                "--bed_meth_model_hap1",
                str(beds[0]),
                "--bed_meth_model_hap2",
                str(beds[1]),
                "--reference_fai",
                str(fai),
                "--reference_name",
                "GRCh38",
                "--regions",
                "chr2,chr1",
                "--output_dir",
                str(output),
            ]
            environment = os.environ.copy()
            source = str(Path(__file__).resolve().parents[1] / "src")
            environment["PYTHONPATH"] = f"{source}:{source}/util"
            completed = subprocess.run(
                command, check=False, env=environment, capture_output=True, text=True
            )
            self.assertEqual(completed.returncode, 0, completed.stderr)

            qc = json.loads((output / "CHILD.phasing-qc.json").read_text(encoding="utf-8"))
            self.assertEqual(qc["status"], "complete")
            self.assertEqual(qc["enabled_modes"], ["model"])
            self.assertEqual(qc["hap_map_blocks"], 2)
            self.assertEqual(qc["informative_sites"], 4)
            self.assertEqual(qc["mismatch_sites"], 1)
            self.assertFalse(list(output.glob("*.bit-vector-sites-mismatches.*")))
            with pysam.TabixFile(str(output / "CHILD.bit-vector-sites-match-status.bed.gz")) as track:
                self.assertEqual(list(track.contigs), ["chr1", "chr2"])
                self.assertEqual(list(track.fetch("chr1")), [
                    "chr1\t1\t2\tMatch:C>T\t0\t.\t1\t2\t0,128,55",
                    "chr1\t5\t6\tMatch:A>G\t0\t.\t5\t6\t0,128,55",
                    "chr1\t7\t8\tMismatch:G>A\t0\t.\t7\t8\t200,35,45",
                ])
                self.assertEqual(list(track.fetch("chr2")), ["chr2\t3\t4\tMatch:G>A\t0\t.\t3\t4\t0,128,55"])
            self.assertTrue((output / "CHILD.dna-methylation.bed").is_file())
            hap_map_rows = [
                line.split("\t")
                for line in (output / "CHILD.hap-map-blocks.bed")
                .read_text(encoding="utf-8")
                .splitlines()
            ]
            self.assertEqual(
                [(row[0], row[3], row[4]) for row in hap_map_rows],
                [("chr1", "0_hap1", "2_hap2"), ("chr2", "1_hap2", "3_hap1")],
            )
            with pyBigWig.open(
                str(output / "CHILD.dna-methylation.pat.model.GRCh38.bw")
            ) as bigwig:
                self.assertAlmostEqual(bigwig.values("chr1", 1, 2)[0], 0.8)
                self.assertAlmostEqual(bigwig.values("chr2", 3, 4)[0], 0.1)

            no_bigwig_output = root / "output-no-bigwig"
            no_bigwig_command = command[:-1] + [
                str(no_bigwig_output), "--no-bigwig", "--legacy-mismatch-outputs",
            ]
            completed = subprocess.run(
                no_bigwig_command,
                check=False,
                env=environment,
                capture_output=True,
                text=True,
            )
            self.assertEqual(completed.returncode, 0, completed.stderr)
            self.assertFalse(list(no_bigwig_output.glob("*.bw")))
            self.assertTrue((no_bigwig_output / "CHILD.phasing-qc.json").is_file())
            self.assertFalse(list(no_bigwig_output.glob("*.bit-vector-sites-match-status.*")))
            self.assertTrue((no_bigwig_output / "CHILD.bit-vector-sites-mismatches.vcf.gz.tbi").is_file())
            self.assertEqual(
                (no_bigwig_output / "CHILD.bit-vector-sites-mismatches.bed").read_text(),
                "chr1\t7\t8\tG\tA\n",
            )


if __name__ == "__main__":
    unittest.main()
