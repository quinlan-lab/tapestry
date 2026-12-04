import os
from contextlib import contextmanager
from pathlib import Path
from typing import TextIO
import polars as pl
import pysam
from util.version_sort import version_sort


# https://samtools.github.io/hts-specs/BEDv1.pdf
# "We recommend that only a single tab (\t) be used as field separator."
# "Comment lines start with # with no horizontal whitespace beforehand. A # appearing anywhere else in a data line is treated as feature data, not a comment."
def write_dataframe_to_bed(df: pl.DataFrame, file_path: str, source: str):
    """
    Writes a Polars DataFrame to a file in BED format.

    The BED format is defined here as:
    1. Fields are separated by tabs.
    2. The header line is prefixed with a '#' character.

    Args:
        df: The Polars DataFrame to be written to disk.
        file_path: The path of the output file.
    """
    with open(file_path, "w") as f:
        # Create the custom header string and write it to the file
        header_string = f"##source='{source}'\n"
        header_string += "#" + "\t".join(df.columns) + "\n"
        f.write(header_string)

        # Write the DataFrame content directly to the file handler,
        # without a header.
        df.write_csv(f, separator='\t', include_header=False)

def write_header(filename, header):
    with open(filename, 'w') as f:
        f.write('\n'.join(header) + '\n')

def write_data(output_dir, df, filename_stem, suffix='bed'):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    df.write_csv(
        output_dir / f"{filename_stem}.{suffix}",         
        separator='\t', 
        include_header=False
    )
    write_header(
        output_dir / f"{filename_stem}.{suffix}.header", 
        header=df.columns
    )

def write_bed(output_dir, df, filename_stem):
    write_data(output_dir, df, filename_stem, suffix='bed')

def write_bedgraph(output_dir, df, filename_stem):
    write_data(output_dir, df, filename_stem, suffix='bedgraph')

def write_bed_and_header(file_path, df):
    file_path = Path(file_path)
    parent_dir = file_path.parent
    file_stem = file_path.stem
    file_suffix = file_path.suffix
    assert file_suffix == ".bed"
    write_bed(parent_dir, df, file_stem)


def write_bit_vector_mismatches_bed(output_dir, df_sites_mismatch, logger, uid=None, parental=None):
    """Write bitvector mismatch sites to BED for later proximity computation.

    Used by both pedigree-wise and trio-wise workflows.
    """
    prefix = f"{uid}." if uid else ""
    suffix = f".{parental}" if parental else ""
    bed = f"{output_dir}/{prefix}bit-vector-sites-mismatches{suffix}.bed"
    write_bed_and_header(bed, df_sites_mismatch)
    logger.info(f"Wrote sites where bit vectors are mismatched to: '{bed}'")
    logger.info("These will be used for later computation of proximity of (all) cpg sites to mismatch sites")


def write_bit_vector_mismatches_vcf(output_dir, df_sites_mismatch, logger, uid=None, parental=None):
    """Write bitvector mismatch sites to VCF for IGV visualization, then compress and index.

    Used by both pedigree-wise and trio-wise workflows.
    """
    prefix = f"{uid}." if uid else ""
    suffix = f".{parental}" if parental else ""
    stem = f"{output_dir}/{prefix}bit-vector-sites-mismatches{suffix}"
    vcf = f"{stem}.vcf"
    write_df_to_vcf(df_sites_mismatch, vcf, uid=uid)

    pysam.tabix_compress(vcf, f"{vcf}.gz", force=True)
    pysam.tabix_index(f"{vcf}.gz", preset="vcf", force=True)
    Path(vcf).unlink()

    logger.info(f"Wrote bit-vector-sites-mismatches (for IGV) to: '{vcf}.gz'")


@contextmanager
def bit_vector_match_status_bed(output_dir, logger, *, uid, parental=None):
    """Write an indexed IGV BED9 track, accepting batches in chromosome order."""
    suffix = f".{parental}" if parental else ""
    bed = Path(output_dir) / f"{uid}.bit-vector-sites-match-status{suffix}.bed"
    compressed = f"{bed}.gz"
    with bed.open("w") as handle:
        # IGV accepts a comment-prefixed track line, which Tabix skips on fetch.
        handle.write("#track itemRgb=On\n")
        yield handle
    pysam.tabix_compress(str(bed), compressed, force=True)
    pysam.tabix_index(compressed, preset="bed", force=True)
    bed.unlink()
    logger.info("Wrote SNV match/mismatch track to '%s'", compressed)


def append_bit_vector_sites(handle: TextIO, sites: pl.DataFrame) -> None:
    """Append sorted one-base BED features with a label and color per SNV."""
    mismatch = pl.col("mismatch")
    status = pl.when(mismatch).then(pl.lit("Mismatch")).otherwise(pl.lit("Match"))
    version_sort(sites).select(
        "chrom", "start", "end",
        pl.concat_str(status, pl.lit(":"), "REF", pl.lit(">"), "ALT").alias("name"),
        pl.lit(0).alias("score"),
        pl.lit(".").alias("strand"),
        pl.col("start").alias("thickStart"),
        pl.col("end").alias("thickEnd"),
        pl.when(mismatch).then(pl.lit("200,35,45")).otherwise(pl.lit("0,128,55")).alias("itemRgb"),
    ).write_csv(handle, separator="\t", include_header=False)


def write_df_to_vcf(df, vcf, uid=None):
    df = df.sort(["chrom", "start", "end"])

    sample = uid if uid else "SAMPLE"
    header = [
        '##fileformat=VCFv4.2',
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + sample
    ]

    with open(vcf, 'w') as f:
        for line in header:
            f.write(line + '\n')

        for row in df.iter_rows(named=True):
            chrom = row['chrom']
            pos = row['start'] + 1  # VCF is 1-based
            id_ = '.'
            ref = row['REF']
            alt = row['ALT']
            qual = '.'
            flt = '.'
            info = '.'
            fmt_keys = '.'
            fmt_vals = '.'
            f.write(f"{chrom}\t{pos}\t{id_}\t{ref}\t{alt}\t{qual}\t{flt}\t{info}\t{fmt_keys}\t{fmt_vals}\n")


def add_bigwig_entries(bigwig, df, label, pb_cpg_tool_mode, chunk_size=100_000):
    """Append one unambiguous value per interval in bounded Python lists."""
    value_column = f"methylation_level_{label}_{pb_cpg_tool_mode}"
    interval_columns = ["chrom", "start", "end"]
    df_bed_graph = (
        df
        .filter(pl.col(value_column).is_not_null())
        .select(interval_columns + [value_column])
        .group_by(interval_columns)
        .agg(
            pl.col(value_column).first().alias(value_column),
            pl.col(value_column).n_unique().alias("_distinct_values"),
        )
        .sort(["chrom", "start", "end"])
    )

    conflicts = df_bed_graph.filter(pl.col("_distinct_values") > 1)
    if not conflicts.is_empty():
        examples = ", ".join(
            f"{chrom}:{start}-{end}"
            for chrom, start, end in conflicts.select(interval_columns)
            .head(5)
            .iter_rows()
        )
        raise ValueError(
            f"Conflicting {label} {pb_cpg_tool_mode} BigWig values at "
            f"{len(conflicts)} interval(s); examples: {examples}"
        )

    df_bed_graph = df_bed_graph.drop("_distinct_values")
    for offset in range(0, len(df_bed_graph), chunk_size):
        chunk = df_bed_graph.slice(offset, chunk_size)
        bigwig.addEntries(
            chunk["chrom"].to_list(),
            chunk["start"].to_list(),
            ends=chunk["end"].to_list(),
            values=chunk[value_column].to_list(),
        )


def write_methylation(df, file_path, source):
    """Write an already sorted methylation dataframe to a bgzipped, indexed BED.

    Input must group rows by chromosome with nondecreasing start coordinates
    within each chromosome. This function preserves row order; it does not sort
    or explicitly validate ordering before tabix indexing. Callers must supply
    natural chromosome order when required by downstream consumers.

    Writes the BED, compresses it with bgzip, and creates a tabix index. The
    original uncompressed file is removed after successful indexing. The
    .sorted.bed.gz suffix is retained for compatibility.

    Returns the root path (without .sorted.bed.gz suffix).
    """
    write_dataframe_to_bed(df, file_path, source)
    root, _suffix = os.path.splitext(file_path)
    compressed = f"{root}.sorted.bed.gz"
    pysam.tabix_compress(file_path, compressed, force=True)
    pysam.tabix_index(compressed, preset="bed", force=True)
    Path(file_path).unlink()

    return root

