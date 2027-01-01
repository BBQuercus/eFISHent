"""Map transcript IDs to gene names using GTF annotation files."""

import logging
import os
import re
from collections.abc import Iterable

import pandas as pd

from .off_target_genes import (
    aggregate_off_target_genes as aggregate_off_target_genes,
)
from .off_target_genes import (
    map_transcript_to_gene as map_transcript_to_gene,
)
from .off_target_genes import strip_version

logger = logging.getLogger("custom-logger")

# Cache for transcript-to-gene mapping
_transcript_gene_cache: dict[str, dict[str, str]] = {}


def build_transcript_gene_map(gtf_path: str) -> dict[str, str]:
    """Build a mapping from transcript_id to gene_name using a GTF file.

    Supports Ensembl GTF (gene_name attribute), GENCODE GTF, and
    gffread-generated FASTAs (gene_id in header). Caches results
    per GTF path to avoid re-parsing.

    Args:
        gtf_path: Path to GTF or prepared parquet file.

    Returns:
        Dictionary mapping transcript_id -> gene_name.
    """
    if gtf_path in _transcript_gene_cache:
        return _transcript_gene_cache[gtf_path]

    mapping: dict[str, str] = {}

    # Try parquet first (prepared by indexing.py / PrepareAnnotationFile)
    # PrepareAnnotationFile outputs "{gtf_path}.parq", so check both extensions
    parquet_candidates = []
    if gtf_path.endswith((".parquet", ".parq")):
        parquet_candidates.append(gtf_path)
    else:
        parquet_candidates.append(gtf_path + ".parq")  # PrepareAnnotationFile output
        parquet_candidates.append(os.path.splitext(gtf_path)[0] + ".parquet")

    parquet_path = None
    for candidate in parquet_candidates:
        if os.path.isfile(candidate):
            parquet_path = candidate
            break

    if parquet_path is not None:
        mapping = _parse_parquet_gtf(parquet_path)
    elif os.path.isfile(gtf_path):
        mapping = _parse_raw_gtf(gtf_path)
    else:
        logger.warning(f"GTF file not found: {gtf_path}")

    _transcript_gene_cache[gtf_path] = mapping
    logger.debug(f"Built transcript->gene mapping with {len(mapping)} entries")
    return mapping


def transcripts_at_locus(
    candidates: list[str], target_ids: set[str], gtf_path: str
) -> set[str]:
    """Find the candidates that share exon bases with the target's transcripts.

    Without an exon of target_ids in the annotation (the sequence file can have a free
    name), the first annotated candidate stands for the target.
    """
    from .indexing import read_annotation

    wanted = {strip_version(name).lower() for name in [*target_ids, *candidates]}
    df = read_annotation(
        _prepared_annotation(gtf_path),
        ["feature", "transcript_id", "seqname", "start", "end"],
    )
    df = df[df["feature"] == "exon"]
    ids = {name: strip_version(str(name)).lower() for name in df["transcript_id"].unique()}
    df = df[df["transcript_id"].isin([name for name, key in ids.items() if key in wanted])]
    exons: dict[str, list[tuple[str, int, int]]] = {}
    for name, *exon in zip(df["transcript_id"], df["seqname"], df["start"], df["end"]):
        exons.setdefault(ids[name], []).append(tuple(exon))

    keys = {name: strip_version(name).lower() for name in candidates}
    target = [exon for name in target_ids for exon in exons.get(strip_version(name).lower(), [])]
    if not target:
        target = next((exons[key] for key in keys.values() if key in exons), [])
    return {
        name
        for name, key in keys.items()
        if any(
            chrom == other and start <= other_end and other_start <= end
            for chrom, start, end in exons.get(key, [])
            for other, other_start, other_end in target
        )
    }


def _prepared_annotation(gtf_path: str) -> str:
    """Path of the prepared parquet annotation; prepares it if it is missing."""
    path = gtf_path if gtf_path.endswith((".parquet", ".parq")) else gtf_path + ".parq"
    if not os.path.isfile(path):
        from .indexing import PrepareAnnotationFile

        PrepareAnnotationFile().prepare_gtf_file(gtf_path, path)
    return path


def _transcript_map(pairs: Iterable[tuple[str, str]]) -> dict[str, str]:
    """Map transcript IDs to gene names.

    Versioned IDs (ENST00000123456.1 -> gene) are also mapped without version,
    unless transcripts of several genes share that name.
    """
    mapping = {tid: gname for tid, gname in pairs if tid and gname}
    genes_of: dict[str, set[str]] = {}
    for tid, gname in mapping.items():
        genes_of.setdefault(strip_version(tid), set()).add(gname)
    unversioned = {base: genes.pop() for base, genes in genes_of.items() if len(genes) == 1}
    return unversioned | mapping


def _string_pairs(df: pd.DataFrame, key_col: str, value_col: str) -> list[tuple[str, str]]:
    """Unique non-null (key, value) pairs of two columns, as strings."""
    pairs = df[[key_col, value_col]].dropna().drop_duplicates()
    return [(str(row[key_col]), str(row[value_col])) for _, row in pairs.iterrows()]


def _parse_parquet_gtf(parquet_path: str) -> dict[str, str]:
    """Parse a parquet-formatted GTF file for transcript->gene mapping."""
    from .indexing import read_annotation

    df = read_annotation(parquet_path, ["transcript_id", "gene_id", "gene_name"])
    mapping: dict[str, str] = {}
    columns = set(df.columns)

    name_col = "gene_name" if "gene_name" in columns else "gene_id"
    if {"gene_id", "gene_name"} <= columns:
        # Many annotated genes have no name; their transcripts go by the gene ID
        df["gene_name"] = df["gene_name"].astype(object).fillna(df["gene_id"].astype(object))
    if {"transcript_id", name_col} <= columns:
        mapping = _transcript_map(_string_pairs(df, "transcript_id", name_col))

    # Also build gene_id -> gene_name mapping
    if {"gene_id", "gene_name"} <= columns:
        for gid, gname in _string_pairs(df, "gene_id", "gene_name"):
            if gid and gname and gid != gname:
                mapping[gid] = mapping[strip_version(gid)] = gname

    return mapping


def _transcript_and_gene(attrs: str) -> tuple[str, str] | None:
    """Extract transcript_id and gene_name (preferred) or gene_id from GTF attributes."""
    tid_match = re.search(r'transcript_id "([^"]+)"', attrs)
    if not tid_match:
        return None
    gene_match = re.search(r'gene_name "([^"]+)"', attrs) or re.search(
        r'gene_id "([^"]+)"', attrs
    )
    if not gene_match:
        return None
    return tid_match.group(1), gene_match.group(1)


def _parse_raw_gtf(gtf_path: str) -> dict[str, str]:
    """Parse a raw GTF file for transcript->gene mapping."""
    import gzip

    pairs = []

    opener = gzip.open if gtf_path.endswith(".gz") else open
    with opener(gtf_path, "rt") as f:  # type: ignore
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            pair = _transcript_and_gene(fields[8])
            if pair is not None:
                pairs.append(pair)

    return _transcript_map(pairs)
