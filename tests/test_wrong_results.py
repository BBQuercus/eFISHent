"""Small cases, each with one right answer, for the steps that choose, count and report probes."""

import contextvars
import copy
import random
import threading
from concurrent.futures import ThreadPoolExecutor
from unittest.mock import patch

import Bio.Seq
import Bio.SeqIO
import Bio.SeqRecord
import luigi
import pandas as pd
import pysam
import pytest

from eFISHent import accessibility, updates
from eFISHent.alignment import AlignProbeCandidates
from eFISHent.analyze import AnalyzeProbeset
from eFISHent.basic_filtering import compute_off_target_tm
from eFISHent.cleanup import CleanUpOutput
from eFISHent.completion_report import _format_recommendation_breakdown
from eFISHent.config import ProbeConfig
from eFISHent.gene_annotation import build_transcript_gene_map, read_transcripts
from eFISHent.indexing import PrepareAnnotationFile
from eFISHent.off_target_genes import aggregate_off_target_genes
from eFISHent.off_target_report import OffTargetReportMixin
from eFISHent.optimization import OptimizeProbeCoverage, is_binding
from eFISHent.own_site import (
    Transcript,
    find_loci,
    find_own_sites,
    find_own_transcript_hits,
    tile_target,
)
from eFISHent.region_selection import RegionSelectionMixin
from eFISHent.util import create_data_table


def _record(seq: str, start: int, number: int = 1) -> Bio.SeqRecord.SeqRecord:
    return Bio.SeqRecord.SeqRecord(Bio.Seq.Seq(seq), id=f"candidate-{number}-{start}")


def _optimizer(records, spacing: int) -> OptimizeProbeCoverage:
    """Task with the table that OptimizeProbeCoverage.run makes of its candidates."""
    task = OptimizeProbeCoverage()
    task.df = create_data_table(records)
    task.df["end"] += spacing
    return task


# Melting temperatures at the default salt: BALANCED about 50 °C, HOT far above it.
BALANCED = "ACTGACTGATCGTACGATGCA"
HOT = "GCGGCCGCGGCGCCGGCGGCC"


@pytest.mark.parametrize("spacing", [2, 10])
@pytest.mark.parametrize("too_close", [True, False])
def test_tm_swap_keeps_the_spacing_to_the_right(spacing, too_close):
    """A better Tm is no reason to move a probe nearer to its neighbour than --spacing."""
    length, neighbour = len(BALANCED), 200
    better = neighbour - length - (spacing - 1 if too_close else spacing + 1)
    records = [
        _record(BALANCED, 100, 1),
        _record(HOT, better - 8, 2),
        _record(BALANCED, neighbour, 3),
        _record(BALANCED, better, 4),
    ]
    task = _optimizer(records, spacing)
    with patch.object(ProbeConfig, "spacing", spacing):
        chosen = task.refine_tm_uniformity([r.id for r in records[:3]], records)
    assert (records[3].id in chosen) == (not too_close)


def test_tm_swap_respects_the_probe_similarity_limit():
    """A probe that would stick to another chosen probe is no better alternative."""
    sticky = str(Bio.Seq.Seq(BALANCED).reverse_complement())
    records = [
        _record(BALANCED, 100, 1),
        _record(HOT, 200, 2),
        _record("CATTGACCGTAAGTCCATGAC", 300, 3),
        _record(sticky, 201, 4),
    ]
    assert is_binding(BALANCED, sticky, 0.8)
    task = _optimizer(records, spacing=2)
    with patch.object(ProbeConfig, "sequence_similarity", 80):
        chosen = task.refine_tm_uniformity([r.id for r in records[:3]], records)
    assert records[3].id not in chosen


def test_similarity_filter_removes_the_probe_that_binds():
    """The gap filler appends probes at the end, so order is not position."""
    sticky = str(Bio.Seq.Seq(BALANCED).reverse_complement())
    other = "CATTGACCGTAAGTCCATGAC"
    records = [_record(BALANCED, 0, 1), _record(sticky, 50, 2), _record(other, 100, 3)]
    task = _optimizer(records, spacing=2)
    kept = task.filter_binding_probes([records[0].id, records[2].id, records[1].id], 0.8)
    assert sorted(kept) == [records[0].id, records[2].id]


def test_overlapping_probes_share_a_block_of_the_optimal_method():
    """Blocks are solved on their own, so probes that overlap must not be in two blocks."""
    records = [_record("A" * 25, 0, 1), _record("A" * 21, 1, 2), _record("A" * 21, 25, 3)]
    task = _optimizer(records, spacing=2)

    class InlinePool:
        def __init__(self, _threads):
            self.map = lambda function, values: [function(value) for value in values]

        def __enter__(self):
            return self

        def __exit__(self, *_):
            return None

    with (
        patch("eFISHent.optimization.multiprocessing.Pool", InlinePool),
        patch("eFISHent.optimization.optimal_model", lambda df, _limit: list(df["name"])),
    ):
        task.run_optimal(1, 1)
    assert task.df["block"].nunique() == 1


def test_summary_counts_flagged_probes():
    table = pd.DataFrame(
        {"recommendation": ["PASS", "FLAG(low_quality)", "FLAG(low_quality,many_off_targets)", "FAIL"]}
    )
    text = _format_recommendation_breakdown(table)
    assert "1 PASS" in text and "2 FLAG" in text and "1 FAIL" in text


def _hits(*subjects: str) -> pd.DataFrame:
    return pd.DataFrame(
        {"qseqid": "p", "sseqid": subjects, "pident": 100.0, "length": 21, "mismatch": 0}
    )


@pytest.mark.parametrize("target", ["homo_sapiens_actb", "ACTB_cds", "ACTB"])
def test_report_hides_only_hits_of_the_target(target):
    mapping = {"ENST0000012": "TP53", "ENST0000034": "ACTB"}
    result = aggregate_off_target_genes(_hits("ENST0000012", "ENST0000034"), mapping, target)
    assert result["p"]["off_target_genes"] == "TP53(1)"


def test_report_shows_hits_that_only_look_like_the_target():
    """ENST...12 is not "ACTB exon 2", and a GFP reporter for MYC does not make MYC the target."""
    mapping = {"ENST0000012": "TP53", "ENST0000034": "MYC"}
    exon = aggregate_off_target_genes(_hits("ENST0000012"), mapping, "ACTB_exon_2")
    reporter = aggregate_off_target_genes(_hits("ENST0000034"), mapping, "MYC_GFP")
    assert exon["p"]["off_target_genes"] == "TP53(1)"
    assert reporter["p"]["off_target_genes"] == "MYC(1)"


def test_worm_isoforms_belong_to_the_target():
    hits = _hits("T07A9.9a.1", "T07A9.9b.1", "T07A9.91.1")
    result = aggregate_off_target_genes(hits, {}, "T07A9.9")
    assert result["p"]["off_target_genes"] == "T07A9.91.1(1)"


def test_report_knows_the_target_by_its_ensembl_id():
    mapping = {"ENST0000012": "TP53", "ENST0000034": "ACTB", "ENSG000007": "ACTB"}
    result = aggregate_off_target_genes(
        _hits("ENST0000012", "ENST0000034"), mapping, "ENSG000007"
    )
    assert result["p"]["off_target_genes"] == "TP53(1)"


def test_transcripts_of_unnamed_genes_have_a_gene(tmp_path):
    """Annotated genes without a name go by their ID."""
    gtf = tmp_path / "genes.gtf"
    gtf.write_text(
        '1\tx\texon\t1\t9\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene_name "NAMED";\n'
        '1\tx\texon\t1\t9\t.\t+\t.\tgene_id "G2"; transcript_id "T2";\n'
    )
    PrepareAnnotationFile().prepare_gtf_file(str(gtf), f"{gtf}.parq")
    mapping = build_transcript_gene_map(str(gtf))
    assert mapping["T1"] == "NAMED"
    assert mapping["T2"] == "G2"


def test_ids_with_a_dot_inside_stay_apart(tmp_path):
    """Yeast genes like SPAC212.01c and SPAC212.06c are neighbours, not versions."""
    genes = ("SPAC212.01c", "SPAC212.02", "SPAC212.06c")
    gtf = tmp_path / "genes.gtf"
    gtf.write_text("".join(
        f'I\tx\texon\t1\t9\t.\t+\t.\tgene_id "{gene}"; transcript_id "{gene}.1";\n' for gene in genes
    ) + 'I\tx\texon\t1\t9\t.\t+\t.\tgene_id "ENSG00000000001.2"; transcript_id "ENST00000000001.4"; gene_name "NAMED";\n')
    PrepareAnnotationFile().prepare_gtf_file(str(gtf), f"{gtf}.parq")
    mapping = build_transcript_gene_map(str(gtf))
    assert [mapping[f"{gene}.1"] for gene in genes] == list(genes)
    assert "SPAC212" not in mapping
    assert mapping["ENST00000000001"] == mapping["ENSG00000000001"] == "NAMED"
    counts = tmp_path / "counts.csv"
    counts.write_text("gene,tpm\nSPAC212.01c,900\nSPAC212.02,3\nSPAC212.99,7\nENSG00000000001.7,5\n")
    expression = OffTargetReportMixin()._load_gene_expression(str(counts), str(gtf))
    assert (expression["SPAC212.01c"], expression["SPAC212.02"]) == (900, 3)
    assert expression["NAMED"] == 5


def revcomp(seq: str) -> str:
    return str(Bio.Seq.Seq(seq).reverse_complement())


GENE = "".join(random.Random(5).choices("ACGT", k=400))


def _sam(*hits: tuple[str, int, str, int]) -> pd.DataFrame:
    rows = [{"qname": q, "flag": flag, "rname": "1", "pos": pos, "cigar": cigar}
            for q, pos, cigar, flag in hits]
    return pd.DataFrame(rows)


@pytest.mark.parametrize("strand", ["+", "-"])
def test_own_site_lies_in_order_with_the_gene(strand):
    """Exons 0-200 and 200-400 with a 1 kb intron; a clipped hit starts before its position."""
    end = 10_000  # one past the gene on the minus strand
    def hit(name, start, length, clip=0, shift=0):
        begin = 5_000 + start + (1_000 if start >= 200 else 0) + shift
        if strand == "-":
            begin = end - (begin - 5_000) - length
        cigar = f"{clip}S{length - clip}M" if clip else f"{length}M"
        return name, begin + clip + 1, cigar, 0 if strand == "+" else 16

    tiles = [hit(name, int(name), 24) for name in tile_target(GENE)
             if int(name) <= 176 or int(name) >= 200]
    # A processed copy of a part of the gene elsewhere on the chromosome
    copy = [(name, 90_000 + int(name), "24M", 0) for name in tile_target(GENE)
            if 120 <= int(name) <= 260]
    loci = find_loci(_sam(*tiles, *copy), GENE)
    probes = {"exon": GENE[50:71], "clipped": GENE[230:270], "junction": GENE[190:211]}
    hits = _sam(
        hit("exon", 50, 21), ("exon", 40_000, "21M", 0),
        hit("clipped", 230, 40, shift=300), hit("clipped", 230, 40, clip=8),
        ("junction", 90_191, "21M", 0),
    )
    assert find_own_sites(hits, probes, GENE, loci).tolist() == [True, False, False, True, False]


def test_processed_copy_does_not_win_against_its_gene():
    """The gene has no hits for tiles across its 7 junctions, the copy none for a changed piece."""
    junctions = range(50, 400, 50)
    tiles = [int(name) for name in tile_target(GENE)]
    copy = [(str(t), 90_001 + t, "24M", 0) for t in tiles if not 180 < t + 24 <= 260]
    gene = [(str(t), 5_001 + t + t // 50 * 1_000, "24M", 0) for t in tiles
            if not any(t < j < t + 24 for j in junctions)]
    assert len(copy) > len(gene)
    hits = pd.concat([_sam(*copy).assign(rname="2"), _sam(*gene)], ignore_index=True)
    assert find_loci(hits, GENE)[0].tiles[0].chrom == "1"


def test_probe_that_misses_one_of_two_equal_loci_has_no_own_site():
    """The target can come from either place, whatever the order of the aligner's rows."""
    places = {"1": 5_001, "2": 90_001}
    tiles = pd.concat([_sam(*((name, pos + int(name), "24M", 0) for name in tile_target(GENE)))
                       .assign(rname=chrom) for chrom, pos in places.items()], ignore_index=True)
    probes = {"both": GENE[50:71], "one": GENE[100:121]}
    hits = _sam(("both", 90_051, "21M", 0), ("both", 5_051, "21M", 0), ("one", 90_101, "21M", 0))
    hits["rname"] = ["2", "1", "2"]
    for rows in (tiles, tiles[::-1]):
        own = find_own_sites(hits, probes, GENE, find_loci(rows, GENE))
        assert own.tolist() == [False, True, False]


def test_probe_with_a_mismatch_keeps_its_own_site():
    tiles = _sam(*((name, 5_001 + int(name), "24M", 0) for name in tile_target(GENE)))
    loci = find_loci(tiles, GENE)
    swapped = "A" if GENE[60] != "A" else "C"
    probe = GENE[50:60] + swapped + GENE[61:71]
    antisense = str(Bio.Seq.Seq(GENE[50:71]).reverse_complement())
    hits = _sam(("a", 5_051, "21M", 0), ("b", 5_051, "21M", 16))
    assert find_own_sites(hits, {"a": probe, "b": antisense}, GENE, loci).all()


def _tiles_in(genome: str, target: str) -> pd.DataFrame:
    """Every place of every tile of target on the plus strand of genome."""
    return _sam(*(
        (name, at + 1, f"{len(tile)}M", 0)
        for name, tile in tile_target(target).items()
        for at in range(len(genome)) if genome.startswith(tile, at)
    ))


@pytest.mark.parametrize("first", [0, 1])
@pytest.mark.parametrize("inserted", [False, True])
def test_coordinate_chooses_between_two_sites_close_together(first, inserted):
    """Sites at 100 and 105: the tiles say 100, or both where the genome has 5 bases more."""
    genome = GENE[:110] + "ACGTA" * inserted + GENE[110:]
    hits = _sam(("p", 101, "21M", 0), ("p", 106, "21M", 0)).iloc[[first, 1 - first]].reset_index(drop=True)
    own = find_own_sites(hits, {"p": GENE[100:121]}, GENE, find_loci(_tiles_in(genome, GENE), GENE))
    assert hits.loc[own, "pos"].tolist() == ([] if inserted else [101])


def _own_transcript_hits(genome, exons, target, probe, places, named=()):
    """Which hits of a probe are the target's own RNA; READ lies on the plus strand of genome.

    places are the transcript, the first base from 0, if there is a gap, and how many of
    the probe's bases match if it is not all 21 (those on the 5' side of the transcript).
    """
    target, probe = revcomp(target), revcomp(probe)
    step = {name: revcomp(tile) for name, tile in tile_target(target).items()}
    loci = find_loci(_sam(*(
        (name, at + 1, "24M", 16) for name, tile in step.items()
        for at in range(len(genome)) if genome.startswith(tile, at)
    )), target)
    hits = pd.DataFrame(
        [("p", name, 22 - sum(part or [21]), 21, at + sum(part or [21]), at + 1, gaps)
         for name, at, gaps, *part in places],
        columns=["qseqid", "sseqid", "qstart", "qend", "sstart", "send", "gapopen"],
    )
    return find_own_transcript_hits(
        hits, {"p": probe}, target, loci, {"READ": Transcript.from_exons("1", "+", exons)},
        list(named),
    ).tolist()


SPACER = "".join(random.Random(7).choices("ACGT", k=1_000))


@pytest.mark.parametrize("doubt", [None, "named elsewhere", "named unclear", "two equal loci", "gap"])
def test_transcript_of_another_name_needs_proof(doubt):
    """READ has the bases of the gene at its own place and a copy of 100 of them after that."""
    genome = SPACER + GENE + SPACER + GENE[:100] + SPACER
    if doubt == "two equal loci":
        genome += GENE
    named = {
        "named elsewhere": [Transcript.from_exons("1", "+", [(2_001, 2_300)])],
        "named unclear": [None],
    }
    own = _own_transcript_hits(
        genome, [(1_001, 1_400), (2_401, 2_500)], GENE, GENE[50:71],
        [("READ", 50, doubt == "gap"), ("READ", 450, 0), ("OTHER", 50, 0)], named.get(doubt, ()),
    )
    assert own == [doubt is None, False, False]


@pytest.mark.parametrize("start, length", [(195, 24), (197, 24), (195, 36), (205, 36), (210, 36)])
@pytest.mark.parametrize("second_in_transcript", [True, False])
def test_tandem_duplication_has_no_own_place(start, length, second_in_transcript):
    """The genome has a piece of the target twice in a row, so nothing tells the two apart."""
    end = 195 + length
    genome = SPACER + GENE[:end] + GENE[195:] + SPACER
    places = [("READ", start, 0)] + [("READ", start + length, 0)] * second_in_transcript
    end = 1_400 + length if second_in_transcript else 1_000 + end
    own = _own_transcript_hits(genome, [(1_001, end)], GENE, GENE[start : start + 21], places)
    assert not any(own)


def test_junction_probe_keeps_its_transcript():
    """Half of the probe lies before an intron and half behind it: that is one place."""
    genome = SPACER + GENE[:200] + SPACER + GENE[200:] + SPACER
    exons = [(1_001, 1_200), (2_201, 2_400)]
    assert _own_transcript_hits(genome, exons, GENE, GENE[190:211], [("READ", 190, 0)]) == [True]


@pytest.mark.parametrize("has_name", [True, False])
def test_retained_intron_is_not_the_exon_path(has_name):
    """The intron begins like the next exon, so READ has all 21 bases, but 11 in the intron."""
    genome = SPACER + GENE[:211] + SPACER + GENE[200:] + SPACER
    spliced = Transcript.from_exons("1", "+", [(1_001, 1_200), (2_212, 2_411)])
    places = [("READ", 190, 0), ("READ", 179, 0)]
    own = _own_transcript_hits(
        genome, [(1_001, 2_411)], GENE, GENE[190:211], places[:1], [spliced] * has_name)
    assert own == [False]
    # A probe that ends before the intron is at its own place, if the exon path is known
    own = _own_transcript_hits(
        genome, [(1_001, 2_411)], GENE, GENE[179:200], places[1:], [spliced] * has_name)
    assert own == [has_name]


def test_partial_hit_on_the_exon_path_is_own():
    """18 bases on the first exon; the intron ends with 14 of these 18 bases."""
    similar = list(GENE[182:200])
    for i in (3, 7, 11, 15):
        similar[i] = "A" if similar[i] != "A" else "C"
    genome = SPACER + GENE[:200] + SPACER + "".join(similar) + GENE[200:] + SPACER
    spliced = Transcript.from_exons("1", "+", [(1_001, 1_200), (2_219, 2_418)])
    hits = [("READ", 182, 0, 18), ("READ", 183, 0, 18)]
    exons = [(1_001, 1_400)]
    assert _own_transcript_hits(genome, exons, GENE, GENE[182:203], hits, [spliced]) == [True, False]


@pytest.mark.parametrize("strand, is_known", [("+", True), ("-", True), (".", False), ("?", False)])
def test_transcript_without_a_strand_is_not_resolved(tmp_path, strand, is_known):
    gtf = tmp_path / "a.gtf"
    gtf.write_text(f'1\tx\texon\t11\t20\t.\t{strand}\t.\tgene_id "G"; transcript_id "T";\n')
    found = read_transcripts(["T", "MISSING"], str(gtf))
    assert list(found) == ["T"]
    assert (found["T"] is not None) == is_known


def test_order_of_the_annotation_does_not_choose_the_introns():
    """Two transcripts with two exons each, and each keeps the intron of the other."""
    a = [("A", 1, 100), ("A", 201, 500)]
    b = [("B", 1, 300), ("B", 401, 500)]
    spans = [
        sorted(RegionSelectionMixin._exon_spans(
            pd.DataFrame(rows, columns=["transcript_id", "start", "end"])))
        for rows in (a + b, b + a)
    ]
    assert spans[0] == spans[1]


@pytest.mark.parametrize("clip", [0, 4])
@pytest.mark.parametrize("reverse", [False, True])
def test_tm_of_an_off_target_uses_the_aligned_bases(tmp_path, clip, reverse):
    """SAM gives the place of the first aligned base and the sequence along the genome."""
    genome = tmp_path / "genome.fa"
    genome.write_text(f">1\n{GENE}\n")
    place = GENE[100:125]
    probe = str(Bio.Seq.Seq(place[:clip]).complement()) + place[clip:]
    hit = pd.Series({"flag": 16 if reverse else 0, "rname": "1", "pos": 101 + clip,
                     "cigar": f"{clip}S{25 - clip}M" if clip else "25M", "seq": probe})
    task = AlignProbeCandidates()
    task.off_target_min_tm = 40
    assert task._is_significant_off_target(pysam.FastaFile(str(genome)), hit, 390, 10)


@pytest.mark.parametrize("cigar", ["10M1D15M", "10M1I14M"])
def test_off_target_with_a_bulge_counts_in_the_tm_filter(tmp_path, cigar):
    """24 or 25 paired bases with one extra base in a strand are a stable duplex."""
    genome = tmp_path / "genome.fa"
    genome.write_text(f">1\n{GENE}\n")
    probe = GENE[100:110] + (GENE[111:126] if "D" in cigar else "T" + GENE[110:124])
    hit = pd.Series({"flag": 0, "rname": "1", "pos": 101, "cigar": cigar, "seq": probe})
    task = AlignProbeCandidates.separate()
    task.off_target_min_tm = 40
    assert task._is_significant_off_target(pysam.FastaFile(str(genome)), hit, 390, 10)


def test_tm_rescue_counts_a_site_that_binds_better_than_the_own_one(tmp_path):
    """The own site has a mismatch and melts first; only the other one counts."""
    place = GENE[100:125]
    own = place[:12] + str(Bio.Seq.Seq(place[12]).complement()) + place[13:]
    genome = tmp_path / "genome.fa"
    genome.write_text(f">1\n{GENE[:100]}{own}{GENE[125:]}\n>2\n{GENE}\n")
    hits = pd.DataFrame({"qname": "p", "flag": "0", "rname": ["1", "2"], "pos": "101",
                         "cigar": "25M", "seq": place})
    na, formamide = ProbeConfig().na_concentration, ProbeConfig().formamide_concentration
    melting = [compute_off_target_tm(place, seq, na, formamide) for seq in (own, place)]
    assert melting[0] < melting[1]
    task = AlignProbeCandidates()
    task.max_off_targets, task.off_target_min_tm = 0, sum(melting) / 2
    with patch("eFISHent.off_target_genome.GeneralConfig") as config:
        config.return_value.reference_genome = str(genome)
        assert task.filter_thermodynamic_off_targets(hits[:0], hits).empty


@pytest.mark.parametrize("first", [0, 1])
def test_tm_rescue_counts_a_stable_site_beside_the_own_one(tmp_path, first):
    """In a repeat of 5 bases the next site overlaps the own one and binds better."""
    target = GENE[:100] + "GATCC" * 6 + GENE[130:]
    probe = target[100:125]
    genome = target[:102] + "A" + target[103:]
    for name, seq in (("genome", genome), ("target", target), ("probes", probe)):
        (tmp_path / f"{name}.fa").write_text(f">{'1' if name == 'genome' else 'p'}\n{seq}\n")
    hits = pd.DataFrame({"qname": "p", "flag": "0", "rname": "1", "pos": ["101", "106"],
                         "cigar": "25M", "seq": probe}).iloc[[first, 1 - first]].reset_index(drop=True)
    na, formamide = ProbeConfig().na_concentration, ProbeConfig().formamide_concentration
    melting = [compute_off_target_tm(probe, genome[i : i + 25], na, formamide) for i in (100, 105)]
    assert melting[0] < melting[1]
    task = copy.copy(AlignProbeCandidates())
    task.fname_target, task.fname_fasta = str(tmp_path / "target.fa"), str(tmp_path / "probes.fa")
    task.is_endogenous, task._all_hits = True, None
    task._loci = find_loci(_tiles_in(genome, target), target)
    task.max_off_targets, task.off_target_min_tm = 0, sum(melting) / 2
    with patch("eFISHent.off_target_genome.GeneralConfig") as config:
        config.return_value.reference_genome = str(tmp_path / "genome.fa")
        assert task.filter_thermodynamic_off_targets(hits[:0], hits).empty


_FULL = (101, "21M", True)


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("first", [0, 1])
@pytest.mark.parametrize(
    "deleted, rows",
    [
        # Beside the full alignment, no other one takes its place
        *((0, [_FULL, (101, cigar, False)]) for cigar in (
            "3S18M", "3H18M", "2H1S18M", "18M3S", "18M3H", "9M1I11M", "10M1D11M", "3S15M3S")),
        (0, [_FULL, (104, "3S18M", False)]),
        (0, [_FULL, (104, "3H18M", False)]),
        (0, [(101, "9=1X11=", True), (104, "3H18M", False)]),
        # A clipped alignment alone, and beside one that only has its position
        (0, [(104, "3H18M", True), (104, "21M", False)]),
        (0, [(104, "3S18M", True), (104, "18M3S", False)]),
        (0, [(101, "18M3H", True), (98, "21M", False)]),
        (0, [(104, "3S15M3S", True), (101, "9M1I11M", False)]),
        # The target lacks a base of the genome: the gap is at the own place
        (1, [(101, "10M1D11M", True), (101, "9M1I11M", False)]),
        (1, [(101, "10M1D11M", False), (101, "21M", False)]),
    ],
)
def test_shape_of_an_alignment_tells_its_place(tmp_path, strand, first, deleted, rows):
    """Each row is POS, CIGAR and if it is the own site of a probe of bases 101 to 121."""
    target = GENE[:110] + GENE[110 + deleted:]
    genome, probe = GENE, target[100:121]
    if strand == "-":  # the same picture, with a target that reads the other way
        target, probe = revcomp(target), revcomp(probe)
    (tmp_path / "target.fa").write_text(f">t\n{target}\n")
    (tmp_path / "probes.fa").write_text(f">p\n{probe}\n")
    tiles = _tiles_in(genome, target) if strand == "+" else _sam(*(
        (name, at + 1, "24M", 16) for name, tile in tile_target(target).items()
        for at in range(len(genome)) if genome.startswith(revcomp(tile), at)))
    flag = 0 if strand == "+" else 16
    hits = _sam(*(("p", pos, cigar, flag) for pos, cigar, _ in rows)).iloc[[first, 1 - first]]
    task = AlignProbeCandidates.separate()
    task.fname_target, task.fname_fasta = str(tmp_path / "target.fa"), str(tmp_path / "probes.fa")
    task.is_endogenous, task._loci = True, find_loci(tiles, target)
    for frame in (hits, hits.reset_index(drop=True)):
        is_own = task._own_sites(frame)
        assert set(zip(frame.loc[is_own, "pos"], frame.loc[is_own, "cigar"])) == {
            (pos, cigar) for pos, cigar, own in rows if own}


@pytest.mark.parametrize("in_threads", [False, True])
def test_analyses_in_one_process_do_not_share_their_state(tmp_path, in_threads):
    """Two genes, each with one probe that binds only its own gene."""
    other = "".join(random.Random(6).choices("ACGT", k=400))
    genome = GENE + "T" * 50 + other
    barrier = threading.Barrier(2 if in_threads else 1, timeout=10)
    probe_file = contextvars.ContextVar("probe_file")

    def align(task, threads):
        """Find all perfect places; both analyses have written their probes before one reads."""
        barrier.wait()
        rows = [f"{r.id}\t0\t1\t{at + 1}\t255\t{len(r)}M\t*\t0\t0\t{r.seq}\t{'I' * len(r)}\tNM:i:0"
                for r in Bio.SeqIO.parse(task.fname_fasta, "fasta")
                for at in range(len(genome)) if genome.startswith(str(r.seq), at)]
        with open(task.fname_sam, "w") as f:
            f.write("\n".join([f"@SQ\tSN:1\tLN:{len(genome)}", *rows]) + "\n")
        barrier.wait()

    def analyse(name, target):
        folder = tmp_path / name
        folder.mkdir()
        (folder / "probes.fa").write_text(f">{name}\n{target[100:121]}\n")
        (folder / "target.fa").write_text(f">{name}\n{target}\n")
        probe_file.set(str(folder / "probes.fa"))
        analysis = copy.copy(AnalyzeProbeset())
        analysis.input = lambda: {"sequence": luigi.LocalTarget(str(folder / "target.fa"))}
        table = analysis._compute_off_targets(pd.DataFrame({"name": [name]}))
        return dict(zip(table["name"], table["off_targets"]))

    with (
        patch("eFISHent.analyze.RunConfig") as run_config,
        patch("eFISHent.analyze.SequenceConfig") as sequence_config,
        patch("eFISHent.analyze.util.get_genome_name", return_value="genome"),
        patch.object(AlignProbeCandidates, "align_probes", align),
        patch.object(AlignProbeCandidates, "align_probes_bowtie2", align),
    ):
        type(run_config.return_value).analyze_probeset = property(lambda _: probe_file.get())
        sequence_config.return_value.is_endogenous = True
        genes = {"a": GENE, "b": other}
        with ThreadPoolExecutor(2 if in_threads else 1) as pool:
            assert list(pool.map(analyse, genes, genes.values())) == [{"a": 0}, {"b": 0}]


def test_genome_check_counts_places_and_not_alignments(tmp_path):
    """Exact counts from given BLAST rows, where a real search adds shorter alignments."""
    starts = {"close": [998, 1_003], "row": range(990, 1_026, 5), "once": [500]}
    rows = [(name, "1", 100, 25, 0, 0, 1, 25, at, at + 24, 25)
            for name, places in starts.items() for at in places]
    rows += [
        ("once", "1", 100, 22, 0, 0, 4, 25, 503, 524, 25),  # the same place, 3 bases shorter
        ("once", "1", 100, 25, 0, 0, 1, 25, 524, 500, 25),  # the other strand
        ("once", "1", 100, 19, 0, 0, 1, 19, 700, 718, 25),  # less than 80 % of the probe
    ]
    with patch("eFISHent.genome_verification.subprocess.check_call") as blast:
        blast.side_effect = lambda args, **_: pd.DataFrame(rows).to_csv(
            args[args.index("-out") + 1], sep="\t", header=False, index=False)
        counts = CleanUpOutput._count_genomic_hits("probes.fa", "genome")
    assert counts == {"close": 2, "row": 8, "once": 2}


@pytest.mark.parametrize("pos, masked", [(77, False), (78, True), (101, True), (102, False)])
def test_repeat_mask_uses_the_positions_of_dustmasker(pos, masked):
    """A hit of 24 bases and the mask 100 - 100: both count from 0 there, SAM from 1."""
    task = AlignProbeCandidates()
    hit = pd.DataFrame({"rname": ["1"], "pos": [str(pos)], "seq": [GENE[:24]]})
    with (
        patch("eFISHent.off_target_genome.shutil.which", return_value="dustmasker"),
        patch.object(task, "_run_dustmasker"),
        patch.object(task, "_load_masked_intervals", return_value={"1": ([100], [100])}),
    ):
        assert task.filter_masked_off_targets(hit).empty == masked


def test_accessibility_folds_the_rna_and_not_the_probe_strand():
    """A stem of G-U pairs exists in the RNA only; its complement (C-A) cannot pair."""
    stem, loop = "GGUUGGGUUGGGUUG", "GAAAACAAAAG"
    partner = "UGAUUUGAUUUGAUU"  # pairs with stem partly through G-U
    rna = ("AACAACAACA" + stem + loop + partner + "AACAACAACA").replace("U", "T")
    template = str(Bio.Seq.Seq(rna).reverse_complement())
    start = template.index(str(Bio.Seq.Seq(stem.replace("U", "T")).reverse_complement()))
    table = pd.DataFrame({"start": [start], "end": [start + len(stem)]})
    expected = accessibility.fold_sequence(rna)
    if expected is None:
        pytest.skip("needs the Fold binary")
    unpaired = expected[10 : 10 + len(stem)].count(".") / len(stem)
    antisense = accessibility.fold_sequence(template)[::-1][10 : 10 + len(stem)].count(".")
    assert antisense / len(stem) != unpaired  # otherwise this test proves nothing
    score = accessibility.compute_accessibility_scores(table, template).iloc[0]
    assert score == pytest.approx(unpaired, abs=1e-3)


def test_update_runs_the_installer_with_bash(tmp_path, capsys):
    """install.sh is a bash script; plain sh (dash on Debian) stops at its first lines."""
    script = tmp_path / "install.sh"
    script.write_text(f'set -euo pipefail\n[[ "$1" == --deps-only ]]\ntouch {tmp_path}/ran\n')
    updates._run_install_script(["cat", str(script)], tmp_path)
    assert (tmp_path / "ran").exists()
    assert "issues" not in capsys.readouterr().out


def test_printed_install_commands_use_bash(tmp_path, capsys):
    updates._update_dependencies(tmp_path / "missing")
    nothing = {"jellyfish": {"found": False, "needed_for": "k-mers"}}
    with patch.object(updates, "check_all_dependencies", return_value=nothing):
        updates._print_dependency_summary()
    commands = [line for line in capsys.readouterr().out.splitlines() if "curl" in line]
    assert len(commands) == 2
    assert all(line.endswith("| bash") for line in commands)


def test_repeat_mask_finds_chromosomes_with_a_description(tmp_path):
    """Ensembl headers go on after the name; the aligner only reports the name."""
    intervals = tmp_path / "mask.intervals"
    intervals.write_text(">1 dna:chromosome chromosome:GRCh38:1:1:248956422:1 REF\n12 - 48\n")
    assert AlignProbeCandidates._load_masked_intervals(str(intervals)) == {"1": ([12], [48])}
