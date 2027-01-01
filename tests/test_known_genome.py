"""Full runs on a small invented genome where the right answer is known by construction.

The genome is random sequence with two spliced genes (PLUSG on the plus strand, MINUSG on
the minus strand) and FOREIGN, a gene that is not in the genome. Each test plants the
off-target sites it needs, so every count and every position can be checked exactly.
"""

import os
import random
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
import pytest

from eFISHent.cleanup import CleanUpOutput

_DEPS = os.path.expanduser("~/.local/efishent/deps/bin")
_PATH = f"{_DEPS}{os.pathsep}{os.environ.get('PATH', '')}"
_TOOLS = ("bowtie2", "bowtie2-build", "jellyfish", "blastn", "makeblastdb")

pytestmark = pytest.mark.skipif(
    not all(shutil.which(tool, path=_PATH) for tool in _TOOLS),
    reason="needs bowtie2, jellyfish and BLAST+",
)

EXONS = [(0, 150), (330, 450), (500, 620), (670, 800)]  # half-open, sense direction
GENE_LENGTH = 800
PLUS_START = 5_000  # 0-based position of PLUSG on chrA
MINUS_START = 15_000  # 0-based position of MINUSG on chrA
PLANT_START = 4_000  # 0-based position on chrB where tests plant off-target sites

# Few candidates, because folding each of them takes most of the time of a run
FAST = ("--min-length", 21, "--max-length", 21, "--min-gc", 45, "--max-gc", 55)


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def random_dna(rng: random.Random, length: int) -> str:
    """Random sequence without runs of 4 equal bases, so most windows make valid probes."""
    seq = ""
    while len(seq) < length:
        base = rng.choice("ACGT")
        if seq[-3:] != base * 3:
            seq += base
    return seq


def splice(gene: str) -> str:
    return "".join(gene[start:end] for start, end in EXONS)


@dataclass
class World:
    """The invented genome; sequences of the genes are in sense direction."""

    path: Path
    chroms: dict[str, str]
    plus: str
    minus: str
    foreign: str

    def plant(self, seq: str, offset: int = 0) -> None:
        """Replace a piece of chrB, far away from both genes, with seq."""
        start = PLANT_START + offset
        chrom = self.chroms["chrB"]
        self.chroms["chrB"] = chrom[:start] + seq + chrom[start + len(seq) :]

    def fasta(self, name: str, records: dict[str, str]) -> Path:
        path = self.path / name
        path.write_text("".join(f">{key}\n{seq}\n" for key, seq in records.items()))
        return path

    def gtf(self, extra: str = "") -> Path:
        lines = []
        for name, start, strand in (
            ("PLUSG", PLUS_START, "+"),
            ("MINUSG", MINUS_START, "-"),
        ):
            ids = f'gene_id "ID_{name}00001"; gene_name "{name}"; gene_biotype "protein_coding";'
            tx = f'{ids} transcript_id "TX_{name}";'
            exons = EXONS
            if strand == "-":
                exons = [(GENE_LENGTH - end, GENE_LENGTH - begin) for begin, end in EXONS]
            rows = [("gene", 0, GENE_LENGTH, ids), ("transcript", 0, GENE_LENGTH, tx)]
            rows += [
                ("exon", begin, end, f'{tx} exon_number "{n}";')
                for n, (begin, end) in enumerate(sorted(exons, reverse=strand == "-"), 1)
            ]
            lines += [
                f"chrA\ttest\t{kind}\t{start + begin + 1}\t{start + end}\t.\t{strand}\t.\t{attrs}"
                for kind, begin, end, attrs in rows
            ]
        path = self.path / "genome.gtf"
        path.write_text("\n".join(lines) + "\n" + extra)
        return path

    def run(self, *args: object, ok: bool = True) -> subprocess.CompletedProcess:
        """Run efishent on this genome in the world's folder."""
        genome = self.fasta("genome.fa", self.chroms)
        cmd = [sys.executable, "-m", "eFISHent", "--reference-genome", genome, "--threads", 1, *args]
        result = subprocess.run(
            [str(part) for part in cmd],
            cwd=self.path,
            env={**os.environ, "PATH": _PATH, "COLUMNS": "200"},
            capture_output=True,
            text=True,
            timeout=300,
        )
        assert (result.returncode == 0) == ok, result.stdout + result.stderr
        return result

    def design(self, name: str, seq: str, *args: object) -> pd.DataFrame:
        """Design probes against seq and return the final probe table."""
        self.run("--sequence-file", self.fasta(f"{name}.fasta", {name: seq}), *FAST, *args)
        (table,) = [f for f in self.path.glob(f"{name}_*.csv") if not f.stem.endswith("_counts")]
        return pd.read_csv(table)

    def analyse(self, name: str, seq: str, targets: dict[str, str], *args: object) -> pd.DataFrame:
        """Analyse one probe against each piece in targets; the report's table by probe name."""
        probes = self.fasta("probes.fasta", {key: revcomp(piece) for key, piece in targets.items()})
        self.run(
            "--sequence-file", self.fasta(f"{name}.fasta", {name: seq}),
            "--analyze-probeset", probes, *args,
        )
        folder = args[args.index("--output-dir") + 1] if "--output-dir" in args else "."
        return pd.read_csv(self.path / folder / "probes_analysis.csv").set_index("name")

    def candidates_after_alignment(self) -> list[str]:
        """Sequences that passed the off-target count (run with --save-intermediates)."""
        (fasta,) = self.path.glob("*_aligned.fasta")
        return fasta.read_text().split("\n")[1::2]


@pytest.fixture
def world(tmp_path) -> World:
    rng = random.Random(1)
    plus, minus = random_dna(rng, GENE_LENGTH), random_dna(rng, GENE_LENGTH)
    chrom_a = random_dna(rng, 25_000)
    for start, seq in ((PLUS_START, plus), (MINUS_START, revcomp(minus))):
        chrom_a = chrom_a[:start] + seq + chrom_a[start + GENE_LENGTH :]
    chroms = {"chrA": chrom_a, "chrB": random_dna(rng, 15_000)}
    return World(tmp_path, chroms, plus, minus, random_dna(rng, 600))


def sites(gene: str, probes: pd.DataFrame) -> list[tuple[int, int]]:
    """Where each probe binds on the sense strand of gene; fails if it binds nowhere."""
    found = []
    for probe in probes["sequence"]:
        start = gene.find(revcomp(probe))
        assert start >= 0, f"{probe} is not complementary to one piece of the gene"
        found.append((start, start + len(probe)))
    return found


def touches_exon(site: tuple[int, int]) -> bool:
    return any(site[0] < end and start < site[1] for start, end in EXONS)


@pytest.mark.parametrize(
    "gene, fasta_is_sense",
    [("plus", True), ("plus", False), ("minus", True), ("minus", False)],
)
def test_intron_probes_bind_only_introns(world, gene, fasta_is_sense):
    """No intron probe may touch an exon or bridge two introns, whatever the strand."""
    sense = getattr(world, gene)
    probes = world.design(
        f"{gene}g".upper(),
        sense if fasta_is_sense else revcomp(sense),
        "--is-plus-strand", fasta_is_sense,
        "--target-regions", "intron",
        "--reference-annotation", world.gtf(),
    )
    assert len(probes) >= 5
    assert [site for site in sites(sense, probes) if touches_exon(site)] == []


def test_intron_probes_avoid_the_exons_of_every_isoform(world):
    """An exon that only a second transcript has is no intron; a retained intron is one."""
    second = (190, 300)
    exons = [second, (450, 620)]
    extra = "".join(
        f'chrA\ttest\texon\t{PLUS_START + start + 1}\t{PLUS_START + end}\t.\t+\t.\t'
        'gene_id "ID_PLUSG00001"; gene_name "PLUSG"; transcript_id "TX_SECOND";\n'
        for start, end in exons
    )
    probes = world.design(
        "PLUSG", world.plus,
        "--target-regions", "intron", "--reference-annotation", world.gtf(extra),
    )
    found = sites(world.plus, probes)
    assert [s for s in found if touches_exon(s) or (s[0] < second[1] and second[0] < s[1])] == []
    assert [s for s in found if 450 <= s[0] < 500]


def test_gene_with_flanks_has_the_same_introns(world):
    chrom = world.chroms["chrA"]
    probes = world.design(
        "PLUSG", chrom[PLUS_START - 60 : PLUS_START + GENE_LENGTH + 40],
        "--target-regions", "intron", "--reference-annotation", world.gtf(),
    )
    assert len(probes) >= 5
    assert [site for site in sites(world.plus, probes) if touches_exon(site)] == []


@pytest.mark.parametrize("piece", ["mRNA", "one exon"])
def test_sequence_without_introns_stops_intron_mode(world, piece):
    """An mRNA (what NCBI returns) must stop the run instead of giving exon probes."""
    seq = splice(world.plus) if piece == "mRNA" else world.plus[: EXONS[0][1]]
    world.run(
        "--sequence-file", world.fasta("PLUSG.fasta", {"PLUSG": seq}),
        "--target-regions", "intron",
        "--reference-annotation", world.gtf(),
        ok=False,
    )
    assert list(world.path.glob("PLUSG_*.csv")) == []


@pytest.mark.parametrize("aligner", ["bowtie2", "bowtie"])
def test_analysis_counts_every_site_of_a_foreign_probe(world, aligner):
    """A foreign gene has no own place in the genome, so each planted site counts."""
    if aligner == "bowtie" and not shutil.which("bowtie", path=_PATH):
        pytest.skip("needs bowtie")
    targets = [world.foreign[start : start + 22] for start in (20, 60, 100)]
    world.plant(targets[1])
    world.plant(targets[2], offset=1_000)
    world.plant(revcomp(targets[2]), offset=2_000)
    probes = world.fasta(
        "probes.fasta", {f"sites{n}": revcomp(seq) for n, seq in enumerate(targets)}
    )
    world.run(
        "--sequence-file", world.fasta("FOREIGN.fasta", {"FOREIGN": world.foreign}),
        "--analyze-probeset", probes,
        "--is-endogenous", False,
        "--aligner", aligner,
    )
    table = pd.read_csv(world.path / "probes_analysis.csv").set_index("name")
    assert table["off_targets"].to_dict() == {"sites0": 0, "sites1": 1, "sites2": 2}


def test_one_chance_hit_does_not_make_a_gene_endogenous(world):
    """A forgotten --is-endogenous False must not hide the site of a foreign probe."""
    site = world.foreign[24:48]
    world.plant(site)
    world.run(
        "--sequence-file", world.fasta("FOREIGN.fasta", {"FOREIGN": world.foreign}),
        "--analyze-probeset", world.fasta("probes.fasta", {"site": revcomp(site)}),
    )
    assert pd.read_csv(world.path / "probes_analysis.csv")["off_targets"].tolist() == [1]


def test_analysis_does_not_count_the_own_site(world):
    """A probe of a gene in the genome has its own site plus the planted ones."""
    mrna = splice(world.plus)
    junction = EXONS[0][1]
    # The last probe binds across an exon junction, so the genome has no own site for it
    targets = [mrna[start : start + 22] for start in (20, 60, junction - 16)]
    world.plant(targets[1])
    world.plant(targets[2], offset=1_000)
    probes = world.fasta(
        "probes.fasta", {f"sites{n}": revcomp(seq) for n, seq in enumerate(targets)}
    )
    world.run(
        "--sequence-file", world.fasta("PLUSG.fasta", {"PLUSG": mrna}),
        "--analyze-probeset", probes,
    )
    table = pd.read_csv(world.path / "probes_analysis.csv").set_index("name")
    assert table["off_targets"].to_dict() == {"sites0": 0, "sites1": 1, "sites2": 1}


def test_junction_probe_has_no_own_site(world):
    """Its hits count: in a full processed copy, which looks like the gene, and in an intron."""
    mrna = splice(world.plus)
    junctions = [150, 270]  # on the mRNA
    targets = {
        "exon": mrna[40:62],
        "copy": mrna[junctions[0] - 11 : junctions[0] + 11],
        "intron": mrna[junctions[1] - 11 : junctions[1] + 11],
    }
    world.plant(mrna)
    inside_intron = PLUS_START + EXONS[1][1] + 15
    chrom = world.chroms["chrA"]
    world.chroms["chrA"] = (
        chrom[:inside_intron] + targets["intron"] + chrom[inside_intron + 22 :]
    )
    table = world.analyse("PLUSG", mrna, targets)
    assert table["off_targets"].to_dict() == {"exon": 1, "copy": 1, "intron": 2}


def test_short_stretches_do_not_make_a_gene_endogenous(world):
    """Two pieces of a foreign gene in the genome are off-targets of their probes."""
    pieces = {"first": world.foreign[100:140], "second": world.foreign[400:440]}
    world.plant(pieces["first"])
    world.plant(pieces["second"], offset=2_000)
    targets = {name: piece[9:31] for name, piece in pieces.items()}
    table = world.analyse("FOREIGN", world.foreign, targets)
    assert table["off_targets"].to_dict() == {"first": 1, "second": 1}


@pytest.mark.parametrize("aligner", ["bowtie2", "bowtie"])
def test_analysis_marks_counts_that_stop_at_the_limit(world, aligner):
    """A probe with more hits than the aligner lists has a lower bound, never 0."""
    if aligner == "bowtie" and not shutil.which("bowtie", path=_PATH):
        pytest.skip("needs bowtie")
    targets = {"often": world.foreign[20:42], "once": world.foreign[100:122]}
    world.plant(targets["once"])
    world.chroms["chrC"] = (targets["often"] + "ACGTTGCA") * 10_005
    table = world.analyse(
        "FOREIGN", world.foreign, targets, "--is-endogenous", False, "--aligner", aligner
    )
    assert table.loc["often", "off_targets"] >= 1_000
    assert table["off_targets_lower_bound"].to_dict() == {"often": True, "once": False}
    assert table.loc["once", "off_targets"] == 1


def test_analysis_ignores_alternative_loci_on_request(world):
    targets = {"exon": world.plus[40:62]}
    world.chroms["chrA_alt"] = world.chroms["chrA"][4_000:7_000]
    args = ("PLUSG", splice(world.plus), targets)
    assert world.analyse(*args)["off_targets"].tolist() == [1]
    assert world.analyse(*args, "--no-alternative-loci", True)["off_targets"].tolist() == [0]


def test_analysis_runs_again_with_other_settings(world):
    """Results lie in the output directory, and no older result stands for a new one."""
    args = ("PLUSG", splice(world.plus), {"exon": world.plus[40:62]}, "--output-dir")
    first = world.analyse(*args, "one")["TM"].tolist()
    assert world.analyse(*args, "two", "--na-concentration", 100)["TM"].tolist() < first
    assert world.analyse(*args, "one", "--na-concentration", 100)["TM"].tolist() < first
    assert list(world.path.glob("probes_analysis*")) == []


@pytest.mark.parametrize("target", ["tagged", "fusion", "circular"])
def test_target_in_pieces_keeps_its_probes(world, target):
    """Every piece binds at its own place, even if the genome has no place for the whole."""
    plus, minus = world.plus[:300], world.minus[:400]
    pieces = {
        "tagged": [plus, "GATTACAGATCCGTAATCGCTAGGCTTAAC", world.plus[300:]],
        "fusion": [plus, minus],
        "circular": [world.plus[400:700], world.plus[100:400]],
    }[target]
    world.design("PLUSG", "".join(pieces), "--max-kmers", 100, "--save-intermediates", True)
    (basic,) = world.path.glob("*_basic.fasta")
    before = {revcomp(probe) for probe in basic.read_text().split("\n")[1::2]}
    after = {revcomp(probe) for probe in world.candidates_after_alignment()}
    for piece in (pieces[0], pieces[-1]):
        inside = {site for site in before if site in piece}
        assert inside
        assert len(inside & after) >= 0.9 * len(inside)  # chance hits remove a few


@pytest.mark.parametrize("length", [30, 100])
def test_design_counts_the_only_site_of_a_junction_probe(world, length):
    """The one place in the genome that such a probe binds is an off-target.

    100 bases stand for a processed pseudogene.
    """
    mrna = splice(world.plus)
    copy = mrna[EXONS[0][1] - length // 2 : EXONS[0][1] + length // 2]
    world.plant(copy)
    world.design("PLUSG", mrna, "--max-kmers", 100, "--save-intermediates", True)
    candidates = world.candidates_after_alignment()
    assert candidates
    assert [probe for probe in candidates if revcomp(probe) in copy] == []


def test_off_target_counts_where_the_own_site_is_ignored(world):
    """An annotated pseudogene on the target's own locus must not excuse a hit elsewhere."""
    mrna = splice(world.plus)
    copy = mrna[:120]
    world.plant(copy)
    pseudogene = (
        f"chrA\ttest\tgene\t{PLUS_START - 50}\t{PLUS_START + 160}\t.\t-\t.\t"
        'gene_id "ID_PSEUDO00001"; gene_name "PSEUDO"; gene_biotype "processed_pseudogene";\n'
    )
    world.design(
        "PLUSG", mrna,
        "--reference-annotation", world.gtf(pseudogene),
        "--max-kmers", 100, "--save-intermediates", True,
    )
    candidates = world.candidates_after_alignment()
    assert candidates
    assert [probe for probe in candidates if revcomp(probe) in copy] == []


def test_alternative_locus_takes_no_probes(world):
    """With --no-alternative-loci a second copy of the locus changes nothing."""
    mrna = splice(world.plus)
    plain = world.design("PLAIN", mrna)
    world.chroms = {"chr1_KI_alt": world.chroms["chrA"][4_000:7_000], **world.chroms}
    for path in world.path.glob("genome*"):
        path.unlink()
    ignored = world.design("PLUSG", mrna, "--no-alternative-loci", True, "--max-kmers", 100)
    assert len(ignored) >= len(plain) > 5


def _copy_gene(length: int) -> str:
    """Annotation of COPYG, a gene of its own on chrB with the first bases of an mRNA."""
    ids = 'gene_id "ID_COPYG00001"; gene_name "COPYG"; transcript_id "TX_COPYG";'
    return "".join(
        f"chrB\ttest\t{kind}\t{PLANT_START + 1}\t{PLANT_START + length}\t.\t+\t.\t{ids}\n"
        for kind in ("gene", "transcript", "exon")
    )


@pytest.mark.parametrize("annotation", [True, False])
def test_identical_transcript_of_another_gene_counts(world, annotation):
    """COPYG shares most of the probes with PLUSG, but it lies elsewhere in the genome."""
    mrna = splice(world.plus)
    shared = 360  # of 520
    world.plant(mrna[:shared])
    transcripts = {"TX_PLUSG": mrna, "TX_COPYG": mrna[:shared], "TX_MINUSG": splice(world.minus)}
    args = ["--reference-transcriptome", world.fasta("transcripts.fa", transcripts)]
    if annotation:
        args += ["--reference-annotation", world.gtf(_copy_gene(shared))]
    found = sites(mrna, world.design("PLUSG", mrna, *args))
    assert found
    assert [site for site in found if site[1] <= shared] == []


def test_look_alike_of_a_target_without_annotation_counts(world):
    """The annotation lacks PLUSG, so the annotated COPYG must not take its place."""
    mrna = splice(world.plus)
    shared = 360
    world.plant(mrna[:shared])
    annotation = world.path / "copy.gtf"
    annotation.write_text(_copy_gene(shared))
    transcripts = {"TX_PLUSG": mrna, "TX_COPYG": mrna[:shared], "TX_MINUSG": splice(world.minus)}
    found = sites(mrna, world.design(
        "PLUSG", mrna,
        "--reference-transcriptome", world.fasta("transcripts.fa", transcripts),
        "--reference-annotation", annotation,
    ))
    assert found
    assert [site for site in found if site[1] <= shared] == []


@pytest.mark.parametrize("strand", ["+", "-"])
def test_one_shared_base_does_not_excuse_a_copy(world, strand):
    """The last base of PLUSG is in an exon of OTHERG, which has a copy in its next exon."""
    mrna = splice(world.plus)
    shared, copy_start = 360, 10_000
    copy = mrna[:shared] if strand == "+" else revcomp(mrna[:shared])
    chrom = world.chroms["chrA"]
    world.chroms["chrA"] = chrom = chrom[:copy_start] + copy + chrom[copy_start + shared :]
    exons = [(PLUS_START + GENE_LENGTH - 1, PLUS_START + 850), (copy_start, copy_start + shared)]
    other = "".join(chrom[start:end] for start, end in exons)
    lines = [
        f"chrA\ttest\texon\t{start + 1}\t{end}\t.\t{strand}\t.\t"
        'gene_id "ID_OTHERG00001"; gene_name "OTHERG"; transcript_id "TX_OTHERG";\n'
        for start, end in exons
    ]
    transcripts = {
        "TX_PLUSG": mrna,
        "TX_OTHERG": other if strand == "+" else revcomp(other),
        "TX_MINUSG": splice(world.minus),
    }
    found = sites(mrna, world.design(
        "PLUSG", mrna,
        "--reference-transcriptome", world.fasta("transcripts.fa", transcripts),
        "--reference-annotation", world.gtf("".join(lines)),
    ))
    assert found
    assert [site for site in found if site[1] <= shared] == []


@pytest.mark.parametrize("gene", ["plus", "minus"])
def test_annotation_shows_the_place_of_a_target_with_a_free_name(world, gene):
    """No transcript has the name of the target, but one lies where the genome has it."""
    mrna = splice(getattr(world, gene))
    transcripts = {"TX_PLUSG": splice(world.plus), "TX_MINUSG": splice(world.minus)}
    probes = world.design(
        "construct", mrna,
        "--reference-transcriptome", world.fasta("transcripts.fa", transcripts),
        "--reference-annotation", world.gtf(),
    )
    assert len(probes) >= 5


def test_transcript_at_the_same_place_is_the_target(world):
    """READG reads through PLUSG: the same RNA under another name is no off-target."""
    mrna = splice(world.plus)
    lines = [
        f"chrA\ttest\texon\t{PLUS_START + start + 1}\t{PLUS_START + end}\t.\t+\t.\t"
        'gene_id "ID_READG00001"; gene_name "READG"; transcript_id "TX_READG";\n'
        for start, end in EXONS[:3]
    ]
    transcripts = {"TX_PLUSG": mrna, "TX_READG": mrna[:390], "TX_MINUSG": splice(world.minus)}
    probes = world.design(
        "PLUSG", mrna,
        "--reference-transcriptome", world.fasta("transcripts.fa", transcripts),
        "--reference-annotation", world.gtf("".join(lines)),
    )
    assert [site for site in sites(mrna, probes) if site[1] <= 390]


def test_target_known_by_its_place_only(world):
    """The sequence has a free name and there is no annotation: this is said, not hidden."""
    mrna = splice(world.plus)
    transcripts = {"TX_1": mrna, "TX_2": splice(world.minus)}
    world.fasta("construct.fasta", {"construct": mrna})
    result = world.run(
        "--sequence-file", "construct.fasta", *FAST,
        "--reference-transcriptome", world.fasta("transcripts.fa", transcripts),
    )
    assert "TX_1" in result.stdout
    assert "--reference-annotation" in result.stdout


@pytest.mark.parametrize("names", [("chrA", "chrB"), ("1", "2")])
def test_genome_check_counts_sites_that_lie_close_together(tmp_path, monkeypatch, names):
    """Two sites 302 bases apart are two, on chromosomes with any name."""
    monkeypatch.setenv("PATH", _PATH)
    rng = random.Random(2)
    site, gap = random_dna(rng, 24), random_dna(rng, 278)
    both_strands = site + random_dna(rng, 60) + revcomp(site)
    genome = {names[0]: random_dna(rng, 2_000) + site + gap + site, names[1]: both_strands}
    database = tmp_path / "genome.fa"
    database.write_text("".join(f">{name}\n{seq}\n" for name, seq in genome.items()))
    subprocess.check_call(
        ["makeblastdb", "-in", database, "-dbtype", "nucl", "-out", database],
        stdout=subprocess.DEVNULL,
    )
    probes = tmp_path / "probes.fa"
    probes.write_text(f">1\n{site}\n")
    assert CleanUpOutput._count_genomic_hits(str(probes), str(database)) == {"1": 4}


@pytest.mark.parametrize("starts", [(998, 1_003), tuple(range(990, 1_026, 5))])
def test_genome_check_counts_every_start_in_a_repeat(tmp_path, monkeypatch, starts):
    """Perfect sites 5 bases apart are as many places for the probe to bind."""
    monkeypatch.setenv("PATH", _PATH)
    rng = random.Random(4)
    unit, length = "GATCC", 25
    repeat = unit * ((starts[-1] - starts[0] + length) // len(unit))
    genome = random_dna(rng, starts[0] - 1) + "A" + repeat + "AA" + random_dna(rng, 1_000)
    database, probes = tmp_path / "genome.fa", tmp_path / "probes.fa"
    database.write_text(f">1\n{genome}\n")
    probes.write_text(f">1\n{repeat[:length]}\n")
    subprocess.check_call(
        ["makeblastdb", "-in", database, "-dbtype", "nucl", "-out", database],
        stdout=subprocess.DEVNULL,
    )
    assert [i for i in range(len(genome)) if genome.startswith(repeat[:length], i)] == list(starts)
    assert CleanUpOutput._count_genomic_hits(str(probes), str(database))["1"] >= len(starts)


@pytest.mark.parametrize("aligner", ["bowtie2", "bowtie"])
def test_analysis_leaves_the_folder_of_the_probes_alone(world, aligner):
    """A file of the user with the name of a scratch file stays, and no scratch file does."""
    if aligner == "bowtie" and not shutil.which("bowtie", path=_PATH):
        pytest.skip("needs bowtie")
    folder = world.path / "mine"
    folder.mkdir()
    probes = folder / "probes.fasta"
    probes.write_text(f">exon\n{revcomp(world.plus[40:62])}\n")
    for name in ("probes.fastq", "probes_analysis.sam", "probes.fasta.bt2.fa"):
        (folder / name).write_text("mine")
    before = {path: path.read_text() for path in folder.iterdir()}
    world.run(
        "--sequence-file", world.fasta("PLUSG.fasta", {"PLUSG": splice(world.plus)}),
        "--analyze-probeset", probes, "--aligner", aligner, "--output-dir", world.path / "out",
    )
    assert {path: path.read_text() for path in folder.iterdir()} == before


def test_report_claims_no_check_that_did_not_run(world):
    """The genome BLAST check is skipped when the transcriptome decides; the report says so."""
    transcripts = {"TX_PLUSG": splice(world.plus), "TX_MINUSG": splice(world.minus)}
    args = [
        "--sequence-file", world.fasta("PLUSG.fasta", {"PLUSG": splice(world.plus)}),
        *FAST,
    ]
    with_genome_check = world.run(*args)
    assert "probes verified" in with_genome_check.stdout
    skipped = world.run(
        *args,
        "--reference-annotation", world.gtf(),
        "--reference-transcriptome", world.fasta("transcripts.fa", transcripts),
    )
    assert "probes verified" not in skipped.stdout
    assert "Not run" in skipped.stdout


@pytest.mark.parametrize("gene", ["plus", "minus"])
@pytest.mark.parametrize("plant_sense", [True, False])
def test_tm_rescue_keeps_no_probe_with_a_stable_off_target(world, gene, plant_sense):
    """--off-target-min-tm may only rescue probes whose off-target would melt.

    Looks at the candidates after the alignment, because a later BLAST check removes most
    of the wrong ones from the final table.
    """
    sense = splice(getattr(world, gene))
    stable, weak = sense[20:120], sense[200:300]
    # Changed bases every 7 nt leave a duplex that melts below 45 degrees
    swap = {"A": "C", "C": "A", "G": "T", "T": "G"}
    weak_copy = "".join(swap[base] if i % 7 == 3 else base for i, base in enumerate(weak))
    for copy, offset in ((stable, 0), (weak_copy, 1_000)):
        world.plant(copy if plant_sense else revcomp(copy), offset)
    world.design(
        f"{gene}g".upper(), sense,
        "--max-kmers", 100, "--off-target-min-tm", 45, "--save-intermediates", True,
    )
    targets = [revcomp(probe) for probe in world.candidates_after_alignment()]
    assert [target for target in targets if target in stable] == []
    assert [target for target in targets if target in weak]


def test_letter_case_of_the_sequence_does_not_matter(world):
    """Soft-masked (lowercase) FASTA files describe the same gene."""
    upper = world.design("UPPER", splice(world.plus), "--filter-low-complexity", True)
    lower = world.design("LOWER", splice(world.plus).lower(), "--filter-low-complexity", True)
    assert lower["sequence"].tolist() == upper["sequence"].tolist()


def test_failed_design_has_a_failing_exit_code(world):
    """Job scripts see only the exit code."""
    gene = world.fasta("GENE.fasta", {"GENE": "AT" * 100})  # no candidate passes the GC filter
    result = world.run("--sequence-file", gene, ok=False)
    assert "No probes remaining" in result.stdout + result.stderr


def test_no_probe_contains_an_unknown_base(world):
    """An N in the target has no complement that can be ordered."""
    seq = splice(world.plus)
    seq = "".join("N" if i % 40 == 30 else base for i, base in enumerate(seq))
    probes = world.design("PLUSG", seq)
    assert len(probes) >= 5
    assert not probes["sequence"].str.upper().str.contains("N").any()


def _count_table(world: World, plus: float, minus: float, anti: float = 0) -> Path:
    path = world.path / "counts.txt"
    path.write_text(f"gene_id\ttpm\nID_PLUSG00001\t{plus}\nID_MINUSG00001\t{minus}\nID_ANTI\t{anti}\n")
    return path


@pytest.mark.parametrize("name", ["PLUSG", "PLUSG_cds"])
def test_own_expression_does_not_remove_probes(world, name):
    """The own site is no off-target, also where an expressed antisense gene overlaps it."""
    antisense = (
        f"chrA\ttest\tgene\t{PLUS_START - 100}\t{PLUS_START + 1_000}\t.\t-\t.\t"
        'gene_id "ID_ANTI"; gene_name "ANTI"; transcript_id "TX_ANTI"; exon_number "1";\n'
    )
    annotation = world.gtf(antisense)
    probes = world.design(
        name,
        splice(world.plus),
        "--reference-annotation", annotation,
        "--encode-count-table", _count_table(world, plus=1000, minus=1, anti=900),
        "--max-expression-percentage", 100,
    )
    assert len(probes) >= 5


def test_expression_filter_removes_hits_in_an_expressed_gene(world):
    """With off-targets allowed, a site in a highly expressed gene still disqualifies."""
    window = (20, 120)
    chrom = world.chroms["chrA"]
    start = MINUS_START + 100
    copy = splice(world.plus)[slice(*window)]
    world.chroms["chrA"] = chrom[:start] + copy + chrom[start + len(copy) :]
    probes = world.design(
        "PLUSG",
        splice(world.plus),
        "--reference-annotation", world.gtf(),
        "--encode-count-table", _count_table(world, plus=1000, minus=900),
        "--max-off-targets", 1,
        "--max-kmers", 100,
        "--max-expression-percentage", 100,
    )
    found = sites(splice(world.plus), probes)
    assert found
    assert not [s for s in found if s[0] >= window[0] and s[1] <= window[1]]


def test_expression_filter_sees_a_gene_inside_an_intron(world):
    """A hit in an expressed gene counts also where that gene lies inside the target."""
    window = (20, 120)
    copy = splice(world.plus)[slice(*window)]
    start = PLUS_START + EXONS[0][1] + 40  # in the first intron
    chrom = world.chroms["chrA"]
    world.chroms["chrA"] = chrom[:start] + copy + chrom[start + len(copy) :]
    nested = (
        f"chrA\ttest\tgene\t{start - 10}\t{start + 110}\t.\t+\t.\t"
        'gene_id "ID_ANTI"; gene_name "NESTED"; transcript_id "TX_N"; exon_number "1";\n'
    )
    probes = world.design(
        "PLUSG",
        splice(world.plus),
        "--reference-annotation", world.gtf(nested),
        "--encode-count-table", _count_table(world, plus=1000, minus=1, anti=900),
        "--max-off-targets", 1,
        "--max-kmers", 100,
        "--max-expression-percentage", 100,
    )
    found = sites(splice(world.plus), probes)
    assert found
    assert not [s for s in found if s[0] >= window[0] and s[1] <= window[1]]


def test_count_table_gives_the_report_an_expression_risk(world):
    """A tab-separated .txt table with versioned IDs works in the report as in the filter."""
    copy = splice(world.plus)[20:120]
    minus = splice(world.minus)
    transcripts = {
        "TX_PLUSG": splice(world.plus),
        "TX_MINUSG": minus[:200] + copy + minus[300:],
    }
    counts = _count_table(world, plus=1, minus=900)
    counts.write_text(counts.read_text().replace("ID_MINUSG00001", "ID_MINUSG00001.3"))
    probes = world.design(
        "PLUSG",
        splice(world.plus),
        "--reference-annotation", world.gtf(),
        "--reference-transcriptome", world.fasta("transcripts.fa", transcripts),
        "--encode-count-table", counts,
        "--max-transcriptome-off-targets", 5,
        "--reject-cross-hybridization", False,
    )
    hits = probes[probes["off_target_genes"].fillna("").str.contains("MINUSG")]
    assert len(hits) > 0
    assert set(hits["expression_risk"]) == {"MINUSG:HIGH(900)"}
