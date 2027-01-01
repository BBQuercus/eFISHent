"""Off-target filters for alignments based on the reference genome sequence."""

import bisect
import copy
import logging
import os
import re
import shutil
import subprocess
import tempfile

import Bio.Seq
import Bio.SeqIO
import pandas as pd
import pysam

from . import constants, util
from .basic_filtering import compute_off_target_tm
from .config import GeneralConfig, ProbeConfig
from .console import warn
from .own_site import Locus, find_loci, find_own_sites, is_in_genome, tile_target


class GenomeOffTargetFilterMixin:
    """Filter alignment hits by repeat masking and off-target duplex stability.

    Mixed into AlignProbeCandidates, which provides the filter settings.
    """

    logger = logging.getLogger("custom-logger")
    is_endogenous: bool
    max_off_targets: int
    off_target_min_tm: float
    fname_fasta: str
    fname_target: str = ""  # target sequence in the direction of the probes
    no_alternative_loci: bool = False
    _all_hits: pd.DataFrame | None = None  # before hits in repeats, pseudogenes, ... go
    _loci: list[Locus] | None = None  # places of the target in the genome, best first

    def _run_dustmasker(self) -> str:
        """Run dustmasker on the reference genome and cache results."""
        genome = os.path.abspath(GeneralConfig().reference_genome)
        output_path = os.path.join(
            util.get_output_dir(),
            f"{util.get_gene_name()}_dustmasker.intervals",
        )
        if os.path.isfile(output_path):
            self.logger.debug(f"Using cached dustmasker output: {output_path}")
            return output_path

        from .console import spinner

        with spinner("Identifying repetitive regions (dustmasker)..."):
            subprocess.check_call(
                [
                    "dustmasker",
                    "-in", genome,
                    "-outfmt", "interval",
                    "-out", output_path,
                ],
                stdout=subprocess.DEVNULL,
                stderr=subprocess.STDOUT,
            )
        return output_path

    @staticmethod
    def _load_masked_intervals(path: str) -> dict:
        """Parse dustmasker interval output into sorted interval lookup.

        Returns dict of {chrom: (sorted_starts, sorted_ends)}.
        """
        masked = {}
        current_chrom = None
        starts, ends = [], []

        with open(path) as f:
            for line in f:
                line = line.strip()
                if line.startswith(">"):
                    if current_chrom and starts:
                        masked[current_chrom] = (starts, ends)
                    # The aligner names a chromosome by the first word of its header
                    current_chrom = line[1:].split()[0]
                    starts, ends = [], []
                elif " - " in line:
                    parts = line.split(" - ")
                    starts.append(int(parts[0]))
                    ends.append(int(parts[1]))
        if current_chrom and starts:
            masked[current_chrom] = (starts, ends)

        return masked

    def _is_in_masked_region(self, chrom: str, pos: int, length: int) -> bool:
        """Check if an alignment (pos from 0, like the mask) overlaps a masked region."""
        if chrom not in self._masked_intervals:
            return False
        starts, ends = self._masked_intervals[chrom]
        # Find first interval that could overlap [pos, pos+length)
        idx = bisect.bisect_right(starts, pos) - 1
        for i in range(max(0, idx), min(len(starts), idx + 2)):
            if starts[i] < pos + length and ends[i] >= pos:
                return True
        return False

    def filter_masked_off_targets(self, df_sam: pd.DataFrame) -> pd.DataFrame:
        """Remove off-target hits in repetitive/masked regions before counting.

        This modifies the SAM DataFrame to exclude hits in masked regions,
        so the subsequent count-based filter sees fewer off-targets per probe.
        """
        if not shutil.which("dustmasker"):
            self.logger.warning(
                "dustmasker not found — skipping repeat masking. "
                "Install BLAST+ to enable."
            )
            return df_sam

        mask_path = self._run_dustmasker()
        self._masked_intervals = self._load_masked_intervals(mask_path)

        total_before = len(df_sam)
        is_masked = df_sam.apply(
            lambda row: self._is_in_masked_region(
                row["rname"], int(row["pos"]) - 1, len(str(row["seq"]))
            ),
            axis=1,
        )
        df_sam = df_sam[~is_masked]
        removed = total_before - len(df_sam)
        self.logger.debug(
            f"Removed {removed} alignments in masked/repetitive regions"
        )
        return df_sam

    def _is_significant_off_target(
        self,
        genome: pysam.FastaFile,
        hit: pd.Series,
        na: float,
        formamide: float,
    ) -> bool:
        """Check if an off-target hit is stable enough to count (Tm >= off_target_min_tm).

        Hits whose genomic target sequence cannot be fetched count as significant, and so
        do hits with an insertion or deletion, for which there is no Tm.
        """
        if re.search("[ID]", hit["cigar"]):
            return True
        # SAM gives position and sequence in reference direction, and the position of
        # the first aligned base: step back over clipped bases to compare full length
        clipped = re.match(r"(\d+)S", hit["cigar"])
        start = int(hit["pos"]) - 1 - (int(clipped.group(1)) if clipped else 0)
        probe_seq = hit["seq"].upper()
        try:
            target_seq = genome.fetch(
                hit["rname"], max(start, 0), start + len(probe_seq)
            ).upper()
        except (ValueError, KeyError):
            return True
        # Bases of the probe that hang over a chromosome end pair with nothing
        if start < 0:
            target_seq = "N" * -start + target_seq
        target_seq = target_seq.ljust(len(probe_seq), "N")
        if int(hit["flag"]) & constants.SAM_FLAG_REVERSE:
            probe_seq = Bio.Seq.reverse_complement(probe_seq)
            target_seq = Bio.Seq.reverse_complement(target_seq)

        tm = compute_off_target_tm(probe_seq, target_seq, na, formamide)
        return tm >= self.off_target_min_tm

    def _perfect_hits(self, sequences: dict[str, str]) -> pd.DataFrame:
        """Align sequences like probes and return their hits without any mismatch."""
        task = copy.copy(self)
        threads = GeneralConfig().threads
        with tempfile.TemporaryDirectory() as folder:
            task.fname_fasta = os.path.join(folder, "pieces.fasta")
            task.fname_sam = os.path.join(folder, "pieces.sam")
            with open(task.fname_fasta, "w") as f:
                f.writelines(f">{name}\n{seq}\n" for name, seq in sequences.items())
            if self.aligner == "bowtie2":
                task.align_probes_bowtie2(threads=threads)
            else:
                task.align_probes(threads=threads)
            records = pysam.view(task.fname_sam, "--exclude-flags", "4").split("\n")
        df = self.parse_raw_pysam("\n".join(r for r in records if "\tNM:i:0" in r))
        return df[df["cigar"] == df["qname"].map(lambda name: f"{len(sequences[name])}M")]

    def target_loci(self, target: str) -> list[Locus]:
        """Find the places of the target in the genome, the best one first.

        Empty if the genome does not have the target, which the user is told.
        """
        if self._loci is None:
            df_tiles = self._perfect_hits(tile_target(target))
            if self.no_alternative_loci:
                df_tiles = df_tiles[~df_tiles["rname"].str.contains("_alt")]
            self._loci = find_loci(df_tiles, target)
            if not is_in_genome(self._loci, target):
                self._loci = []
                warn(
                    self.logger,
                    "Less than half of the target sequence was found in the reference genome, "
                    "so every genome hit of a probe counts as an off-target. "
                    "For a foreign gene, use --is-endogenous False.",
                )
        return self._loci

    def _own_sites(self, df_sam: pd.DataFrame) -> pd.Series:
        """Mark the hits that are the probe's own place in the genome.

        df_sam can be a part of _all_hits: a probe whose own place is not in it
        has none there, so that all of its hits count as off-targets. The same holds
        for a target that the genome does not have.
        Without the target sequence (fname_target) the first hit of every
        endogenous probe counts as such.
        """
        if not self.is_endogenous or df_sam.empty:
            return pd.Series(False, index=df_sam.index)
        if not self.fname_target:
            return ~df_sam["qname"].duplicated()
        target = str(Bio.SeqIO.read(self.fname_target, "fasta").seq)
        loci = self.target_loci(target)
        probes = {seq.id: str(seq.seq) for seq in Bio.SeqIO.parse(self.fname_fasta, "fasta")}
        hits = df_sam if self._all_hits is None else self._all_hits
        own = hits[find_own_sites(hits, probes, target, loci)]
        place = ["qname", "rname", "pos", "cigar", "flag"]  # clipped hits share a pos
        is_own = pd.MultiIndex.from_frame(df_sam[place]).isin(pd.MultiIndex.from_frame(own[place]))
        return pd.Series(is_own, index=df_sam.index)

    def filter_thermodynamic_off_targets(
        self, df_sam: pd.DataFrame, df_pre_count: pd.DataFrame
    ) -> pd.DataFrame:
        """Rescue probes whose off-targets are thermodynamically unstable.

        Re-examines probes that were removed by count-based filtering.
        For each off-target alignment, extracts the genomic target sequence
        and computes the predicted Tm. If all off-target Tms are below
        off_target_min_tm, the probe is rescued.

        Uses df_pre_count (the DataFrame after mask/intergenic filtering but
        before count-based filtering) so rescue evaluation respects the same
        pre-filters as the count-based step.
        """
        genome_path = os.path.abspath(GeneralConfig().reference_genome)

        # Index the genome if needed
        fai_path = genome_path + ".fai"
        if not os.path.isfile(fai_path):
            pysam.faidx(genome_path)

        genome = pysam.FastaFile(genome_path)

        # Find probes that were removed by count-based filtering
        kept_probes = set(df_sam["qname"].unique())
        all_probes = set(df_pre_count["qname"].unique())
        removed_probes = all_probes - kept_probes

        if not removed_probes:
            genome.close()
            return df_sam

        self.logger.debug(
            f"Thermodynamic re-evaluation of {len(removed_probes)} removed probes"
        )

        na = ProbeConfig().na_concentration
        formamide = ProbeConfig().formamide_concentration
        df_off_targets = df_pre_count[~self._own_sites(df_pre_count)]
        rescued = []

        for probe_name in removed_probes:
            hits = df_off_targets[df_off_targets["qname"] == probe_name]
            significant_count = sum(
                self._is_significant_off_target(genome, hit, na, formamide)
                for _, hit in hits.iterrows()
            )
            if significant_count <= self.max_off_targets:
                rescued.append(probe_name)

        genome.close()

        if rescued:
            self.logger.debug(
                f"Rescued {len(rescued)} probes with thermodynamically "
                f"unstable off-targets (Tm < {self.off_target_min_tm}°C)"
            )
            # Add rescued probes back from the pre-count data (respects prior filters)
            rescued_rows = df_pre_count[df_pre_count["qname"].isin(rescued)]
            df_sam = pd.concat([df_sam, rescued_rows], ignore_index=True)

        return df_sam
