"""Cross-validate probe specificity with BLAST against the reference genome."""

import os
import shutil
import subprocess
import tempfile

import Bio.SeqIO
import pandas as pd

from .config import GeneralConfig, ProbeConfig, SequenceConfig
from .console import warn
from .own_site import TOLERANCE


class GenomeVerificationMixin:
    """Genome BLAST check counting near-full-length hits per probe."""

    def _ensure_genome_blast_db(self, genome: str) -> str | None:
        """Build the genome BLAST DB next to the FASTA, or reuse if cached.

        Falls back to a temporary directory if the genome directory is not
        writable. Returns the DB prefix (path without .nsq), or None on
        failure.
        """
        from .console import spinner

        if os.path.isfile(genome + ".nsq"):
            return genome

        genome_dir = os.path.dirname(genome) or "."
        if os.access(genome_dir, os.W_OK):
            db_path = genome
        else:
            self._verification_tmpdir = tempfile.mkdtemp(prefix="efishent_blastdb_")
            db_path = os.path.join(self._verification_tmpdir, "genome")
            self.logger.debug(
                f"Genome directory {genome_dir} not writable; "
                f"building one-shot BLAST DB in {self._verification_tmpdir}"
            )

        try:
            with spinner("Building verification BLAST database (cached for future runs)..."):
                subprocess.check_call(
                    ["makeblastdb", "-in", genome, "-dbtype", "nucl",
                     "-out", db_path],
                    stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT,
                )
        except subprocess.CalledProcessError as e:
            self.logger.debug(f"makeblastdb failed: {e}")
            return None
        return db_path

    def _not_run(self, reason: str) -> dict:
        """Result of a check that failed to run; tells the user."""
        warn(self.logger, f"The genome BLAST check did not run: {reason}")
        return {"not_run": reason}

    def _run_blast_verification(self, probes_fasta: str) -> dict:
        """Cross-validate final probes with BLAST against the reference genome.

        Uses a different algorithm than Bowtie2 alignment to independently
        verify probe specificity. Only counts near-full-length matches
        (>= 75% of probe length at >= 90% identity) as significant hits.
        Returns total, clean, flagged and max_expected, or the reason as not_run:
        an error, no BLAST, or the transcriptome BLAST decides on off-targets
        (default max_off_targets of an endogenous gene), where genome hits do not
        count and the search would take minutes.
        """
        if (
            GeneralConfig().reference_transcriptome
            and ProbeConfig().max_off_targets == 0
            and SequenceConfig().is_endogenous
        ):
            return {"not_run": "the transcriptome check decides on off-targets"}
        if not shutil.which("blastn") or not shutil.which("makeblastdb"):
            return self._not_run("BLAST+ is not installed")

        genome = os.path.abspath(GeneralConfig().reference_genome)
        if not os.path.isfile(genome):
            return self._not_run(f"{genome} is missing")

        self._verification_tmpdir = None
        try:
            is_endogenous = SequenceConfig().is_endogenous
            max_off = ProbeConfig().max_off_targets
            max_expected = max_off + (1 if is_endogenous else 0)
            db_path = self._ensure_genome_blast_db(genome)
            if db_path is None:
                return self._not_run("the BLAST database of the genome could not be built")
            hits_per_probe = self._count_genomic_hits(probes_fasta, db_path)

            probes = [r.id for r in Bio.SeqIO.parse(probes_fasta, "fasta")]
            clean = sum(
                1 for p in probes
                if hits_per_probe.get(p, 0) <= max_expected
            )
            flagged = {
                p: hits_per_probe.get(p, 0)
                for p in probes
                if hits_per_probe.get(p, 0) > max_expected
            }
            return {
                "total": len(probes),
                "clean": clean,
                "flagged": flagged,
                "max_expected": max_expected,
            }
        except Exception as e:
            return self._not_run(str(e))
        finally:
            if self._verification_tmpdir:
                shutil.rmtree(self._verification_tmpdir, ignore_errors=True)
                self._verification_tmpdir = None

    @staticmethod
    def _count_genomic_hits(probes_fasta: str, db_path: str) -> dict[str, int]:
        """BLAST probes against the genome and count significant loci per probe."""
        from .console import spinner

        with tempfile.TemporaryDirectory() as tmpdir:
            blast_out = os.path.join(tmpdir, "blast.tsv")

            # BLAST with sensitive parameters
            with spinner("Running BLAST cross-validation..."):
                subprocess.check_call(
                    ["blastn", "-task", "blastn",
                     "-query", probes_fasta, "-db", db_path,
                     "-evalue", "10", "-word_size", "11",
                     "-dust", "no",
                     "-num_threads", str(GeneralConfig().threads),
                     "-outfmt", "6 qseqid sseqid pident length mismatch "
                                "gapopen qstart qend sstart send qlen",
                     "-out", blast_out],
                    stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT,
                )

            # Parse results
            cols = ["qseqid", "sseqid", "pident", "length", "mismatch",
                    "gapopen", "qstart", "qend", "sstart", "send", "qlen"]
            if os.path.getsize(blast_out) > 0:
                df_blast = pd.read_csv(
                    blast_out, sep="\t", header=None, names=cols,
                    dtype={"qseqid": str, "sseqid": str},  # chromosomes can be called 1
                )
            else:
                df_blast = pd.DataFrame(columns=cols)

        # Significant hits: near-full-length high-identity matches only
        # >= 95% identity AND alignment covers >= 80% of probe length
        # For a 20nt probe this means ~16nt at ≤1 mismatch
        df_blast["effective_len"] = df_blast["length"] - df_blast["gapopen"]
        sig = df_blast[
            (df_blast["pident"] >= 95)
            & (df_blast["effective_len"] >= df_blast["qlen"] * 0.80)
        ]

        if ProbeConfig().no_alternative_loci:
            sig = sig[~sig["sseqid"].str.contains("_alt")]

        # Count the sites per probe: where its first base lies, on each strand. BLAST can
        # report one site twice, a few bases apart
        is_reverse = sig["sstart"] > sig["send"]
        to_first_base = (sig["qstart"] - 1).where(is_reverse, 1 - sig["qstart"])
        sites = sig.assign(is_reverse=is_reverse, first_base=sig["sstart"] + to_first_base)
        sites = sites.sort_values(["qseqid", "sseqid", "is_reverse", "first_base"])
        distance = sites.groupby(["qseqid", "sseqid", "is_reverse"])["first_base"].diff()
        return sites[~(distance <= TOLERANCE)].groupby("qseqid").size().to_dict()
