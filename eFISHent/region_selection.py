"""Select exonic or intronic regions of a gene sequence using the annotation."""

import logging
import os

import Bio.Seq
import Bio.SeqRecord
import pandas as pd
import pysam

from .config import GeneralConfig
from .console import print_warning


class RegionSelectionMixin:
    """Extract exon/intron regions of the target gene; mixed into PrepareSequence."""

    logger = logging.getLogger("custom-logger")

    def _extract_exon_boundaries(
        self, gene_name: str, annotation_path: str, sequence: Bio.SeqRecord.SeqRecord
    ) -> list[tuple[int, int]] | None:
        """Find the exons of a gene on its genomic sequence.

        Returns sorted, merged half-open (start, end) positions on sequence. The
        reference genome tells where and in which direction the sequence lies,
        so either strand works. Returns None if the annotation has no exons for
        the gene; raises ValueError if the sequence is not at the gene's locus
        (e.g. a spliced mRNA).
        """
        gene_exons = self._annotated_exons(gene_name, annotation_path)
        if gene_exons is None:
            self.logger.debug(f"No exons found for gene {gene_name} in GTF")
            return None

        # One name can stand for several genes; those at the place of the sequence count
        boundaries: list[tuple[int, int]] = []
        length = len(sequence)
        for _, exons in gene_exons.groupby(["seqname", "gene_id"], observed=True):
            located = self._locate_on_genome(exons, str(sequence.seq).upper())
            if located is None:
                continue
            offset, is_forward = located
            for start, end in self._exon_spans(exons):
                start, end = start - offset, end - offset
                if not is_forward:
                    start, end = length - end, length - start
                boundaries.append((start, end))
        if boundaries:
            merged = self._merge(boundaries)
            self.logger.debug(f"Found {len(merged)} exons for {gene_name}")
            return merged

        raise ValueError(
            f"The sequence of {gene_name} is not in the reference genome at the annotated "
            "position of the gene, so its introns are unknown. --target-regions intron needs "
            "the unspliced gene, base for base from the same genome, as --sequence-file; "
            "NCBI downloads are spliced transcripts."
        )

    @staticmethod
    def _exon_spans(exons: pd.DataFrame) -> list[tuple[int, int]]:
        """Exons of all transcripts of a gene as half-open genome intervals.

        The transcript with the most exons (then the longest) proposes the introns. An exon of
        another transcript inside an intron counts as exon. One that covers a whole
        intron is a retained intron, and that intron stays one, unless more
        transcripts keep it than splice it out.
        """
        spans = [(int(s) - 1, int(e)) for s, e in zip(exons["start"], exons["end"])]
        if "transcript_id" not in exons.columns:
            return spans
        transcripts: dict[str, list[tuple[int, int]]] = {}
        for name, span in zip(exons["transcript_id"], spans):
            transcripts.setdefault(name, []).append(span)
        introns = {
            name: {(end, start) for (_, end), (start, _) in zip(own, own[1:])}
            for name, own in ((name, sorted(own)) for name, own in transcripts.items())
        }
        primary = max(
            sorted(transcripts),  # the order of the annotation must not decide
            key=lambda name: (len(transcripts[name]), sum(b - a for a, b in transcripts[name])),
        )
        for left, right in introns[primary]:
            covering = [span for span in spans if span[0] <= left and right <= span[1]]
            if len(covering) > sum((left, right) in own for own in introns.values()):
                continue
            spans = [span for span in spans if span not in covering]
            spans += [(start, left) for start, _ in covering if start < left]
            spans += [(right, end) for _, end in covering if right < end]
        return spans

    @staticmethod
    def _merge(spans: list[tuple[int, int]]) -> list[tuple[int, int]]:
        """Sort intervals and join those that touch or overlap."""
        merged: list[tuple[int, int]] = []
        for start, end in sorted(spans):
            if merged and start <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
            else:
                merged.append((start, end))
        return merged

    def _annotated_exons(self, gene_name: str, annotation_path: str) -> pd.DataFrame | None:
        """Exon rows of all genes with this name (or ID), None if there are none."""
        try:
            from .indexing import PrepareAnnotationFile, read_annotation
            parq_path = annotation_path + ".parq"
            if not os.path.isfile(parq_path):
                task = PrepareAnnotationFile()
                task.prepare_gtf_file(annotation_path, parq_path)
            df = read_annotation(
                parq_path,
                ["seqname", "feature", "gene_name", "gene_id", "transcript_id",
                 "start", "end"],
            )
        except Exception as e:
            self.logger.debug(f"Could not parse GTF for region selection: {e}")
            return None

        exons = df[df["feature"] == "exon"]
        names = exons["gene_name"] if "gene_name" in exons.columns else exons["gene_id"]
        gene_exons = exons[names.astype(str).str.upper() == gene_name.upper()]
        if gene_exons.empty:
            gene_exons = exons[
                exons["gene_id"].str.contains(gene_name, case=False, na=False, regex=False)
            ]
        return None if gene_exons.empty else gene_exons

    @staticmethod
    def _locate_on_genome(exons: pd.DataFrame, sequence: str) -> tuple[int, bool] | None:
        """Find sequence at the locus of a gene's exons, with room for flanks.

        Returns its 0-based chromosome position and whether it runs in the
        direction of the reference, or None if it is not there.
        """
        span_start = max(int(exons["start"].min()) - 1 - len(sequence), 0)
        span_end = int(exons["end"].max()) + len(sequence)
        with pysam.FastaFile(os.path.abspath(GeneralConfig().reference_genome)) as genome:
            chrom = str(exons["seqname"].iloc[0])
            if chrom not in genome.references:
                return None
            span = genome.fetch(chrom, span_start, span_end).upper()
        for is_forward in (True, False):
            piece = sequence if is_forward else Bio.Seq.reverse_complement(sequence)
            offset = span.find(piece)
            if offset >= 0:
                return span_start + offset, is_forward
        return None

    def _apply_region_selection(
        self,
        sequence: Bio.SeqRecord.SeqRecord,
        target_regions: str,
        gene_name: str,
    ) -> Bio.SeqRecord.SeqRecord:
        """Extract specific regions (exon/intron) from a sequence.

        For 'exon' mode (default) and 'both': returns the sequence as given; for
        'both' that has to be the unspliced gene, or no probe can bind an intron.
        For 'intron' mode: cuts out the introns, which needs genome and GTF and the
        genomic sequence as given, before the strand is selected. Raises ValueError
        if the introns are unknown.
        """
        if target_regions == "intron":
            exons = self._intron_mode_exons(gene_name, sequence)
            return self._extract_intronic_sequence(sequence, exons, gene_name)
        if target_regions == "both":
            self._warn_if_spliced(gene_name, sequence)
        return sequence

    def _warn_if_spliced(
        self, gene_name: str, sequence: Bio.SeqRecord.SeqRecord
    ) -> None:
        """Warn if the sequence cannot be recognised as an unspliced gene."""
        config = GeneralConfig()
        if config.reference_annotation and config.reference_genome:
            try:
                if self._extract_exon_boundaries(
                    gene_name, config.reference_annotation, sequence
                ):
                    return
            except ValueError as e:
                self.logger.debug(str(e))
        print_warning(
            f"The sequence of {gene_name} was not recognised as an unspliced gene. "
            "If it is an mRNA, --target-regions both gives no probes in introns."
        )

    def _intron_mode_exons(
        self, gene_name: str, sequence: Bio.SeqRecord.SeqRecord
    ) -> list[tuple[int, int]]:
        """Get the exons that intron probes must avoid, or raise ValueError."""
        annotation = GeneralConfig().reference_annotation
        if not annotation or not GeneralConfig().reference_genome:
            raise ValueError(
                "--target-regions intron requires --reference-annotation "
                "and --reference-genome."
            )
        exons = self._extract_exon_boundaries(gene_name, annotation, sequence)
        if exons is None:
            raise ValueError(
                f"The annotation has no exons for {gene_name}, so its introns are "
                "unknown. Give the annotated name with --gene-name."
            )
        return exons

    def _extract_intronic_sequence(
        self,
        sequence: Bio.SeqRecord.SeqRecord,
        exons: list[tuple[int, int]],
        gene_name: str,
    ) -> Bio.SeqRecord.SeqRecord:
        """Join the introns (gaps between exons) of a sequence.

        Each exon in between is replaced by as many Ns, so no probe can bridge
        two introns. Raises ValueError if there are no introns.
        """
        seq_str = str(sequence.seq)
        intronic_parts = []
        intronic_seq = ""
        for (_, prev_end), (exon_start, exon_end) in zip(exons, exons[1:]):
            intron = seq_str[max(prev_end, 0) : max(exon_start, 0)]
            if intron:
                intronic_parts.append(intron)
                intronic_seq += intron + "N" * (exon_end - exon_start)
        intronic_seq = intronic_seq.rstrip("N")

        if not intronic_parts:
            raise ValueError(
                f"No intronic regions found for {gene_name}. "
                f"Gene may be single-exon, or the sequence lies in one exon."
            )

        self.logger.info(
            f"Extracted {len(intronic_parts)} intronic regions "
            f"({sum(map(len, intronic_parts)):,} nt) from {len(seq_str):,} nt gene"
        )
        return Bio.SeqRecord.SeqRecord(
            Bio.Seq.Seq(intronic_seq),
            id=f"{sequence.id}_introns",
            name=sequence.name,
            description=f"intronic regions of {sequence.id}",
        )
