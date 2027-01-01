"""Tell a probe's own place in the genome from its off-target hits.

A hit is the probe's own place only if that is certain. In doubt it counts as an
off-target: a lost probe costs less than an off-target that nobody sees.
"""

import re
from collections.abc import Callable, Iterable
from dataclasses import dataclass
from functools import cached_property

import Bio.Seq
import numpy as np
import pandas as pd

from . import constants

TILE_LENGTH = 24
MAX_TILES = 1_000  # long targets get fewer tiles per base
MAX_TILE_HITS = 20  # tiles in repeats do not help to find the gene
MIN_INTRON = 20
MAX_INTRON = 1_500_000
MIN_PIECE = 100  # bases of the target that a locus must have; less can be chance
MIN_SAME = 0.75  # part of the bases that makes a second place as good as the own one
MAX_DELETION = 5  # bases that the target may have more than the genome in one place


@dataclass(frozen=True)
class Anchor:
    """A piece of the target and one place in the genome that has its sequence.

    position runs along the strand that reads like the target, so that both
    numbers grow together (it is negative on the minus strand).
    """

    chrom: str
    is_reverse: bool
    in_target: int
    position: int

    @property
    def shift(self) -> int:
        """The same for all anchors of one exon, up to an insertion or deletion."""
        return self.position - self.in_target


@dataclass(frozen=True)
class Locus:
    """A place in the genome with a large part of the target, as tiles in their order."""

    tiles: tuple[Anchor, ...]
    step: int  # distance between two tiles in the target

    @cached_property
    def explained(self) -> set[int]:
        """Tiles that fit this locus: those found there and those that an intron splits.

        With the split ones, a processed copy (no introns) does not beat its gene.
        """
        found = {tile.in_target for tile in self.tiles}
        most = 2 * max(TILE_LENGTH // self.step, 1)  # two junctions, a short exon between
        for a, b in zip(self.tiles, self.tiles[1:]):
            between = range(a.in_target + self.step, b.in_target, self.step)
            if b.shift - a.shift >= MIN_INTRON and len(between) <= most:
                found.update(between)
        return found

    def covers(self, start: int, length: int) -> bool:
        first, last = self.tiles[0].in_target, self.tiles[-1].in_target
        return first - TILE_LENGTH <= start and start + length <= last + 2 * TILE_LENGTH

    def around(self, start: int, length: int) -> tuple[Anchor, Anchor]:
        """The last tile up to the start and the first one up to the end of a piece."""
        tiles, end = self.tiles, start + length
        before = next((t for t in reversed(tiles) if t.in_target <= start), tiles[0])
        after = next((t for t in tiles if t.in_target + TILE_LENGTH >= end), tiles[-1])
        return before, after

    def fits(self, hit: Anchor, length: int) -> bool:
        """Check if hit lies exactly in line with a neighbouring tile.

        A hit a few bases beside that line is another site, as in a short repeat.
        """
        first = self.tiles[0]
        return (hit.chrom, hit.is_reverse) == (first.chrom, first.is_reverse) and any(
            hit.shift == tile.shift for tile in self.around(hit.in_target, length)
        )

    def places_of(self, piece: str, start: int, fetch: Callable[[str, int, int], str]) -> int:
        """Count the places in line with any tile where the genome reads like piece.

        start is the place of piece in the target. A piece across an intron has none.
        """
        first, count = self.tiles[0], 0
        for shift in {tile.shift for tile in self.tiles}:
            begin = start + shift if not first.is_reverse else -(start + shift + len(piece))
            if begin < 0:
                continue
            found = fetch(first.chrom, begin, begin + len(piece)).upper()
            if first.is_reverse:
                found = Bio.Seq.reverse_complement(found)
            count += sum(a == b for a, b in zip(piece, found)) >= MIN_SAME * len(piece)
        return count

    def has_intron_at(self, start: int, length: int) -> bool:
        before, after = self.around(start, length)
        return after.shift - before.shift >= MIN_INTRON


def _anchor(hit, in_target: int, length: int, same_strand: bool = True) -> Anchor:
    """Anchor of a SAM record; its position counts from the first base of the probe."""
    clipped = re.match(r"(\d+)S", hit.cigar)
    begin = int(hit.pos) - 1 - (int(clipped.group(1)) if clipped else 0)
    is_reverse = bool(int(hit.flag) & constants.SAM_FLAG_REVERSE) == same_strand
    return Anchor(hit.rname, is_reverse, in_target, -(begin + length) if is_reverse else begin)


def tile_step(target: str) -> int:
    return max(TILE_LENGTH // 3, len(target) // MAX_TILES)


def tile_target(target: str) -> dict[str, str]:
    """Cut the target into overlapping pieces; each name is the position in the target."""
    tiles = {
        str(start): target[start : start + TILE_LENGTH].upper()
        for start in range(0, max(len(target) - TILE_LENGTH, 0) + 1, tile_step(target))
    }
    return {name: tile for name, tile in tiles.items() if "N" not in tile}


def _longest_chain(in_target: np.ndarray, position: np.ndarray) -> list[int]:
    """Indices of the most tiles in order along one gene, with as few jumps as possible.

    Sorted by in_target. The genome may have an intron between two tiles, the
    target an insert such as a tag.
    """
    per_tile = 1_000_000  # one more tile is worth more than any number of jumps
    value = np.full(len(in_target), per_tile)
    previous = np.full(len(in_target), -1)
    for i in range(1, len(in_target)):
        in_genome = position[i] - position[:i]
        step = in_target[i] - in_target[:i]
        in_order = (step > 0) & (in_genome >= -MAX_DELETION) & (in_genome <= MAX_INTRON)
        if in_order.any():
            gain = np.where(in_order, value[:i] - (in_genome != step), -1)
            previous[i] = gain.argmax()
            value[i] += gain.max()
    chain = [int(value.argmax())]
    while previous[chain[-1]] >= 0:
        chain.append(int(previous[chain[-1]]))
    return chain[::-1]


def find_loci(df_tiles: pd.DataFrame, target: str) -> list[Locus]:
    """Find the places in the genome that have much of the target, the best one first.

    df_tiles are the perfect hits of tile_target(target). Besides the gene, its
    copies and the parts of a fusion or circular RNA are loci.
    """
    hits = df_tiles.groupby("qname")["pos"].transform("size")
    groups: dict[tuple[str, bool], set[Anchor]] = {}
    for hit in df_tiles[hits <= MAX_TILE_HITS].itertuples():
        anchor = _anchor(hit, int(hit.qname), min(TILE_LENGTH, len(target)))
        groups.setdefault((anchor.chrom, anchor.is_reverse), set()).add(anchor)

    loci = []
    step = tile_step(target)
    fewest_tiles = (min(MIN_PIECE, len(target) / 2) - TILE_LENGTH) / step + 1
    for group in groups.values():
        anchors = sorted(group, key=lambda a: (a.in_target, a.position))
        while anchors:
            chain = _longest_chain(
                np.array([a.in_target for a in anchors]), np.array([a.position for a in anchors])
            )
            locus = Locus(tuple(anchors[i] for i in chain), step)
            if len(locus.explained) < fewest_tiles:
                break
            loci.append(locus)
            used = set(chain)
            anchors = [anchor for i, anchor in enumerate(anchors) if i not in used]
    # The last parts make the order of equal loci independent of the aligner
    return sorted(
        loci,
        key=lambda locus: (
            -len(locus.explained), locus.tiles[0].chrom, locus.tiles[0].is_reverse,
            locus.tiles[0].position,
        ),
    )


def is_in_genome(loci: list[Locus], target: str) -> bool:
    """Check if the loci have at least half of the target.

    A foreign gene can share a piece with the genome, such as a common 3' UTR.
    """
    found = set().union(*(locus.explained for locus in loci))
    return len(found) * 2 >= max(len(tile_target(target)), 1)


def _position_in_target(probe: str, target: str) -> tuple[int, bool] | None:
    """Where the probe lies on the target and if both have the same direction.

    Accepts up to 3 mismatches; None if the probe is from another sequence.
    """
    reverse = Bio.Seq.reverse_complement(probe)
    for seq, same_strand in ((probe, True), (reverse, False)):
        if (start := target.find(seq)) >= 0:
            return start, same_strand
    mismatches, start, same_strand = min(
        (
            (sum(a != b for a, b in zip(seq, target[i : i + len(seq)])), i, same)
            for seq, same in ((probe, True), (reverse, False))
            for i in range(len(target) - len(seq) + 1)
        ),
        default=(len(probe), 0, True),
    )
    return (start, same_strand) if mismatches <= 3 else None


def _own_locus(
    start: int, length: int, loci: list[Locus], hits: Iterable[Anchor] = ()
) -> Locus | None:
    """The best locus that covers the probe, None if the target can come from another one.

    A locus with one of the probe's hits is no such other one: that hit counts.
    """
    near = [locus for locus in loci if locus.covers(start, length)]
    if not near:
        return None
    best = near[0]
    for other in near[1:]:
        if any(other.fits(hit, length) for hit in hits):
            continue
        # Two equal loci, or a gene with an intron at this place and best is its processed copy
        is_equal = len(other.explained) == len(best.explained)
        is_gene = (
            2 * len(other.explained) >= len(best.explained)
            and other.has_intron_at(start, length)
            and not best.has_intron_at(start, length)
        )
        if is_equal or is_gene:
            return None
    return best


def _own_hit(hits: dict[int, Anchor], start: int, length: int, loci: list[Locus]) -> int | None:
    """Key of the hit at the probe's own place, None if there is none or a doubt."""
    locus = _own_locus(start, length, loci, hits.values())
    own = {hit.position: key for key, hit in hits.items() if locus and locus.fits(hit, length)}
    # Two places fit where the genome has a few bases more or less than the target
    return next(iter(own.values())) if len(own) == 1 else None


def find_own_sites(
    df_sam: pd.DataFrame, probes: dict[str, str], target: str, loci: list[Locus]
) -> pd.Series:
    """Mark the hit of each probe that is its own place in the genome.

    loci come from find_loci(). Probes from another sequence and probes across
    an exon junction have no own place, so all of their hits are off-targets.
    """
    target = target.upper()
    is_own = pd.Series(False, index=df_sam.index)
    for name, hits in df_sam.groupby("qname", sort=False):
        place = _position_in_target(probes[name].upper(), target)
        if place is None:
            continue
        start, same_strand = place
        length = len(probes[name])
        anchors = {
            hit.Index: _anchor(hit, start, length, same_strand) for hit in hits.itertuples()
        }
        own = _own_hit(anchors, start, length, loci)
        if own is not None:
            is_own[own] = True
    return is_own


@dataclass(frozen=True)
class Transcript:
    """Places of a transcript's bases in the genome, in its 5' to 3' order.

    is_reverse and positions are those of an Anchor for a sequence that reads like
    the probes, so against the transcript.
    """

    chrom: str
    is_reverse: bool
    positions: np.ndarray

    @classmethod
    def from_exons(cls, chrom: str, strand: str, exons: list[tuple[int, int]]) -> "Transcript":
        """exons are start and end as in a GTF: from 1, both included; strand is + or -."""
        bases = np.concatenate([np.arange(start - 1, end) for start, end in sorted(exons)])
        return cls(chrom, strand == "+", -(bases + 1) if strand == "+" else bases[::-1])

    def lies_at(self, locus: Locus) -> bool:
        """Check if the transcript has bases of the target at this locus."""
        first = locus.tiles[0]
        return (self.chrom, self.is_reverse) == (first.chrom, first.is_reverse) and bool(
            np.isin([tile.position for tile in locus.tiles], self.positions).any()
        )


def find_own_transcript_hits(
    df_blast: pd.DataFrame,
    probes: dict[str, str],
    target: str,
    loci: list[Locus],
    transcripts: dict[str, Transcript | None],
    named: list[Transcript | None],
    fetch: Callable[[str, int, int], str],
) -> pd.Series:
    """Mark the BLAST hits that are the target's own RNA under another name.

    That is a hit whose bases all lie at the probe's own place in the genome, on the
    same strand, if the gene has no second place for them (a tandem duplication).
    transcripts are keyed by sseqid; a hit of any other one, or of None (place not
    clear), is not marked. named are the annotated transcripts with the name of the
    target: if there are some, one of them must lie at that place too. fetch returns
    a piece of a chromosome from its start and end, half-open and from 0.
    """
    target = target.upper()
    is_own = pd.Series(False, index=df_blast.index)
    places = {
        name: _position_in_target(probes[name].upper(), target)
        for name in df_blast["qseqid"].unique()
    }
    trusted = {id(locus) for locus in loci if not named or any(t and t.lies_at(locus) for t in named)}
    for hit in df_blast.itertuples():
        transcript, place = transcripts.get(hit.sseqid), places[hit.qseqid]
        if transcript is None or place is None or not place[1] or hit.gapopen:
            continue
        start, length = place[0], len(probes[hit.qseqid])
        locus = _own_locus(start, length, loci)
        if locus is None or id(locus) not in trusted or hit.sstart > len(transcript.positions):
            continue
        first = locus.tiles[0]
        if (transcript.chrom, transcript.is_reverse) != (first.chrom, first.is_reverse):
            continue
        in_genome = transcript.positions[hit.send - 1 : hit.sstart][::-1]
        shifts = in_genome - np.arange(start + hit.qstart - 1, start + hit.qend)
        if {tile.shift for tile in locus.around(start, length)}.issuperset(shifts):
            piece = probes[hit.qseqid][hit.qstart - 1 : hit.qend].upper()
            is_own[hit.Index] = locus.places_of(piece, start + hit.qstart - 1, fetch) <= 1
    return is_own
