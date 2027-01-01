"""Tell a probe's own place in the genome from its off-target hits.

A hit is the probe's own place only if that is certain. In doubt it counts as an
off-target: a lost probe costs less than an off-target that nobody sees.
"""

import re
from collections.abc import Iterable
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
class Hit:
    """An alignment of a probe: where its first base lies, and the base after its last one.

    Bases that the aligner clipped count as if they lay beside the aligned ones. With an
    insertion or deletion, the two ends have different shifts.
    """

    first: Anchor
    end: Anchor
    matched: int  # bases aligned with a base of the genome
    is_ungapped: bool  # all bases of the probe in one piece

    @classmethod
    def from_sam(cls, row, in_target: int, length: int, same_strand: bool = True) -> "Hit":
        """in_target is the place of the probe in the target, same_strand if both read alike."""
        cigar = [(int(n), op) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", row.cigar)]
        inner = [i for i, (_, op) in enumerate(cigar) if op not in "SH"]
        begin = int(row.pos) - 1
        end = begin + sum(n for n, op in cigar if op in "MDN=X")
        begin -= sum(n for n, _ in cigar[: inner[0]])
        end += sum(n for n, _ in cigar[inner[-1] + 1 :])
        is_reverse = bool(int(row.flag) & constants.SAM_FLAG_REVERSE) == same_strand
        first, after = (-end, -begin) if is_reverse else (begin, end)
        return cls(
            Anchor(row.rname, is_reverse, in_target, first),
            Anchor(row.rname, is_reverse, in_target + length, after),
            matched=sum(n for n, op in cigar if op in "M=X"),
            is_ungapped=all(op in "M=X" for _, op in cigar),
        )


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

    def fits(self, hit: Hit) -> bool:
        """Check if both ends of hit lie exactly in line with a neighbouring tile.

        A hit a few bases beside that line is another site, as in a short repeat.
        """
        first, start = self.tiles[0], hit.first.in_target
        before, after = self.around(start, hit.end.in_target - start)
        pairs = ((before, before), (before, after), (after, after))
        in_line = {(a.shift, b.shift) for a, b in pairs}
        return (hit.first.chrom, hit.first.is_reverse) == (first.chrom, first.is_reverse) and (
            hit.first.shift, hit.end.shift
        ) in in_line

    def has_intron_at(self, start: int, length: int) -> bool:
        before, after = self.around(start, length)
        return after.shift - before.shift >= MIN_INTRON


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
        anchor = Hit.from_sam(hit, int(hit.qname), min(TILE_LENGTH, len(target))).first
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
    start: int, length: int, loci: list[Locus], hits: Iterable[Hit] = ()
) -> Locus | None:
    """The best locus that covers the probe, None if the target can come from another one.

    A locus with one of the probe's hits is no such other one: that hit counts.
    """
    near = [locus for locus in loci if locus.covers(start, length)]
    if not near:
        return None
    best = near[0]
    for other in near[1:]:
        if any(other.fits(hit) for hit in hits):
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


def _own_hit(hits: dict[int, Hit], start: int, length: int, loci: list[Locus]) -> int | None:
    """Key of the hit at the probe's own place, None if there is none or a doubt."""
    locus = _own_locus(start, length, loci, hits.values())
    own = [key for key, hit in hits.items() if locus and locus.fits(hit)]
    # Two places fit where the genome has a few bases more or less than the target
    if len({(hits[key].first, hits[key].end) for key in own}) != 1:
        return None
    # The aligner can list one place twice, also with fewer of its bases
    return max(own, key=lambda key: (hits[key].is_ungapped, hits[key].matched))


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
        placed = {
            hit.Index: Hit.from_sam(hit, start, length, same_strand) for hit in hits.itertuples()
        }
        own = _own_hit(placed, start, length, loci)
        if own is not None:
            is_own[own] = True
    return is_own


@dataclass(frozen=True)
class Transcript:
    """The exon path of a transcript: the places of its bases in the genome.

    is_reverse and path are those of an Anchor for a sequence that reads like the
    probes, so path begins at the 3' end of the transcript and its numbers grow.
    """

    chrom: str
    is_reverse: bool
    path: np.ndarray

    @classmethod
    def from_exons(cls, chrom: str, strand: str, exons: list[tuple[int, int]]) -> "Transcript":
        """exons are start and end as in a GTF: from 1, both included; strand is + or -."""
        bases = np.concatenate([np.arange(start - 1, end) for start, end in sorted(exons)])
        return cls(chrom, strand == "+", -(bases + 1)[::-1] if strand == "+" else bases)

    def has(self, tiles: Iterable[Anchor], offset: int) -> bool:
        """Check if each tile has an end on the path where the target has it at this offset."""
        return all(
            any(
                np.array_equal(self.path_at(offset + tile.in_target + i, 1), [tile.position + i])
                for i in (0, TILE_LENGTH - 1)
            )
            for tile in tiles
        )

    def path_at(self, start: int, length: int) -> np.ndarray:
        """Places of some bases in a row, empty if they are not all on the path."""
        inside = 0 <= start and start + length <= len(self.path)
        return self.path[start : start + length] if inside else self.path[:0]

    def offset_of(self, locus: Locus) -> int | None:
        """Where on the path the target begins (negative if the target is longer).

        None if the tiles on the path are not all in one line with it. Then the target
        has another exon path: an exon more or less, a retained intron, an insert.
        """
        first = locus.tiles[0]
        if (self.chrom, self.is_reverse) != (first.chrom, first.is_reverse):
            return None
        # An end of a tile can lie in an intron that has the same few bases as the next exon
        ends = np.array([
            (tile.in_target + i, tile.position + i)
            for tile in locus.tiles for i in (0, TILE_LENGTH - 1)
        ])
        index = np.searchsorted(self.path, ends[:, 1]).clip(max=len(self.path) - 1)
        offsets = np.unique((index - ends[:, 0])[self.path[index] == ends[:, 1]])
        return int(offsets[0]) if len(offsets) == 1 else None


def _target_paths(
    locus: Locus, transcripts: Iterable[Transcript | None], named: list[Transcript | None]
) -> list[tuple[Transcript, int]]:
    """Annotated transcripts with the exon path of the target here, and the target's offset.

    Those are transcripts with the name of the target. Without any, one of the others
    shows the path only if it has every tile of the target.
    """
    return [
        (path, offset)
        for path in named or transcripts
        if path is not None
        and (offset := path.offset_of(locus)) is not None
        and (named or path.has(locus.tiles, offset))
    ]


def find_own_transcript_hits(
    df_blast: pd.DataFrame,
    probes: dict[str, str],
    target: str,
    loci: list[Locus],
    transcripts: dict[str, Transcript | None],
    named: list[Transcript | None],
) -> pd.Series:
    """Mark the BLAST hits that are the target's own RNA under another name.

    That is a hit whose bases all lie where the exon path of the target has them,
    junctions included. transcripts are keyed by sseqid; a hit of any other one, or of
    None (place not clear), is not marked. named are the annotated transcripts with the
    name of the target. If no annotated transcript shows the exon path, no hit is marked.
    """
    target = target.upper()
    is_own = pd.Series(False, index=df_blast.index)
    places = {
        name: _position_in_target(probes[name].upper(), target)
        for name in df_blast["qseqid"].unique()
    }
    paths = {id(locus): _target_paths(locus, transcripts.values(), named) for locus in loci}
    for hit in df_blast.itertuples():
        transcript, place = transcripts.get(hit.sseqid), places[hit.qseqid]
        if transcript is None or place is None or not place[1] or hit.gapopen:
            continue
        start, length = place[0], len(probes[hit.qseqid])
        locus = _own_locus(start, length, loci)
        if locus is None:
            continue
        around = locus.around(start, length)
        here = [(path, offset) for path, offset in paths[id(locus)] if path.has(around, offset)]
        # The hit runs against the transcript, from base sstart down to send
        in_genome = transcript.path_at(len(transcript.path) - hit.sstart, hit.sstart - hit.send + 1)
        matched = start + hit.qstart - 1, hit.qend - hit.qstart + 1
        is_own[hit.Index] = len(here) > 0 and all(
            (path.chrom, path.is_reverse) == (transcript.chrom, transcript.is_reverse)
            and len(in_genome) > 0
            and np.array_equal(path.path_at(offset + matched[0], matched[1]), in_genome)
            for path, offset in here
        )
    return is_own
