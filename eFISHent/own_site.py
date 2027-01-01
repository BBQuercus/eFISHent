"""Tell a probe's own place in the genome from its off-target hits.

A hit is the probe's own place only if that is certain. In doubt it counts as an
off-target: a lost probe costs less than an off-target that nobody sees.
"""

import re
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
TOLERANCE = 5  # bases by which a hit may lie beside its place (small indels)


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
        """The same for all anchors of one exon."""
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

    def _around(self, start: int, length: int) -> tuple[Anchor, Anchor]:
        """The last tile up to the start and the first one up to the end of a piece."""
        tiles, end = self.tiles, start + length
        before = next((t for t in reversed(tiles) if t.in_target <= start), tiles[0])
        after = next((t for t in tiles if t.in_target + TILE_LENGTH >= end), tiles[-1])
        return before, after

    def fits(self, hit: Anchor, length: int) -> bool:
        """Check if hit continues the exon of a neighbouring tile."""
        first = self.tiles[0]
        return (hit.chrom, hit.is_reverse) == (first.chrom, first.is_reverse) and any(
            abs(hit.shift - tile.shift) <= TOLERANCE
            for tile in self._around(hit.in_target, length)
        )

    def has_intron_at(self, start: int, length: int) -> bool:
        before, after = self._around(start, length)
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
        in_order = (step > 0) & (in_genome >= -TOLERANCE) & (in_genome <= MAX_INTRON)
        if in_order.any():
            is_jump = np.abs(in_genome - step) > TOLERANCE
            gain = np.where(in_order, value[:i] - is_jump, -1)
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


def _own_hit(hits: dict[int, Anchor], start: int, length: int, loci: list[Locus]) -> int | None:
    """Key of the hit at the probe's own place, None if there is none or a doubt.

    The place is in the best locus that covers the probe.
    """
    near = [locus for locus in loci if locus.covers(start, length)]
    if not near:
        return None
    best = near[0]
    own = [key for key, hit in hits.items() if best.fits(hit, length)]
    if not own:
        return None
    for other in near[1:]:
        if any(other.fits(hit, length) for hit in hits.values()):
            continue
        # The target can come from the other locus, where this probe has no hit: two
        # equal loci, or a gene with an intron at this place and best is its processed copy
        is_equal = len(other.explained) == len(best.explained)
        is_gene = (
            2 * len(other.explained) >= len(best.explained)
            and other.has_intron_at(start, length)
            and not best.has_intron_at(start, length)
        )
        if is_equal or is_gene:
            return None
    return min(own)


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
