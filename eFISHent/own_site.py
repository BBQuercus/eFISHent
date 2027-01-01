"""Tell a probe's own place in the genome from its off-target hits."""

import re
from dataclasses import dataclass

import Bio.Seq
import pandas as pd

from . import constants

TILE_LENGTH = 24
MAX_TILES = 400  # long genes get fewer tiles per base
MAX_TILE_HITS = 20  # tiles in repeats do not help to find the gene
MIN_INTRON = 20
MAX_INTRON = 1_500_000
TOLERANCE = 5  # bases by which a hit may lie before its place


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

    def can_precede(self, other: "Anchor") -> bool:
        """Check if other lies further along the same gene.

        The genome may have an intron in between, the target an insert such as a tag.
        """
        in_genome = other.position - self.position
        return other.in_target >= self.in_target and -TOLERANCE <= in_genome <= MAX_INTRON

    def has_intron_before(self, other: "Anchor") -> bool:
        """Check if the genome has clearly more bases up to other than the target."""
        in_target = other.in_target - self.in_target
        return other.position - self.position - in_target >= MIN_INTRON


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
    step = tile_step(target)
    tiles = {
        str(start): target[start : start + TILE_LENGTH].upper()
        for start in range(0, len(target) - TILE_LENGTH + 1, step)
    }
    return {name: tile for name, tile in tiles.items() if "N" not in tile}


def _score(gene: list[Anchor], step: int) -> int:
    """Number of tiles, with those that an intron splits.

    Without them a processed copy, which has no introns, could win against its gene.
    """
    split = sum(
        min((b.in_target - a.in_target) // step - 1, TILE_LENGTH // step)
        for a, b in zip(gene, gene[1:])
        if a.has_intron_before(b)
    )
    return len(gene) + split


def find_gene(df_tiles: pd.DataFrame, step: int = TILE_LENGTH // 3) -> list[Anchor]:
    """Find the place in the genome that has most of the target's tiles in order.

    df_tiles are the (nearly) full-length hits of tile_target(), step is the
    distance between two tiles.
    """
    hits = df_tiles.groupby("qname")["pos"].transform("size")
    groups: dict[tuple[str, bool], list[Anchor]] = {}
    for hit in df_tiles[hits <= MAX_TILE_HITS].itertuples():
        anchor = _anchor(hit, int(hit.qname), TILE_LENGTH)
        groups.setdefault((anchor.chrom, anchor.is_reverse), []).append(anchor)

    best: list[Anchor] = []
    for anchors in groups.values():
        anchors = sorted(set(anchors), key=lambda a: (a.in_target, a.position))
        lengths = [1] * len(anchors)
        previous = [-1] * len(anchors)
        for i, anchor in enumerate(anchors):
            for j in range(i):
                if (
                    lengths[j] >= lengths[i]
                    and anchors[j].in_target < anchor.in_target
                    and anchors[j].can_precede(anchor)
                ):
                    lengths[i], previous[i] = lengths[j] + 1, j
        i = lengths.index(max(lengths))
        chain = []
        while i >= 0:
            chain.append(anchors[i])
            i = previous[i]
        chain.reverse()
        if _score(chain, step) > _score(best, step):
            best = chain
    return best


def is_chance(gene: list[Anchor], n_tiles: int) -> bool:
    """Check if the target is foreign: a large genome has one short piece of any sequence.

    Tiles of one piece overlap each other. A target with few tiles can be a real one
    whose other tiles cross exon junctions.
    """
    one_piece = bool(gene) and gene[-1].in_target - gene[0].in_target < TILE_LENGTH
    return one_piece and n_tiles >= 10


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


def find_own_sites(
    df_sam: pd.DataFrame, probes: dict[str, str], target: str, gene: list[Anchor]
) -> pd.Series:
    """Mark the hit of each probe that is its own place in the genome.

    That is the hit which fits in its order between the tiles of the gene (from
    find_gene), otherwise the first hit: a part of a fusion or of a circular RNA
    lies apart from the rest. Probes from another sequence and probes across an
    exon junction have no own place, so all of their hits are off-targets.
    """
    target = target.upper()
    is_own = pd.Series(False, index=df_sam.index)
    for name, hits in df_sam.groupby("qname", sort=False):
        place = _position_in_target(probes[name].upper(), target)
        if place is None:
            continue
        start, same_strand = place
        before = [tile for tile in gene if tile.in_target <= start][-1:]
        after = [tile for tile in gene if tile.in_target >= start][:1]
        for hit in hits.itertuples():
            anchor = _anchor(hit, start, len(probes[name]), same_strand)
            if (
                gene
                and (anchor.chrom, anchor.is_reverse) == (gene[0].chrom, gene[0].is_reverse)
                and all(tile.can_precede(anchor) for tile in before)
                and all(anchor.can_precede(tile) for tile in after)
            ):
                is_own[hit.Index] = True
                break
        else:
            if not (before and after and before[0].has_intron_before(after[0])):
                is_own[hits.index[0]] = True
    return is_own
