"""AA-level equivalence groups for V/D/J alleles.

Many V (and to a lesser extent J / D) alleles in any :class:`DataConfig`
are nucleotide-distinct but amino-acid-identical when translated in their
canonical frame. Downstream classifiers that operate on translated
sequences cannot resolve such alleles past the AA-equivalence class.

This module produces, for each gene segment, a mapping from each allele
name to the frozenset of all alleles sharing its translated germline AA.
The canonical reading frame for an allele is derived from its
``anchor`` attribute (V-Cys for V, conserved W/F for J). D alleles have
no anchor and are translated from frame 0 — see the function's Notes
section for the implications.
"""

import logging
from typing import Dict, FrozenSet

from .misc import translate

logger = logging.getLogger(__name__)


def aa_equivalent_alleles(dataconfig, gene: str) -> Dict[str, FrozenSet[str]]:
    """Compute AA-equivalence groups for one gene segment.

    Each allele is translated from a canonical frame derived from its
    ``anchor`` attribute. Alleles whose translated germline AA strings
    are byte-identical are placed in the same equivalence group.

    Args:
        dataconfig: A :class:`DataConfig` whose ``allele_list(gene)`` is
            iterated. Each :class:`Allele` is read for ``name``,
            ``ungapped_seq``, and ``anchor``.
        gene: One of ``'v'``, ``'d'``, ``'j'`` (case-insensitive).

    Returns:
        Dict mapping each allele name to a frozenset of all
        AA-equivalent allele names for that gene (the returned set
        always includes the queried allele itself).

    Notes:
        D alleles have no anchor and are translated from frame 0. The
        resulting equivalence is therefore approximate: two D alleles
        reported as equivalent here may still be distinguishable in
        samples with particular trimming patterns. This is a strict
        improvement over not grouping D alleles at all.

        Alleles whose anchor is ``None`` (rare; can occur for V/J
        alleles where the anchor resolver rejected the candidate)
        fall back to frame 0 with a debug-level log entry.
    """
    gene = gene.lower()
    if gene not in ("v", "d", "j"):
        raise ValueError(f"gene must be one of 'v', 'd', 'j'; got {gene!r}")

    alleles = list(dataconfig.allele_list(gene))

    # First pass: translate each allele in its canonical frame.
    name_to_aa: Dict[str, str] = {}
    for allele in alleles:
        if gene == "d" or allele.anchor is None:
            if gene != "d":
                logger.debug(
                    "Allele %s has no anchor; falling back to frame 0 for "
                    "AA equivalence grouping.",
                    allele.name,
                )
            frame_offset = 0
        else:
            frame_offset = allele.anchor % 3
        name_to_aa[allele.name] = translate(allele.ungapped_seq[frame_offset:])

    # Second pass: group by translated AA, then map each name to its
    # group as a frozenset.
    aa_to_names: Dict[str, list] = {}
    for name, aa in name_to_aa.items():
        aa_to_names.setdefault(aa, []).append(name)

    result: Dict[str, FrozenSet[str]] = {}
    for names in aa_to_names.values():
        group = frozenset(names)
        for name in names:
            result[name] = group
    return result
