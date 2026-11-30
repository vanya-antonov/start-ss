"""Utilities for comparing RNA secondary structures."""


def _parse_dot_bracket(structure: str) -> set[tuple[int, int]] | None:
    """Parse a dot-bracket string into base-pair indices, or return None if invalid."""
    pairs = set()
    opening_positions = []

    for index, symbol in enumerate(structure):
        if symbol == ".":
            continue
        if symbol == "(":
            opening_positions.append(index)
        elif symbol == ")":
            if not opening_positions:
                return None
            pairs.add((opening_positions.pop(), index))
        else:
            return None

    if opening_positions:
        return None
    return pairs


def num_missing_human_base_pairs(
    human_structure: str,
    other_structure: str,
) -> int | None:
    """Count human base pairs absent from another RNA structure.

    Both inputs must be equal-length dot-bracket strings containing only dots
    and parentheses, with all parentheses balanced. Base pairs are matched by
    their zero-based nucleotide indices. The comparison is asymmetric: it
    counts pairs present in the human structure but absent from the other
    structure; additional pairs in the other structure are not penalized.

    Return the number of missing human base pairs, or ``None`` if either
    structure is invalid or their lengths differ.
    """
    if len(human_structure) != len(other_structure):
        return None

    human_pairs = _parse_dot_bracket(human_structure)
    other_pairs = _parse_dot_bracket(other_structure)
    if human_pairs is None or other_pairs is None:
        return None

    return len(human_pairs - other_pairs)
