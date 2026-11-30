"""Tests for RNA dot-bracket structure comparison."""

import pytest

from lib.rnafold import num_missing_human_base_pairs


@pytest.mark.parametrize(
    ("case", "human_structure", "other_structure", "expected"),
    [
        pytest.param(
            "identical structures",
            "........((((....))))..............................",
            "........((((....))))..............................",
            0,
            id="identical-structures",
        ),
        pytest.param(
            "one human base pair lost",
            "........((((....))))..............................",
            ".........(((....)))...............................",
            1,
            id="one-human-base-pair-lost",
        ),
        pytest.param(
            "two human base pairs lost",
            "........((((....))))..............................",
            "..........((....))................................",
            2,
            id="two-human-base-pairs-lost",
        ),
        pytest.param(
            "invalid dot-bracket structure",
            "........((((....))))..............................",
            ".........(((....))))..............................",
            None,
            id="invalid-dot-bracket-structure",
        ),
        pytest.param(
            "different structure lengths",
            "........((((....))))..............................",
            "........((((....)))).............................",
            None,
            id="different-structure-lengths",
        ),
    ],
)
def test_num_missing_human_base_pairs(
    case: str,
    human_structure: str,
    other_structure: str,
    expected: int | None,
) -> None:
    """Check the requested structure comparison cases."""
    result = num_missing_human_base_pairs(human_structure, other_structure)
    assert result == expected, case
