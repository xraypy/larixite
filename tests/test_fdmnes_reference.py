"""The generated FDMNES inputs do not change, except for the intended changes"""

import pytest

from fdmnes_reference import (
    CASES,
    WRONG_OCCUPANCY,
    compare_cards,
    drop_occupancy,
    parse_cards,
    read_reference,
)


@pytest.mark.parametrize("name", CASES)
def test_same_input_as_reference(name: str) -> None:
    ref = read_reference()[name]
    new = parse_cards(CASES[name].get_input())
    if name in WRONG_OCCUPANCY:
        assert compare_cards(ref, new).keys() == {"Crystal"}
        ref, new = drop_occupancy(ref), drop_occupancy(new)
    assert compare_cards(ref, new) == {}


@pytest.mark.parametrize("name", CASES)
def test_input_is_tidy(name: str) -> None:
    """No disabled cards, no empty lines; every value is below its card"""
    header, body = [], []
    for line in CASES[name].get_input().splitlines():
        (header if line.startswith("!") and not body else body).append(line)
    assert len(header) == 4
    assert body[-1] == "End"
    for line in body:
        assert line.strip()
        assert not line.startswith("!") or line.startswith("! --- ")
