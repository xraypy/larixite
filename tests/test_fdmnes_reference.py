"""The generated FDMNES inputs do not change, except for the intended changes"""

import pytest

from fdmnes_reference import CASES, compare_cards, parse_cards, read_reference


@pytest.mark.parametrize("name", CASES)
def test_same_input_as_reference(name: str) -> None:
    text = CASES[name].get_input()
    assert compare_cards(read_reference()[name], parse_cards(text)) == {}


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
