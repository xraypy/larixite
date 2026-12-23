#!/usr/bin/env python
# coding: utf-8
"""
Cards of a FDMNES input file
============================

A FDMNES input file is a list of cards: a keyword, followed by lines of values
for some of them. Here a card always carries its own values, so a value can
never be written without its keyword.
"""

from collections.abc import Sequence

from pydantic import BaseModel, Field

from larixite.utils import strict_ascii

SPACER = "   "  #: default indentation of the values


class DeprecationError(AttributeError):
    """Use of a feature that has been removed"""


class Card(BaseModel):
    """A FDMNES card"""

    keyword: str  #: FDMNES keyword
    lines: list[str] = Field(default_factory=list)  #: lines below the keyword, already formatted
    comment: str | None = None  #: comment on the line of the keyword

    @classmethod
    def of(
        cls, keyword: str, *values: object, spacer: str = SPACER, comment: str | None = None
    ) -> "Card":
        """Card with one value per line, indented by `spacer`"""
        return cls(keyword=keyword, lines=[f"{spacer}{val}" for val in values], comment=comment)

    def render(self) -> list[str]:
        """Lines of text of the card"""
        head = self.keyword if self.comment is None else f"{self.keyword}  ! {self.comment}"
        return [head, *self.lines]


class Section(BaseModel):
    """A titled group of cards"""

    title: str | None = None  #: written as a comment line above the cards
    cards: list[Card] = Field(default_factory=list)

    def render(self) -> list[str]:
        """Lines of text of the section (none if it has no cards)"""
        if not self.cards:
            return []
        out = [] if self.title is None else [f"! --- {self.title}"]
        for card in self.cards:
            out.extend(card.render())
        return out


def render_input(header: Sequence[str], sections: Sequence[Section]) -> str:
    """Text of the FDMNES input file

    Parameters
    ----------
    header : sequence of str
        comment lines at the top of the file (without `!`)
    sections : sequence of Section
        the cards, in the order they are written; `End` is added at the end
    """
    lines = [f"! {line}" for line in header]
    for section in sections:
        lines.extend(section.render())
    lines.append("End")
    return strict_ascii("\n".join(lines) + "\n")
