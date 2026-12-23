"""
Parameters of FDMNES with several values
========================================

They describe the physics, not the FDMNES syntax: `FdmnesXasInput` converts them
to the values of the cards.
"""

import re
from collections.abc import Iterable
from typing import Annotated, Any, Literal

import numpy as np
from pydantic import (
    BaseModel,
    BeforeValidator,
    ConfigDict,
    Field,
    ValidationError,
    model_validator,
)

#: angular momentum of the orbitals
ORBITAL_L = {"s": 0, "p": 1, "d": 2, "f": 3}


def first_error(err: ValidationError) -> str:
    """Short text of a pydantic error: `name: message`"""
    info = err.errors()[0]
    name = ".".join(str(x) for x in info["loc"])
    msg = info["msg"].removeprefix("Value error, ")
    return f"{name}: {msg}" if name else msg


def to_number(value: Any) -> int | float:
    """Number from a number or a text (an integer stays an integer)"""
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, str):
        try:
            value = float(value) if re.search("[^0-9+ -]", value) else int(value)
        except ValueError:
            raise ValueError(f"needs a number (got {value!r})") from None
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not np.isfinite(value):
        raise ValueError(f"needs a number (got {value!r})")
    return value


def _vector(value: Any) -> Any:
    """Direction with 3 components, not zero"""
    if value is None:
        return None
    if isinstance(value, str) or not isinstance(value, Iterable):
        raise ValueError(f"needs 3 numbers, e.g. (0, 0, 1) (got {value!r})")
    vector = tuple(to_number(x) for x in value)
    if len(vector) != 3:
        raise ValueError(f"needs 3 numbers, e.g. (0, 0, 1) (got {len(vector)})")
    if not any(vector):
        raise ValueError("the vector is zero")
    return vector


def _not_negative(value: Any) -> Any:
    if value is None:
        return None
    number = to_number(value)
    if number < 0:
        raise ValueError(f"cannot be negative (got {value!r})")
    return number


def parse_orbital(value: Any) -> tuple[int, int]:
    """Quantum numbers (n, l) of an orbital, e.g. "4p" -> (4, 1)"""
    match = re.fullmatch("([1-7])([spdf])", str(value).strip().lower())
    if match is None or ORBITAL_L[match[2]] >= int(match[1]):
        raise ValueError(f"{value!r} is not an orbital, e.g. '3d'")
    return int(match[1]), ORBITAL_L[match[2]]


def _orbital(value: Any) -> Any:
    if value is None:
        return None
    parse_orbital(value)
    return str(value).strip().lower()


Vector = Annotated[tuple[int | float, int | float, int | float] | None, BeforeValidator(_vector)]
NotNegative = Annotated[int | float, BeforeValidator(_not_negative)]
Orbital = Annotated[str | None, BeforeValidator(_orbital)]


class CardModel(BaseModel):
    """Base of the parameters with several values: read only, with short error messages"""

    model_config = ConfigDict(frozen=True, extra="forbid")

    def __init__(self, **data: Any) -> None:
        try:
            super().__init__(**data)
        except ValidationError as err:
            raise ValueError(first_error(err)) from None

    def __repr_args__(self) -> Iterable[tuple[str | None, Any]]:
        """Only what is different from the defaults"""
        for name, value in super().__repr_args__():
            if name is None or value != type(self).model_fields[name].default:
                yield name, value


class Polarization(CardModel):
    """A polarization of the incident beam

    Examples
    --------
    Polarization(e=(0, 0, 1))                   # E along c, dipole only
    Polarization(e=(0, 0, 1), k=(1, 0, 0))      # with the wave vector, for `quadrupole`
    Polarization(circular=True, k=(0, 0, 1))    # right + left, and their difference
    Polarization(e=(1, 0, 1), basis="cartesian")
    """

    e: Vector = Field(None, description="direction of the electric field (linear polarization)")
    k: Vector = Field(None, description="direction of the beam; needed for quadrupole and circular")
    weight: NotNegative | None = Field(None, description="weight in the average of the polarizations")
    circular: bool = Field(False, description="circular polarization, along `k`")
    basis: Literal["uvw", "cartesian"] = Field(
        "uvw", description="uvw: directions of the lattice, [uvw] = u*a + v*b + w*c; cartesian: x, y, z"
    )

    @model_validator(mode="after")
    def _check_vectors(self) -> "Polarization":
        if self.circular and self.k is None:
            raise ValueError("a circular polarization needs the direction of the beam, `k`")
        if self.circular and self.e is not None:
            raise ValueError("a circular polarization has no `e`, only `k`")
        if not self.circular and self.e is None:
            raise ValueError("a linear polarization needs the electric field, `e`")
        return self


class Screening(CardModel):
    """Charge screening the core hole, and the orbital that receives it

    Example
    -------
    Screening(orbital="4p", charge=0.5)
    """

    orbital: Orbital = Field(None, description="orbital, e.g. '4p' (None: chosen by FDMNES)")
    charge: NotNegative = Field(description="number of electrons (FDMNES default: 1)")


#: orbital screening the core hole if not given: (last Z, orbital)
#: (FDMNES `general.f90`, subroutine `Screendef`, version 2026.03.10)
_SCREENING_ORBITALS = (
    (3, "2s"), (9, "2p"), (11, "3s"), (17, "3p"), (20, "4s"), (30, "3d"), (35, "4p"), (38, "5s"), (48, "4d"),
    (53, "5p"), (56, "6s"), (71, "4f"), (80, "5d"), (85, "6p"), (88, "7s"), (101, "5f"), (103, "6d"),
)  # fmt: skip


def default_screening_orbital(z: int) -> str:
    """Orbital chosen by FDMNES to screen the core hole of the element with atomic number `z`"""
    return next(orbital for last, orbital in _SCREENING_ORBITALS if z <= last)


def fdmnes_configuration(z: int) -> dict[str, int]:
    """Electron configuration of an atom used by FDMNES, e.g. Cu: 3d9 4s2 (not 3d10 4s1)

    The orbitals are filled in order (`dirac.f90`, subroutine `config`). The exceptions
    for the lanthanides and actinides are not reproduced: their f orbitals are left out.
    """
    order = sorted(((n, l) for n in range(1, 8) for l in range(min(n, 4))), key=lambda nl: (nl[0] + nl[1], nl[0]))
    orbitals: dict[str, int] = {}
    left = z
    for n, l in order:
        if left <= 0:
            break
        nel = min(left, 2 * (2 * l + 1))
        left -= nel
        orbitals[f"{n}{'spdf'[l]}"] = nel
    if 57 <= z <= 71:
        orbitals.pop("4f", None)
    if 89 <= z <= 103:
        orbitals.pop("5f", None)
    return orbitals
