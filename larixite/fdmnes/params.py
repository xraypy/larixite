#!/usr/bin/env python
"""
Parameters of a FDMNES XAS calculation
======================================

One attribute for each FDMNES card:

- `None`: card not written, FDMNES decides
- `False`: off, never written
- `True` or a value: written
"""

import difflib
import re
from typing import Annotated, Any

import numpy as np
from pydantic import BaseModel, BeforeValidator, ConfigDict, Field, ValidationError

from larixite.fdmnes.cards import DeprecationError
from larixite.utils import get_logger

logger = get_logger("larixite.fdmnes")

REMOVED_TEMPLATE = (
    "the FDMNES input template (`tmplpath`, `template`) was removed in larixite 2026.2.0: "
    "larixite writes the input file from the parameters of `FdmnesXasInput`; "
    "to write your own text use `write_input(inputtext=...)`"
)

REMOVED_PARAMS = (
    "`params` was removed in larixite 2026.2.0: use the attributes of `FdmnesXasInput`, "
    "e.g. `quadrupole=True` (see `show_params()`)"
)

#: attribute -> FDMNES keyword
KEYWORDS: dict[str, str] = {
    "energpho": "Energpho",
    "green": "Green",
    "quadrupole": "Quadrupole",
    "polarize": "Polarize",
    "tddft": "TDDFT",
    "memory_save": "Memory_save",
    "relativism": "Relativism",
    "spinorbit": "Spinorbit",
    "density": "Density",
    "density_all": "Density_all",
    "hedin": "Hedin",
    "spgr_atom": "SpGr_atom",
    "vmax": "Vmax",
    "scf": "SCF",
    "scf_exc": "SCF_exc",
    "rself": "R_self",
    "nself": "N_self",
    "pself": "P_self",
    "convolution": "Convolution",
    "ecut": "E_cut",
    "dec": "Dec",
    "gamma_hole": "Gamma_hole",
    "ecent": "Ecent",
    "elarg": "Elarg",
    "gamma_max": "Gamma_max",
    "gaussian": "Gaussian",
    "estart": "Estart",
}

VALID_EDGES = (
    "K", "L1", "L2", "L3", "L23", "M1", "M2", "M3", "M23", "M4", "M5", "M45",
    "N1", "N2", "N3", "N23", "N4", "N5", "N45",
)  # fmt: skip

#: edge used when only the shell is recognized
SHELL_EDGES = {"K": "K", "L": "L23", "M": "M45", "N": "N45"}

ROMAN = {"III": "3", "II": "2", "IV": "4", "I": "1", "V": "5"}


def default_edge(z: int) -> str:
    """Edge used if not given: K, or L23 for the heavy elements"""
    return "K" if z < 58 else "L23"


def correct_edge(edge: str) -> str:
    """Edge as written by FDMNES, e.g. "l2,3", "L" and "LII-III" -> "L23"

    A wrong edge is replaced by the usual one of its shell (e.g. "K5" -> "K"),
    with an info message.
    """
    text = str(edge).upper().replace("EDGE", "").strip()
    shell, sub = text[:1], text[1:]
    if shell not in SHELL_EDGES:
        raise ValueError(f"{edge!r} is not an edge, use one of: {', '.join(VALID_EDGES)}")
    sub = re.sub("III|II|IV|I|V", lambda m: ROMAN[m.group()], sub)
    new = shell + re.sub("[^A-Z0-9]", "", sub)
    if new not in VALID_EDGES:
        new = SHELL_EDGES[shell]
    if new != edge:
        logger.info(f"Edge '{edge}' changed to '{new}'")
    return new


def _flag(value: Any) -> Any:
    """On/off card"""
    if value is None or isinstance(value, (bool, np.bool_)):
        return None if value is None else bool(value)
    raise ValueError(f"must be True, False or None (got {value!r})")


def _to_number(value: Any) -> int | float:
    """Number from a number or a text (an integer stays an integer)"""
    if isinstance(value, (bool, np.bool_)) or value is None:
        raise ValueError(f"needs a number (got {value!r})")
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, str):
        try:
            value = int(value)
        except ValueError:
            try:
                value = float(value)
            except ValueError:
                raise ValueError(f"needs a number (got {value!r})") from None
    if not isinstance(value, (int, float)) or not np.isfinite(value):
        raise ValueError(f"needs a number (got {value!r})")
    return value


def _positive(value: Any) -> int | float:
    number = _to_number(value)
    if number <= 0:
        raise ValueError(f"needs a positive number (got {value!r})")
    return number


def _value(value: Any) -> Any:
    """Card with a number, which can be switched off (None or False)"""
    if value is None or value is False:
        return value
    return _to_number(value)


def _values(value: Any) -> Any:
    """As `_value()`, or a text with several numbers (e.g. `Gamma_hole` "1.5 1." for L23)"""
    if isinstance(value, str) and len(value.split()) > 1:
        for item in value.split():
            _to_number(item)
        return value.strip()
    return _value(value)


def _numbers(value: Any) -> str:
    """Text with a list of numbers"""
    if not isinstance(value, str) or not value.split():
        raise ValueError(f"needs a text with numbers, e.g. '-10. 0.25 60.' (got {value!r})")
    for item in value.split():
        _to_number(item)
    return value


Flag = Annotated[bool | None, BeforeValidator(_flag)]
Value = Annotated[int | float | bool | None, BeforeValidator(_value)]
Values = Annotated[int | float | str | bool | None, BeforeValidator(_values)]
Positive = Annotated[int | float, BeforeValidator(_positive)]
Numbers = Annotated[str, BeforeValidator(_numbers)]


def first_error(err: ValidationError) -> str:
    """Short text of a pydantic error: `name: message`"""
    info = err.errors()[0]
    name = ".".join(str(x) for x in info["loc"])
    return f"{name}: {info['msg'].removeprefix('Value error, ')}"


class FdmnesParams(BaseModel):
    """Parameters of a FDMNES XAS calculation, each one checked when it is set"""

    model_config = ConfigDict(validate_assignment=True, extra="forbid", arbitrary_types_allowed=True)

    #: calculation
    erange: Numbers = Field("-10.0 0.25 60.0 1.0 100.0", description="energy range, relative to the edge (eV)")
    radius: Positive = Field(7, description="radius of the calculation (A)")
    green: Flag = Field(True, description="multiple scattering (muffin-tin), otherwise finite differences")
    memory_save: Flag = Field(True, description="use less memory")
    vmax: Values = Field(None, description="maximum of the potential, for molecules (eV)")
    energpho: Flag = Field(None, description="photon energy in the output instead of relative to the edge")
    #: physics
    quadrupole: Flag = Field(None, description="quadrupole transitions (E1E2, E2E2)")
    tddft: Flag = Field(None, description="time-dependent DFT")
    relativism: Flag = Field(None, description="relativistic calculation")
    spinorbit: Flag = Field(None, description="spin-orbit coupling (4-8 times longer)")
    hedin: Flag = Field(None, description="Hedin-Lundqvist exchange-correlation potential")
    spgr_atom: Flag = Field(None, description="symmetry of the atoms from the space group")
    polarize: Flag = Field(None, description="polarized spectra")
    #: output
    density: Flag = Field(None, description="density of states of the absorber")
    density_all: Flag = Field(None, description="density of states of all the atoms")
    #: SCF
    scf: Flag = Field(None, description="self-consistent calculation")
    scf_exc: Flag = Field(None, description="self-consistent calculation of the excited absorber (turns SCF on)")
    rself: Value = Field(
        None, description="SCF radius (None: 3.5 A, or `radius` if smaller; False: FDMNES default, `radius`)"
    )
    nself: Value = Field(100, description="SCF: maximum number of iterations")
    pself: Value = Field(0.025, description="SCF: initial weight")
    #: convolution
    convolution: Flag = Field(True, description="convolution of the spectrum")
    ecut: Values = Field(None, description="convolution: cut energy, Fermi level (eV)")
    dec: Flag = Field(None, description="convolution: apply the shift by `ecut`")
    gamma_hole: Values = Field(None, description="convolution: core-hole width (eV)")
    ecent: Values = Field(30.0, description="convolution: center of the arctangent (eV)")
    elarg: Values = Field(30.0, description="convolution: width of the arctangent (eV)")
    gamma_max: Values = Field(8, description="convolution: maximum width (eV)")
    gaussian: Values = Field(None, description="convolution: gaussian width, experimental resolution (eV)")
    estart: Values = Field(None, description="convolution: first energy of the output (eV)")

    @classmethod
    def unknown(cls, name: str) -> str:
        """Error message for an unknown parameter"""
        close = difflib.get_close_matches(name.lower(), list(cls.model_fields), n=1)
        hint = f", did you mean `{close[0]}`?" if close else " (see `show_params()`)"
        return f"unknown parameter `{name}`{hint}"

    @classmethod
    def check_names(cls, names: list[str]) -> None:
        """Error for unknown or removed parameters"""
        for name in names:
            if name == "params":
                raise DeprecationError(REMOVED_PARAMS)
            if name not in cls.model_fields:
                raise AttributeError(cls.unknown(name))


def convert_old_params(settings: dict[str, Any]) -> dict[str, Any]:
    """Settings of a job written with the `params` dictionary {card: True/False}

    With `optimize`, the cards were stored after the optimization: those left off
    are set to False, otherwise they would be optimized again.
    """
    new = settings.copy()
    params: dict[str, bool] = new.pop("params")
    off = False if new.get("optimize") else None
    for name, keyword in KEYWORDS.items():
        on = params.get(keyword) is True
        default = FdmnesParams.model_fields[name].default
        if name == "rself":
            #: written by larixite also if not given by the user
            auto = min(float(new.get("radius", 7)), 3.5)
            if not on:
                new[name] = False
            elif new.get(name) == auto:
                new[name] = None
        elif isinstance(default, bool):  #: on by default
            new[name] = on
        elif name in ("nself", "pself", "ecent", "elarg", "gamma_max"):
            if not on:
                new[name] = None
        elif name in ("vmax", "ecut", "gamma_hole", "gaussian", "estart"):
            if not on:
                new[name] = off if name == "vmax" else None
        elif on:
            new[name] = True
        else:
            new[name] = off
    if params.get("SCF_exc") is True and params.get("SCF") is not True:
        new["scf"] = None  #: SCF_exc alone was turning SCF on
    return new
