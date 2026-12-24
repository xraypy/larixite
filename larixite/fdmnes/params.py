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
import textwrap
from pathlib import Path
from typing import Annotated, Any

import numpy as np
from pydantic import BaseModel, BeforeValidator, ConfigDict, Field
from pymatgen.core import Element

from larixite.fdmnes.cards import SPACER, DeprecationError
from larixite.fdmnes.models import AtomConf, Polarization, Screening, to_number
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
    "screening": "Screening",
    "atom_conf": "Atom_conf",
    "charge_free": "Chfree",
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

#: cards written by larixite that are not parameters -> what to use instead
FIXED_CARDS: dict[str, str] = {
    "Header": "it is always written",
    "Python": "it is always written",
    "Comment": "use `get_input(comment=...)`",
    "Filout": "use `fileout_prefix`",
    "Edge": "use `edge`",
    "Range": "use `erange`",
    "Radius": "use `radius`",
    "Absorber": "use `absorber`",
    "Z_absorber": "use `absorber`",
    "Conv_out": "use `convolution`",
    "End": "it is always written, at the end",
    "Jump": "it would skip the cards below",
    "Atom": "use `atom_conf`",
    "Dilatorb": "use `atom_conf`, with `dilate`",
} | dict.fromkeys(
    ("Spgroup", "Occupancy", "Crystal", "Crystal_t", "Cif_file", "Pdb_file", "Molecule", "Film", "Film_Cif_file",
     "Film_Pdb_file", "Flapw"),
    "the structure is written by larixite, see `struct_type`",
)  # fmt: skip

#: other names of these cards in FDMNES (`main.f90`, function `Traduction`, version 2026.03.10)
ALIASES: dict[str, str] = {
    "Energpho": "energphot enrgphot ephoton",
    "Quadrupole": "quadripol",
    "Polarize": "polar polarisat polarise polarised polarizat polarized",
    "TDDFT": "td_dft td_lda tdlda xcorr",
    "Memory_save": "biologie biology memorysav save_memo savememor",
    "Relativism": "relat",
    "Spinorbit": "spin_orbi",
    "Density": "densite state_den statedens",
    "Density_all": "densityal state_all stateall",
    "Hedin": "hedin_lun hedinlund",
    "Vmax": "v_intmax v_max",
    "Screening": "ecrantage",
    "Chfree": "charge_fr chargefre ch_free chlib chlibre free_ch free_char freech",
    "Atom": "atome atomes atomi atomo atoms",
    "Dilatorb": "dilat dilat_or dilatati",
    "SCF": "self_cons selfcons",
    "SCF_exc": "scfexc self_exc selfexc",
    "R_self": "r_scf r_selfcon rscf rself rselfcons",
    "N_self": "n_scf nscf nself",
    "P_self": "p0_scf p0_self p0scf p_scf p_self0 pscf pscf0 pself pself0",
    "Convolution": "arc",
    "E_cut": "e_cut_imp e_cutimp e_fermi ecut ecut_imp ecutimp efermi",
    "Ecent": "e_cent e_center e_centre ecenter ecentre",
    "Elarg": "e_large e_width elarge ewidth",
    "Gaussian": "gaus gauss resolutio",
    "Estart": "e_start",
    "Filout": "file_out fileout",
    "Edge": "seuil soglia threshold",
    "Range": "gamme",
    "Radius": "raggio rayon rsort rsorte",
    "Absorber": "absorbeur absorbor assorbito iabsorbeu",
    "Z_absorber": "numat_abs numatabs zabsorber zabsorbeu",
    "End": "fin fine",
    "Crystal": "crist cristal cristallo cryst",
    "Cif_file": "ciffile cristal_c crystal_c",
    "Pdb_file": "cristal_p crystal_p pdbfile",
    "Molecule": "molec molecola",
    "Flapw": "lapw wien",
}


def short_keyword(text: str) -> str:
    """Keyword as read by FDMNES: the first 9 characters, in lower case"""
    return text.lower()[:9]


def _managed_cards() -> dict[str, tuple[str, str]]:
    """Cards written by larixite: {keyword read by FDMNES: (card, what to use instead)}"""
    hints = {keyword: f"use `{name}`" for name, keyword in KEYWORDS.items()} | FIXED_CARDS
    return {
        short_keyword(name): (card, hint)
        for card, hint in hints.items()
        for name in (card, *ALIASES.get(card, "").split())
    }


MANAGED_CARDS = _managed_cards()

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


def _positive(value: Any) -> int | float:
    number = to_number(value)
    if number <= 0:
        raise ValueError(f"needs a positive number (got {value!r})")
    return number


def _value(value: Any) -> Any:
    """Card with a number, which can be switched off (None or False)"""
    if value is None or value is False:
        return value
    return to_number(value)


def _values(value: Any) -> Any:
    """As `_value()`, or a text with several numbers (e.g. `Gamma_hole` "1.5 1." for L23)"""
    if isinstance(value, str) and len(value.split()) > 1:
        for item in value.split():
            to_number(item)
        return value.strip()
    return _value(value)


def _numbers(value: Any) -> str:
    """Text with a list of numbers"""
    if not isinstance(value, str) or not value.split():
        raise ValueError(f"needs a text with numbers, e.g. '-10. 0.25 60.' (got {value!r})")
    for item in value.split():
        to_number(item)
    return value


def _extra(value: Any) -> str | None:
    """Free text with other cards: refused if it contains a card written by larixite

    A line in the first column is a card, or an indented value if it does not start with
    a letter. FDMNES ignores the indentation: all the lines are checked.
    """
    if value is None:
        return None
    if not isinstance(value, str):
        raise ValueError(f"needs a text, as written in the FDMNES input (got {value!r})")
    lines: list[str] = []
    for line in textwrap.dedent(value.expandtabs(4)).splitlines():
        content = line.split("!")[0].split()
        if not line.strip():
            continue
        if content:
            card, hint = MANAGED_CARDS.get(short_keyword(content[0]), ("", ""))
            if card:
                raise ValueError(f"`{content[0]}` is not possible here (card {card}): {hint}")
            if not line[0].isspace() and not line[0].isalpha():
                line = f"{SPACER}{line}"
            if not any(x.split("!")[0].strip() for x in lines) and not content[0][0].isalpha():
                raise ValueError(f"needs a card before its values (got {content[0]!r})")
        lines.append(line.rstrip())
    return "\n".join(lines) or None


def _polarize(value: Any) -> Any:
    """On/off, or a list of polarizations (also as dictionaries, from the YAML)"""
    if value is None or isinstance(value, (bool, np.bool_)):
        return _flag(value)
    items = [value] if isinstance(value, (Polarization, dict)) else value
    if not isinstance(items, (list, tuple)) or not items:
        raise ValueError(f"needs True, or one or more Polarization(...) (got {value!r})")
    out: list[Polarization] = []
    for item in items:
        if isinstance(item, dict):
            item = Polarization(**item)
        if not isinstance(item, Polarization):
            raise ValueError(f"needs True, or one or more Polarization(...) (got {item!r})")
        out.append(item)
    return out


def _screening(value: Any) -> Any:
    """Charge of the screening, or a Screening (also as a dictionary, from the YAML)"""
    if value is None or value is False or isinstance(value, Screening):
        return value
    return Screening(**value) if isinstance(value, dict) else Screening(charge=value).charge


def _atom_conf(value: Any) -> Any:
    """One or more atom configurations (also as dictionaries, from the YAML)"""
    if value is None or value is False:
        return value
    items = [value] if isinstance(value, (AtomConf, dict)) else value
    if not isinstance(items, (list, tuple)) or not items:
        raise ValueError(f"needs one or more AtomConf(...) (got {value!r})")
    out: list[AtomConf] = []
    for item in items:
        if isinstance(item, dict):
            item = AtomConf(**item)
        if not isinstance(item, AtomConf):
            raise ValueError(f"needs one or more AtomConf(...) (got {item!r})")
        out.append(item)
    return out


Flag = Annotated[bool | None, BeforeValidator(_flag)]
Value = Annotated[int | float | bool | None, BeforeValidator(_value)]
Values = Annotated[int | float | str | bool | None, BeforeValidator(_values)]
Positive = Annotated[int | float, BeforeValidator(_positive)]
Numbers = Annotated[str, BeforeValidator(_numbers)]
Extra = Annotated[str | None, BeforeValidator(_extra)]
Polarize = Annotated[bool | list[Polarization] | None, BeforeValidator(_polarize)]
AtomConfs = Annotated[list[AtomConf] | bool | None, BeforeValidator(_atom_conf)]
ScreeningValue = Annotated[Screening | int | float | bool | None, BeforeValidator(_screening)]




class ParamInfo(BaseModel):
    """A parameter of `FdmnesXasInput`"""

    name: str
    value: Any  #: the attribute
    used: Any  #: the value for the input: chosen by larixite if `value` is None, None if it is not written
    default: Any
    description: str
    required: bool = False  #: always given by the user, without default

    @property
    def is_default(self) -> bool:
        return not self.required and bool(self.value == self.default)


class ParamsTable(BaseModel):
    """Parameters of `FdmnesXasInput`, `print()` shows them as a table"""

    params: list[ParamInfo]

    def __getitem__(self, name: str) -> ParamInfo:
        for param in self.params:
            if param.name == name:
                return param
        raise KeyError(name)

    def changed(self) -> list[ParamInfo]:
        """Parameters different from their default, without the required ones"""
        return [param for param in self.params if not param.required and not param.is_default]

    def __str__(self) -> str:
        lines: list[str] = []
        for param in self.params:
            text = _param_text(param.value)
            if param.used is None and param.value is not None:
                text += " (not written)"
            elif param.used != param.value:
                text += f" -> {_param_text(param.used)}"
            lines.append(f"{param.name:18s} {text:32s} {param.description}")
        return "\n".join(lines)


def _param_text(value: Any) -> str:
    if isinstance(value, Path):
        return str(value)
    return repr(value.symbol if isinstance(value, Element) else value)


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
    polarize: Polarize = Field(
        None, description="polarized spectra: True (all the independent ones) or a list of Polarization"
    )
    screening: ScreeningValue = Field(
        None, description="charge screening the core hole: a number, or Screening(orbital, charge)"
    )
    atom_conf: AtomConfs = Field(None, description="electron configuration of some atoms: a list of AtomConf")
    charge_free: Flag = Field(None, description="accept a cell or molecule that is not neutral")
    #: output
    density: Flag = Field(None, description="density of states of the absorber")
    density_all: Flag = Field(None, description="density of states of all the atoms")
    #: other cards
    extra: Extra = Field(None, description="text with other FDMNES cards, written as it is")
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
        if name in ("screening", "atom_conf"):  #: they were never written
            continue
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
