#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Generating FDMNES input files
==============================

[FDMNES](http://fdmnes.neel.cnrs.fr/) is a program for calculating X-ray
spectroscopy (XAS, XES, RIXS) from the atomic structures

"""

import hashlib
import time
from copy import deepcopy
from typing import Any
import numpy as np
import yaml
from pydantic import BaseModel, ConfigDict, Field, PrivateAttr, ValidationError
from pathlib import Path
import os
import shutil
import subprocess
from pymatgen.core import __version__ as pymatgen_version, Element, Molecule, Structure
from pymatgen.core.sites import Site
from pymatgen.io.cif import CifWriter
from larixite.struct import get_structure, get_structure_from_text, get_structure_from_pmg
from larixite.struct.xas import (
    ABSORBER_TAG,
    SiteElement,
    UniqueSites,
    XasStructure,
    site_elements,
    site_label,
    structs_equal,
)
from larixite.struct.xas_cif import XasStructureCif
from larixite.fdmnes.cards import Card, DeprecationError, Section, read_cards, render_input
from larixite.fdmnes.models import (
    Atom,
    AtomConf,
    core_orbitals,
    CardModel,
    Polarization,
    Screening,
    default_screening_orbital,
    fdmnes_configuration,
    first_error,
    parse_orbital,
)
from larixite.fdmnes.params import (
    KEYWORDS,
    REMOVED_PARAMS,
    REMOVED_TEMPLATE,
    FdmnesParams,
    ParamInfo,
    ParamsTable,
    convert_old_params,
    correct_edge,
    default_edge,
)
from larixite.utils import get_logger, isotime, read_textfile
from larixite.version import __version__ as larixite_version


logger = get_logger("larixite.fdmnes")

TEMPLATE_FOLDER = Path(Path(__file__).parent.parent, "templates")

#: tolerance used by FDMNES to bring fractional coordinates into [0, 1)
FDMNES_FRAC_EPS = 1e-7

#: parameters without effect if their main one (`scf`, `convolution`) is off
SCF_PARAMS = ("scf_exc", "nself", "pself")
CONVOLUTION_PARAMS = ("ecut", "dec", "gamma_hole", "ecent", "elarg", "gamma_max", "gaussian", "estart")


def wrap_frac_coord(x: float, eps: float = FDMNES_FRAC_EPS) -> float:
    """Bring a fractional coordinate into [0, 1) as FDMNES does

    FDMNES (`spgroup.f90`, subroutine `spgroup`, version 2025_07_15) reduces the
    fractional coordinates of the `Crystal` atoms before applying the space-group
    operations, with `eps = 1e-7`, repeated twice::

        where( posn > 1._db - eps ) posn = posn - 1
        where( posn < - eps ) posn = posn + 1

    so a value within `eps` of 1 (e.g. 1.0, as pymatgen may give after `x % 1` of a
    tiny negative number, e.g. in a supercell) is read as ~0, and a value just below
    0 as ~1. The generated positions are reduced in the same way, and duplicates
    (same atom type, positions within 1e-6) are removed: a coordinate written as 1.0
    or 0.0 gives the same atom list. Larixite applies the same reduction when writing
    the input, only to get readable coordinates (0.0 instead of 1.0); the physics is
    unchanged. A result of -0.0 is written as 0.0.
    """
    for _ in range(2):
        if x > 1.0 - eps:
            x -= 1.0
        if x < -eps:
            x += 1.0
    return 0.0 if abs(x) < eps else x


def format_occupancy(occ: float) -> str:
    """Occupancy with 3 decimals, or 6 if needed (e.g. 1/3)

    Rounding to 3 decimals could give more than 1 in total on a site, refused by FDMNES.
    """
    return f"{occ:>5.3f}" if abs(occ - round(occ, 3)) < 1e-6 else f"{occ:.6f}"


def _clean_env():
    """Return environment without SLURM_ variables."""
    env = dict(os.environ)
    for key in list(env):
        if key.startswith("SLURM_"):
            del env[key]
    return env


class _ParamsDumper(yaml.Dumper):
    """Write a text with several lines (`extra`) as it is"""


def _represent_text(dumper: yaml.Dumper, text: str) -> yaml.ScalarNode:
    style = "|" if "\n" in text else None
    return dumper.represent_scalar("tag:yaml.org,2002:str", text, style=style)


_ParamsDumper.add_representer(str, _represent_text)


#: a source file more than these levels above the job directory is outside the project
MAX_LEVELS_UP: int = 3


def relative_source(source: str | Path | None, jobdir: str | Path) -> str | None:
    """Path of the source structure file relative to the job directory

    None if there is no source file, or if it is outside the project: more than
    `MAX_LEVELS_UP` levels above the job directory, or with only the root of the
    file system in common.
    """
    if source is None:
        return None
    path, start = Path(source).resolve(), Path(jobdir).resolve()
    try:
        common = Path(os.path.commonpath([path, start]))
    except ValueError:  #: different drives (Windows)
        return None
    if common == Path(common.anchor):
        return None
    if len(start.relative_to(common).parts) > MAX_LEVELS_UP:
        return None
    return Path(os.path.relpath(path, start)).as_posix()


def find_source(structpath: str | None, jobdir: str | Path) -> Path | None:
    """Source structure file of a job, from the `structpath` of its YAML file

    A relative path starts from the job directory; absolute paths are those of older
    files. If the file is not there, its copy in the job directory is used, if any.
    The path is returned also if the file does not exist, to keep its name.
    """
    if structpath in (None, "None"):  #: "None" in older files
        return None
    jobdir = Path(jobdir).resolve()
    path = Path(os.path.normpath(jobdir / Path(structpath).expanduser()))
    copied = jobdir / path.name
    return copied if copied.is_file() and not path.is_file() else path


def _to_element(value: str | Element) -> Element:
    """Element from its symbol"""
    if isinstance(value, Element):
        return value
    if not isinstance(value, str):
        raise ValueError(f"absorber: needs an element, e.g. \"Fe\" (got {value!r})")
    try:
        return Element(value)
    except ValueError:
        raise ValueError(f"absorber: {value!r} is not an element") from None


class CrystalAtom(BaseModel):
    """A line of the `Crystal` list of atoms: one element on a site"""

    model_config = ConfigDict(arbitrary_types_allowed=True)

    iunique: int  #: index of the inequivalent site
    istruct: int  #: index of the site in `XasStructure.struct` (the first one, if it represents all the equivalent)
    site: Site
    z: int  #: atomic number
    occupancy: float  #: total of the element on the site
    number: int  #: equivalent atoms represented
    label: str  #: species with their occupancies, e.g. `Fe2+:0.5 Fe3+:0.5`
    wyckoff: str


class WrittenAtom(BaseModel):
    """An atom of the list written in the input (`Crystal` or `Molecule`)"""

    iunique: int  #: index of the inequivalent site
    istruct: int  #: index in `XasStructure.struct`
    z: int  #: atomic number
    weight: float  #: number of equivalent atoms in the cell, times the occupancy


class StoredCluster(BaseModel):
    """Cluster restored from a job, with what it was built from"""

    model_config = ConfigDict(arbitrary_types_allowed=True)

    cluster: Molecule
    struct: Structure | Molecule
    absorber: Element
    absorber_idx: int
    cluster_size: float
    seed: int

    def is_valid(self, xs: XasStructure) -> bool:
        """False if the structure, absorber, radius or seed were changed"""
        return (
            (self.absorber, self.absorber_idx, self.cluster_size, self.seed)
            == (xs.absorber, xs.absorber_idx, xs.cluster_size, xs.seed)
        ) and structs_equal(self.struct, xs.struct)


class FdmnesXasInput(FdmnesParams):
    """Input generator for a XAS calculation with FDMNES

    The parameters are attributes (see `show_params()`), given at the creation or
    changed later: `None` = card not written (FDMNES decides), `False` = off,
    `True` or a value = written.

    Parameters
    ----------
    structpath : str, Path or XasStructure
        path to the structural file, or directly the XasStructure object
    absorber : str or Element
        absorbing element (not its atomic number); to change it later, or to
        calculate a single atom: `f.absorber = "O"` (element), `f.absorber = 1` (site `iunique` of
        `show_unique_sites()`) or `f.absorber = Atom(istruct=16)`
    **params
        all the other attributes
    """

    structpath: Path | None = Field(None, frozen=True, description="structural file")
    absorber: Element = Field(description="absorbing element")
    absorber_site_only: bool = Field(
        False, description="crystal: only the site of the absorber atom, not all those of the element"
    )
    edge: str = Field("K", description="absorption edge")
    struct_type: str = Field("crystal", description="crystal, cif or molecule")
    seed: int = Field(0, ge=0, description="molecule: seed of the random filling of the partially occupied sites")
    frame: int = Field(0, frozen=True, description="index of the frame in the structural file")
    optimize: bool = Field(False, description="choose the parameters left at None")
    fileout_prefix: str = Field("job", description="name of the job")
    outdir: Path = Field(
        default_factory=lambda: Path.home() / ".larixite" / "fdmnes", description="directory of the jobs"
    )
    spacer: str = Field("   ", description="indentation of the values in the input")

    _xs: XasStructure = PrivateAttr()
    _jobs: list[Path] = PrivateAttr(default_factory=list)
    _modified_cache: bool | None = PrivateAttr(default=None)
    #: structure restored from a job not modified, compared if the source file is missing
    _restored: Structure | Molecule | None = PrivateAttr(default=None)
    _stored_cluster: StoredCluster | None = PrivateAttr(default=None)  #: from the restored job
    _source_sha256: str | None = PrivateAttr(default=None)  #: from the provenance of the restored job
    _abs_iunique: bool = PrivateAttr(default=False)  #: absorber chosen by inequivalent site
    _auto_edge: bool = PrivateAttr(default=True)  #: edge chosen from the absorber

    def __init__(
        self,
        structpath: str | Path | XasStructure,
        absorber: str | Element,
        **params: Any,
    ) -> None:
        if params.pop("tmplpath", None) is not None:
            raise DeprecationError(REMOVED_TEMPLATE)
        if params.get("params", "") is None:
            del params["params"]
        self.check_names(list(params))
        absorber = _to_element(absorber)
        if isinstance(structpath, XasStructure):
            xs = structpath
            if xs.absorber != absorber:
                errmsg = (
                    f"absorber {absorber} differs from the absorber {xs.absorber} of the structure "
                    f"-> change it with `XasStructure.modify(..., absorber=\"{absorber}\")`"
                )
                logger.error(errmsg)
                raise ValueError(errmsg)
        else:
            xs = get_structure(Path(structpath), absorber=absorber)
        edge = params.pop("edge", None)
        params["edge"] = default_edge(absorber.Z) if edge is None else correct_edge(edge)
        if params.get("struct_type") is None:
            params["struct_type"] = xs.struct_type
        for name in ("fileout_prefix", "outdir"):
            if params.get(name, "") is None:
                del params[name]
        try:
            super().__init__(structpath=xs.filepath, absorber=absorber, **params)
        except ValidationError as err:
            raise ValueError(first_error(err)) from None
        self._xs = xs
        self._auto_edge = edge is None
        xs.struct_type = self.struct_type
        xs.radius = self.radius
        xs.seed = self.seed

    def __setattr__(self, name: str, value: Any) -> None:
        """Check the value and keep the structure in sync"""
        if name.startswith("_"):
            super().__setattr__(name, value)
            return
        if name == "tmplpath":
            if value is not None:
                raise DeprecationError(REMOVED_TEMPLATE)
            return
        self.check_names([name])
        if name == "absorber":
            self._set_absorber(value)
            return
        if type(self).model_fields[name].frozen:
            raise AttributeError(f"`{name}` cannot be changed, create a new input")
        if name == "edge":
            self._auto_edge = value is None
            value = default_edge(self.absorber.Z) if value is None else correct_edge(value)
        elif name in ("fileout_prefix", "outdir") and value is None:
            value = type(self).model_fields[name].get_default(call_default_factory=True)
        elif name == "struct_type" and value is None:
            value = "crystal" if isinstance(self._xs, XasStructureCif) else "molecule"
        try:
            super().__setattr__(name, value)
        except ValidationError as err:
            raise ValueError(first_error(err)) from None
        if name in ("radius", "seed", "struct_type"):
            setattr(self._xs, name, getattr(self, name))

    @property
    def params(self) -> None:
        """Removed in 2026.2.0"""
        raise DeprecationError(REMOVED_PARAMS)

    def _find_atom(self, value: Any, name: str) -> tuple[int, SiteElement]:
        """Index in `xs.struct` (the first of the equivalent atoms) and element of an atom

        `value`: `Atom(...)`, or only a number: the inequivalent site (`iunique`)
        """
        atom = value if isinstance(value, Atom) else Atom(iunique=value)
        if atom.iunique is not None:
            sites = {idx: (istruct, site) for idx, site, istruct, *_ in self._xs.unique_sites}
            index, which = atom.iunique, "iunique"
        else:
            sites = dict(enumerate(enumerate(self._xs.struct)))
            index, which = int(atom.istruct or 0), "istruct"
        if index not in sites:
            listed = ", ".join(f"{i}: {site.species_string}" for i, (_, site) in list(sites.items())[:20])
            more = ", ..." if len(sites) > 20 else ""
            raise ValueError(f"{name}: no atom with {which}={index}, there are {listed}{more}")
        istruct, site = sites[index]
        elements = site_elements(site)
        if atom.isite >= len(elements):
            listed = ", ".join(f"{i}: {elem.symbol}" for i, elem in enumerate(elements))
            raise ValueError(f"{name}: no isite={atom.isite} on the site {which}={index}, there are {listed}")
        return istruct, elements[atom.isite]

    def _set_absorber(self, value: str | int | Element | Atom) -> None:
        """Change the absorber: an element or a single site

        - `f.absorber = "Fe"`: all the atoms of the element (`Z_absorber`)
        - `f.absorber = 1`: only the inequivalent site `iunique` of `show_unique_sites()`
          (`Absorber`); its element and position are printed. Same as `Atom(iunique=1)`
        - `f.absorber = Atom(istruct=16)`: only this atom of the pymatgen structure
        - `f.absorber = Atom(iunique=0, isite=1)`: the second element sharing the site

        `f.absorber` always gives the element. A molecule is always calculated for a single
        atom: with an element, the first one. The structure given at the creation is not changed.
        """
        idx: int | None = None
        name = ""
        if isinstance(value, (str, Element)):
            elem = _to_element(value)
            if elem.symbol not in {el.symbol for el in self._xs.struct.composition.elements}:
                raise ValueError(f"absorber: {elem.symbol} is not in the structure ({self._xs.formula})")
        elif isinstance(value, Atom) or hasattr(value, "__index__") and not isinstance(value, bool):
            try:
                idx, found = self._find_atom(value, "absorber")
            except ValueError as err:
                raise ValueError(str(err) if str(err).startswith("absorber") else f"absorber: {err}") from None
            elem, name = Element(found.symbol), found.name
        else:
            raise ValueError(f"absorber: needs an element, `iunique` or Atom(...) (got {value!r})")
        if elem != self._xs.absorber or (idx is not None and idx != self._xs.absorber_idx):
            #: the structure may be used by other inputs
            xs = deepcopy(self._xs)
            xs.absorber = elem
            xs._set_absorber_tag(xs.get_absorber_indexes()[0] if idx is None else idx)
            xs.build_sites()
            self._xs = xs
        super().__setattr__("absorber", elem)
        super().__setattr__("absorber_site_only", idx is not None)
        self._abs_iunique = idx is not None and not (isinstance(value, Atom) and value.istruct is not None)
        if self._auto_edge:
            super().__setattr__("edge", default_edge(elem.Z))
        if idx is not None:
            print(f"absorber: iunique={self._xs.absorber_unique_idx}, istruct={idx}: {self._describe_site(idx, name)}")

    def _describe_site(self, idx: int, name: str) -> str:
        """Element, label and position of a site of the structure"""
        site = self._xs.struct[idx]
        label = f" ({site.label})" if site.label not in (None, name) else ""
        is_crystal = isinstance(self._xs, XasStructureCif)
        coords = [wrap_frac_coord(float(x)) for x in site.frac_coords] if is_crystal else site.coords
        unit = "fractional" if is_crystal else "A"
        return f"{name}{label} at {' '.join(f'{x:.4f}' for x in coords)} ({unit})"

    def get_unique_sites(self) -> UniqueSites:
        """Inequivalent sites, with the indexes for `absorber` and `AtomConf`"""
        return self._xs.get_unique_sites()

    def show_unique_sites(self) -> None:
        """Print the inequivalent sites, with the indexes for `absorber` and `AtomConf`"""
        self._xs.show_unique_sites()

    def _absorber_line(self) -> int:
        """Position of the absorber atom in the `Crystal` list, from 0"""
        p1 = self._xs.space_group_setting is None
        index = self._xs.absorber_idx if p1 else self._xs.absorber_unique_idx
        for i, atom in enumerate(self._crystal_atoms()):
            if (atom.istruct if p1 else atom.iunique) == index and atom.z == self._xs.absorber.Z:
                return i
        errmsg = f"[{self._xs.label}] absorber site not found in the crystal atom list"
        logger.error(errmsg)
        raise ValueError(errmsg)

    def _default(self, name: str) -> Any:
        """Default of a parameter, for this absorber and structure"""
        if name == "edge":
            return default_edge(self.absorber.Z)
        if name == "struct_type":
            return "crystal" if isinstance(self._xs, XasStructureCif) else "molecule"
        return type(self).model_fields[name].get_default(call_default_factory=True)

    def get_params(self) -> ParamsTable:
        """All the parameters, as an object (`show_params()` prints them)"""
        used = self._used_values()
        params: list[ParamInfo] = []
        for name, info in type(self).model_fields.items():
            value = getattr(self, name)
            required = name in ("structpath", "absorber")
            description = info.description or ""
            if name == "absorber" and self.absorber_site_only:
                description += f", only the atom {self._absorber_line()}"
            params.append(
                ParamInfo(
                    name=name,
                    value=value,
                    used=used.get(name, value),
                    default=None if required else self._default(name),
                    description=description,
                    required=required,
                )
            )
        return ParamsTable(params=params)

    def show_params(self) -> None:
        """Print all the parameters: attribute, value and description (see `get_params()`)

        The value used in the input is also shown if it is different (`value -> used`,
        or `not written`), e.g. for the parameters chosen by `optimize`.
        """
        print(self.get_params())

    @property
    def xs(self):
        return self._xs

    def _is_modified(self) -> bool:
        """`self.xs.is_modified()`, cached during `write_input()`

        If the source file of a restored job is missing (e.g. another machine), the
        structure is compared with the restored one.
        """
        if self._modified_cache is not None:
            return self._modified_cache
        if self._restored is not None and not self._has_source():
            return not structs_equal(self._xs.struct, self._restored)
        return self._xs.is_modified()

    def _has_source(self) -> bool:
        """True if the source structure file exists"""
        return self._xs.filepath is not None and Path(self._xs.filepath).is_file()

    def _generates_cif(self) -> bool:
        """struct_type "cif": True if the CIF file is generated, False if the source is copied"""
        return self._is_modified() or not self._has_source()

    def _cif_filename(self) -> str:
        """Name of the CIF file read by FDMNES (struct_type "cif")

        The source file name if the structure is not modified, otherwise
        `{fileout_prefix}_struct.cif` (written by `write_input()`)
        """
        if self._generates_cif():
            return f"{self.fileout_prefix}_struct.cif"
        return Path(self._xs.filepath).name

    def _get_cluster(self) -> Molecule:
        """Cluster of struct_type "molecule": the one stored in the restored job, if still valid"""
        self._xs.radius = self.radius  #: the structure may be shared with other inputs
        self._xs.seed = self.seed
        if self._stored_cluster is not None and self._stored_cluster.is_valid(self._xs):
            return self._stored_cluster.cluster
        return self._xs.cluster

    def _cluster_filename(self) -> str | None:
        """File of the cluster used, only if it was filled randomly (partially occupied sites)"""
        if "mol" in self.struct_type.lower() and self._xs.has_partial_occupancy:
            return f"{self.fileout_prefix}_cluster.json"
        return None

    def _structure_record(self) -> dict:
        """Record of the structure used, stored in the `structure` key of the params YAML"""
        modified = self._is_modified()
        modifications = list(self._xs.modifications)
        if modified and not modifications:
            modifications = ["unrecorded modification"]
        return {
            "json": f"{self.fileout_prefix}_struct.json",
            "class": "cif" if isinstance(self._xs, XasStructureCif) else "xyz",
            "name": self._xs.name,
            "label": self._xs.label,
            "frame": self._xs.frame,
            "absorber_idx": int(self._xs.absorber_idx),
            "modified": modified,
            "modifications": modifications,
        }

    def set_radius(self, value: float) -> None:
        """Same as `f.radius = value`"""
        self.radius = value

    def optimize_params(self) -> dict[str, bool | float]:
        """Values chosen by `optimize` for this structure and absorber

        They are used only for the parameters left at None, which are not modified.
        """
        params: dict[str, bool | float] = {}
        atoms_z = [species.Z for species in self._xs.struct.types_of_species]
        abs_z = self.absorber.Z
        transition_metals = [range(21, 31), range(39, 49), range(57, 81)]
        if any(abs_z in r for r in transition_metals):
            params["quadrupole"] = True
        if self.edge == "L23" and abs_z in range(21, 26):
            params["tddft"] = True
        if any(z > 36 for z in atoms_z):
            params["relativism"] = True
        if any(z > 50 for z in atoms_z):
            params["spinorbit"] = True
        if "mol" in self.struct_type.lower():
            params["vmax"] = -6
        params["scf"] = True
        return params

    def _get_values(self) -> dict[str, Any]:
        """Values of the parameters for the input: attributes, completed by `optimize`"""
        added = self._added_values()
        if added:
            logger.info(f"optimize: {', '.join(f'{k}={v}' for k, v in added.items())}")
        if added.get("spinorbit"):
            logger.info(
                "Spinorbit enabled. **NOTE**: the simulations are typically 4 to 8 times longer and need 2 times more memory space"
            )
        return {name: getattr(self, name) for name in KEYWORDS} | added

    def _added_values(self) -> dict[str, bool | float]:
        """Values chosen by `optimize`, only for the parameters left at None"""
        if not self.optimize:
            return {}
        return {name: value for name, value in self.optimize_params().items() if getattr(self, name) is None}

    def _used_values(self) -> dict[str, Any]:
        """As `_get_values()`, with the default `R_self` and None for the parameters without effect"""
        values: dict[str, Any] = {name: getattr(self, name) for name in KEYWORDS} | self._added_values()
        if self._scf_is_on(values):
            values["rself"] = self._get_rself(values)
        else:
            values |= dict.fromkeys(SCF_PARAMS)
        if not values["convolution"]:
            values |= dict.fromkeys(CONVOLUTION_PARAMS)
        return values

    @staticmethod
    def _scf_is_on(values: dict[str, Any]) -> bool:
        """`SCF_exc` turns SCF on"""
        return bool(values["scf"] or (values["scf"] is None and values["scf_exc"]))

    def _get_rself(self, values: dict[str, Any]) -> Any:
        """SCF radius used with SCF"""
        return float(min(self.radius, 3.5)) if values["rself"] is None else values["rself"]

    def get_structure(self, struct_type: str | None = None) -> str:
        """Get the text of the structure section of the input (see `get_structure_cards()`)"""
        cards = self.get_structure_cards(struct_type=struct_type)
        return "\n".join(line for card in cards for line in card.render())

    def get_structure_cards(self, struct_type: str | None = None) -> list[Card]:
        """Get the cards of the structure section of the input

        Parameters
        ------------

        struct_type: None | str [None -> self.struct_type]
            type of the structure -> see Notes

        Notes
        -----

        FDMNES supports various structure types:
            - Crystal  -> Implemented (default)
            - Molecule -> Implemented (cluster around the absorber, see `XasStructure.build_cluster()`)
            - Cif_file -> Implemented
            - Film  -> Not implemented yet
            - Surface  -> Not implemented yet
            - Interface  -> Not implemented yet
            - Pdb_file  -> Not implemented yet
            - Film_Pdb_file  -> Not implemented yet
            - Film_Cif_file  -> Not implemented yet

        """
        if struct_type is not None:
            self.struct_type = struct_type
        else:
            struct_type = self.struct_type
        if "crys" in struct_type.lower() and isinstance(self._xs.struct, Molecule):
            errmsg = "cannot generate a crystal input from a molecule -> use `struct_type='molecule'`"
            logger.error(errmsg)
            raise AttributeError(errmsg)
        logger.debug(f"Generating structure section for {struct_type}")
        if "crys" in struct_type.lower():
            #: space group: `P1` with all the atoms, or the inequivalent atoms only
            if self._xs.space_group_setting is None:
                logger.info(
                    f"[{self._xs.label}] the cell is not in a setting of space group {self._xs.space_group} (e.g. supercell) -> `P1` with all the atoms"
                )
                spgrp: int | str = "P1"
            else:
                spgrp = self._xs.space_group
                #: FDMNES doesn't recognize 1 and 2 as space groups
                spgrp = {1: "P1", 2: "P-1"}.get(spgrp, spgrp)
            lattice = self._xs.sym_struct.lattice
            lines: list[str] = [
                f"{self.spacer}{lattice.a} {lattice.b} {lattice.c} {lattice.alpha} {lattice.beta} {lattice.gamma}"
            ]
            for atom in self._crystal_atoms():
                site = atom.site
                #: fractional coordinates reduced to [0, 1) as FDMNES does (see `wrap_frac_coord`)
                fa, fb, fc = (wrap_frac_coord(float(x)) for x in (site.a, site.b, site.c))
                lines.append(
                    f"{atom.z:>3d} {fa:15.10f} {fb:15.10f} {fc:15.10f} {format_occupancy(atom.occupancy)} !{site.label:>4s} {atom.wyckoff:>4s} {atom.label:>4s}"
                )
            #: absorber: all sites of the absorbing element, or only the absorber atom (numbered from 1)
            if self.absorber_site_only:
                absorber = self._card("Absorber", self._absorber_line() + 1)
            else:
                absorber = self._card("Z_absorber", self.absorber.Z)
            return [
                absorber,
                self._card("Spgroup", spgrp),
                self._card("Occupancy"),
                Card(keyword="Crystal", lines=lines),
            ]
        if "cif" in struct_type.lower():
            if self.absorber_site_only:
                errmsg = "a single absorber atom (`absorber` as index, `absorber_site_only`) is not possible with struct_type 'cif' -> use 'crystal'"
                logger.error(errmsg)
                raise NotImplementedError(errmsg)
            for _, site, *_ in self._xs.unique_sites:
                if len({sp.Z for sp in site.species}) < len(site.species):
                    logger.warning(
                        f"site {site.label} has several oxidation states of an element ({site.species_string}), "
                        "not treated by FDMNES when it reads the CIF -> use struct_type 'crystal'"
                    )
            return [
                self._card("Z_absorber", self.absorber.Z),
                self._card("Cif_file", self._cif_filename()),
            ]
        if "mol" in struct_type.lower():
            #: build the cluster and map by distance from absorber at (0,0,0)
            mol = self._get_cluster()
            map_mol_by_dist: list[tuple[int, float]] = [(0, 0.0)]
            for i, site in enumerate(mol[1:]):
                isite = i + 1
                dist = mol.get_distance(0, isite)
                map_mol_by_dist.append((isite, dist))
            atoms = [f"{self.spacer}1.0 1.0 1.0 90.0 90.0 90.0"]
            for i, dist in sorted(map_mol_by_dist, key=lambda x: x[1]):
                site = mol[i]
                el = site.species.elements[0]
                atoms.append(
                    f"{el.Z:>3d} {site.x:15.10f} {site.y:15.10f} {site.z:15.10f} ! {site.label:>6s} {dist:10.5f}"
                )
            return [self._card("Absorber", 1), Card(keyword="Molecule", lines=atoms)]
        errmsg = f"Structure type `{struct_type}` not supported"
        logger.error(errmsg)
        raise AttributeError(errmsg)

    def _crystal_atoms(self) -> list[CrystalAtom]:
        """Atoms of the `Crystal` list, one per element on a site with its own occupancy

        Different oxidation states of an element on the same site (e.g. Fe2+ and Fe3+) are
        one atom with the total occupancy: they are the same for FDMNES, which would ignore
        all of them but the first, leaving the site partially empty (version 2026.03.10).

        The inequivalent sites, or all the sites if the cell is not in a setting of its
        space group. Partial occupancy is treated by FDMNES.
        """
        unique = self._xs.unique_sites
        if self._xs.space_group_setting is None:
            wyckoffs = {idx: wyckoff for idx, *_, wyckoff in unique}
            groups = [self._xs.unique_map[site_label(site)] - 1 for site in self._xs.struct]
            sites = [(idx, i, self._xs.struct[i], 1, wyckoffs[idx]) for i, idx in enumerate(groups)]
        else:
            sites = [(idx, istruct, site, number, wyckoff) for idx, site, istruct, _, number, wyckoff in unique]
        return [
            CrystalAtom(
                iunique=iunique,
                istruct=istruct,
                site=site,
                z=elem.z,
                occupancy=elem.occupancy,
                number=number,
                wyckoff=wyckoff,
                label=(
                    elem.name
                    if site.is_ordered
                    else " ".join(f"{sp}:{occ:.4}" for sp, occ in sorted(zip(elem.species, elem.occupancies)))
                ),
            )
            for iunique, istruct, site, number, wyckoff in sites
            for elem in site_elements(site)
        ]

    def _card(self, keyword: str, *values: object) -> Card:
        """Card with its values, one per line, indented by `self.spacer`"""
        return Card.of(keyword, *values, spacer=self.spacer)

    def _cards(self, values: dict[str, Any], *names: str) -> list[Card]:
        """Cards of the given parameters, without those at None or False"""
        cards: list[Card] = []
        for name in names:
            value = values[name]
            if value is None or value is False:
                continue
            cards.append(self._card(KEYWORDS[name], *([] if value is True else [value])))
        return cards

    def _warn_unused(self, values: dict[str, Any], main: str, *names: str) -> None:
        """Warning for the parameters set by the user but without effect"""
        for name in names:
            value = values[name]
            if value is None or value is False or value == type(self).model_fields[name].default:
                continue
            logger.warning(f"`{name}` has no effect without `{main}` -> not written")

    def _unit_vector(self, vector: tuple[float, ...], basis: str) -> np.ndarray:
        """Cartesian unit vector of a direction (without a lattice, [uvw] = x, y, z)"""
        cart = np.array(vector, dtype=float)
        if basis == "uvw" and isinstance(self._xs.struct, Structure):
            cart = cart @ self._xs.struct.lattice.matrix
        return cart / np.linalg.norm(cart)

    def _fdmnes_vector(self, cart: np.ndarray) -> np.ndarray:
        """Components of a vector as read by FDMNES: along the *normalized* axes of the cell

        The axes are not orthogonal in general, e.g. in a hexagonal cell. A molecule is
        written in a cubic cell: cartesian components.
        """
        if "mol" in self.struct_type.lower() or not isinstance(self._xs.struct, Structure):
            return cart
        lattice = self._xs.struct.lattice
        axes = lattice.matrix / np.array(lattice.abc)[:, None]
        return np.linalg.solve(axes.T, cart)

    def _polarize_cards(self, values: dict[str, Any]) -> list[Card]:
        """Polarizations: one per line, `e [k] [weight]` (circular: `e` is zero)"""
        pols: list[Polarization] | bool | None = values["polarize"]
        if not isinstance(pols, list):
            return self._cards(values, "polarize")
        weighted = any(pol.weight is not None for pol in pols)
        lines: list[str] = []
        for pol in pols:
            e = np.zeros(3) if pol.e is None else self._unit_vector(pol.e, pol.basis)
            k = None if pol.k is None else self._unit_vector(pol.k, pol.basis)
            if k is not None and abs(e @ k) > np.sin(np.radians(1)):
                angle = np.degrees(np.arccos(np.clip(e @ k, -1, 1)))
                raise ValueError(f"polarize: `e` and `k` must be perpendicular, not at {angle:.1f} degrees: {pol!r}")
            if k is None and values["quadrupole"]:
                logger.warning(f"without `k` the quadrupole transitions are not calculated: {pol!r}")
            numbers = [*self._fdmnes_vector(e), *([] if k is None else self._fdmnes_vector(k))]
            text = " ".join(f"{x + 0.0:.8f}" for x in np.round(numbers, 8))
            if weighted:
                text += f" {pol.weight or 0}"
            lines.append(f"{self.spacer}{text} ! {pol!r}")
        return [Card(keyword=KEYWORDS["polarize"], lines=lines)]

    def _written_atoms(self, structure: list[Card]) -> list[WrittenAtom]:
        """Atoms in the order in which they are written in the structure cards"""
        lines = structure[-1].lines[1:]  #: the first one is the cell
        if structure[-1].keyword == "Crystal":
            return [
                WrittenAtom(iunique=atom.iunique, istruct=atom.istruct, z=atom.z, weight=atom.number * atom.occupancy)
                for atom in self._crystal_atoms()
            ]
        #: cluster around the absorber: find each atom in the structure
        struct = self._xs.struct
        coords = np.array([[float(x) for x in line.split()[1:4]] for line in lines]) + self._xs.absorber_site.coords
        atoms: list[WrittenAtom] = []
        for line, pos in zip(lines, coords):
            if isinstance(struct, Structure):
                delta = struct.frac_coords - struct.lattice.get_fractional_coords(pos)
                delta = struct.lattice.get_cartesian_coords(delta - np.round(delta))
            else:
                delta = struct.cart_coords - pos
            istruct = int(np.argmin(np.linalg.norm(delta, axis=1)))
            iunique = self._xs.unique_map[site_label(struct[istruct])] - 1
            atoms.append(WrittenAtom(iunique=iunique, istruct=istruct, z=int(line.split()[0]), weight=1))
        return atoms

    def _choose_atoms(self, conf: AtomConf, atoms: list[WrittenAtom], crystal: bool) -> dict[int, int]:
        """Atoms of a configuration: position in the input -> priority of the choice

        0: by element, 1: by inequivalent site, 2: single atom
        """
        if isinstance(conf.atoms, str):
            if conf.atoms not in {el.symbol for el in self._xs.struct.composition.elements}:
                raise ValueError(f"atom_conf: {conf.atoms} is not in the structure ({self._xs.formula})")
            return {i: 0 for i, atom in enumerate(atoms) if atom.z == Element(conf.atoms).Z}
        chosen: dict[int, int] = {}
        elements: set[int] = set()
        for value in conf.atoms if isinstance(conf.atoms, tuple) else (conf.atoms,):
            istruct, elem = self._find_atom(value, "atom_conf")
            elements.add(elem.z)
            iunique = self._xs.unique_map[site_label(self._xs.struct[istruct])] - 1
            if isinstance(value, Atom) and value.istruct is not None:
                number = self._xs.unique_sites[iunique][4]
                if crystal and self._xs.space_group_setting is not None and number > 1:
                    raise ValueError(
                        f"atom_conf: the space group makes the {number} atoms of the site iunique={iunique} the same, "
                        f"not possible for {value!r} only -> use iunique={iunique}, or a supercell"
                    )
                found = {i: 2 for i, atom in enumerate(atoms) if atom.istruct == istruct and atom.z == elem.z}
            else:
                found = {i: 1 for i, atom in enumerate(atoms) if atom.iunique == iunique and atom.z == elem.z}
            chosen = {i: max(found.get(i, 0), chosen.get(i, 0)) for i in found | chosen}
        if len(elements) > 1:
            raise ValueError(f"atom_conf: the atoms are not of the same element: {conf!r}")
        return chosen

    def _atom_conf_cards(self, values: dict[str, Any], structure: list[Card]) -> list[Card]:
        """Electron configurations: `n_atoms, atoms (from 1), n_orbitals, (n l electrons)...`

        For the priority of the configurations see `_choose_atoms()`. `Dilatorb`
        refers to the number of the configuration (line) and of its orbital.
        """
        confs: list[AtomConf] | bool | None = values["atom_conf"]
        charge_free = self._cards(values, "charge_free")
        if not isinstance(confs, list):
            return charge_free
        if structure[-1].keyword == "Cif_file":
            raise NotImplementedError(
                "`atom_conf` is not possible with struct_type 'cif' (atoms numbered by FDMNES) -> use 'crystal'"
            )
        atoms = self._written_atoms(structure)
        chosen: dict[int, AtomConf] = {}  #: position in the input -> configuration
        priority: dict[int, int] = {}
        done: set[tuple[int, int]] = set()
        for conf in confs:
            for i, level in self._choose_atoms(conf, atoms, structure[-1].keyword == "Crystal").items():
                if (i, level) in done:
                    raise ValueError(f"atom_conf: atoms with two configurations: {conf!r}")
                done.add((i, level))
                if level > priority.get(i, -1):
                    chosen[i], priority[i] = conf, level
        if self._abs_iunique:
            iabs, zabs = self._xs.absorber_unique_idx, self.absorber.Z
            same = [chosen.get(i) for i, atom in enumerate(atoms) if (atom.iunique, atom.z) == (iabs, zabs)]
            if any(conf is not same[0] for conf in same):
                logger.warning(
                    f"atom_conf: the atoms of the absorber site iunique={iabs} have different configurations, only the "
                    f"one with istruct={self._xs.absorber_idx} is calculated -> choose it with `Atom(istruct=...)`"
                )
        self._warn_charge(atoms, chosen, bool(charge_free))
        for conf in confs:
            z = next((atoms[i].z for i, c in chosen.items() if c is conf), 0)
            inner = [orbital for orbital in conf.orbitals if orbital in core_orbitals(z)]
            if inner:
                logger.warning(
                    f"atom_conf: {', '.join(inner)} of {Element.from_Z(z)} are inner orbitals, `orbitals` is for the "
                    "valence ones -> check that it is what you want (the core hole is made by FDMNES from `edge`)"
                )

        lines: list[str] = []
        dilate: list[str] = []
        for conf in confs:
            found = [i for i, c in chosen.items() if c is conf]
            orbitals = " ".join(
                "{} {} {}".format(*parse_orbital(orbital), nel) for orbital, nel in conf.orbitals.items()
            )
            #: FDMNES reads 300 characters
            for part in (sorted(found)[i : i + 40] for i in range(0, len(found), 40)):
                text = f"{self.spacer}{len(part)} {' '.join(str(i + 1) for i in part)} {len(conf.orbitals)} {orbitals}"
                note = f" ! {conf!r}"
                lines.append(text + note if len(text + note) < 300 else text)
                for orbital, value in (conf.dilate or {}).items():
                    iorb = list(conf.orbitals).index(orbital) + 1
                    dilate.append(f"{self.spacer}{len(lines)} {iorb} {value}")
        if not lines:
            logger.warning("atom_conf: none of these atoms is in the cluster -> not written")
            return charge_free
        cards = [Card(keyword=KEYWORDS["atom_conf"], lines=lines)]
        if dilate:
            dilate += self._dilate_absorber(structure, atoms, chosen)
            cards.append(Card(keyword="Dilatorb", lines=dilate))
        return cards + charge_free

    def _dilate_absorber(
        self, structure: list[Card], atoms: list[WrittenAtom], chosen: dict[int, AtomConf]
    ) -> list[str]:
        """Lines of `Dilatorb` for the excited absorber (configuration 0)"""
        if structure[0].keyword == "Absorber":
            absorbers = [int(structure[0].lines[0]) - 1]
        else:
            absorbers = [i for i, atom in enumerate(atoms) if atom.z == self.absorber.Z]
        found: list[list[tuple[int, float]]] = []
        for i in absorbers:
            conf = chosen.get(i)
            dilate = (conf.dilate or {}) if conf else {}
            found.append([(list(conf.orbitals).index(orb) + 1, val) for orb, val in dilate.items()] if conf else [])
        if any(lines != found[0] for lines in found):
            raise ValueError(
                "atom_conf: the absorber atoms must have the same orbitals dilated -> choose one with `f.absorber = index`"
            )
        return [f"{self.spacer}0 {iorb} {value} ! excited absorber" for iorb, value in found[0]]

    def _warn_charge(self, atoms: list[WrittenAtom], chosen: dict[int, AtomConf], charge_free: bool) -> None:
        """Warning if the cell or molecule is not neutral: FDMNES stops without `Chfree`"""
        electrons = 0.0
        for i, conf in chosen.items():
            default = fdmnes_configuration(atoms[i].z)
            if any(orb.endswith("f") for orb in conf.orbitals):
                return  #: default f electrons not known (see `fdmnes_configuration()`)
            electrons += atoms[i].weight * sum(nel - default.get(orb, 0) for orb, nel in conf.orbitals.items())
        if abs(electrons) > 1e-4 and not charge_free:
            logger.warning(
                f"atom_conf: the charge is {-electrons:+.4g}, not neutral, FDMNES stops -> change the electrons "
                "(e.g. in 4s or 4p) or use `charge_free=True`"
            )

    def _screening_cards(self, values: dict[str, Any]) -> list[Card]:
        """Screening of the core hole: `[n l] charge`"""
        value: Screening | int | float | bool | None = values["screening"]
        if value is None or value is False:
            return []
        screening = value if isinstance(value, Screening) else Screening(charge=value)
        orbital = screening.orbital or default_screening_orbital(self.absorber.Z)
        n, l = parse_orbital(orbital)
        occupied = fdmnes_configuration(self.absorber.Z)
        if not self.atom_conf and occupied.get(orbital, 0) + screening.charge > 2 * (2 * l + 1):
            logger.warning(
                f"screening: the {orbital} orbital of {self.absorber.symbol} has no place for {screening.charge} electrons, "
                f"FDMNES may stop -> give another one, e.g. Screening(orbital='{max(int(x[0]) for x in occupied)}p', charge=0.5)"
            )
        excited = values["scf_exc"] or any("excited" in line.lower() for line in (self.extra or "").splitlines())
        if self.edge[1:] not in ("", "1") and not excited:
            logger.warning(f"screening: no effect at the {self.edge} edge, FDMNES does not include the core hole")
        numbers = [screening.charge] if screening.orbital is None else [n, l, screening.charge]
        return [self._card(KEYWORDS["screening"], " ".join(str(x) for x in numbers))]

    def _scf_cards(self, values: dict[str, Any]) -> list[Card]:
        """Self-consistency: `N_self` and `P_self` are used by FDMNES only with SCF

        Without SCF, FDMNES still uses `R_self` (one cycle to get the Fermi level)
        with min(Radius, 3.5) by default: it is written only if given.
        """
        if self._scf_is_on(values):
            values = values | {"rself": self._get_rself(values)}
            return self._cards(values, "scf", "scf_exc", "rself", "nself", "pself")
        self._warn_unused(values, "scf", *SCF_PARAMS)
        return self._cards(values, "rself")

    def _convolution_cards(self, values: dict[str, Any]) -> list[Card]:
        """Convolution: all its cards or none (`Conv_out` alone starts the convolution)"""
        if not values["convolution"]:
            self._warn_unused(values, "convolution", *CONVOLUTION_PARAMS)
            return []
        return [
            self._card("Convolution"),
            self._card("Conv_out", f"{self.fileout_prefix}_conv"),
            *self._cards(values, *CONVOLUTION_PARAMS),
        ]

    def _extra_cards(self) -> list[Card]:
        """Cards given as text by the user (`extra`), with their comments"""
        if self.extra is None:
            return []
        first, *lines = self.extra.splitlines()
        return [Card(keyword=first, lines=lines)]

    def get_sections(self, comment: str = "", struct_type: str | None = None) -> list[Section]:
        """Get the active cards of the FDMNES input, grouped in sections"""
        structure = self.get_structure_cards(struct_type=struct_type)
        values = self._get_values()
        title = f"{self._xs.name}: {self.absorber.symbol} ({self.absorber.Z}) {self.edge} edge{comment}"
        return [
            Section(
                cards=[
                    self._card("Header"),
                    self._card("Python"),
                    self._card("Comment", title),
                    self._card("Filout", self.fileout_prefix),
                ]
            ),
            Section(
                title="Calculation",
                cards=[
                    self._card("Edge", self.edge),
                    self._card("Range", self.erange),
                    *self._cards(values, "energpho"),
                    self._card("Radius", f"{self.radius:.2f}"),
                    *self._cards(
                        values,
                        "green",
                        "quadrupole",
                        "tddft",
                        "memory_save",
                        "relativism",
                        "spinorbit",
                        "density",
                        "density_all",
                        "hedin",
                        "spgr_atom",
                        "vmax",
                    ),
                    *self._polarize_cards(values),
                    *self._screening_cards(values),
                ],
            ),
            Section(title="Self-consistency", cards=self._scf_cards(values)),
            Section(title="Atoms", cards=self._atom_conf_cards(values, structure)),
            Section(title="Extra", cards=self._extra_cards()),
            Section(title=f"Structure ({self.struct_type})", cards=structure),
            Section(title="Convolution", cards=self._convolution_cards(values)),
        ]

    def get_input(
        self,
        comment: str = "",
        struct_type: str | None = None,
        template: None = None,
    ) -> str:
        """Get the FDMNES input text (only the active cards)

        Parameters
        ----------
        comment : str
            text added to the `Comment` card
        struct_type : str or None
            type of the structure [None -> `self.struct_type`]
        template : None
            removed in 2026.2.0
        """
        if template is not None:
            raise DeprecationError(REMOVED_TEMPLATE)
        header = [
            "FDMNES input file generated by larixite",
            isotime(),
            f"larixite : {larixite_version.split('.post')[0]}",
            f"pymatgen : {pymatgen_version}",
        ]
        return render_input(header, self.get_sections(comment=comment, struct_type=struct_type))

    def write_input(
        self, inputtext: str | None = None, outdir: str | Path | None = None
    ) -> Path:
        """Write the FDMNES input text to disk and return the job output directory

        The job directory `{outdir}/{fileout_prefix}_{YYMMDD}_{HHMMSS}` contains:

        - `{fileout_prefix}.inp`: FDMNES input file
        - `fdmfile.txt`: FDMNES file list
        - `{fileout_prefix}_struct.json`: the structure used (pymatgen JSON), from
          which `from_yaml()` restores it (see `dump_params()`)
        - struct_type "molecule" with partially occupied sites only,
          `{fileout_prefix}_cluster.json`: the cluster used (pymatgen JSON)
        - struct_type "cif" only, the CIF file read by FDMNES: the source file
          (copied) if the structure is not modified, otherwise
          `{fileout_prefix}_struct.cif` (written from the modified structure)
        - `{fileout_prefix}_params.yaml`: input parameters (see `dump_params()`)
        - `provenance.yaml`: write-once provenance record (see `dump_provenance()`)
        """
        self._modified_cache = None
        modified = self._is_modified()
        if modified and not self._xs.modifications:
            logger.warning(
                f"[{self._xs.label}] structure differs from {self._xs.filepath} but no modification is recorded (see `XasStructure.modify()`)"
            )
        if not modified and self._xs.modifications:
            logger.warning(
                f"[{self._xs.label}] modifications {self._xs.modifications} recorded, but the structure equals {self._xs.filepath}"
            )
        self._modified_cache = modified
        try:
            return self._write_input(inputtext=inputtext, outdir=outdir)
        finally:
            self._modified_cache = None

    def _write_input(
        self, inputtext: str | None = None, outdir: str | Path | None = None
    ) -> Path:
        """See `write_input()`"""
        if inputtext is None:
            inputtext = self.get_input()
        if isinstance(outdir, str):
            outdir = Path(outdir)
        if outdir is None:
            outdir = self.outdir
        tstamp = time.strftime("%y%m%d_%H%M%S")  #: 260518_144910
        jobdir = outdir / f"{self.fileout_prefix}_{tstamp}"
        jobdir.mkdir(parents=True, exist_ok=True)
        fileout_name = f"{self.fileout_prefix}.inp"
        fnout = jobdir / fileout_name
        with open(fnout, "w") as fp:
            fp.write(inputtext)
        with open(jobdir / "fdmfile.txt", "w") as fp:
            fp.write(f"1\n{fileout_name}\n")
            logger.info(f"written {fp.name}")
        if self.struct_type is not None and "cif" in self.struct_type.lower():
            if self._generates_cif():
                if not isinstance(self._xs.struct, Structure):
                    raise AttributeError(
                        f"[{self._xs.label}] cannot write a CIF file from a {type(self._xs.struct).__name__}"
                    )
                cifpath = jobdir / self._cif_filename()
                CifWriter(self._xs.struct, symprec=0.01, refine_struct=False).write_file(cifpath)
                logger.info(f"written {cifpath.name}")
            else:
                src = Path(self._xs.filepath)
                shutil.copy2(src, jobdir)
                logger.info(f"copied {src.name} to {jobdir}")
        self._jobs.append(jobdir)
        _ = self.dump_params(jobdir / f"{self.fileout_prefix}_params.yaml")
        _ = self.dump_provenance(jobdir)
        return jobdir

    def write_sbatch(
        self,
        jobdir: str | Path | None = None,
        template: str | Path | None = None,
        ncpus: int = 12,
        nnodes: int = 1,
        mem_per_cpu: str = "16GB",
        walltime: str = "8:00:00",
        constraint: str = "",
        partition: str = "nice,nice-long",
        **kwargs,
    ) -> Path:
        """Generates a SBATCH file (SLURM workload manager) using a template

        Arguments
        ---------
        jobdir: str, Path or None
            path to the job directory to write the SBATCH file
            if None: uses last job directory
        template: str, Path or None
            path to the SBATCH template file
            if None, the default template will be used (`fdmnes_sbatch_esrf.tmpl`)
        **kwargs
            keyword arguments to be replaced in the template file

        Returns
        -------
        None: writes `{self.fileout_prefix}.sbatch`

        """
        if template is None:
            template = TEMPLATE_FOLDER / "fdmnes_sbatch_esrf.tmpl"
        if jobdir is None:
            try:
                jobdir = self._jobs[-1]
            except IndexError:
                logger.error("execute `write_input` first")
                return
        if isinstance(jobdir, str):
            jobdir = Path(jobdir)
        sbatchout = jobdir / f"{self.fileout_prefix}.sbatch"
        kwargs = {
            "jobname": self.fileout_prefix,
            "nnodes": nnodes,
            "ncpus": ncpus,
            "mem_per_cpu": mem_per_cpu,
            "walltime": walltime,
            "constraint": constraint,
            "partition": partition,
            **kwargs,
        }
        with open(sbatchout, "w") as fp, open(template) as tp:
            fp.write(tp.read().format(**kwargs))
            logger.info(f"written {fp.name}")
        return sbatchout

    def run_sbatch(self, jobdir: Path) -> str | None:
        """Submit the sbatch script via `sbatch --parsable`.

        Writes `status.yaml` with status=``submitted`` and the SLURM job ID.
        Returns the job ID on success, None on failure.
        """
        sbatch_script = jobdir / f"{self.fileout_prefix}.sbatch"
        if not sbatch_script.exists():
            logger.warning(f"No sbatch script found for job {self.fileout_prefix}")
            return None

        try:
            result = subprocess.run(
                ["sbatch", "--parsable", str(sbatch_script)],
                capture_output=True,
                text=True,
                check=True,
                cwd=jobdir,
                env=_clean_env(),
            )
            slurm_job_id = result.stdout.strip()
            status_file = jobdir / "status.yaml"
            status_file.write_text(
                yaml.dump(
                    {
                        "status": "submitted",
                        "slurm_job_id": slurm_job_id,
                    }
                )
            )
            logger.info(
                f"SUBMITTED job {self.fileout_prefix} (slurm job id: {slurm_job_id})"
            )
            return slurm_job_id
        except subprocess.CalledProcessError as e:
            logger.error(f"FAILED to submit job {self.fileout_prefix}: {e}")
            return None

    @staticmethod
    def _model_record(model: CardModel) -> dict[str, Any]:
        """Content of a parameter with several values, for the YAML"""
        return model.model_dump(mode="json", exclude_defaults=True)

    def dump_params(self, yamlpath: str | Path | None = None) -> Path:
        """Dump input parameters to a YAML file

        The structure in use is dumped next to the YAML file as pymatgen JSON
        (`{fileout_prefix}_struct.json`), recorded in the `structure` key with the
        absorber site and the modifications (see `XasStructure.modify()`).
        For struct_type "molecule" with partially occupied sites, the cluster used is
        dumped too (`{fileout_prefix}_cluster.json`, key `cluster_json`).

        `structpath` is relative to the directory of the YAML file, or only the file
        name if the source file is outside the project (see `relative_source()`).
        `outdir` is not written: it depends on the machine.

        Parameters
        ----------
        yamlpath : str | Path | None
            path to the output YAML file
            if None: writes `{jobdir}/{fileout_prefix}_params.yaml`
            if jobdir doesn't exist yet, writes next to the structural file

        Returns
        -------
        Path
            path to the written YAML file
        """
        params_dict: dict[str, Any] = {name: getattr(self, name) for name in type(self).model_fields}
        params_dict["absorber"] = self.absorber.symbol
        del params_dict["outdir"]
        if isinstance(self.polarize, list):
            params_dict["polarize"] = [self._model_record(pol) for pol in self.polarize]
        if isinstance(self.atom_conf, list):
            params_dict["atom_conf"] = [self._model_record(conf) for conf in self.atom_conf]
        if isinstance(self.screening, Screening):
            params_dict["screening"] = self._model_record(self.screening)

        if yamlpath is None:
            if self._jobs:
                yamlpath = self._jobs[-1] / f"{self.fileout_prefix}_params.yaml"
            else:
                yamlpath = (
                    Path(self.structpath).parent / f"{self.fileout_prefix}_params.yaml"
                )

        if isinstance(yamlpath, str):
            yamlpath = Path(yamlpath)

        if self.structpath is not None:
            params_dict["structpath"] = (
                relative_source(self.structpath, yamlpath.parent) or self.structpath.name
            )
        record = self._structure_record()
        params_dict["structure"] = record
        jsonpath = yamlpath.parent / record["json"]
        jsonpath.write_text(self._xs.struct.to(fmt="json"))
        logger.info(f"written {jsonpath.name}")
        cluster_name = self._cluster_filename()
        if cluster_name is not None:
            record["cluster_json"] = cluster_name
            (yamlpath.parent / cluster_name).write_text(self._get_cluster().to_json())
            logger.info(f"written {cluster_name}")

        with open(yamlpath, "w") as fp:
            yaml.dump(params_dict, fp, Dumper=_ParamsDumper, default_flow_style=None, sort_keys=False)
        logger.info(f"written {yamlpath.name}")
        return yamlpath

    def dump_provenance(self, jobdir: str | Path) -> Path:
        """Write the provenance record `{jobdir}/provenance.yaml`

        Called once by `write_input()`; not updated afterwards.

        Keys: `schema`, `created` (ISO 8601 local time), `structure_file`,
        `structure_path`, `structure_sha256` (the source structure file, its path
        relative to the job directory and the sha256 of its bytes; the path is None
        if the file does not exist or is outside the project, see
        `relative_source()`; all None if the structure does not come from a
        file), `structure_json`, `structure_json_sha256` (the structure
        used, see `dump_params()`; None if not written yet), `absorber_idx`,
        `modified` (structure differs from the source file), `modifications`,
        `code`, `code_version` (None if unknown), `larixite_version`. Only for a
        cluster with partially occupied sites: `cluster_json`, `cluster_json_sha256`.

        Parameters
        ----------
        jobdir : str | Path
            path to the job directory

        Returns
        -------
        Path
            path to the written YAML file
        """
        jobdir = Path(jobdir)
        structpath = self._xs.filepath
        structure_file, structure_path, structure_sha256 = None, None, None
        if structpath is not None:
            structpath = Path(structpath).resolve()
            structure_file = structpath.name
            structure_sha256 = self._source_sha256
            if structpath.is_file():
                structure_path = relative_source(structpath, jobdir)
                structure_sha256 = hashlib.sha256(structpath.read_bytes()).hexdigest()
        record = self._structure_record()
        jsonpath = jobdir / record["json"]
        json_sha256 = None
        if jsonpath.is_file():
            json_sha256 = hashlib.sha256(jsonpath.read_bytes()).hexdigest()
        prov = {
            "schema": 2,
            "created": isotime(sep="T"),
            "structure_file": structure_file,
            "structure_path": structure_path,
            "structure_sha256": structure_sha256,
            "structure_json": record["json"],
            "structure_json_sha256": json_sha256,
            "absorber_idx": record["absorber_idx"],
            "modified": record["modified"],
            "modifications": record["modifications"],
            "code": "fdmnes",
            "code_version": None,
            "larixite_version": larixite_version,
        }
        cluster_name = self._cluster_filename()
        if cluster_name is not None:
            path = jobdir / cluster_name
            prov["cluster_json"] = cluster_name
            prov["cluster_json_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest() if path.is_file() else None
        provpath = jobdir / "provenance.yaml"
        with open(provpath, "w") as fp:
            yaml.safe_dump(prov, fp, default_flow_style=False, sort_keys=False)
        logger.info(f"written {provpath.name}")
        return provpath

    @classmethod
    def from_yaml(cls, yamlpath: str | Path) -> "FdmnesXasInput":
        """Restore a FdmnesXasInput object from a YAML parameters file

        The structure is restored from the pymatgen JSON written next to the YAML
        file (`structure` key, see `dump_params()`), with its absorber site and
        modifications; the source file (`structpath`) is not read. The cluster of
        partially occupied sites is also the stored one, built again only if the
        structure, absorber, radius or seed are changed. Files written by
        older versions (no `structure` key) fall back to reading `structpath`.

        For a job directory (the `.inp` file is next to the YAML file), `outdir` is the
        directory that contains it: a job written again goes next to the restored one.

        Parameters
        ----------
        yamlpath : str | Path
            path to the YAML file previously written by `dump_params()`

        Returns
        -------
        FdmnesXasInput
            reconstructed input object
        """
        if isinstance(yamlpath, str):
            yamlpath = Path(yamlpath)

        with open(yamlpath) as fp:
            params_dict = yaml.safe_load(fp)

        jobdir = yamlpath.resolve().parent
        recorded = params_dict.pop("structpath")
        structpath = find_source(recorded, jobdir)
        record = params_dict.pop("structure", None)
        #: "!" placeholders (files written before they were mapped to None)
        kwargs: dict[str, Any] = {
            k: (None if v == "!" else v) for k, v in params_dict.items()
        }
        if kwargs.get("params") is not None:
            kwargs = convert_old_params(kwargs)
        if (jobdir / f"{kwargs.get('fileout_prefix')}.inp").is_file():
            kwargs["outdir"] = jobdir.parent
        if record is None:
            if structpath is None or not structpath.is_file():
                structpath = Path(recorded)  #: relative to the working directory
            logger.warning(
                f"{yamlpath.name}: no `structure` record (older larixite) -> structure read from {structpath}"
            )
            return cls(structpath, **kwargs)
        jsonpath = yamlpath.parent / record["json"]
        pmgcls = Structure if record["class"] == "cif" else Molecule
        obj = pmgcls.from_str(jsonpath.read_text(), fmt="json")
        xs = get_structure_from_pmg(
            obj,
            kwargs["absorber"],
            label=record["label"],
            source=structpath,
            name=record["name"],
            frame=record.get("frame", 0),
        )
        #: the absorber atom is tagged in the JSON; the recorded index is a check
        #: (or the fallback for JSON written without the tag)
        if not any(site.properties.get(ABSORBER_TAG) for site in obj):
            xs._set_absorber_tag(record["absorber_idx"])
            xs.build_sites()
        elif xs.absorber_idx != record["absorber_idx"]:
            logger.warning(
                f"{yamlpath.name}: absorber site {xs.absorber_idx} (tag) differs from the recorded {record['absorber_idx']}"
            )
        xs.modifications = list(record.get("modifications", []))
        inp = cls(xs, **kwargs)
        if not record.get("modified", True):
            inp._restored = obj.copy()
        if record.get("cluster_json"):
            clusterpath = jobdir / record["cluster_json"]
            if clusterpath.is_file():
                inp._stored_cluster = StoredCluster(
                    cluster=Molecule.from_str(clusterpath.read_text(), fmt="json"),
                    struct=obj.copy(),
                    absorber=xs.absorber,
                    absorber_idx=xs.absorber_idx,
                    cluster_size=xs.cluster_size,
                    seed=xs.seed,
                )
            else:
                logger.warning(f"{clusterpath.name} not found -> cluster built again with seed={inp.seed}")
        provpath = jobdir / "provenance.yaml"
        if provpath.is_file():
            prov = yaml.safe_load(provpath.read_text()) or {}
            if structpath is not None and prov.get("structure_file") == structpath.name:
                inp._source_sha256 = prov.get("structure_sha256")
        inp._compare_with_file(yamlpath.parent / f"{inp.fileout_prefix}.inp")
        return inp


    def _compare_with_file(self, inpfile: Path) -> None:
        """Warning if the input is not the one written in the file"""
        if not inpfile.is_file():
            return
        old = {card.keyword: card.lines for card in read_cards(inpfile.read_text())}
        new = {card.keyword: card.lines for card in read_cards(self.get_input())}
        diff = [key for key in {**old, **new} if key != "Comment" and old.get(key) != new.get(key)]
        if diff:
            logger.warning(f"the restored input differs from {inpfile.name}: {', '.join(diff)}")


def struct2fdmnes(
    inp: str | Path,
    absorber: str | int | Element,
    frame: int = 0,
    format: str = "cif",
    filename: None | str = None,
    radius: float = 7,
    edge: str | None = None,
    optimize: bool = True,
    green: bool = True,
) -> dict:
    """convert CIF/XYZ  into a dictionary of {name: text} for FDMNES output files

    Parameters
    ----------
    inp : str or Path
        text of CIF file, name of CIF file, or Path to CIF file
    absorber : str, int, or Element
        Atomic symbo or number of the absorbing element
    frame : int, optional
        Index of the structure for multi-frame structures in the CIF file [0]
    format : str
        format of text : 'cif' or 'xyz' ['cif']
    filename : str
        full path to filename  ['unknown.{format}']
    optimize : bool
        optimize input parameters based on absorber and structure [True]
    green : bool
        use muffin-tin approximation [True]

    Returns
    -------
    dict
        Dictionary with the FDMNES input

    """
    if len(str(inp)) < 512 and Path(inp).exists():
        if filename is None:
            filename = Path(inp).absolute().as_posix()
        inp = read_textfile(inp)
    if filename is None:
        filename = f"unknown.{format}"

    if isinstance(absorber, str):
        absorber = Element(absorber)
    elif isinstance(absorber, int):
        absorber = Element.from_Z(absorber)

    structs = get_structure_from_text(
        inp, absorber, frame=frame, format=format, filename=filename
    )
    fout_prefix = f"{filename.replace('.', '_')}_{absorber.symbol}"
    fout_name = f"{fout_prefix}.inp"
    fdm = FdmnesXasInput(
        structs,
        absorber=absorber,
        frame=frame,
        edge=edge,
        radius=radius,
        fileout_prefix=fout_prefix,
        optimize=optimize,
    )
    fdm.green = green
    return {"fdmfile.txt": f"1\n{fout_name}\n", fout_name: fdm.get_input()}
