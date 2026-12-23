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
from pymatgen.core.periodic_table import DummySpecies, Species
from pymatgen.core.sites import Site
from pymatgen.io.cif import CifWriter
from larixite.struct import get_structure, get_structure_from_text, get_structure_from_pmg
from larixite.struct.xas import ABSORBER_TAG, XasStructure, site_label
from larixite.struct.xas_cif import XasStructureCif
from larixite.fdmnes.cards import Card, DeprecationError, Section, read_cards, render_input
from larixite.fdmnes.models import (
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

    group: int  #: index of the site in the list of sites used
    istruct: int  #: index of the site in `XasStructure.struct`
    site: Site
    species: Element | Species | DummySpecies  #: the element, if it has several oxidation states on the site
    occupancy: float  #: total of the element on the site
    label: str  #: species with their occupancies, e.g. `Fe2+:0.5 Fe3+:0.5`
    wyckoff: str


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
        calculate a single atom: `f.absorber = "O"` (element) or `f.absorber = 0` (index of
        the atom in the list written in the input, from 0)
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
        if name in ("radius", "struct_type"):
            setattr(self._xs, name, getattr(self, name))

    @property
    def params(self) -> None:
        """Removed in 2026.2.0"""
        raise DeprecationError(REMOVED_PARAMS)

    def _set_absorber(self, value: str | int | Element) -> None:
        """Change the absorber: an element or a single atom

        - `f.absorber = "Fe"`: all the atoms of the element (`Z_absorber`)
        - `f.absorber = 0`: only the atom with this index, from 0, in the list of atoms
          (`Absorber`); its element and position are printed. For a crystal it is the
          list written in the input (`Crystal`), for a molecule the one of the structural file.

        `f.absorber` always gives the element. A molecule is always calculated for a single
        atom: with an element, the first one. The structure given at the creation is not changed.
        """
        if isinstance(value, bool) or not isinstance(value, (str, Element)) and not hasattr(value, "__index__"):
            raise ValueError(f"absorber: needs an element or the index of an atom (got {value!r})")
        idx: int | None = None
        species: str | None = None
        if isinstance(value, (str, Element)):
            elem = _to_element(value)
            if elem.symbol not in {el.symbol for el in self._xs.struct.composition.elements}:
                raise ValueError(f"absorber: {elem.symbol} is not in the structure ({self._xs.formula})")
        else:
            atoms = self._list_atoms()
            iatom = value.__index__()
            if not 0 <= iatom < len(atoms):
                listed = ", ".join(f"{i}: {sp.symbol}" for i, (_, sp) in enumerate(atoms[:20]))
                more = ", ..." if len(atoms) > 20 else ""
                raise ValueError(f"absorber: no atom {iatom}, the atoms are {listed}{more}")
            idx, sp = atoms[iatom]
            elem, species = Element(sp.symbol), str(sp)
        if elem != self._xs.absorber or (idx is not None and idx != self._xs.absorber_idx):
            #: the structure may be used by other inputs
            xs = deepcopy(self._xs)
            xs.absorber = elem
            xs._set_absorber_tag(xs.get_absorber_indexes()[0] if idx is None else idx)
            xs.build_sites()
            self._xs = xs
        super().__setattr__("absorber", elem)
        super().__setattr__("absorber_site_only", idx is not None)
        if self._auto_edge:
            super().__setattr__("edge", default_edge(elem.Z))
        if idx is not None:
            print(f"absorber: atom {iatom}, {self._describe_site(idx, species)}")

    def _describe_site(self, idx: int, species: str | None) -> str:
        """Element, label and position of a site of the structure"""
        site = self._xs.struct[idx]
        name = species or self.absorber.symbol
        label = f" ({site.label})" if site.label not in (None, name) else ""
        is_crystal = isinstance(self._xs, XasStructureCif)
        coords = [wrap_frac_coord(float(x)) for x in site.frac_coords] if is_crystal else site.coords
        unit = "fractional" if is_crystal else "A"
        return f"{name}{label} at {' '.join(f'{x:.4f}' for x in coords)} ({unit})"

    def _list_atoms(self) -> list[tuple[int, Any]]:
        """Atoms that can be chosen with an index: (index in `xs.struct`, species)"""
        if isinstance(self._xs, XasStructureCif):
            return [(atom.istruct, atom.species) for atom in self._crystal_atoms()]
        return [(i, site.species.elements[0]) for i, site in enumerate(self._xs.struct)]

    def _absorber_line(self) -> int:
        """Index of the absorber atom in the list of atoms (see `_set_absorber()`)"""
        if not isinstance(self._xs, XasStructureCif):
            return self._xs.absorber_idx
        group = (
            self._xs.absorber_idx
            if self._xs.space_group_setting is None
            else self._xs.absorber_unique_idx
        )
        lines = [
            i
            for i, atom in enumerate(self._crystal_atoms())
            if atom.group == group and atom.species.Z == self._xs.absorber.Z
        ]
        if not lines:
            errmsg = f"[{self._xs.label}] absorber site not found in the crystal atom list"
            logger.error(errmsg)
            raise ValueError(errmsg)
        return lines[0]

    def show_params(self) -> None:
        """Print all the parameters: attribute, value and description"""
        rows: list[tuple[str, str, str]] = []
        for name, info in type(self).model_fields.items():
            value = getattr(self, name)
            text = value.symbol if isinstance(value, Element) else value
            text = str(text) if isinstance(text, Path) else repr(text)
            description = info.description or ""
            if name == "absorber" and self.absorber_site_only:
                description += f", only the atom {self._absorber_line()}"
            rows.append((name, text, description))
        for name, text, description in rows:
            print(f"{name:18s} {text:32s} {description}")

    @property
    def xs(self):
        return self._xs

    def _is_modified(self) -> bool:
        """`self.xs.is_modified()`, cached during `write_input()`"""
        if self._modified_cache is not None:
            return self._modified_cache
        return self._xs.is_modified()

    def _cif_filename(self) -> str:
        """Name of the CIF file read by FDMNES (struct_type "cif")

        The source file name if the structure is not modified, otherwise
        `{fileout_prefix}_struct.cif` (written by `write_input()`)
        """
        if self._is_modified():
            return f"{self.fileout_prefix}_struct.cif"
        return Path(self._xs.filepath).name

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
        """Values of the parameters written in the input: attributes, completed by `optimize`"""
        values: dict[str, Any] = {name: getattr(self, name) for name in KEYWORDS}
        if not self.optimize:
            return values
        added = {k: v for k, v in self.optimize_params().items() if values[k] is None}
        if added:
            logger.info(f"optimize: {', '.join(f'{k}={v}' for k, v in added.items())}")
        if added.get("spinorbit"):
            logger.info(
                "Spinorbit enabled. **NOTE**: the simulations are typically 4 to 8 times longer and need 2 times more memory space"
            )
        return values | added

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
            - Molecule -> TODO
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
                site, elem = atom.site, atom.species
                #: fractional coordinates reduced to [0, 1) as FDMNES does (see `wrap_frac_coord`)
                fa, fb, fc = (wrap_frac_coord(float(x)) for x in (site.a, site.b, site.c))
                lines.append(
                    f"{elem.Z:>3d} {fa:15.10f} {fb:15.10f} {fc:15.10f} {format_occupancy(atom.occupancy)} !{site.label:>4s} {atom.wyckoff:>4s} {atom.label:>4s}"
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
            self._xs.radius = self.radius  #: the structure may be shared with other inputs
            mol = self._xs.cluster
            map_mol_by_dist = [(0, 0)]
            for i, site in enumerate(mol[1:]):
                isite = i + 1
                dist = mol.get_distance(0, isite)
                map_mol_by_dist.append((isite, dist))
            atoms = [f"{self.spacer}1.0 1.0 1.0 90.0 90.0 90.0"]
            for i, dist in sorted(map_mol_by_dist, key=lambda x: x[1]):
                site = mol[i]
                if not len(site.species) == 1:
                    raise NotImplementedError("TODO: partial site occupancy")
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
        if self._xs.space_group_setting is None:
            wyckoffs = {idx: wyckoff for idx, *_, wyckoff in self._xs.unique_sites}
            sites = [
                (i, i, site, wyckoffs[self._xs.unique_map[site_label(site)] - 1])
                for i, site in enumerate(self._xs.struct)
            ]
        else:
            sites = [
                (idx, istruct, site, wyckoff)
                for idx, site, istruct, _, _, wyckoff in self._xs.unique_sites
            ]
        atoms: list[CrystalAtom] = []
        for group, istruct, site, wyckoff in sites:
            elements: dict[int, list[tuple[Any, float]]] = {}
            for species, occ in site.species.items():
                elements.setdefault(species.Z, []).append((species, occ))
            for z, found in elements.items():
                atoms.append(
                    CrystalAtom(
                        group=group,
                        istruct=istruct,
                        site=site,
                        species=found[0][0] if len(found) == 1 else Element.from_Z(z),
                        occupancy=sum(occ for _, occ in found),
                        wyckoff=wyckoff,
                        label=str(found[0][0]) if site.is_ordered else " ".join(sorted(f"{sp}:{occ:.4}" for sp, occ in found)),
                    )
                )
        return atoms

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

    def _screening_cards(self, values: dict[str, Any]) -> list[Card]:
        """Screening of the core hole: `[n l] charge`"""
        value: Screening | int | float | bool | None = values["screening"]
        if value is None or value is False:
            return []
        screening = value if isinstance(value, Screening) else Screening(charge=value)
        orbital = screening.orbital or default_screening_orbital(self.absorber.Z)
        n, l = parse_orbital(orbital)
        occupied = fdmnes_configuration(self.absorber.Z)
        if occupied.get(orbital, 0) + screening.charge > 2 * (2 * l + 1):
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
        #: SCF_exc turns SCF on
        if values["scf"] or (values["scf"] is None and values["scf_exc"]):
            if values["rself"] is None:
                values = values | {"rself": float(min(self.radius, 3.5))}
            return self._cards(values, "scf", "scf_exc", "rself", "nself", "pself")
        self._warn_unused(values, "scf", "scf_exc", "nself", "pself")
        return self._cards(values, "rself")

    def _convolution_cards(self, values: dict[str, Any]) -> list[Card]:
        """Convolution: all its cards or none (`Conv_out` alone starts the convolution)"""
        names = ("ecut", "dec", "gamma_hole", "ecent", "elarg", "gamma_max", "gaussian", "estart")
        if not values["convolution"]:
            self._warn_unused(values, "convolution", *names)
            return []
        return [
            self._card("Convolution"),
            self._card("Conv_out", f"{self.fileout_prefix}_conv"),
            *self._cards(values, *names),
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
        - struct_type "cif" only, the CIF file read by FDMNES: the source file
          (copied) if the structure is not modified, otherwise
          `{fileout_prefix}_struct.cif` (written from the modified structure)
        - `{fileout_prefix}_params.yaml`: input parameters (see `dump_params()`)
        - `provenance.yaml`: write-once provenance record (see `dump_provenance()`)
        """
        self._modified_cache = None
        modified = self._xs.is_modified()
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
            if self._is_modified():
                if not isinstance(self._xs.struct, Structure):
                    raise AttributeError(
                        f"[{self._xs.label}] cannot write a CIF file from a {type(self._xs.struct).__name__}"
                    )
                cifpath = jobdir / self._cif_filename()
                CifWriter(self._xs.struct, symprec=0.01, refine_struct=False).write_file(cifpath)
                logger.info(f"written {cifpath.name} (modified structure)")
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
        params_dict["structpath"] = str(self.structpath)
        params_dict["absorber"] = self.absorber.symbol
        params_dict["outdir"] = str(self.outdir)
        if isinstance(self.polarize, list):
            params_dict["polarize"] = [self._model_record(pol) for pol in self.polarize]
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

        record = self._structure_record()
        params_dict["structure"] = record
        jsonpath = yamlpath.parent / record["json"]
        jsonpath.write_text(self._xs.struct.to(fmt="json"))
        logger.info(f"written {jsonpath.name}")

        with open(yamlpath, "w") as fp:
            yaml.dump(params_dict, fp, Dumper=_ParamsDumper, default_flow_style=None, sort_keys=False)
        logger.info(f"written {yamlpath.name}")
        return yamlpath

    def dump_provenance(self, jobdir: str | Path) -> Path:
        """Write the provenance record `{jobdir}/provenance.yaml`

        Called once by `write_input()`; not updated afterwards.

        Keys: `schema`, `created` (ISO 8601 local time), `structure_file`,
        `structure_path`, `structure_sha256` (the source structure file and the
        sha256 of its bytes, None if the structure does not come from an
        existing file), `structure_json`, `structure_json_sha256` (the structure
        used, see `dump_params()`; None if not written yet), `absorber_idx`,
        `modified` (structure differs from the source file), `modifications`,
        `code`, `code_version` (None if unknown), `larixite_version`.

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
            structure_path = str(structpath)
            if structpath.is_file():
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
        modifications; the source file (`structpath`) is not read. Files written by
        older versions (no `structure` key) fall back to reading `structpath`.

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

        structpath = params_dict.pop("structpath")
        record = params_dict.pop("structure", None)
        #: "!" placeholders (files written before they were mapped to None)
        kwargs: dict[str, Any] = {
            k: (None if v == "!" else v) for k, v in params_dict.items()
        }
        if kwargs.get("params") is not None:
            kwargs = convert_old_params(kwargs)
        if record is None:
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
