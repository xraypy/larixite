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
from typing import Any
import yaml
from dataclasses import dataclass
from pathlib import Path
import os
import shutil
import subprocess
from pymatgen.core import __version__ as pymatgen_version, Element, Molecule, Structure
from pymatgen.io.cif import CifWriter
from larixite.struct import get_structure, get_structure_from_text, get_structure_from_pmg
from larixite.struct.xas import ABSORBER_TAG, XasStructure, site_label
from larixite.struct.xas_cif import XasStructureCif
from larixite.fdmnes.cards import Card, DeprecationError, Section, render_input
from larixite.utils import get_logger, isotime, read_textfile
from larixite.version import __version__ as larixite_version


logger = get_logger("larixite.fdmnes")

TEMPLATE_FOLDER = Path(Path(__file__).parent.parent, "templates")

REMOVED_TEMPLATE = (
    "the FDMNES input template (`tmplpath`, `template`) was removed in larixite 2026.2.0: "
    "larixite writes the input file from the parameters of `FdmnesXasInput`; "
    "to write your own text use `write_input(inputtext=...)`"
)

FDMNES_DEFAULT_PARAMS = {  #: "FDMNES key name": True/False
    "Energpho": False,
    "Quadrupole": False,
    "Polarize": False,  #: -> TODO: implement giving polarization vectors
    "Density": False,
    "Density_all": False,
    "Green": True,
    "Memory_save": True,
    "Relativism": False,
    "Spinorbit": False,
    "SCF": False,
    "SCF_exc": False,
    "R_self": True,
    "N_self": True,
    "P_self": True,
    "Vmax": False,
    "Screening": False,  #: -> TODO
    "Dilatorb": False,  #: -> TODO
    "TDDFT": False,
    "SpGr_atom": False,  #: `Full_atom` is by default since March 2026
    "Hedin": False,  #: `PBE69` is by default since March 2026
    "Atom_conf": False,  #: preferred over `Atom` (permits to keep atomic number in the list of atoms) -> TODO
    "COOP": False,  #: -> TODO
    "Convolution": True,
    "E_cut": False,  #: taken from E_fermi
    "Dec": False,  #: apply energy shift by E_cut
    "Ecent": True,  #: arctan center
    "Elarg": True,  #: arctan width
    "Gamma_hole": False,  #: use core-hole broadening
    "Gamma_max": True,
    "Gaussian": False,
}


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


@dataclass
class FdmnesXasInput:
    """Input generator for a XAS calculation with FDMNES"""

    structpath: (
        str | Path | XasStructure
    )  #: str or path to the structural file, or directly the XasStructure object
    absorber: str | int | Element  #: atomic symbol or number of the absorbing element
    edge: str | None = None  #: edge for calculation
    struct_type: str | None = None  #: type of the structure
    frame: int = (
        0  #: index of the frame inside the structure (e.g. for multi-frame XYZ files)
    )
    radius: float = 7  #: radius of the calculation
    green: bool = True  #: use muffin-tin approximation
    scf: bool = False  #: enable SCF
    erange: str = "-10.0 0.25 60.0 1.0 100.0"  #: energy range
    rself: float | None = None  #: radius for the SCF calculation
    nself: int = 100  #: number of maximum iterations for the SCF calculation
    pself: float = 0.025  #: initial weight for the SCF calculation
    vmax: float | str | None = None  #: maximum potential value for molecules
    fileout_prefix: str | None = None  #: prefix for the FDMNES job (deafault: "job" / extension: .inp)
    tmplpath: None = None  #: removed in 2026.2.0 (the input file is not based on a template anymore)
    params: dict[str, bool] | None = None  #: enable/disable parameters for FDMNES
    optimize: bool = False  #: optimize the input parameters
    spacer: str = "   "  #: spacer string for the FDMNES input text
    outdir: str | Path | None = None  #: path to the output directory of the FDMNES jobs
    ecut: float | str | None = None  #: energy cutoff for the convolution
    ecent: float = 30.  #: energy center for the convolution
    elarg: float = 30.  #: energy width for the convolution
    gamma_hole: float | str | None = None  #: start width of the energy convolution (None -> core-hole broadening)
    gamma_max: float = 8  #: maximum energy for the convolution
    gaussian: float | str | None = None  #: gaussian broadening (= experimental braodening)
    estart: float | str | None = None  #: starting energy for the output spectrum
    absorber_site_only: bool = False  #: crystal: calculate only the inequivalent site of the absorber atom (`Absorber`), not all sites of the absorbing element (`Z_absorber`)

    def __post_init__(self):
        """Validate and optimize attributes"""
        #: absorber
        if isinstance(self.absorber, str):
            self.absorber = Element(self.absorber)
        elif isinstance(self.absorber, int):
            self.absorber = Element.from_Z(self.absorber)
        #: init structure object and type
        if isinstance(self.structpath, str):
            self.structpath = Path(self.structpath)
        if isinstance(self.structpath, XasStructure):
            self._xs = self.structpath
            if self._xs.absorber != self.absorber:
                errmsg = (
                    f"absorber {self.absorber} differs from the absorber {self._xs.absorber} of the structure "
                    f"-> change it with `XasStructure.modify(..., absorber=\"{self.absorber}\")`"
                )
                logger.error(errmsg)
                raise ValueError(errmsg)
            self.structpath = self._xs.filepath
        else:
            self._xs = get_structure(self.structpath, absorber=self.absorber)
        if self.fileout_prefix is None:
            self.fileout_prefix = "job"
        #: parameters
        #: always a copy: neither the defaults nor the dict given by the user are modified
        self.params = dict(
            FDMNES_DEFAULT_PARAMS if self.params is None else self.params
        )
        self.params["Green"] = self.green
        self.params["SCF"] = self.scf
        #: radius
        self.set_radius(self.radius)
        #: R_self
        if self.rself is None:
            self.set_rself()
        else:
            self.params["R_self"] = True
        #: atictivate Vmax if given by the user
        if self.vmax is None:
            self.params["Vmax"] = False
            self.vmax = "!"
        else:
            self.params["Vmax"] = True
        #: structure type
        if self.struct_type is None:
            self.struct_type = self._xs.struct_type
        else:
            self._xs.struct_type = self.struct_type
        #: absorption edge
        self.validate_edge()
        #: optimize params
        if self.optimize:
            self.params = self.optimize_params()
        #: set outdir to None before writing the input
        if isinstance(self.outdir, str):
            self.outdir = Path(self.outdir)
        if self.outdir is None:
            self.outdir = Path.home() / ".larixite" / "fdmnes"
        #: CONVOLUTION
        if self.ecut is None:
            self.params["E_cut"] = False
            self.ecut = "!"
        else:
            self.params["E_cut"] = True
        if self.gamma_hole is None:
            self.params["Gamma_hole"] = False
            self.gamma_hole = "!"
        else:
            self.params["Gamma_hole"] = True
        if self.gaussian is None:
            self.params["Gaussian"] = False
            self.gaussian = "!"
        else:
            self.params["Gaussian"] = True
        if self.estart is None:
            self.params["Estart"] = False
            self.estart = "!"
        else:
            self.params["Estart"] = True
        #: store a list of jobs
        self._jobs = []

    def __setattr__(self, name: str, value):
        """Sync green/scf with params dict on assignment"""
        if name == "tmplpath" and value is not None:
            raise DeprecationError(REMOVED_TEMPLATE)
        super().__setattr__(name, value)
        if name == "green" and hasattr(self, "params") and self.params is not None:
            self.params["Green"] = value
        elif name == "scf" and hasattr(self, "params") and self.params is not None:
            self.params["SCF"] = value

    @property
    def xs(self):
        return self._xs

    def _is_modified(self) -> bool:
        """`self.xs.is_modified()`, cached during `write_input()`"""
        cached = getattr(self, "_modified_cache", None)
        if cached is not None:
            return cached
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

    def set_radius(self, value: float):
        self.radius = value
        self._xs.radius = value

    def set_rself(self):
        if self.radius < 3.5:
            self.rself = self.radius
        else:
            self.rself = 3.5
        logger.debug(f"R_self set to {self.rself} for radius {self.radius}")

    def validate_edge(self):
        """Validates and adjusts the edge attribute"""

        valid_edges = [
            "K",
            "L1",
            "L2",
            "L3",
            "L23",
            "M1",
            "M2",
            "M3",
            "M23",
            "M4",
            "M5",
            "M45",
            "N1",
            "N2",
            "N3",
            "N23",
            "N4",
            "N5",
            "N45",
        ]
        if self.edge is None:
            self.edge = "K" if self.absorber.Z < 58 else "L"
        if self.edge == "L":
            self.edge = "L23"
            logger.warning("Edge 'L' changed to 'L23'")
        if self.edge == "M":
            self.edge = "M45"
            logger.warning("Edge 'M' changed to 'M45'")
        if self.edge not in valid_edges:
            bad_edge = self.edge
            self.edge = "K" if self.absorber.Z < 58 else "L"
            logger.error(f"Edge {bad_edge} not valid -> changed to {self.edge}")

    def optimize_params(self) -> dict:
        """Optimize the given input parameters"""
        params = self.params.copy()
        atoms_z = [species.Z for species in self._xs.struct.types_of_species]
        abs_z = self.absorber.Z
        transition_metals = [range(21, 31), range(39, 49), range(57, 81)]

        if any(abs_z in r for r in transition_metals):
            params["Quadrupole"] = True

        if self.edge == "L23" and abs_z in range(21, 26):
            params["TDDFT"] = True

        if any(z > 36 for z in atoms_z):
            params["Relativism"] = True

        if any(z > 50 for z in atoms_z):
            params["Spinorbit"] = True
            logger.info(
                "Spinorbit enabled. **NOTE**: the simulations are typically 4 to 8 times longer and need 2 times more memory space"
            )

        if "mol" in self.struct_type.lower():
            params["Vmax"] = True
            self.vmax = -6
            logger.info(f"Molecule: Vmax enablend and set to {self.vmax}")

        #: enable SCF
        self.scf = True
        params["SCF"] = True
        logger.info("SCF enabled")

        return params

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
            self.optimize_params()
        else:
            struct_type = self.struct_type
        if "crys" in struct_type.lower() and isinstance(self._xs.struct, Molecule):
            errmsg = "cannot generate a crystal input from a molecule -> use `struct_type='molecule'`"
            logger.error(errmsg)
            raise AttributeError(errmsg)
        logger.debug(f"Generating structure section for {struct_type}")
        if "crys" in struct_type.lower():
            #: space group and list of atoms (only the inequivalent ones, except for `P1`)
            if self._xs.space_group_setting is None:
                logger.info(
                    f"[{self._xs.label}] the cell is not in a setting of space group {self._xs.space_group} (e.g. supercell) -> `P1` with all the atoms"
                )
                spgrp: int | str = "P1"
                sites = self._all_sites()
            else:
                spgrp = self._xs.space_group
                #: FDMNES doesn't recognize 1 and 2 as space groups
                spgrp = {1: "P1", 2: "P-1"}.get(spgrp, spgrp)
                sites = self._xs.unique_sites
            #: crystal
            abs_idx: int | None = None  #: index of the absorber in `sites`
            if self.absorber_site_only:
                abs_idx = (
                    self._xs.absorber_unique_idx
                    if sites is self._xs.unique_sites
                    else self._xs.absorber_idx
                )
            abs_atom: int | None = None  #: number of the absorber atom in the `Crystal` list
            lattice = self._xs.sym_struct.lattice
            atoms: list[str] = [
                f"{self.spacer}{lattice.a} {lattice.b} {lattice.c} {lattice.alpha} {lattice.beta} {lattice.gamma}"
            ]
            for (
                idx,
                site,
                site_index,
                occupancy,
                len_sites,
                wyckoff,
            ) in sites:
                zelems = [elem.Z for elem in site.species.elements]
                if not len(set(zelems)) == 1:
                    logger.warning(
                        f"[{self._xs.label}] site {idx} has species with different Z -> {site.species_string}"
                    )
                #: one line per species with its own occupancy (partial occupancy is treated by FDMNES)
                for elem, occ in site.species.items():
                    elstr = str(elem) if site.is_ordered else f"{elem}:{occ:.4}"
                    #: fractional coordinates reduced to [0, 1) as FDMNES does (see `wrap_frac_coord`)
                    fa, fb, fc = (wrap_frac_coord(float(x)) for x in (site.a, site.b, site.c))
                    sitestr = f"{elem.Z:>3d} {fa:15.10f} {fb:15.10f} {fc:15.10f} {format_occupancy(occ)} !{site.label:>4s} {wyckoff:>4s} {elstr:>4s}"
                    atoms.append(sitestr)
                    if idx == abs_idx and elem.Z == self._xs.absorber.Z:
                        abs_atom = len(atoms) - 1  #: the first line is the lattice
            #: absorber: all sites of the absorbing element, or only the site of the absorber atom
            if abs_idx is None:
                absorber = self._card("Z_absorber", self.absorber.Z)
            elif abs_atom is not None:
                absorber = self._card("Absorber", abs_atom)
            else:
                errmsg = f"[{self._xs.label}] absorber site not found in the crystal atom list"
                logger.error(errmsg)
                raise ValueError(errmsg)
            return [
                absorber,
                self._card("Spgroup", spgrp),
                self._card("Occupancy"),
                Card(keyword="Crystal", lines=atoms),
            ]
        if "cif" in struct_type.lower():
            if self.absorber_site_only:
                errmsg = "`absorber_site_only` is implemented for struct_type 'crystal' only"
                logger.error(errmsg)
                raise NotImplementedError(errmsg)
            return [
                self._card("Z_absorber", self.absorber.Z),
                self._card("Cif_file", self._cif_filename()),
            ]
        if "mol" in struct_type.lower():
            #: build the cluster and map by distance from absorber at (0,0,0)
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

    def _all_sites(self) -> list[tuple]:
        """All the sites of the structure, in the same form as `XasStructure.unique_sites`"""
        wyckoffs = {idx: wyckoff for idx, *_, wyckoff in self._xs.unique_sites}
        sites: list[tuple] = []
        for i, site in enumerate(self._xs.struct):
            unique = self._xs.unique_map[site_label(site)] - 1
            sites.append((i, site, i, self._xs.get_occupancy(site), 1, wyckoffs[unique]))
        return sites

    def _card(self, keyword: str, *values: object) -> Card:
        """Card with its values, one per line, indented by `self.spacer`"""
        return Card.of(keyword, *values, spacer=self.spacer)

    def _enabled(self, params: dict[str, bool], *names: str) -> list[Card]:
        """Cards without values, those enabled in `params`"""
        return [self._card(name) for name in names if params.get(name) is True]

    def _valued(self, params: dict[str, bool], **values: object) -> list[Card]:
        """Cards with a value, those enabled in `params`"""
        cards: list[Card] = []
        for name, value in values.items():
            if params.get(name) is not True:
                continue
            if value is None or value == "!":
                logger.warning(f"{name} is enabled without a value -> not written")
                continue
            cards.append(self._card(name, value))
        return cards

    def _scf_cards(self, params: dict[str, bool]) -> list[Card]:
        """Self-consistency: `N_self` and `P_self` are used by FDMNES only with SCF

        Without SCF, FDMNES still uses `R_self` (one cycle to get the Fermi level)
        with min(Radius, 3.5) by default: it is written only if different.
        """
        if params.get("SCF") is True or params.get("SCF_exc") is True:  #: SCF_exc implies SCF
            return [
                *self._enabled(params, "SCF", "SCF_exc"),
                *self._valued(params, R_self=self.rself, N_self=self.nself, P_self=self.pself),
            ]
        if self.rself == min(self.radius, 3.5):
            return []
        return self._valued(params, R_self=self.rself)

    def _convolution_cards(self, params: dict[str, bool]) -> list[Card]:
        """Convolution: all its cards or none (`Conv_out` alone starts the convolution)"""
        if params.get("Convolution") is not True:
            return []
        return [
            self._card("Convolution"),
            self._card("Conv_out", f"{self.fileout_prefix}_conv"),
            *self._valued(params, E_cut=self.ecut),
            *self._enabled(params, "Dec"),
            *self._valued(
                params,
                Gamma_hole=self.gamma_hole,
                Ecent=self.ecent,
                Elarg=self.elarg,
                Gamma_max=self.gamma_max,
                Gaussian=self.gaussian,
                Estart=self.estart,
            ),
        ]

    def get_sections(self, comment: str = "", struct_type: str | None = None) -> list[Section]:
        """Get the active cards of the FDMNES input, grouped in sections"""
        params = self.params.copy()
        structure = self.get_structure_cards(struct_type=struct_type)
        if params.get("Atom_conf") is True:
            logger.warning("Atom_conf requires the atomic configurations, not supported yet -> not written")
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
                    *self._enabled(params, "Energpho"),
                    self._card("Radius", f"{self.radius:.2f}"),
                    *self._enabled(
                        params,
                        "Green",
                        "Quadrupole",
                        "Polarize",
                        "TDDFT",
                        "Memory_save",
                        "Relativism",
                        "Spinorbit",
                        "Density",
                        "Density_all",
                        "Hedin",
                        "SpGr_atom",
                    ),
                    *self._valued(params, Vmax=self.vmax),
                ],
            ),
            Section(title="Self-consistency", cards=self._scf_cards(params)),
            Section(title=f"Structure ({self.struct_type})", cards=structure),
            Section(title="Convolution", cards=self._convolution_cards(params)),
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
        def _unset(value):
            """Map the "!" placeholder set in `__post_init__` back to None"""
            return None if value == "!" else value

        params_dict = {
            "structpath": str(self.structpath),
            "absorber": self.absorber.symbol,
            "edge": self.edge,
            "struct_type": self.struct_type,
            "frame": self.frame,
            "radius": self.radius,
            "green": self.green,
            "scf": self.scf,
            "erange": self.erange,
            "rself": self.rself,
            "nself": self.nself,
            "pself": self.pself,
            "vmax": _unset(self.vmax),
            "fileout_prefix": self.fileout_prefix,
            "params": self.params,
            "optimize": self.optimize,
            "spacer": self.spacer,
            "outdir": str(self.outdir) if self.outdir else None,
            "ecut": _unset(self.ecut),
            "ecent": self.ecent,
            "elarg": self.elarg,
            "gamma_hole": _unset(self.gamma_hole),
            "gamma_max": self.gamma_max,
            "gaussian": _unset(self.gaussian),
            "estart": _unset(self.estart),
            "absorber_site_only": self.absorber_site_only,
        }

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
            yaml.dump(params_dict, fp, default_flow_style=False)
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
        #: consistency check with the input file of the job
        inpfile = yamlpath.parent / f"{inp.fileout_prefix}.inp"
        if inpfile.is_file() and inp.get_structure() not in inpfile.read_text():
            logger.warning(
                f"{yamlpath.name}: the restored structure does not match the one in {inpfile.name}"
            )
        return inp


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
