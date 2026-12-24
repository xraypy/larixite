#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Specialize XasStructure to handle structures from CIF files
=============================================================
"""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
import spglib
from pymatgen.core import Molecule, Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from larixite.struct.xas import XasStructure
from larixite.utils import get_logger

logger = get_logger("larixite.struct")

#: symmetry operations: (rotation matrix, translation in 1/24 of the cell)
SymmOps = frozenset[tuple[tuple[int, ...], tuple[int, ...]]]


def _symm_ops(rotations: np.ndarray, translations: np.ndarray, atol: float = 0.004) -> SymmOps | None:
    """Symmetry operations in a comparable form

    The translations of all the settings of the space groups are multiples of 1/24:
    None if it is not the case (within `atol`, fractional).
    """
    steps = np.asarray(translations) * 24
    if np.any(np.abs(steps - np.round(steps)) > 24 * atol):
        return None
    ints = np.round(steps).astype(int) % 24
    return frozenset(
        (tuple(int(x) for x in rot.flatten()), tuple(int(x) for x in trans))
        for rot, trans in zip(np.asarray(rotations), ints)
    )


@lru_cache(maxsize=None)
def space_group_settings(number: int) -> dict[str, SymmOps]:
    """Settings (axes and origin choices) of a space group: {choice: symmetry operations}

    `choice` is the name used by spglib, e.g. "1" and "2" (origin), "H" and "R",
    "b1" (monoclinic) or "" if there is only one or for the standard one.
    """
    settings: dict[str, SymmOps] = {}
    for hall in range(1, 531):
        sgtype = spglib.get_spacegroup_type(hall)
        if sgtype is None or sgtype.number != number:
            continue
        symm = spglib.get_symmetry_from_database(hall)
        ops = None if symm is None else _symm_ops(symm["rotations"], symm["translations"])
        if ops is not None:
            settings[sgtype.choice] = ops
    return settings


@dataclass
class XasStructureCif(XasStructure):
    @property
    def struct(self):
        return self.structure

    def _set_struct(self, obj: Structure) -> None:
        if not isinstance(obj, Structure):
            raise TypeError(f"[{self.label}] expected a Structure, got {type(obj)}")
        self.structure = obj
        self.molecule = Molecule.from_dict(obj.as_dict())

    @property
    def sga(self):
        return SpacegroupAnalyzer(self.struct, symprec=0.01, angle_tolerance=5)

    @property
    def space_group_setting(self) -> str | None:
        """Setting (axes and origin choice) in which the structure is described

        spglib gives only the space group *type*: here its symmetry operations are
        compared with those of all the settings of the space group.
        None if the structure is not in one of them (e.g. a supercell, a primitive
        cell or a shifted origin): the space group cannot be used to generate the atoms.
        """
        sd = self.sga.get_symmetry_dataset()
        ops = _symm_ops(sd.rotations, sd.translations)
        for choice, setting in space_group_settings(sd.number).items():
            if ops == setting:
                return choice
        return None

    @property
    def space_group(self) -> int | str:
        """Space group number, with the setting if needed (e.g. "227:2")

        If the structure is not in one of the settings of the space group (see
        `space_group_setting`), only the number is given.
        """
        number = int(self.sga.get_symmetry_dataset().number)
        setting = self.space_group_setting
        return f"{number}:{setting}" if setting else number

    @property
    def sym_struct(self):
        return self.sga.get_symmetrized_structure()

    @property
    def wyckoff_symbols(self):
        return self.sym_struct.wyckoff_symbols

    @property
    def equivalent_sites(self):
        return self.sym_struct.equivalent_sites
