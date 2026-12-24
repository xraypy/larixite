#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Atomic structure with an absorber element
==========================================
"""

import math
import numpy as np
from copy import deepcopy
from pathlib import Path
from dataclasses import dataclass, field
from collections.abc import Callable
from typing import Union, List, Literal
from random import Random
from pydantic import BaseModel
from pymatgen.core import Molecule, Structure, Element, Site
from pymatgen.transformations.transformation_abc import AbstractTransformation
from larixite.utils import fcompact, get_logger

TOIMPLEMENT = "To implement as subclass, depending on the input structure file format"
ABSORBER_TAG = "larixite_absorber"  #: site property (True on one site) identifying the absorber atom
OCCUPANCY_TOL = 0.005  #: a site is full if its total occupancy is within this value of 1 (e.g. 3 x 0.333)
MIN_DISTANCE = 0.6  #: atoms of a cluster closer than this (Angstrom) cannot be real
logger = get_logger("larixite.struct")


def site_has_element(site: Site, symbol: str) -> bool:
    """True if the element `symbol` is one of the species on `site`

    Exact match on the element symbol (oxidation states ignored), so that
    e.g. 'C' does not match a 'Co' site.
    """
    return symbol in [sp.symbol for sp in site.species]


class SiteElement(BaseModel):
    """An element on a site, whatever its oxidation states"""

    z: int  #: atomic number
    symbol: str
    species: list[str]  #: e.g. `["Fe2+", "Fe3+"]`
    occupancies: list[float]  #: of each species

    @property
    def occupancy(self) -> float:
        """Total occupancy of the element"""
        return float(sum(self.occupancies))

    @property
    def name(self) -> str:
        """The species, or the element if it has several oxidation states"""
        return self.species[0] if len(self.species) == 1 else self.symbol


def site_elements(site: Site) -> list[SiteElement]:
    """Elements on a site, the one with the largest occupancy first: `isite` is the index in this list"""
    found: dict[int, SiteElement] = {}
    for sp in sorted(site.species):
        elem = found.setdefault(sp.Z, SiteElement(z=sp.Z, symbol=sp.symbol, species=[], occupancies=[]))
        elem.species.append(str(sp))
        elem.occupancies.append(float(site.species[sp]))
    return sorted(found.values(), key=lambda elem: -round(elem.occupancy, 6))


def site_fractions(site: Site) -> dict[str | None, float]:
    """Fraction of a site occupied by each element, the total is 1

    None is the vacancy, last and only if the site is partially empty (more than
    `OCCUPANCY_TOL`). The oxidation states of an element are summed.
    """
    fractions: dict[str | None, float] = {
        elem.symbol: elem.occupancy for elem in sorted(site_elements(site), key=lambda elem: elem.z)
    }
    total = sum(fractions.values())
    if total < 1 - OCCUPANCY_TOL:
        fractions[None] = 1 - total
        return fractions
    return {symbol: occ / total for symbol, occ in fractions.items()}


def draw_species(fractions: dict[str | None, float], nsites: int, rng: Random) -> list[str | None]:
    """Fill `nsites` equivalent sites with the given fractions, in random order

    The number of each species is `nsites * fraction`, or one of the two closest
    integers, with the probability that gives the exact average (systematic sampling).
    """
    drawn: list[str | None] = []
    offset = rng.random()
    cumulative = 0.0
    for symbol, fraction in fractions.items():
        cumulative += fraction
        #: points `offset`, `offset + 1`, ... below the cumulative number (rounded: 10 x 0.5 is 5)
        upto = math.ceil(round(nsites * cumulative, 6) - offset)
        drawn += [symbol] * (min(upto, nsites) - len(drawn))
    rng.shuffle(drawn)
    return drawn


def _index_ranges(indexes: list[int], maxlen: int = 40) -> str:
    """Sorted indexes in short form, e.g. `0-15,18`"""
    parts: list[list[int]] = []
    for i in indexes:
        if parts and i == parts[-1][1] + 1:
            parts[-1][1] = i
        else:
            parts.append([i, i])
    text = ",".join(str(a) if a == b else f"{a}-{b}" for a, b in parts)
    return text if len(text) <= maxlen else text[:maxlen].rsplit(",", 1)[0] + ",..."


def _xyz(coords: np.ndarray) -> tuple[float, float, float]:
    x, y, z = coords
    return float(x), float(y), float(z)


def _coords_text(coords: tuple[float, float, float] | None) -> str:
    """Coordinates of a site for the tables (-0 written as 0)"""
    return "-" if coords is None else " ".join(f"{round(x, 5) + 0.0:.5f}" for x in coords)


class UniqueSite(BaseModel):
    """An inequivalent site of a structure"""

    iunique: int  #: index of the inequivalent site
    istruct: list[int]  #: indexes in the pymatgen structure of all the equivalent atoms
    elements: list[SiteElement]  #: elements sharing the site, `isite` is the index in this list
    species_string: str  #: as given by pymatgen, e.g. `Fe:0.823, Ti:0.177`
    label: str | None
    wyckoff: str | None
    cart_coords: tuple[float, float, float]  #: Angstrom
    frac_coords: tuple[float, float, float] | None  #: None for molecules
    is_absorber: bool  #: True for the site of the absorber atom

    @property
    def multiplicity(self) -> int:
        """Number of equivalent atoms"""
        return len(self.istruct)

    def occupancy(self, symbol: str | None = None) -> float:
        """Occupancy of an element (0 if it is not on the site), or the total one"""
        return round(sum(elem.occupancy for elem in self.elements if symbol in (None, elem.symbol)), 6)


class UniqueSites(BaseModel):
    """Inequivalent sites of a structure, `print()` shows them as a table"""

    name: str  #: name of the structure
    absorber: str  #: symbol of the absorbing element
    sites: list[UniqueSite]

    @property
    def absorber_sites(self) -> list[UniqueSite]:
        """All the sites with the absorbing element"""
        return [site for site in self.sites if self.absorber in [elem.symbol for elem in site.elements]]

    def __str__(self) -> str:
        rows = [
            ["iunique", "istruct", "isite", "label", "frac_coords", "occu", "cart_coords", "nsites", "wyckoff", "species_string"]
        ]  # fmt: skip
        with_absorber = [site.iunique for site in self.absorber_sites]
        for site in self.sites:
            rows.append(
                [
                    f"{site.iunique} (abs)" if site.is_absorber else str(site.iunique),
                    _index_ranges(site.istruct),
                    ", ".join(f"{i}: {elem.symbol}" for i, elem in enumerate(site.elements)),
                    str(site.label),
                    _coords_text(site.frac_coords),
                    str(site.occupancy(self.absorber if site.iunique in with_absorber else None)),
                    _coords_text(site.cart_coords),
                    str(site.multiplicity),
                    str(site.wyckoff),
                    site.species_string,
                ]
            )
        widths = [max(len(row[i]) for row in rows) for i in range(len(rows[0]))]
        lines = ["  ".join(text.ljust(width) for text, width in zip(row, widths)).rstrip() for row in rows]
        return "\n".join([f"Unique sites for {self.name}", *lines])


def site_label(site: Site) -> str:
    """
    return a string label for a pymatgen Site object,
    using the species string and fractional coordinates

    Parameters
    ----------
    site : pymatgen Site object

    Returns
    -------
    str
    """
    try:
        site_coords = site.frac_coords
    except AttributeError:
        site_coords = site.coords
    coords = ",".join([fcompact(s) for s in site_coords])
    return f"{site.species_string}[{coords}]"


def structs_equal(
    struct1: Structure | Molecule,
    struct2: Structure | Molecule,
    atol: float = 1e-6,
) -> bool:
    """True if two pymatgen structures (or molecules) are the same

    Same type, same sites in the same order with the same species and
    occupancies, and coordinates within `atol` (for a Structure: lattice
    matrix in Angstrom and fractional coordinates; for a Molecule: cartesian
    coordinates in Angstrom). Site labels and properties are not compared.
    """
    if type(struct1) is not type(struct2) or len(struct1) != len(struct2):
        return False
    for site1, site2 in zip(struct1.sites, struct2.sites):
        if dict(site1.species.items()) != dict(site2.species.items()):
            return False
    if isinstance(struct1, Structure) and isinstance(struct2, Structure):
        return bool(
            np.allclose(struct1.lattice.matrix, struct2.lattice.matrix, rtol=0, atol=atol)
            and np.allclose(struct1.frac_coords, struct2.frac_coords, rtol=0, atol=atol)
        )
    return bool(np.allclose(struct1.cart_coords, struct2.cart_coords, rtol=0, atol=atol))


def transformation_note(trans: AbstractTransformation) -> str:
    """Note describing a pymatgen Transformation: class name and parameters

    e.g. "RadialSiteDistortionTransformation(site_index=0, displacement=0.05, nn_only=True)"
    """
    try:
        params = {k: v for k, v in trans.as_dict().items() if not k.startswith("@")}
    except (AttributeError, TypeError, NotImplementedError):
        return type(trans).__name__
    args = ", ".join(f"{k}={v!r}" for k, v in params.items())
    return f"{type(trans).__name__}({args})"


@dataclass
class XasStructure:
    """Data model for an atomic structure with an absorber element

    .. note::

        This class is agnostic of the file format for the atomic structure.
        Specific handling for different formats should be implemented in
        subclasses. The goal of this class is to provide a common API
        for manipulating atomic structures with an absorber element.

    """

    name: str  #: unique name, usually the input filename
    label: str  #: a short label, usually the input filename without extension
    filepath: Path  #: Path object to the input file
    structure: Structure  #: pymatgen Structure
    molecule: Molecule  #: pymatgen Molecule
    absorber: Element  #: pymatgen Element for the absorber
    radius: float = 7  #: radius of the absorption sphere from the absorbing atom
    radius_ext: float = 2.5  #: radius extension of the absorption sphere => cluster_size = radius + radius_ext
    struct_type: str = Literal["crystal", "molecule"]  #: type of the structure
    frame: int = 0  #: index of the frame in the source file (multi-frame files)
    modifications: list[str] = field(default_factory=list)  #: notes on the changes applied to the source structure (see `modify()`)
    seed: int = 0  #: seed of the random filling of the partially occupied sites (see `build_cluster()`)

    def __post_init__(self):
        valid = self._tagged_absorbers()
        if valid:
            idx = valid[0]  #: tagged structure (e.g. restored from JSON): lowest index
        else:
            if self._tagged_indexes():
                logger.warning(
                    f"[{self.label}] tagged absorber site without {self.absorber.symbol} -> first absorber site used"
                )
            idx = self.get_absorber_indexes()[0]
        self._set_absorber_tag(idx)
        self.build_sites()

    def _tagged_indexes(self) -> list[int]:
        """Indexes of the sites tagged as absorber (site property `ABSORBER_TAG`)"""
        return [i for i, site in enumerate(self.struct) if site.properties.get(ABSORBER_TAG)]

    def _tagged_absorbers(self) -> list[int]:
        """Indexes of the tagged sites containing the absorber element"""
        return [
            i
            for i in self._tagged_indexes()
            if site_has_element(self.struct[i], self.absorber.symbol)
        ]

    def _set_absorber_tag(self, idx: int) -> None:
        """Tag the site `idx` (index in `self.struct`) as the absorber, untag all others"""
        self.struct.add_site_property(ABSORBER_TAG, [i == idx for i in range(len(self.struct))])
        self._absorber_idx = idx

    @property
    def absorber_idx(self) -> int:
        """Index in `self.struct` of the absorber atom

        The absorber atom is identified by a site property (`ABSORBER_TAG`) that
        follows it when the sites are reordered, removed or copied (see `modify()`),
        and is stored with the structure (pymatgen JSON).
        """
        valid = self._tagged_absorbers()
        if len(valid) == 1:
            self._absorber_idx = valid[0]
        elif len(valid) > 1:
            #: copies of the absorber (e.g. supercell made in place): lowest index
            self._set_absorber_tag(valid[0])
        else:
            #: tag lost (e.g. structure replaced in place): last known index, if valid
            idx = self._absorber_idx
            if idx is None or idx >= len(self.struct) or not site_has_element(
                self.struct[idx], self.absorber.symbol
            ):
                errmsg = f"[{self.label}] absorber site not found -> set `absorber_idx`"
                logger.error(errmsg)
                raise IndexError(errmsg)
            self._set_absorber_tag(idx)
        return self._absorber_idx

    @absorber_idx.setter
    def absorber_idx(self, value: int):
        idxerr = f"Absorber index {value} not valid -> cannot set absorber_idx"
        try:
            site = self.get_site(value)
        except IndexError:
            logger.error(idxerr)
            raise IndexError(idxerr)
        #: check absorber symbol is on selected site
        if not site_has_element(site, self.absorber.symbol):
            errmsg = f"Absorber {self.absorber.symbol} not in site {site.species_string} -> cannot set absorber_idx"
            logger.error(errmsg)
            raise IndexError(errmsg)
        idx_in_struct = self.get_absorber_indexes()
        if value in idx_in_struct:
            self._set_absorber_tag(value)
        else:
            #: index of the inequivalent absorber site (e.g. 1 -> second site)
            try:
                self._set_absorber_tag(idx_in_struct[value])
            except IndexError:
                logger.error(idxerr)
                raise IndexError(idxerr)

    @property
    def absorber_unique_idx(self) -> int:
        """Index in `unique_sites` of the inequivalent site containing the absorber atom"""
        group = self.unique_map.get(site_label(self.struct[self.absorber_idx]))
        if group is None:
            errmsg = f"[{self.label}] absorber site not found in the unique sites"
            logger.error(errmsg)
            raise IndexError(errmsg)
        return group - 1

    @property
    def cluster_size(self):
        """The size of the cluster is larger than the radius"""
        return self.radius + self.radius_ext

    @cluster_size.setter
    def cluster_size(self, value: float):
        self.radius = value - self.radius_ext

    @property
    def site_labels(self):
        """List all sites, e.g. `Fe[0.125,0.125,0.125]`"""
        return [site_label(site) for site in self.struct.sites]

    @property
    def formula(self):
        return self.struct.composition.reduced_formula

    @property
    def absorber_site(self):
        if self.absorber_idx is None:
            errmsg = "Absorber site index not set!"
            logger.error(errmsg)
            return IndexError(errmsg)
        return self.struct[self.absorber_idx]

    @property
    def cluster(self):
        # return self.struct.get_sites_in_sphere(
        #    self.absorber_site.coords, self.cluster_size
        # )
        # return self.struct.get_neighbors(self.absorber_site, self.cluster_size)
        return self.build_cluster()

    @property
    def struct(self):
        raise NotImplementedError(TOIMPLEMENT)

    @property
    def sga(self):
        raise NotImplementedError(TOIMPLEMENT)

    @property
    def space_group(self):
        raise NotImplementedError(TOIMPLEMENT)

    @property
    def sym_struct(self):
        raise NotImplementedError(TOIMPLEMENT)

    @property
    def wyckoff_symbols(self):
        raise NotImplementedError(TOIMPLEMENT)

    @property
    def sites(self):
        raise NotImplementedError(TOIMPLEMENT)

    @property
    def equivalent_sites(self):
        raise NotImplementedError(TOIMPLEMENT)

    def _set_struct(self, obj: Structure | Molecule) -> None:
        """Replace `self.struct` with `obj`, keeping `structure`/`molecule` in sync"""
        raise NotImplementedError(TOIMPLEMENT)

    def is_modified(self, atol: float = 1e-6) -> bool:
        """True if the structure differs from the one in the source file (`filepath`)

        The source file is read again (same frame, independently of the absorber)
        and compared with `structs_equal()`. Without a readable source file of the
        same kind (e.g. a cluster cut from a CIF file), the structure is considered
        modified.
        """
        from larixite.struct import read_pmg_structure  #: avoid circular import

        if self.filepath is None or not Path(self.filepath).is_file():
            return True
        try:
            ref = read_pmg_structure(self.filepath, frame=self.frame)
        except (OSError, ValueError, IndexError) as exc:
            logger.warning(f"[{self.label}] cannot read source {self.filepath}: {exc}")
            return True
        return not structs_equal(self.struct, ref, atol=atol)

    def modify(
        self,
        note: str | None,
        func: Callable | AbstractTransformation,
        inplace: bool = False,
        label_suffix: str | None = None,
        absorber: str | Element | None = None,
        absorber_idx: int | None = None,
    ) -> "XasStructure":
        """Modify the structure and record a note about the change

        Parameters
        ----------
        note : str or None
            description of the change, appended to `modifications`
            (None only with a pymatgen Transformation -> `transformation_note(func)`)
        func : callable or pymatgen Transformation
            callable: receives `self.struct` (Structure or Molecule), modifies it in
            place and returns None, or returns a new Structure/Molecule
            Transformation: applied with `func.apply_transformation(self.struct)`
        inplace : bool
            if False (default), modify a deep copy and leave `self` unchanged
        label_suffix : str or None
            if given, appended to `label` and `name` (e.g. "exp2pc")
        absorber : str, Element or None
            new absorbing element (e.g. "Mn" after substituting a Zn atom)
        absorber_idx : int or None
            absorber site after the modification, as for the `absorber_idx` setter;
            if None, the absorber atom is located as follows:

            1. the site(s) tagged as absorber containing the absorber element
               (lowest index if several, e.g. copies in a supercell)
            2. the site at the fractional (molecule: cartesian) coordinates of the
               previous absorber, containing the absorber element (e.g. the
               substituted site, the tag being dropped by `Structure.replace()`)
            3. the only site containing the absorber element
            4. otherwise: ValueError, `absorber_idx` must be given

        Returns
        -------
        XasStructure
            the modified structure (`self` if `inplace`)

        Examples
        --------
        sg_exp = sg.modify("isotropic lattice expansion +2%", lambda s: s.apply_strain(0.02))
        sg_mn = sg_sc.modify("Zn -> Mn", lambda s: s.replace(0, "Mn"), absorber="Mn")
        """
        if isinstance(func, AbstractTransformation):
            if note is None:
                note = transformation_note(func)
        elif not callable(func):
            raise TypeError("`func` must be a callable or a pymatgen Transformation")
        if not note:
            raise ValueError("a `note` describing the modification is required")
        xs = self if inplace else deepcopy(self)
        prev_idx = xs.absorber_idx  #: also (re)sets the tag on the absorber
        prev_site = xs.struct[prev_idx]
        prev_coords = prev_site.frac_coords if isinstance(xs.struct, Structure) else prev_site.coords
        obj = xs.struct
        if isinstance(func, AbstractTransformation):
            newobj = func.apply_transformation(obj)
        else:
            newobj = func(obj)
        if newobj is None:
            newobj = obj
        if not isinstance(newobj, (Structure, Molecule)):
            raise TypeError(f"`func` returned {type(newobj)}, not a Structure/Molecule")
        xs._set_struct(newobj)
        if absorber is not None:
            xs.absorber = Element(absorber) if isinstance(absorber, str) else absorber
        if absorber_idx is not None:
            xs.absorber_idx = absorber_idx
        else:
            xs._set_absorber_tag(xs._locate_absorber(prev_coords))
        xs.build_sites()
        xs.modifications.append(note)
        if label_suffix:
            #: keep only a structure file extension (a label may contain dots, e.g. "Fe2.646Ti.354O4")
            suffix = Path(xs.name).suffix
            if suffix.lower() not in (".cif", ".xyz"):
                suffix = ""
            xs.label = f"{xs.label}_{label_suffix}"
            xs.name = f"{xs.label}{suffix}"
        return xs

    def _locate_absorber(self, prev_coords: np.ndarray) -> int:
        """Locate the absorber atom after a modification (see `modify()`)"""
        sym = self.absorber.symbol
        valid = self._tagged_absorbers()
        if valid:
            if len(valid) > 1:
                logger.info(
                    f"[{self.label}] {len(valid)} copies of the absorber site (e.g. supercell) -> lowest index {valid[0]} (change it with `absorber_idx`)"
                )
            return valid[0]
        is_struct = isinstance(self.struct, Structure)
        for idx, site in enumerate(self.struct):
            if not site_has_element(site, sym):
                continue
            if is_struct:
                delta = site.frac_coords - prev_coords
                delta -= np.round(delta)  #: periodic images
            else:
                delta = site.coords - prev_coords
            if np.allclose(delta, 0, atol=1e-4):
                return idx
        candidates = [i for i, site in enumerate(self.struct) if site_has_element(site, sym)]
        if len(candidates) == 1:
            return candidates[0]
        errmsg = (
            f"[{self.label}] absorber {sym} not identified after the modification "
            f"({len(candidates)} sites with {sym}) -> give `absorber_idx`"
        )
        logger.error(errmsg)
        raise ValueError(errmsg)

    def get_site(self, site_index: int):
        return self.struct[site_index]

    def get_occupancy(self, site: Site, elem: Union[Element, None] = None) -> float:
        """Get the occupancy of a given element on a site

        Parameters
        ==========

        site: pymatgen.core.Site object
        elem: pymatgen.core.Element object or None
            if None: uses self.absorber

        Returns
        =======

        occupancy: float
            if the element is not on the site: total occupancy of the site
        """
        zelems = [el.Z for el in site.species.elements]
        if elem is None:
            elem = self.absorber
        if elem.Z not in zelems:
            logger.debug(f"Element {elem.name} not in site {site}")
            return float(site.species.num_atoms)
        #: first species of that element (e.g. 'Fe2+' on a 'Fe2+:0.5, Fe3+:0.5' site)
        return float(
            next(occ for sp, occ in site.species.items() if sp.symbol == elem.symbol)
        )

    def get_idx_in_struct(self, atom_coords):
        """Get the index corresponding to the given atomic coordinates (cartesian)"""
        for idx, atom in enumerate(self.struct.sites):
            if np.allclose(atom.coords, atom_coords, atol=0.001) is True:
                return idx
        errmsg = f"atomic coordinates {atom_coords} not found in self.struct.sites"
        logger.error(errmsg)
        # raise IndexError(errmsg)
        return None

    def get_absorber_indexes(self) -> List[int]:
        """Get the unique indexes of the absorbing element in the pymatgen structure (self.struct)"""
        absorber_indexes = []
        for sites in self.equivalent_sites:
            site = sites[0]
            if site_has_element(site, self.absorber.symbol):
                occupancy = self.get_occupancy(site)
                site_index = self.get_idx_in_struct(site.coords)
                if occupancy != 1:
                    logger.debug(
                        f"[{self.label}] absorber {self.absorber.symbol} has occupancy of {occupancy} on site {site_index}"
                    )
                absorber_indexes.append(site_index)
        if len(absorber_indexes) == 0:
            errmsg = (
                f"Absorber {self.absorber.symbol} not found in structure {self.name}"
            )
            logger.error(errmsg)
            raise AttributeError(errmsg)
        return absorber_indexes

    def build_sites(self):
        """Parse the symmetrized structure to set the following attributes

        unique_sites:   list of non equivalent sites
        absorber_sites: sublist of unique_sites with the absorber

        .. note::

            content of the lists: (i, site, site_index_in_struct, site_occupancy, len(sites), self.wyckoff_symbols[i])

        """
        self.unique_sites = []
        self.absorber_sites = []
        self.unique_map = {}
        absname = self.absorber.symbol
        for idx, sites in enumerate(self.equivalent_sites):
            site = sites[0]
            site_index = self.get_idx_in_struct(site.coords)
            site_occupancy = self.get_occupancy(site)
            site_tuple = (
                idx,
                site,
                site_index,
                site_occupancy,
                len(sites),
                self.wyckoff_symbols[idx],
            )
            self.unique_sites.append(site_tuple)
            for site in sites:
                self.unique_map[site_label(site)] = idx + 1
            if site_has_element(sites[0], absname):
                self.absorber_sites.append(site_tuple)

        if len(self.absorber_sites) == 0:
            errmsg = (
                f"Absorber {self.absorber.symbol} not found in structure {self.name}"
            )
            logger.error(errmsg)
            raise AttributeError(errmsg)

    @property
    def has_partial_occupancy(self) -> bool:
        """True if some sites are shared by several elements or partially empty

        Several oxidation states of one element (e.g. Fe2+ and Fe3+) filling a site are
        not a partial occupancy.
        """
        return any(len(site_fractions(site)) > 1 for site in self.struct)

    def _draw_symbols(self, sphere: list[tuple[int, np.ndarray]], seed: int) -> list[str | None]:
        """Element on each atom of the cluster (None = vacancy), see `build_cluster()`

        `sphere`: index in `self.struct` and coordinates relative to the absorber
        """
        symbols: list[str | None] = []
        groups: dict[tuple[int, str], list[int]] = {}
        for i, (istruct, _) in enumerate(sphere):
            site = self.struct[istruct]
            fractions = site_fractions(site)
            symbols.append(next(iter(fractions)))
            if len(fractions) > 1:
                key = (self.unique_map.get(site_label(site), 0), site.species_string)
                groups.setdefault(key, []).append(i)
        rng = Random(seed)
        for key in sorted(groups):
            #: order independent of the one in which pymatgen gives the neighbours
            members = sorted(
                groups[key],
                key=lambda i: (round(float(np.linalg.norm(sphere[i][1])), 3), *np.round(sphere[i][1], 3).tolist()),
            )
            drawn = draw_species(site_fractions(self.struct[sphere[members[0]][0]]), len(members), rng)
            for i, symbol in zip(members, drawn):
                symbols[i] = symbol
            counts = ", ".join(f"{drawn.count(sp)} {sp or 'empty'}" for sp in dict.fromkeys(drawn))
            logger.debug(f"[{self.label}] {len(members)} sites {key[1]} (seed={seed}): {counts}")
        return symbols

    def build_cluster(self, radius: float | None = None, seed: int | None = None) -> Molecule:
        """Build a cluster around the absorber as pymatgen Molecule

        The partially occupied sites are filled randomly, with the average composition
        of the crystal: the number of atoms of each element is fixed for all the
        equivalent sites in the cluster (e.g. 10 sites at 50% -> 5 + 5) and only their
        positions are random. A vacancy is treated as an element, without writing the
        atom. If the number is not an integer (e.g. 3.72), one of the two closest is
        drawn (3 or 4), so that the average over many seeds is exact. The absorber is
        always present and not counted.

        Parameters
        ----------
        radius : float or None
            radius of the cluster in Angstrom [None -> `cluster_size`]
        seed : int or None
            seed of the random positions [None -> `self.seed`]. The same structure,
            absorber, radius and seed give the same cluster.
        """
        if radius is None:
            radius = self.cluster_size
        if seed is None:
            seed = self.seed

        atom0 = self.absorber_site
        sphere: list[tuple[int, np.ndarray]] = []
        for neighbor in self.struct.get_neighbors(atom0, radius):
            coords = neighbor.coords - atom0.coords
            if coords @ coords < radius**2:
                sphere.append((neighbor.index, coords))

        #: absorber at the origin
        name0 = atom0.species_string
        symbols = [self.absorber.symbol]
        positions = [np.zeros(3)]
        tags = [f"({name0})_{self.absorber_idx:d}" if len(atom0.species) > 1 else f"{name0}_{self.absorber_idx:d}"]
        for (istruct, coords), symbol in zip(sphere, self._draw_symbols(sphere, seed)):
            if symbol is None:
                continue
            site = self.struct[istruct]
            name, iunique = site.species_string, self.unique_map.get(site_label(site), 0)
            symbols.append(symbol)
            positions.append(coords)
            tags.append(f"({name})_{iunique:d}" if len(site.species) > 1 else f"{name}_{iunique:d}")

        mol = Molecule(
            symbols,
            positions,
            labels=tags,
            site_properties={ABSORBER_TAG: [True] + [False] * (len(symbols) - 1)},
        )
        if len(mol) > 1 and self.has_partial_occupancy:
            closest = float(np.min(mol.distance_matrix[np.triu_indices(len(mol), k=1)]))
            if closest < MIN_DISTANCE:
                logger.warning(
                    f"[{self.label}] atoms at {closest:.2f} A in the cluster: alternative positions "
                    "of the same atom (split sites) are filled independently -> check the structure"
                )
        return mol

    def get_unique_sites(self) -> UniqueSites:
        """Inequivalent sites, as an object (`show_unique_sites()` prints them)"""
        equivalent: dict[int, list[int]] = {}
        for i, site in enumerate(self.struct):
            equivalent.setdefault(self.unique_map.get(site_label(site), 0) - 1, []).append(i)
        #: inequivalent site containing the absorber atom (any of its equivalent atoms)
        abs_unique = self.absorber_unique_idx
        sites: list[UniqueSite] = []
        for idx, site, istruct, _, _, wyckoff in self.unique_sites:
            frac_coords = getattr(site, "frac_coords", None)
            sites.append(
                UniqueSite(
                    iunique=idx,
                    istruct=equivalent.get(idx, [istruct]),
                    elements=site_elements(site),
                    species_string=site.species_string,
                    label=site.label,
                    wyckoff=wyckoff,
                    cart_coords=_xyz(site.coords),
                    frac_coords=None if frac_coords is None else _xyz(frac_coords),
                    is_absorber=idx == abs_unique,
                )
            )
        return UniqueSites(name=self.name, absorber=self.absorber.symbol, sites=sites)

    def show_unique_sites(self) -> None:
        """Print the inequivalent sites (see `get_unique_sites()`)

        - `iunique`: index of the inequivalent site
        - `istruct`: indexes in `self.struct` of all its equivalent atoms
        - `isite`: index of the elements sharing the site (usually only 0)
        - `occu`: occupancy of the absorber, or of all the elements on the sites without it
        """
        print(self.get_unique_sites())
