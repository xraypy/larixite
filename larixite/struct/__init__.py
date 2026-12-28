#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Wrapper on top of pymatgen to handle atomic structures for XAS calculations
============================================================================
"""

import tempfile
import os
from io import StringIO
import numpy as np

from pathlib import Path
from typing import Union
from copy import deepcopy
from pymatgen.io.xyz import XYZ
from pymatgen.io.cif import CifParser
from pymatgen.core import Molecule, Structure, Element, Lattice
from larixite.struct.xas import XasStructure
from larixite.struct.xas_cif import XasStructureCif
from larixite.struct.xas_xyz import XasStructureXyz
from larixite.utils import get_logger, read_textfile
from larixite.amcsd_utils import PMG_CIF_OPTS
from larixite.struct.visualize import visualize
from larixite.struct.analyze import get_coord_env, show_coord_env

logger = get_logger("larixite.struct")

if logger.level != 10:
    import warnings

    warnings.filterwarnings("ignore", category=UserWarning, module="pymatgen")


def mol2struct(molecule: Molecule) -> Structure:
    """Convert a pymatgen Molecule to Structure -> WARNING: not working as expected -> DO NOT USE!"""
    # extend the lattice
    cart_coords = deepcopy(molecule.cart_coords)
    species = deepcopy(molecule.species)
    # build lattice
    xcoords = np.array([coord[0] for coord in cart_coords])
    ycoords = np.array([coord[1] for coord in cart_coords])
    zcoords = np.array([coord[2] for coord in cart_coords])
    alat = xcoords.max() - xcoords.min()
    blat = ycoords.max() - ycoords.min()
    clat = zcoords.max() - zcoords.min()
    offset = np.array([abs(xcoords.min()), abs(ycoords.min()), abs(zcoords.min())])
    cart_coords += offset
    lattice = Lattice.from_parameters(
        a=alat, b=blat, c=clat, alpha=90, beta=90, gamma=90
    )
    struct = Structure(lattice, species, cart_coords, coords_are_cartesian=True)
    return struct


def read_pmg_structure(filepath: str | Path, frame: int = 0) -> Structure | Molecule:
    """Read a structural file into a pymatgen object, independently of any absorber

    Parameters
    ----------
    filepath : str or Path
        CIF file (-> Structure) or XYZ file (-> Molecule)
    frame : int, optional
        index of the structure in multi-frame files [0]
    """
    filepath = Path(filepath)
    if not filepath.exists():
        errmsg = f"{filepath} not found"
        logger.error(errmsg)
        raise FileNotFoundError(errmsg)
    if filepath.suffix == ".cif":
        #: any pymatgen parsing error -> ValueError
        try:
            structs = CifParser(filepath, **PMG_CIF_OPTS)  # type: ignore[arg-type]
        except Exception as exc:
            raise ValueError(f"could not parse text of CIF from {filepath}") from exc
        try:
            return structs.parse_structures(primitive=False)[frame]
        except Exception as exc:
            raise ValueError(
                f"could not get structure {frame} from text of CIF {filepath}"
            ) from exc
    if filepath.suffix == ".xyz":
        return XYZ.from_file(filepath).all_molecules[frame]
    raise ValueError(f"unknown structure format '{filepath.suffix}'")


def get_structure(
    filepath: Union[str, Path], absorber: str, frame: int = 0
) -> XasStructure:
    """Get a subclass of XasStructure from a structural file, according to its format

    Parameters
    ----------
    filepath : str or Path
        Filepath to CIF/XYZ file
    absorber : str
        Atomic symbol of the absorbing element
    frame : int, optional
        Index of the structure for multi-frame structures in the CIF/XYZ file

    Returns
    -------
    XasStructure
        The XAS structure group for the specified file and absorber.
    """
    if isinstance(filepath, str):
        filepath = Path(filepath)
    structout = None
    obj = read_pmg_structure(filepath, frame=frame)
    #: CIF
    if isinstance(obj, Structure):
        struct = obj
        molecule = Molecule.from_dict(struct.as_dict())
        logger.debug("structure created from a CIF file")
        structout = XasStructureCif(
            name=filepath.name,
            label=filepath.stem,
            filepath=filepath,
            structure=struct,
            molecule=molecule,
            struct_type="crystal",
            absorber=Element(absorber),
            frame=frame,
        )
    #: XYZ
    else:
        molecule = obj
        structure = mol2struct(molecule)
        logger.debug("structure created from a XYZ file")
        structout = XasStructureXyz(
            name=filepath.name,
            label=filepath.stem,
            filepath=filepath,
            structure=structure,
            molecule=molecule,
            struct_type="molecule",
            absorber=Element(absorber),
            frame=frame,
        )

    if not structout.struct.is_ordered:
        logger.info(
            f"[{structout.name}] contains partially occupied sites (in a cluster: filled randomly, see `XasStructure.build_cluster()`)"
        )
    return structout


def get_structure_from_text(
    text: str,
    absorber: Union[str, int, Element],
    frame: int = 0,
    format: str = "cif",
    filename: str = "unknown.cif",
) -> XasStructure:
    """Get an XasStructure from the text of a structural file, according to its format

    Parameters
    ----------
    text : str
        text of file
    absorber : str, int, or Element
        Atomic symbo or number of the absorbing element
    frame : int, optional
        Index of the structure for multi-frame structures in the CIF/XYZ file [0]
    format : str
        format of text : 'cif' or 'xyz' ['cif']
    filename : str
        full path to filename  ['unknown.{format}']
    Returns
    -------
    XasStructure
        The XAS structure group for the specified file and absorber.
    """
    if isinstance(absorber, str):
        absorber = Element(absorber)
    elif isinstance(absorber, int):
        absorber = Element.from_Z(absorber)

    structout = None
    filepath = Path(filename).absolute()
    #: CIF
    if format == "cif":
        try:
            structs = CifParser(StringIO(text), **PMG_CIF_OPTS)
        except Exception:
            raise ValueError(f"could not parse CIF text")
        try:
            struct = structs.parse_structures(primitive=False)[frame]
        except Exception:
            raise ValueError(
                f"could not get structure {frame} from text of CIF {filename}"
            )
        molecule = Molecule.from_dict(struct.as_dict())
        logger.debug("structure created from a CIF file")
        structout = XasStructureCif(
            name=filepath.name,
            label=filepath.stem,
            filepath=filepath,
            structure=struct,
            molecule=molecule,
            struct_type="crystal",
            absorber=absorber,
            frame=frame,
        )

    #: XYZ
    elif format == "xyz":
        xyz_tfile = Path(tempfile.gettempdir(), "tmp_0.xyz")
        with open(xyz_tfile, "w") as fh:
            fh.write(text)

        xyz = XYZ.from_file(xyz_tfile)
        molecules = xyz.all_molecules
        molecule = molecules[frame]
        structure = mol2struct(molecule)
        logger.debug("structure created from a XYZ file")
        structout = XasStructureXyz(
            name=filepath.name,
            label=filepath.stem,
            filepath=filepath,
            structure=structure,
            molecule=molecule,
            struct_type="molecule",
            absorber=absorber,
            frame=frame,
        )
        os.unlink(xyz_tfile)
    else:
        raise ValueError(f"unknown structure format '{format}'")

    if not structout.struct.is_ordered:
        logger.info(
            f"[{structout.name}] contains partially occupied sites (in a cluster: filled randomly, see `XasStructure.build_cluster()`)"
        )
    return structout


def get_structure_from_pmg(
    obj: Structure | Molecule,
    absorber: str | int | Element,
    label: str,
    source: str | Path | None = None,
    name: str | None = None,
    frame: int = 0,
) -> XasStructure:
    """Get an XasStructure from an in-memory pymatgen Structure or Molecule (no file)

    Parameters
    ----------
    obj : pymatgen Structure or Molecule
        the atomic structure (copied): a Structure gives a `XasStructureCif`
        (struct_type "crystal"), a Molecule a `XasStructureXyz` (struct_type "molecule")
    absorber : str, int, or Element
        atomic symbol or number of the absorbing element
    label : str
        short label of the structure
    source : str, Path or None
        file the structure derives from (e.g. the CIF a cluster was cut from), stored
        as `filepath` for the provenance; None if it does not come from a file
    name : str or None
        unique name of the structure [None -> `label`]
    frame : int, optional
        frame of `source` the structure derives from [0]

    Returns
    -------
    XasStructure

    Examples
    --------
    sg_cl = get_structure_from_pmg(sg.cluster, "Zn", "ZnO4_cluster", source=sg.filepath)
    """
    if isinstance(absorber, str):
        absorber = Element(absorber)
    elif isinstance(absorber, int):
        absorber = Element.from_Z(absorber)
    filepath = Path(source) if source is not None else None
    if name is None:
        name = label
    if isinstance(obj, Structure):
        structure = obj.copy()
        structout = XasStructureCif(
            name=name,
            label=label,
            filepath=filepath,
            structure=structure,
            molecule=Molecule.from_dict(structure.as_dict()),
            struct_type="crystal",
            absorber=absorber,
            frame=frame,
        )
    elif isinstance(obj, Molecule):
        molecule = obj.copy()
        structout = XasStructureXyz(
            name=name,
            label=label,
            filepath=filepath,
            structure=mol2struct(molecule),
            molecule=molecule,
            struct_type="molecule",
            absorber=absorber,
            frame=frame,
        )
    else:
        raise TypeError(f"expected a pymatgen Structure or Molecule, got {type(obj)}")
    if not structout.struct.is_ordered:
        logger.info(
            f"[{structout.name}] contains partially occupied sites (in a cluster: filled randomly, see `XasStructure.build_cluster()`)"
        )
    return structout


def get_structs_from_dir(
    structsdir: Union[str, Path],
    absorbers: Union[list[str], str],
    globstr: str = "*",
    exclude_names: list[str] = None,
    **kwargs,
) -> list[XasStructure]:
    """Get a list of XasStructure from a directory containing structural files

    Parameters
    ----------
    structsdir : str or Path
        directory containing the structural files
    absorbers : list of str or str
        list of atomic symbols of the absorbing elements for each file or a single symbol for all
    globstr : str, optional
        string to filter the files in the directory
    exclude_names : list of str, optional
        list of filenames to exclude
    **kwargs : dict, optional
        additional keyword arguments to pass to `get_structure`

    Returns
    -------
    list of XasStructure
        list of XasStructure objects

    Examples
    --------

    from pathlib import Path
    curdir = Path().cwd()
    basedir = curdir.parent
    testdir = basedir / "test"
    structsdir = testdir / "structs"
    abs = "Fe"
    structs = get_structs_from_dir(structsdir, abs, globstr=f"*{abs}*", exclude_names=["NAMING.tmpl"])

    """
    if isinstance(structsdir, str):
        structsdir = Path(structsdir)
    structs_paths = list(structsdir.glob(globstr))
    if exclude_names is not None:
        structs_paths = [
            struct for struct in structs_paths if struct.name not in exclude_names
        ]
    if isinstance(absorbers, str):
        absorbers = [absorbers] * len(structs_paths)
    assert len(structs_paths) == len(absorbers), (
        f"number of structures ({len(structs_paths)}) != number of absorbers ({len(absorbers)})"
    )
    structs = []
    for istruct, struct_path in enumerate(structs_paths):
        struct = get_structure(struct_path, absorbers[istruct], **kwargs)
        logger.info(f"{istruct}: {struct.name}")
        structs.append(struct)
    return structs
