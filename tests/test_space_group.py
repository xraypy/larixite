"""The atoms generated from the space group written in the FDMNES input are those of the structure"""

from pathlib import Path

import numpy as np
import pytest
import spglib
from pymatgen.core import Lattice, Structure

from larixite.fdmnes import FdmnesXasInput
from larixite.struct import get_structure, get_structure_from_pmg
from larixite.struct.xas_cif import XasStructureCif, space_group_settings

from fdmnes_reference import parse_cards

STRUCTS = Path(__file__).parent / "structs"
CIFS = sorted(p.name for p in STRUCTS.glob("*.cif"))
HALLS = {
    f"{t.number}:{t.choice}" if t.choice else str(t.number): hall
    for hall in range(1, 531)
    if (t := spglib.get_spacegroup_type(hall)) is not None
}
HALLS |= {"P1": 1, "P-1": 2}


def expand(text: str) -> list[tuple[int, float, np.ndarray]]:
    """All the atoms (Z, occupancy, fractional coordinates) of a `Crystal` input"""
    cards = dict(parse_cards(text))
    symm = spglib.get_symmetry_from_database(HALLS[cards["Spgroup"][0][0]])
    atoms: list[tuple[int, float, np.ndarray]] = []
    for row in cards["Crystal"][1:]:
        z, pos, occ = int(row[0]), np.array(row[1:4], dtype=float), float(row[4])
        found: list[np.ndarray] = []
        for rot, trans in zip(symm["rotations"], symm["translations"]):
            new = rot @ pos + trans
            if not any(np.allclose((d := new - old) - np.round(d), 0, atol=2e-3) for old in found):
                found.append(new)
        atoms.extend((z, occ, new) for new in found)
    return atoms


def assert_same_atoms(xs: XasStructureCif, text: str) -> None:
    #: one atom per element on a site, whatever its oxidation states
    expected = [
        (z, sum(occ for sp, occ in site.species.items() if sp.Z == z), site.frac_coords)
        for site in xs.struct
        for z in {sp.Z for sp in site.species}
    ]
    atoms = expand(text)
    assert len(atoms) == len(expected)
    for z, occ, pos in expected:
        diffs = [p - pos for zz, oo, p in atoms if zz == z and abs(oo - occ) < 1e-3]
        assert any(np.allclose(d - np.round(d), 0, atol=2e-3) for d in diffs)


def crystal_input(xs: XasStructureCif, **options: bool) -> str:
    return FdmnesXasInput(xs, absorber=xs.absorber, struct_type="crystal", **options).get_input()


@pytest.mark.parametrize("name", CIFS)
def test_cif_files(name: str) -> None:
    xs = get_structure(STRUCTS / name, "Zn" if "ZnO" in name else "Fe")
    assert xs.space_group_setting is not None
    assert_same_atoms(xs, crystal_input(xs))


def test_origin_choice() -> None:
    for name in CIFS:
        if "Fe3O4" in name or "magnetite" in name:
            assert get_structure(STRUCTS / name, "Fe").space_group == "227:2"
        if "jarosite" in name:
            assert get_structure(STRUCTS / name, "Fe").space_group == "166:H"


@pytest.mark.parametrize("name", CIFS)
def test_supercell(name: str) -> None:
    """Undoped supercell: more symmetric than what a space group can describe -> P1"""
    xs = get_structure(STRUCTS / name, "Zn" if "ZnO" in name else "Fe")
    sc = xs.modify("supercell", lambda s: s.make_supercell([2, 1, 1]))
    text = crystal_input(sc)
    assert dict(parse_cards(text))["Spgroup"] == [["P1"]]
    assert_same_atoms(sc, text)


def test_supercell_absorber_site_only() -> None:
    xs = get_structure(STRUCTS / "ZnO_mp-2133.cif", "O")
    sc = xs.modify("supercell", lambda s: s.make_supercell([2, 1, 1]))
    cards = dict(parse_cards(crystal_input(sc, absorber_site_only=True)))
    number = int(cards["Absorber"][0][0])
    assert number == sc.absorber_idx + 1 == 5  #: after the 4 Zn
    row = cards["Crystal"][number]
    assert row[0] == "8"
    diff = np.array(row[1:4], dtype=float) - sc.struct[sc.absorber_idx].frac_coords
    assert np.allclose(diff - np.round(diff), 0, atol=1e-6)


def test_doped_supercell() -> None:
    """The symmetry elements of a doped supercell may not be in the standard positions

    Written with space group 156, FDMNES gave 3 O neighbours to Mn, instead of 4, without errors.
    """
    xs = get_structure(STRUCTS / "ZnO_mp-2133.cif", "Zn")
    sc = xs.modify("supercell", lambda s: s.make_supercell([3, 3, 2]))
    mn = sc.modify("Zn -> Mn", lambda s: s.replace(0, "Mn"), absorber="Mn")
    assert_same_atoms(mn, crystal_input(mn))


def test_shifted_origin() -> None:
    xs = get_structure(STRUCTS / "Fe2.646Ti.354O4_magnetite_Bosi2009_AMCSD4820.cif", "Fe")
    shifted = xs.modify("shift", lambda s: s.translate_sites(range(len(s)), [0.1, 0.07, 0.03]))
    text = crystal_input(shifted)
    assert dict(parse_cards(text))["Spgroup"] == [["P1"]]
    assert_same_atoms(shifted, text)


@pytest.mark.parametrize("hall", range(1, 531))
def test_all_settings(hall: int) -> None:
    """Structures built in each of the 530 settings of the space groups"""
    symm = spglib.get_symmetry_from_database(hall)
    rots, trans = symm["rotations"], symm["translations"]
    #: a lattice compatible with the rotations: average of a generic metric tensor
    rng = np.random.default_rng(hall)
    base = np.diag([9.0, 10.3, 11.9]) + rng.uniform(-1, 1, (3, 3))
    metric = np.mean([rot.T @ (base.T @ base) @ rot for rot in rots], axis=0)
    lattice = Lattice(np.linalg.cholesky(metric))
    species: list[str] = []
    coords: list[np.ndarray] = []
    for el, pos in (("Fe", [0.137, 0.059, 0.083]), ("O", [0.291, 0.173, 0.219])):
        for rot, tr in zip(rots, trans):
            species.append(el)
            coords.append((rot @ np.array(pos) + tr) % 1)
    xs = get_structure_from_pmg(Structure(lattice, species, coords), "Fe", label=f"hall_{hall}")
    #: some settings of space group 68 have two names (e.g. "1" and "1ba-c") for the same operations
    sgtype = spglib.get_spacegroup_type(hall)
    settings = space_group_settings(sgtype.number)
    assert xs.space_group_setting is not None
    assert settings[xs.space_group_setting] == settings[sgtype.choice]
    assert_same_atoms(xs, crystal_input(xs))
