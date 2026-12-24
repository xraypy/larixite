"""Parameters of `FdmnesXasInput`: one attribute for each FDMNES card"""

import logging
import re
from pathlib import Path
from typing import Any

import pytest
import yaml
from fdmnes_reference import parse_cards
from pymatgen.core import Element

from larixite.fdmnes import Atom, AtomConf, FdmnesXasInput, Polarization, Screening
from larixite.fdmnes.cards import DeprecationError
from larixite.fdmnes.params import KEYWORDS, correct_edge
from larixite.struct import get_structure

STRUCTS = Path(__file__).parent / "structs"
ZNO = STRUCTS / "ZnO_mp-2133.cif"
FE3O4 = STRUCTS / "Fe3O4_cub_fracOcc_Levy2012_ICSD-183969.cif"
MAGNETITE = STRUCTS / "Fe2.646Ti.354O4_magnetite_Bosi2009_AMCSD4820.cif"
VO6 = STRUCTS / "VO6_Oh.xyz"


def cards(f: FdmnesXasInput) -> dict[str, list[list[str]]]:
    return dict(parse_cards(f.get_input()))


def zno(**params: Any) -> FdmnesXasInput:
    return FdmnesXasInput(ZNO, absorber="Zn", **params)


@pytest.fixture
def log(caplog: pytest.LogCaptureFixture, monkeypatch: pytest.MonkeyPatch) -> pytest.LogCaptureFixture:
    logger = logging.getLogger("larixite.fdmnes")
    monkeypatch.setattr(logger, "propagate", True)
    monkeypatch.setattr(logger, "level", logging.INFO)
    caplog.set_level(logging.INFO, logger="larixite.fdmnes")
    return caplog


@pytest.mark.parametrize("name", [name for name in KEYWORDS if name != "atom_conf"])
def test_every_parameter_at_creation_and_later(name: str) -> None:
    """None and False: not written; True or a value: written"""
    flag = isinstance(FdmnesXasInput.model_fields[name].default, bool) or name in ["energpho", "quadrupole", "tddft", "relativism", "spinorbit", "hedin", "spgr_atom", "polarize", "charge_free", "density", "density_all", "scf", "scf_exc", "dec"]
    value = True if flag else 5
    main = {"scf": True} if name in ("nself", "pself", "scf_exc") else {}
    assert cards(zno(**{**main, name: value}))[KEYWORDS[name]] == ([] if flag else [["5"]])
    f = zno(**main)
    for off in (None, False):
        setattr(f, name, value)
        assert KEYWORDS[name] in cards(f)
        setattr(f, name, off)
        assert KEYWORDS[name] not in cards(f)


def test_inputs_are_independent() -> None:
    sg = get_structure(ZNO, "Zn")
    f = FdmnesXasInput(sg, absorber="Zn", struct_type="molecule", radius=3)
    before = parse_cards(f.get_input())
    g = FdmnesXasInput(sg, absorber="Zn", radius=5, scf=True, quadrupole=True)
    g.absorber = "O"  # type: ignore[assignment]
    assert f.absorber.symbol == sg.absorber.symbol == "Zn"
    assert zno().quadrupole is None
    f.struct_type = "molecule"
    assert parse_cards(f.get_input()) == before


def test_rself() -> None:
    f = zno(scf=True)
    assert cards(f)["R_self"] == [["3.5"]]
    f.radius = 3
    assert cards(f)["R_self"] == [["3.0"]]
    f.rself = 4.5
    assert cards(f)["R_self"] == [["4.5"]]
    f.rself = False
    assert "R_self" not in cards(f)
    #: SCF_exc turns SCF on
    new = cards(zno(scf_exc=True))
    assert "SCF" not in new and new["R_self"] == [["3.5"]] and "N_self" in new
    #: without SCF: only if given
    assert "R_self" not in cards(zno())
    assert cards(zno(rself=3.5))["R_self"] == [["3.5"]]


def test_warning_without_main_card(log: pytest.LogCaptureFixture) -> None:
    new = cards(zno(convolution=False))
    assert not log.records
    assert not {"Convolution", "Conv_out", "Ecent"} & set(new)
    new = cards(zno(nself=50, convolution=False, gaussian=0.8))
    assert [r.levelname for r in log.records] == ["WARNING", "WARNING"]
    assert not {"N_self", "Gaussian", "Conv_out"} & set(new)


def test_optimize_fills_only_none() -> None:
    f = FdmnesXasInput(VO6, absorber="V", optimize=True)
    assert {"SCF", "Quadrupole", "Vmax"} <= set(cards(f))
    assert f.scf is None and f.vmax is None
    f.scf, f.vmax = False, -4
    new = cards(f)
    assert "SCF" not in new and new["Vmax"] == [["-4"]] and "Quadrupole" in new
    f.optimize = False
    assert "Quadrupole" not in cards(f)


def test_structure_text_does_not_change_scf() -> None:
    f = zno()
    f.get_structure(struct_type="molecule")
    assert f.scf is None and "SCF" not in cards(f)


@pytest.mark.parametrize(
    "name,value,match",
    [
        ("sfc", True, "did you mean `scf`"),
        ("radius", "large", "radius: needs a number"),
        ("radius", None, "radius: needs"),
        ("radius", -1, "positive"),
        ("vmax", True, "vmax: needs a number"),
        ("scf", 1, "scf: must be True, False or None"),
        ("erange", "from -10 to 60", "erange: needs a number"),
        ("edge", "X", "not an edge"),
        ("absorber", 9, "no atom with iunique=9, there are 0: Zn, 1: O"),
        ("abs", 0, "unknown parameter"),
        ("frame", 1, "cannot be changed"),
    ],
)
def test_mistakes(name: str, value: Any, match: str) -> None:
    f = zno()
    before = parse_cards(f.get_input())
    with pytest.raises((ValueError, AttributeError), match=match):
        setattr(f, name, value)
    assert parse_cards(f.get_input()) == before
    if name not in ("absorber", "frame"):
        with pytest.raises((ValueError, AttributeError), match=match):
            zno(**{name: value})


def test_creation_needs_an_element() -> None:
    """A number would be ambiguous: atomic number or index of an atom"""
    for bad in (30, 0, "30", "zinc", None):
        with pytest.raises(ValueError, match="absorber: "):
            FdmnesXasInput(ZNO, absorber=bad)  # type: ignore[arg-type]
    assert FdmnesXasInput(ZNO, absorber=Element("Zn")).absorber is Element("Zn")


def test_params_removed() -> None:
    f = zno()
    with pytest.raises(DeprecationError, match="2026.2.0"):
        f.params["Quadrupole"] = True  # type: ignore[index]
    with pytest.raises(DeprecationError, match="2026.2.0"):
        f.params = {}  # type: ignore[assignment]
    with pytest.raises(DeprecationError, match="2026.2.0"):
        zno(params={"Quadrupole": True})


@pytest.mark.parametrize(
    "edge,expected",
    [
        ("k", "K"), ("K5", "K"), ("L", "L23"), ("l3", "L3"), ("L2,3", "L23"), ("L_III", "L3"), ("LII,III", "L23"),
        ("L2/3", "L23"), ("L7", "L23"), ("M", "M45"), ("MIV,V", "M45"), ("MII,III", "M23"), ("L3-edge", "L3"),
    ],
)  # fmt: skip
def test_edge_corrected(edge: str, expected: str, log: pytest.LogCaptureFixture) -> None:
    assert correct_edge(edge) == expected
    assert [r.levelname for r in log.records] == ["INFO"]
    log.clear()
    assert correct_edge(expected) == expected and not log.records


def test_gamma_hole_two_values() -> None:
    assert cards(zno(gamma_hole="1.5 1."))["Gamma_hole"] == [["1.5", "1."]]


def test_absorber_element_and_index(capsys: pytest.CaptureFixture[str]) -> None:
    f = zno()
    assert f.absorber.symbol == "Zn"
    assert cards(f)["Z_absorber"] == [["30"]]
    f.absorber = "O"  # type: ignore[assignment]
    new = cards(f)
    assert new["Z_absorber"] == [["8"]] and "Absorber" not in new
    assert str(f.absorber) == "O"
    f.absorber = 0  # type: ignore[assignment]
    new = cards(f)
    assert new["Absorber"] == [["1"]] and "Z_absorber" not in new
    assert str(f.absorber) == "Zn"
    pos = " ".join(f"{float(x):.4f}" for x in new["Crystal"][1][1:4])  #: as written in the input
    assert capsys.readouterr().out == f"absorber: iunique=0, istruct=0: Zn (Zn0) at {pos} (fractional)\n"
    f.absorber = 1  # type: ignore[assignment]
    assert cards(f)["Absorber"] == [["2"]] and f.absorber.symbol == "O"
    f.absorber = "Zn"  # type: ignore[assignment]
    for bad in (2, -1, True, 0.5, "Fe", "zinc"):
        with pytest.raises(ValueError, match="absorber"):
            f.absorber = bad  # type: ignore[assignment]
    assert f.absorber.symbol == "Zn"


@pytest.mark.parametrize("path", [FE3O4, MAGNETITE])
def test_absorber_every_atom(path: Path, tmp_path: Path) -> None:
    """All the atoms of `show_unique_sites()`, by `iunique` or `istruct`, with their `isite`"""
    f = FdmnesXasInput(path, absorber="Fe", struct_type="crystal", outdir=tmp_path)
    atoms = cards(f)["Crystal"][1:]
    lines: list[list[str]] = []
    for iunique, site, istruct, _, nsites, _ in list(f.xs.unique_sites):
        for isite in range(len({sp.Z for sp in site.species})):
            written = []
            #: the first and the last of the equivalent atoms are the same line
            for atom in (Atom(iunique=iunique, isite=isite), Atom(istruct=istruct, isite=isite),
                         Atom(istruct=istruct + nsites - 1, isite=isite)):  # fmt: skip
                f.absorber = atom  # type: ignore[assignment]
                new = cards(f)
                assert new["Crystal"][1:] == atoms
                written.append(new["Absorber"][0])
                assert f.absorber.Z == int(atoms[int(written[-1][0]) - 1][0])
                f.fileout_prefix = f"job{iunique}{isite}"
                g = FdmnesXasInput.from_yaml(f.write_input() / f"job{iunique}{isite}_params.yaml")
                assert parse_cards(g.get_input()) == parse_cards(f.get_input())
            assert written[0] == written[1] == written[2]
            lines.append(written[0])
    assert lines == [[str(i + 1)] for i in range(len(atoms))]


def test_absorber_mixed_site() -> None:
    f = FdmnesXasInput(MAGNETITE, absorber="Fe", struct_type="crystal")
    f.absorber = 0  # type: ignore[assignment]
    assert f.absorber.symbol == "Fe"  #: 0.823 Fe, 0.177 Ti: the largest occupancy first
    f.absorber = Atom(iunique=0, isite=1)  # type: ignore[assignment]
    assert f.absorber.symbol == "Ti"
    with pytest.raises(ValueError, match="no isite=2 on the site iunique=0, there are 0: Fe, 1: Ti"):
        f.absorber = Atom(iunique=0, isite=2)  # type: ignore[assignment]
    with pytest.raises(ValueError, match="no isite=1 .* there are 0: Fe"):
        FdmnesXasInput(FE3O4, absorber="Fe").absorber = Atom(iunique=0, isite=1)  # type: ignore[assignment]


@pytest.mark.parametrize(
    "options,match",
    [
        ({}, "give `iunique` or `istruct`"),
        ({"iunique": 0, "istruct": 0}, "not both"),
        ({"iunique": -1}, "needs an index, from 0"),
        ({"istruct": 1.5}, "needs an index, from 0"),
        ({"iunique": 0, "isite": -1}, "needs an index, from 0"),
    ],
)
def test_atom_mistakes(options: dict[str, Any], match: str) -> None:
    with pytest.raises(ValueError, match=match):
        Atom(**options)


def test_show_unique_sites(capsys: pytest.CaptureFixture[str]) -> None:
    FdmnesXasInput(MAGNETITE, absorber="Fe").show_unique_sites()
    rows = [re.split(r"\s{2,}", line) for line in capsys.readouterr().out.splitlines()[1:]]
    assert rows[0][:4] == ["iunique", "istruct", "isite", "label"]
    assert [row[:3] for row in rows[1:]] == [["0 (abs)", "0-15", "0: Fe, 1: Ti"], ["1", "16-23", "0: Fe"], ["2", "24-55", "0: O"]]
    FdmnesXasInput(FE3O4, absorber="Fe").show_unique_sites()
    assert "0-15" in (row := capsys.readouterr().out.splitlines()[2]) and re.split(r"\s{2,}", row)[5] == "1.0"


def test_get_unique_sites() -> None:
    f = FdmnesXasInput(MAGNETITE, absorber="Fe")
    table = f.get_unique_sites()
    assert (table.absorber, [site.iunique for site in table.sites]) == ("Fe", [0, 1, 2])
    mixed, tetra, oxygen = table.sites
    assert table.absorber_sites == [mixed, tetra]
    assert mixed.istruct == list(range(16)) and mixed.multiplicity == 16
    assert [elem.symbol for elem in mixed.elements] == ["Fe", "Ti"]  #: `isite`
    assert [mixed.occupancy(symbol) for symbol in ("Fe", "Ti", "O", None)] == [0.823, 0.177, 0, 1]
    assert oxygen.frac_coords == pytest.approx(f.xs.struct[oxygen.istruct[0]].frac_coords)
    assert [site.is_absorber for site in table.sites] == [True, False, False]
    f.absorber = tetra.iunique  # type: ignore[assignment]
    assert [site.is_absorber for site in f.get_unique_sites().sites] == [False, True, False]
    assert type(table).model_validate_json(table.model_dump_json()) == table


def test_get_unique_sites_molecule() -> None:
    table = FdmnesXasInput(VO6, absorber="V").get_unique_sites()
    assert len(table.sites) == 7 and len(table.absorber_sites) == 1
    assert all(site.frac_coords is None and site.multiplicity == 1 for site in table.sites)
    assert len(str(table).splitlines()) == 9


def test_absorber_supercell_p1() -> None:
    sc = get_structure(ZNO, "Zn").modify("supercell", lambda s: s.make_supercell([2, 1, 1]))
    f = FdmnesXasInput(sc, absorber="Zn", struct_type="crystal")
    f.absorber = Atom(istruct=3)  # type: ignore[assignment]
    assert cards(f)["Absorber"] == [["4"]] and f.xs.absorber_idx == 3
    f.absorber = 1  # type: ignore[assignment]  #: iunique
    assert f.absorber.symbol == "O" and cards(f)["Absorber"] == [["5"]]
    assert sc.absorber_idx == 0  #: the structure of the user is not changed


def test_absorber_molecule() -> None:
    f = FdmnesXasInput(VO6, absorber="V")
    f.absorber = 1  # type: ignore[assignment]
    new = cards(f)
    assert f.absorber.symbol == "O"
    assert new["Absorber"] == [["1"]] and new["Molecule"][1][0] == "8"  #: the absorber is written first


def test_absorber_index_not_possible_with_cif() -> None:
    f = zno(struct_type="cif")
    f.absorber = 0  # type: ignore[assignment]
    with pytest.raises(NotImplementedError, match="use 'crystal'"):
        f.get_input()


def test_edge_follows_the_absorber() -> None:
    xs = get_structure(ZNO, "Zn").modify("Zn -> Pb", lambda s: s.replace(0, "Pb"))
    f = FdmnesXasInput(xs, absorber="Zn")
    assert f.edge == "K"
    f.absorber = "Pb"  # type: ignore[assignment]
    assert f.edge == "L23"
    f.edge = "L3"
    f.absorber = "Zn"  # type: ignore[assignment]
    assert f.edge == "L3"  #: chosen by the user
    f.edge = None  # type: ignore[assignment]
    assert f.edge == "K"


def test_yaml(tmp_path: Path, log: pytest.LogCaptureFixture) -> None:
    f = zno(optimize=True, scf=False, gaussian=0.8, outdir=tmp_path)
    jobdir = f.write_input()
    settings = yaml.safe_load((jobdir / "job_params.yaml").read_text())
    assert set(settings) == set(FdmnesXasInput.model_fields) - {"outdir"} | {"structure"}
    assert settings["quadrupole"] is None  #: as set by the user, not optimized
    log.clear()
    g = FdmnesXasInput.from_yaml(jobdir / "job_params.yaml")
    assert parse_cards(g.get_input()) == parse_cards(f.get_input())
    assert not [r for r in log.records if r.levelname == "WARNING"]
    #: the input was edited by hand
    inp = jobdir / "job.inp"
    inp.write_text(inp.read_text().replace("Quadrupole\n", ""))
    FdmnesXasInput.from_yaml(jobdir / "job_params.yaml")
    assert "differs from job.inp: Quadrupole" in log.text


@pytest.mark.parametrize("optimize", [True, False])
def test_yaml_with_old_params(optimize: bool, tmp_path: Path) -> None:
    """Jobs written with the `params` dictionary {card: True/False}"""
    f = zno(outdir=tmp_path)
    yamlpath = f.write_input() / "job_params.yaml"
    settings = yaml.safe_load(yamlpath.read_text())
    old = {k: v for k, v in settings.items() if k not in KEYWORDS}
    old |= {"green": True, "scf": False, "rself": 3.5, "nself": 100, "pself": 0.025, "vmax": "!", "ecut": None}
    old |= {"ecent": 30.0, "elarg": 30.0, "gamma_hole": None, "gamma_max": 8, "gaussian": 0.8, "estart": None}
    on = {"Green", "Relativism", "R_self", "N_self", "P_self", "Convolution", "Ecent", "Elarg", "Gaussian"}
    old |= {"optimize": optimize, "params": {k: k in on for k in KEYWORDS.values()}}
    yamlpath.write_text(yaml.dump(old))
    new = cards(FdmnesXasInput.from_yaml(yamlpath))
    assert {"Green", "Relativism", "Convolution", "Ecent", "Elarg"} <= set(new)
    assert new["Gaussian"] == [["0.8"]]
    assert not {"SCF", "Quadrupole", "Vmax", "Memory_save", "Gamma_max", "R_self", "E_cut"} & set(new)


def test_show_params(capsys: pytest.CaptureFixture[str]) -> None:
    zno(quadrupole=True).show_params()
    out = "\n" + capsys.readouterr().out
    assert all(f"\n{name} " in out for name in FdmnesXasInput.model_fields)


def test_get_params() -> None:
    assert zno().get_params().changed() == []
    assert FdmnesXasInput(VO6, absorber="V").get_params().changed() == []  #: molecule by default
    f = zno(quadrupole=True, radius=5)
    table = f.get_params()
    assert [param.name for param in table.params] == list(FdmnesXasInput.model_fields)
    assert {param.name: param.value for param in table.changed()} == {"quadrupole": True, "radius": 5}
    assert table["radius"].default == 7 and table["absorber"].value == Element("Zn")
    with pytest.raises(KeyError, match="radus"):
        table["radus"]


@pytest.mark.parametrize(
    "params",
    [
        {},
        {"scf": True},
        {"scf": True, "radius": 3},
        {"scf": True, "rself": False},
        {"scf_exc": True},
        {"scf": False, "scf_exc": True, "rself": 4},
        {"optimize": True},
        {"optimize": True, "scf": False, "quadrupole": False},
        {"optimize": True, "struct_type": "molecule", "radius": 3},
        {"convolution": False, "gaussian": 1},
        {"screening": 0.5, "polarize": True},
    ],
)
def test_used_values_are_those_written(params: dict[str, Any]) -> None:
    f = zno(**params)
    table = f.get_params()
    written = cards(f)
    for name, keyword in KEYWORDS.items():
        used = table[name].used
        assert (used not in (None, False)) == (keyword in written), name
        if isinstance(used, (int, float)) and not isinstance(used, bool) and name != "screening":
            assert [float(x) for x in written[keyword][0]] == [used], name


def test_show_params_used(log: pytest.LogCaptureFixture) -> None:
    lines = {line.split()[0]: line for line in str(zno(optimize=True, convolution=False).get_params()).splitlines()}
    assert "None -> True" in lines["scf"] and "None -> 3.5" in lines["rself"]
    assert "8 (not written)" in lines["gamma_max"]
    assert "->" not in lines["green"] and "not written" not in lines["green"]
    assert not log.records  #: the messages are only for the input


EXTRA = """
    ! Hubbard correction
    Hubbard_z
       30 5.0  ! eV
    Nonexc
    Lmax
    2
"""


def test_extra(tmp_path: Path) -> None:
    f = zno(extra=EXTRA, outdir=tmp_path)
    lines = f.get_input().splitlines()
    i = lines.index("! --- Extra")
    assert lines[i + 1 : i + 7] == [
        "! Hubbard correction",
        "Hubbard_z",
        "   30 5.0  ! eV",
        "Nonexc",
        "Lmax",
        "   2",
    ]
    assert lines[i + 7].startswith("! --- Structure")
    new = cards(f)
    assert (new["Hubbard_z"], new["Nonexc"], new["Lmax"]) == ([["30", "5.0"]], [], [["2"]])
    #: stored as it is, and nothing else changes
    g = FdmnesXasInput.from_yaml(f.write_input() / "job_params.yaml")
    assert g.extra == f.extra and parse_cards(g.get_input()) == parse_cards(f.get_input())
    for empty in (None, "", "\n  \n"):
        f.extra = empty
        assert f.extra is None
        assert parse_cards(f.get_input()) == parse_cards(zno().get_input())


@pytest.mark.parametrize("name,card", KEYWORDS.items())
def test_extra_refuses_the_parameters(name: str, card: str) -> None:
    with pytest.raises(ValueError, match=f"use `{name}`"):
        zno(extra=f"Lmax\n   2\n{card}\n   1")


@pytest.mark.parametrize(
    "text,match",
    [
        ("Radius\n 5", "use `radius`"),
        ("  RAYON\n 5", "use `radius`"),  #: other name
        ("Lmax\n 2\n   radius\n 5", "use `radius`"),  #: the indentation is ignored by FDMNES
        ("Relativistic", "use `relativism`"),  #: only 9 characters are read
        ("Quadrupole", "use `quadrupole`"),
        ("Crystal\n 1 1 1 90 90 90", "struct_type"),
        ("Lmax\n 2\nEnd", "at the end"),
        ("Ecrantage\n 0.5", "use `screening`"),
        ("Dilatorb\n 1 1 0.3", "use `atom_conf`"),
        ("Atom\n 26 0", "use `atom_conf`"),
        ("Fin", "at the end"),
        ("Jump", "skip"),
        ("0.5\nLmax", "a card before its values"),
        (0.5, "needs a text"),
        ({"Lmax": 2}, "needs a text"),
    ],
)
def test_extra_mistakes(text: Any, match: str) -> None:
    f = zno()
    with pytest.raises(ValueError, match=match):
        f.extra = text
    assert f.extra is None


def vectors(f: FdmnesXasInput) -> list[list[float]]:
    return [[float(x) for x in row] for row in cards(f)["Polarize"]]


def test_polarize_directions() -> None:
    """Hexagonal cell: components along the normalized, non orthogonal axes"""
    a, c = 3.28910296, 5.306821
    norm = (a**2 + c**2) ** 0.5
    pols = [
        Polarization(e=(0, 0, 2)),
        Polarization(e=(1, 0, 1)),
        Polarization(e=(1, 2, 0)),  #: y axis
        Polarization(e=(0, 1, 0), basis="cartesian"),
    ]
    y = [3**-0.5, 2 * 3**-0.5, 0]  #: FDMNES manual, section "Polarization and dichroism"
    for struct_type in ("crystal", "cif"):
        rows = vectors(zno(polarize=pols, struct_type=struct_type))
        for row, expected in zip(rows, [[0, 0, 1], [a / norm, 0, c / norm], y, y], strict=True):
            assert row == pytest.approx(expected, abs=1e-6)
    #: molecule: cartesian
    rows = vectors(zno(polarize=pols, struct_type="molecule", radius=3))
    assert rows[1] == pytest.approx([a / norm, 0, c / norm], abs=1e-6)
    assert rows[2] == pytest.approx([0, 1, 0], abs=1e-6) and rows[3] == pytest.approx([0, 1, 0], abs=1e-6)
    f = FdmnesXasInput(VO6, absorber="V", polarize=Polarization(e=(1, 1, 0)))
    assert vectors(f)[0] == pytest.approx([2**-0.5, 2**-0.5, 0], abs=1e-6)


def test_polarize_lines() -> None:
    f = zno(polarize=True)
    assert vectors(f) == []
    f.polarize = [Polarization(circular=True, k=(0, 0, 1)), Polarization(e=(0, 0, 1), k=(1, 0, 0))]
    assert vectors(f) == [[0, 0, 0, 0, 0, 1], [0, 0, 1, 1, 0, 0]]
    f.polarize = [Polarization(e=(1, 0, 0), weight=2), Polarization(e=(0, 0, 1))]
    assert vectors(f) == [[1, 0, 0, 2], [0, 0, 1, 0]]
    f.polarize = [Polarization(e=(1, 0, 0), k=(1, 1, 0))]
    with pytest.raises(ValueError, match="perpendicular, not at 60.0 degrees"):
        f.get_input()


def test_polarize_quadrupole_warning(log: pytest.LogCaptureFixture) -> None:
    f = zno(polarize=[Polarization(e=(1, 0, 0))])
    f.get_input()
    assert not log.records
    f.quadrupole = True
    f.get_input()
    assert "without `k` the quadrupole transitions are not calculated" in log.text


@pytest.mark.parametrize(
    "options,match",
    [
        ({}, "needs the electric field"),
        ({"e": (0, 0, 0)}, "e: the vector is zero"),
        ({"e": (0, 1)}, "e: needs 3 numbers"),
        ({"e": "001"}, "e: needs 3 numbers"),
        ({"circular": True}, "needs the direction of the beam"),
        ({"circular": True, "e": (1, 0, 0), "k": (0, 0, 1)}, "has no `e`"),
        ({"e": (1, 0, 0), "weight": -1}, "negative"),
        ({"e": (1, 0, 0), "basis": "hkl"}, "basis"),
        ({"e": (1, 0, 0), "q": (0, 0, 1)}, "q: "),
    ],
)
def test_polarization_mistakes(options: dict[str, Any], match: str) -> None:
    with pytest.raises(ValueError, match=match):
        Polarization(**options)


@pytest.mark.parametrize("value", [1, "x", [], [(0, 0, 1)], [True]])
def test_polarize_mistakes(value: Any) -> None:
    with pytest.raises(ValueError, match="polarize: needs True, or one or more Polarization"):
        zno(polarize=value)


def test_screening(log: pytest.LogCaptureFixture) -> None:
    f = FdmnesXasInput(FE3O4, absorber="Fe", screening=0.5)
    assert cards(f)["Screening"] == [["0.5"]]
    f.screening = Screening(orbital="4P", charge=1)
    assert cards(f)["Screening"] == [["4", "1", "1"]]
    f.screening = 0  #: a value, not off
    assert cards(f)["Screening"] == [["0"]]
    assert "screening" not in log.text
    f.edge = "L3"
    f.get_input()
    assert "no effect at the L3 edge" in log.text
    log.clear()
    f.scf_exc = True
    f.get_input()
    assert "screening" not in log.text


def test_screening_full_orbital(log: pytest.LogCaptureFixture) -> None:
    zno(screening=0.5).get_input()
    assert "the 3d orbital of Zn has no place for 0.5 electrons" in log.text and "'4p'" in log.text
    log.clear()
    zno(screening=Screening(orbital="4p", charge=0.5)).get_input()
    #: Cu is 3d9 4s2 in FDMNES
    FdmnesXasInput(STRUCTS / "CuO6_D4h.xyz", absorber="Cu", screening=0.5).get_input()
    assert not log.records


@pytest.mark.parametrize(
    "value,match",
    [("a lot", "screening: charge: needs a number"), (True, "needs a number"), (-0.5, "negative"), ({"charge": 1, "orbital": "3f"}, "not an orbital")],
)
def test_screening_mistakes(value: Any, match: str) -> None:
    with pytest.raises(ValueError, match=match):
        zno(screening=value)


def test_models_in_yaml(tmp_path: Path) -> None:
    """The YAML contains what the user wrote, not the converted values"""
    pols = [Polarization(e=(1, 0, 1), k=(0, 1, 0), basis="cartesian", weight=0.5), Polarization(circular=True, k=(0, 0, 1))]
    f = zno(polarize=pols, screening=Screening(orbital="4p", charge=0.5), outdir=tmp_path)
    yamlpath = f.write_input() / "job_params.yaml"
    settings = yaml.safe_load(yamlpath.read_text())
    assert settings["polarize"][1] == {"k": [0, 0, 1], "circular": True}
    assert settings["screening"] == {"orbital": "4p", "charge": 0.5}
    g = FdmnesXasInput.from_yaml(yamlpath)
    assert g.polarize == pols and g.screening == f.screening
    assert parse_cards(g.get_input()) == parse_cards(f.get_input())


ZN = AtomConf(atoms="Zn", orbitals={"4s": 1.5})
OX = AtomConf(atoms="O", orbitals={"2s": 2, "2p": 4.5}, dilate={"2p": 0.3})


def conf_warnings(log: pytest.LogCaptureFixture) -> list[str]:
    return [r.getMessage() for r in log.records if r.getMessage().startswith("atom_conf")]


def test_atom_conf(log: pytest.LogCaptureFixture) -> None:
    f = zno(atom_conf=[ZN, OX])
    new = cards(f)
    assert new["Atom_conf"] == ["1 1 1 4 0 1.5".split(), "1 2 2 2 0 2 2 1 4.5".split()]
    assert new["Dilatorb"] == [["2", "2", "0.3"]]
    assert not log.records and "Chfree" not in new
    #: absorber O: its excited atom too
    f.absorber = "O"  # type: ignore[assignment]
    assert cards(f)["Dilatorb"] == [["2", "2", "0.3"], ["0", "2", "0.3"]]
    f.atom_conf = None
    assert not {"Atom_conf", "Dilatorb"} & set(cards(f))


def test_atom_conf_charge(log: pytest.LogCaptureFixture) -> None:
    f = zno(atom_conf=AtomConf(atoms="O", orbitals={"2p": 5}))
    f.get_input()
    assert conf_warnings(log)[0].startswith("atom_conf: the charge is -2, not neutral")  #: 2 O in the cell
    log.clear()
    f.charge_free = True
    assert "Chfree" in cards(f) and not log.records


def test_atom_conf_molecule_same_as_crystal() -> None:
    """All the atoms of the cluster have the configuration of their site in the crystal"""
    f = zno(atom_conf=[AtomConf(atoms=0, orbitals={"4s": 1.5}), AtomConf(atoms=1, orbitals={"2p": 4.5})], charge_free=True)
    assert [row[:2] for row in cards(f)["Atom_conf"]] == [["1", "1"], ["1", "2"]]
    f.struct_type, f.radius = "molecule", 5
    new = cards(f)
    rows, atoms = new["Atom_conf"], new["Molecule"][1:]
    done: list[int] = []
    for row in rows:
        n = int(row[0])
        z = "30" if row[n + 2] == "4" else "8"
        found = [int(x) for x in row[1 : n + 1]]
        assert all(atoms[i - 1][0] == z for i in found)
        done += found
    assert sorted(done) == list(range(1, len(atoms) + 1))
    #: 300 characters are read by FDMNES
    assert all(len(line) < 300 for line in f.get_input().splitlines())


def test_atom_conf_index(log: pytest.LogCaptureFixture) -> None:
    #: a single atom of a supercell, whatever the order: istruct, then iunique, then element
    sc = get_structure(ZNO, "Zn").modify("supercell", lambda s: s.make_supercell([2, 1, 1]))
    one = AtomConf(atoms=Atom(istruct=3), orbitals={"3d": 9, "4p": 1})
    site = AtomConf(atoms=0, orbitals={"4s": 2})
    f = FdmnesXasInput(sc, absorber="Zn", struct_type="crystal", charge_free=True)
    for confs in ([one, site], [site, one], [one, ZN], [ZN, one]):
        f.atom_conf = confs
        found = {tuple(row[1 : int(row[0]) + 1]) for row in cards(f)["Atom_conf"]}
        assert found == {("4",), ("1", "2", "3")}
    f.atom_conf = [ZN, site]  #: ZN has no atoms left
    assert [row[:5] for row in cards(f)["Atom_conf"]] == [["4", "1", "2", "3", "4"]]
    with pytest.raises(ValueError, match="two configurations"):
        f.atom_conf = [site, one, site]
        f.get_input()
    #: absorber by site: only one of the atoms, which are now different
    f.atom_conf = [one, site]
    assert not conf_warnings(log)
    f.absorber = 0  # type: ignore[assignment]
    f.get_input()
    assert "different configurations, only the one with istruct=0" in conf_warnings(log)[0]
    log.clear()
    f.absorber = Atom(istruct=3)  # type: ignore[assignment]
    f.get_input()
    assert not conf_warnings(log)


def test_atom_conf_index_molecule() -> None:
    #: the file of a molecule
    f = FdmnesXasInput(VO6, absorber="V", atom_conf=AtomConf(atoms=(2, Atom(istruct=1)), orbitals={"2p": 4}))
    rows = cards(f)["Atom_conf"]
    assert rows[0][0] == "2" and "1" not in rows[0][1:3]
    f.absorber = 1  # type: ignore[assignment]  #: it is written first
    assert "1" in cards(f)["Atom_conf"][0][1:3]
    #: cluster of a crystal: also a single atom of the cell, with its periodic images
    f = zno(struct_type="molecule", radius=5, charge_free=True)
    rows = []
    for atoms in (Atom(istruct=0), Atom(istruct=1), 0, "Zn"):
        f.atom_conf = AtomConf(atoms=atoms, orbitals={"4s": 1})
        found: set[str] = set()
        for row in cards(f)["Atom_conf"]:
            found |= set(row[1 : int(row[0]) + 1])
        rows.append(found)
    assert rows[0] and rows[1] and not rows[0] & rows[1]
    assert rows[0] | rows[1] == rows[2] == rows[3]


def test_atom_conf_one_of_equivalent_atoms() -> None:
    f = FdmnesXasInput(FE3O4, absorber="Fe", struct_type="crystal")
    f.atom_conf = AtomConf(atoms=Atom(istruct=17), orbitals={"3d": 6})
    with pytest.raises(ValueError, match="makes the 8 atoms of the site iunique=1 the same"):
        f.get_input()


def test_atom_conf_mixed_site() -> None:
    f = FdmnesXasInput(MAGNETITE, absorber="Fe", struct_type="crystal")
    f.atom_conf = [
        AtomConf(atoms=0, orbitals={"3d": 6}),
        AtomConf(atoms=Atom(iunique=0, isite=1), orbitals={"3d": 2}),
    ]
    new = cards(f)
    atoms = new["Crystal"][1:]
    assert [atoms[int(row[1]) - 1][0] for row in new["Atom_conf"]] == ["26", "22"]


def test_atom_conf_oxidation_states(log: pytest.LogCaptureFixture) -> None:
    """Oh Fe of Fe3O4 as Fe3+ or Fe2+: a single atom in the input"""
    f = FdmnesXasInput(FE3O4, absorber="Fe")
    f.absorber = 0  # type: ignore[assignment]
    for orbitals in ({"3d": 5, "4s": 2, "4p": 1}, {"3d": 6, "4s": 2}):
        f.atom_conf = AtomConf(atoms=0, orbitals=orbitals)
        new = cards(f)
        assert new["Absorber"] == [["1"]] and new["Atom_conf"][0][:2] == ["1", "1"]
        assert len(new["Atom_conf"]) == 1
    assert not conf_warnings(log)


def test_atom_conf_dilate_absorbers() -> None:
    conf = AtomConf(atoms=1, orbitals={"3d": 6}, dilate={"3d": 0.1})
    f = FdmnesXasInput(FE3O4, absorber="Fe", struct_type="crystal", atom_conf=conf)
    with pytest.raises(ValueError, match="must have the same orbitals dilated"):
        f.get_input()
    f.absorber = 1  # type: ignore[assignment]
    assert cards(f)["Dilatorb"] == [["1", "1", "0.1"], ["0", "1", "0.1"]]
    f.absorber = 0  # type: ignore[assignment]
    assert cards(f)["Dilatorb"] == [["1", "1", "0.1"]]


@pytest.mark.parametrize(
    "confs,error,match",
    [
        ([AtomConf(atoms="Fe", orbitals={"3d": 5})], ValueError, "Fe is not in the structure"),
        ([AtomConf(atoms=2, orbitals={"4s": 2})], ValueError, "no atom with iunique=2, there are 0: Zn, 1: O"),
        ([AtomConf(atoms=(0, 1), orbitals={"4s": 2})], ValueError, "not of the same element"),
        ([ZN, ZN], ValueError, "two configurations"),
    ],
)
def test_atom_conf_wrong_atoms(confs: list[AtomConf], error: type[Exception], match: str) -> None:
    f = zno(atom_conf=confs)
    with pytest.raises(error, match=match):
        f.get_input()


def test_atom_conf_not_possible_with_cif() -> None:
    with pytest.raises(NotImplementedError, match="use 'crystal'"):
        zno(struct_type="cif", atom_conf=ZN).get_input()


@pytest.mark.parametrize(
    "options,match",
    [
        ({"atoms": "Xx", "orbitals": {"3d": 5}}, "atoms: 'Xx' is not an element"),
        ({"atoms": -1, "orbitals": {"3d": 5}}, "from 0"),
        ({"atoms": True, "orbitals": {"3d": 5}}, "needs an element"),
        ({"atoms": "Fe", "orbitals": {}}, "needs the orbitals"),
        ({"atoms": "Fe", "orbitals": {"2d": 5}}, "'2d' is not an orbital"),
        ({"atoms": "Fe", "orbitals": {"3d": 11}}, "3d has from 0 to 10 electrons"),
        ({"atoms": "Fe", "orbitals": {"3d": 5}, "dilate": {"4s": 0.1}}, "give also the electrons of 4s"),
        ({"atoms": "Fe", "orbitals": {"3d": 5}, "dilate": {"3d": -1}}, "contracted"),
    ],
)
def test_atom_conf_mistakes(options: dict[str, Any], match: str) -> None:
    with pytest.raises(ValueError, match=match):
        AtomConf(**options)
    with pytest.raises(ValueError, match="needs one or more AtomConf"):
        zno(atom_conf={"3d": 5}.keys())


def test_atom_conf_in_yaml(tmp_path: Path) -> None:
    confs = [AtomConf(atoms=(0,), orbitals={"4s": 1.5}), OX]
    f = zno(atom_conf=confs, charge_free=True, outdir=tmp_path)
    yamlpath = f.write_input() / "job_params.yaml"
    assert yaml.safe_load(yamlpath.read_text())["atom_conf"][0] == {"atoms": 0, "orbitals": {"4s": 1.5}}
    g = FdmnesXasInput.from_yaml(yamlpath)
    assert g.atom_conf == confs and g.charge_free is True
    assert parse_cards(g.get_input()) == parse_cards(f.get_input())


@pytest.mark.parametrize(
    "atoms,orbitals,inner",
    [
        ("Zn", {"3d": 10, "4s": 2}, None),
        ("Zn", {"4s": 1, "4p": 1}, None),  #: 4p is empty by default
        ("O", {"2s": 2, "2p": 4}, None),
        ("Zn", {"3p": 6, "4s": 2}, "3p of Zn"),
        (1, {"1s": 2}, "1s of O"),
    ],
)
def test_atom_conf_inner_orbitals(
    atoms: str | int, orbitals: dict[str, float], inner: str | None, log: pytest.LogCaptureFixture
) -> None:
    f = zno(atom_conf=AtomConf(atoms=atoms, orbitals=orbitals))
    assert "Atom_conf" in cards(f)
    found = [text for text in conf_warnings(log) if "inner orbitals" in text]
    assert len(found) == (inner is not None) and all(inner in text for text in found if inner)


def test_atom_in_yaml(tmp_path: Path) -> None:
    sc = get_structure(ZNO, "Zn").modify("supercell", lambda s: s.make_supercell([2, 1, 1]))
    confs = [AtomConf(atoms=(Atom(istruct=3), Atom(istruct=1)), orbitals={"4s": 1}), AtomConf(atoms=1, orbitals={"2p": 5})]
    f = FdmnesXasInput(sc, absorber="Zn", struct_type="crystal", atom_conf=confs, charge_free=True, outdir=tmp_path)
    f.absorber = Atom(istruct=1)  # type: ignore[assignment]
    yamlpath = f.write_input() / "job_params.yaml"
    assert yaml.safe_load(yamlpath.read_text())["atom_conf"][0]["atoms"] == [{"istruct": 3}, {"istruct": 1}]
    g = FdmnesXasInput.from_yaml(yamlpath)
    assert g.atom_conf == confs and g.xs.absorber_idx == 1
    assert parse_cards(g.get_input()) == parse_cards(f.get_input())
