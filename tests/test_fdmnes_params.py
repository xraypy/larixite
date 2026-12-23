"""Parameters of `FdmnesXasInput`: one attribute for each FDMNES card"""

import logging
from pathlib import Path
from typing import Any

import pytest
import yaml
from fdmnes_reference import parse_cards
from pymatgen.core import Element

from larixite.fdmnes import FdmnesXasInput, Polarization, Screening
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


@pytest.mark.parametrize("name", KEYWORDS)
def test_every_parameter_at_creation_and_later(name: str) -> None:
    """None and False: not written; True or a value: written"""
    flag = isinstance(FdmnesXasInput.model_fields[name].default, bool) or name in ["energpho", "quadrupole", "tddft", "relativism", "spinorbit", "hedin", "spgr_atom", "polarize", "density", "density_all", "scf", "scf_exc", "dec"]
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
        ("absorber", 9, "no atom 9, the atoms are 0: Zn, 1: O"),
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
    assert capsys.readouterr().out == f"absorber: atom 0, Zn (Zn0) at {pos} (fractional)\n"
    f.absorber = 1  # type: ignore[assignment]
    assert cards(f)["Absorber"] == [["2"]] and f.absorber.symbol == "O"
    f.absorber = "Zn"  # type: ignore[assignment]
    for bad in (2, -1, True, 0.5, "Fe", "zinc"):
        with pytest.raises(ValueError, match="absorber"):
            f.absorber = bad  # type: ignore[assignment]
    assert f.absorber.symbol == "Zn"


@pytest.mark.parametrize("path,element", [(FE3O4, "Fe"), (MAGNETITE, "Fe")])
def test_absorber_every_line(path: Path, element: str, tmp_path: Path) -> None:
    """The index is the line of the `Crystal` list, also for the elements sharing a site"""
    f = FdmnesXasInput(path, absorber=element, struct_type="crystal", outdir=tmp_path)
    atoms = cards(f)["Crystal"][1:]
    for i, row in enumerate(atoms):
        f.absorber = i  # type: ignore[assignment]
        f.fileout_prefix = f"job{i}"
        assert f.absorber.Z == int(row[0])
        new = cards(f)
        assert new["Absorber"] == [[str(i + 1)]]
        assert new["Crystal"][1:] == atoms
        g = FdmnesXasInput.from_yaml(f.write_input() / f"job{i}_params.yaml")
        assert parse_cards(g.get_input()) == parse_cards(f.get_input())


def test_absorber_supercell_p1() -> None:
    sc = get_structure(ZNO, "Zn").modify("supercell", lambda s: s.make_supercell([2, 1, 1]))
    f = FdmnesXasInput(sc, absorber="Zn", struct_type="crystal")
    f.absorber = 3  # type: ignore[assignment]
    assert cards(f)["Absorber"] == [["4"]] and f.xs.absorber_idx == 3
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
    assert set(settings) == set(FdmnesXasInput.model_fields) | {"structure"}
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
