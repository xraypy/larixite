"""Parameters of `FdmnesXasInput`: one attribute for each FDMNES card"""

import logging
from pathlib import Path
from typing import Any

import pytest
import yaml
from fdmnes_reference import parse_cards
from pymatgen.core import Element

from larixite.fdmnes import FdmnesXasInput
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
    """The index is the line of the `Crystal` list, also for the species sharing a site"""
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
    ! core hole screening
    Screening
       4 1 0.5  ! 4p
    Nonexc
    Lmax
    2
"""


def test_extra(tmp_path: Path) -> None:
    f = zno(extra=EXTRA, outdir=tmp_path)
    lines = f.get_input().splitlines()
    i = lines.index("! --- Extra")
    assert lines[i + 1 : i + 7] == [
        "! core hole screening",
        "Screening",
        "   4 1 0.5  ! 4p",
        "Nonexc",
        "Lmax",
        "   2",
    ]
    assert lines[i + 7].startswith("! --- Structure")
    new = cards(f)
    assert (new["Screening"], new["Nonexc"], new["Lmax"]) == ([["4", "1", "0.5"]], [], [["2"]])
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
