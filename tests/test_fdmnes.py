import hashlib
import logging
import subprocess
from pathlib import Path
from unittest import mock

import numpy as np
import pytest
import yaml

from larixite import get_amcsd, __version__ as larixite_version
from larixite.utils import get_logger
from larixite.struct import get_structure
from larixite.fdmnes import FdmnesXasInput, struct2fdmnes
from larixite.fdmnes.cards import Card, DeprecationError, Section, render_input
from larixite.fdmnes.input import format_occupancy

from fdmnes_reference import parse_cards

logger = get_logger("larixite.test")


def test_fdmnes(tmp_path: Path):
    db = get_amcsd()
    cifids = {
        4438: ("S", "Fe"),
        4820: ("Ti", "Fe"),
        143: ("Fe", "O"),
        2400: ("Fe", "O"),
        2762: ("Fe", "O"),
    }

    for cifid, atoms in cifids.items():
        cif = db.get_cif(cifid)
        outfile = cif.write_cif(verbose=True)
        for abs in atoms:
            logger.info(f"[{cif.label}] {abs}")
            sg = get_structure(outfile, abs)
            f = FdmnesXasInput(sg, absorber=abs)
            text = f.get_input()
            cards = dict(parse_cards(text))
            assert cards["Z_absorber"] == [[str(f.absorber.Z)]]
            assert len(cards["Crystal"]) > 2  #: lattice and atoms
            assert text.endswith("End\n")
            #: test the inputs writes correctly to disk into a temporary directory
            f.outdir = tmp_path
            outdir = f.write_input()
            assert outdir.exists()


CIF_ZNO = Path(__file__).parent / "structs" / "ZnO_mp-2133.cif"


def _input_body(fdm):
    """FDMNES input text without the header lines (timestamp and versions)"""
    return fdm.get_input().split("\n")[3:]


def test_render_input() -> None:
    """A value is always below its card, empty sections are not written"""
    sections = [
        Section(cards=[Card.of("Radius", 5.0)]),
        Section(title="Empty"),
        Section(title="Method", cards=[Card(keyword="Green", comment="multiple scattering")]),
    ]
    assert render_input(["header é"], sections).splitlines() == [
        "! header __",
        "Radius",
        "   5.0",
        "! --- Method",
        "Green  ! multiple scattering",
        "End",
    ]


def test_struct2fdmnes_from_path_or_text() -> None:
    """Same input from a Path, a str path or the text of the CIF file"""
    inputs = []
    for inp in (CIF_ZNO, str(CIF_ZNO), CIF_ZNO.read_text()):
        out = struct2fdmnes(inp, absorber="Zn", filename="ZnO.cif")
        assert set(out) == {"fdmfile.txt", "ZnO_cif_Zn.inp"}
        inputs.append(parse_cards(out["ZnO_cif_Zn.inp"]))
    assert inputs[0] == inputs[1] == inputs[2]


@pytest.mark.parametrize(
    "filename,absorber,expected",
    [
        #: (Z, occupancy) of the atoms on the partially occupied sites
        ("Fe2.646Ti.354O4_magnetite_Bosi2009_AMCSD4820.cif", "Ti", [(22, 0.177), (26, 0.823)]),
        ("Fe2.646Ti.354O4_magnetite_Bosi2009_AMCSD4820.cif", "Fe", [(22, 0.177), (26, 0.823)]),
        ("K.87H6.13Fe2.79S2O14_jarosite_Basciano2007_AMCSD4438.cif", "Fe", [(1, 0.13), (19, 0.87), (26, 0.93)]),
        #: Fe2+ and Fe3+ on the same site
        ("Fe3O4_cub_fracOcc_Levy2012_ICSD-183969.cif", "Fe", []),
    ],
)
def test_partial_occupancy_crystal(filename: str, absorber: str, expected: list[tuple[int, float]]) -> None:
    """Each element has its own occupancy, whatever the absorber"""
    f = FdmnesXasInput(CIF_ZNO.parent / filename, absorber=absorber, struct_type="crystal")
    atoms = dict(parse_cards(f.get_input()))["Crystal"][1:]
    partial = sorted((int(row[0]), float(row[4])) for row in atoms if float(row[4]) < 1)
    assert partial == expected


def test_oxidation_states_on_a_site(caplog: pytest.LogCaptureFixture, monkeypatch: pytest.MonkeyPatch) -> None:
    """Fe2+ and Fe3+ on the same site are one Fe: FDMNES would ignore the second one"""
    f = FdmnesXasInput(CIF_FE3O4, absorber="Fe", struct_type="crystal")
    text = f.get_input()
    atoms = dict(parse_cards(text))["Crystal"][1:]
    assert [(row[0], float(row[4])) for row in atoms] == [("26", 1), ("26", 1), ("8", 1)]
    assert "Fe2+:0.5 Fe3+:0.5" in text  #: kept in the comment
    monkeypatch.setattr(logging.getLogger("larixite.fdmnes"), "propagate", True)
    f.struct_type = "cif"
    f.get_input()
    assert any("several oxidation states" in r.getMessage() for r in caplog.records)


def test_format_occupancy() -> None:
    assert format_occupancy(1) == "1.000"
    assert format_occupancy(0.177) == "0.177"
    assert float(format_occupancy(1 / 3)) + float(format_occupancy(2 / 3)) <= 1


def test_template_removed() -> None:
    f = FdmnesXasInput(CIF_ZNO, absorber="Zn")
    with pytest.raises(DeprecationError, match="removed in larixite 2026.2.0"):
        FdmnesXasInput(CIF_ZNO, absorber="Zn", tmplpath="/some/path")  # type: ignore[arg-type]
    with pytest.raises(DeprecationError, match="removed in larixite 2026.2.0"):
        f.tmplpath = "/some/path"  # type: ignore[assignment]
    with pytest.raises(DeprecationError, match="removed in larixite 2026.2.0"):
        f.get_input(template="my.tmpl")  # type: ignore[arg-type]


def test_from_yaml_roundtrip_defaults(tmp_path):
    f = FdmnesXasInput(CIF_ZNO, absorber="Zn", outdir=tmp_path)
    yamlpath = f.dump_params(tmp_path / "job_params.yaml")
    params = yaml.safe_load(yamlpath.read_text())
    for key in ("vmax", "ecut", "gamma_hole", "gaussian", "estart"):
        assert params[key] is None, key
    g = FdmnesXasInput.from_yaml(yamlpath)
    assert g.vmax is None
    assert _input_body(g) == _input_body(f)


def test_from_yaml_roundtrip_custom(tmp_path):
    f = FdmnesXasInput(
        CIF_ZNO,
        absorber="Zn",
        outdir=tmp_path,
        green=False,
        scf=True,
        vmax=-6.0,
        ecut=-2.5,
        gamma_hole=1.2,
        gaussian=0.8,
        estart=-15.0,
    )
    g = FdmnesXasInput.from_yaml(f.dump_params(tmp_path / "job_params.yaml"))
    assert g.green is False and g.scf is True
    assert _input_body(g) == _input_body(f)


def test_from_yaml_legacy_placeholder(tmp_path):
    f = FdmnesXasInput(CIF_ZNO, absorber="Zn", outdir=tmp_path)
    yamlpath = f.dump_params(tmp_path / "job_params.yaml")
    params = yaml.safe_load(yamlpath.read_text())
    params["vmax"] = "!"  #: as written by older larixite versions
    yamlpath.write_text(yaml.dump(params))
    g = FdmnesXasInput.from_yaml(yamlpath)
    assert g.vmax is None
    assert _input_body(g) == _input_body(f)


PROVENANCE_KEYS = {
    "schema": int,
    "created": str,
    "structure_file": str,
    "structure_path": str,
    "structure_sha256": str,
    "structure_json": str,
    "structure_json_sha256": str,
    "absorber_idx": int,
    "modified": bool,
    "modifications": list,
    "code": str,
    "code_version": type(None),
    "larixite_version": str,
}


def _write_zno_job(tmp_path, structpath=CIF_ZNO):
    f = FdmnesXasInput(structpath, absorber="Zn", outdir=tmp_path)
    return f, f.write_input()


def _project(tmp_path):
    """`structs/` and `sims/` directories, as in melezedb"""
    src = tmp_path / "project" / "structs" / CIF_ZNO.name
    src.parent.mkdir(parents=True)
    src.write_bytes(CIF_ZNO.read_bytes())
    return src, tmp_path / "project" / "sims"


def test_provenance_written(tmp_path):
    src, sims = _project(tmp_path)
    _, jobdir = _write_zno_job(sims, structpath=src)
    provpath = jobdir / "provenance.yaml"
    assert provpath.exists()
    prov = yaml.safe_load(provpath.read_text())
    assert set(prov) == set(PROVENANCE_KEYS)
    for key, typ in PROVENANCE_KEYS.items():
        assert isinstance(prov[key], typ), key
    assert prov["schema"] == 2
    assert prov["code"] == "fdmnes"
    assert prov["larixite_version"] == larixite_version
    assert prov["structure_file"] == CIF_ZNO.name
    assert prov["structure_path"] == f"../../structs/{CIF_ZNO.name}"
    assert (jobdir / prov["structure_path"]).read_bytes() == CIF_ZNO.read_bytes()
    assert prov["structure_sha256"] == hashlib.sha256(CIF_ZNO.read_bytes()).hexdigest()
    jsonpath = jobdir / prov["structure_json"]
    assert prov["structure_json_sha256"] == hashlib.sha256(jsonpath.read_bytes()).hexdigest()
    assert prov["modified"] is False
    assert prov["modifications"] == []


def test_provenance_from_xasstructure(tmp_path):
    xs = get_structure(CIF_ZNO, "Zn")
    _, jobdir = _write_zno_job(tmp_path, structpath=xs)
    prov = yaml.safe_load((jobdir / "provenance.yaml").read_text())
    assert prov["structure_sha256"] == hashlib.sha256(CIF_ZNO.read_bytes()).hexdigest()


def test_provenance_no_file(tmp_path):
    f, _ = _write_zno_job(tmp_path)
    f._xs.filepath = tmp_path / "missing.cif"
    prov = yaml.safe_load(f.dump_provenance(tmp_path).read_text())
    assert prov["structure_file"] == "missing.cif"
    assert prov["structure_sha256"] is None


@pytest.mark.parametrize("struct_type", ["crystal", "molecule", "cif"])
def test_job_without_absolute_paths(tmp_path, struct_type):
    """a project copied to another machine: the job finds its source file"""
    src, sims = _project(tmp_path)
    f = FdmnesXasInput(src, absorber="Zn", struct_type=struct_type, radius=4, outdir=sims)
    jobdir = f.write_input()
    for path in jobdir.iterdir():
        assert str(tmp_path) not in path.read_text(), path.name
    params = yaml.safe_load((jobdir / "job_params.yaml").read_text())
    assert params["structpath"] == f"../../structs/{CIF_ZNO.name}"
    assert "outdir" not in params
    body = _input_body(f)
    moved = tmp_path / "elsewhere"
    (tmp_path / "project").rename(moved)
    g = FdmnesXasInput.from_yaml(moved / "sims" / jobdir.name / "job_params.yaml")
    assert g.structpath == moved / "structs" / CIF_ZNO.name
    assert g.outdir == moved / "sims"
    assert not g.xs.is_modified()
    assert _input_body(g) == body


@pytest.mark.parametrize("struct_type", ["crystal", "cif"])
def test_source_outside_the_project(tmp_path, struct_type, caplog):
    sims = tmp_path / "a" / "b" / "c" / "sims"
    src, _ = _project(tmp_path)
    f = FdmnesXasInput(src, absorber="Zn", struct_type=struct_type, outdir=sims)
    jobdir = f.write_input()
    prov = yaml.safe_load((jobdir / "provenance.yaml").read_text())
    params = yaml.safe_load((jobdir / "job_params.yaml").read_text())
    assert (prov["structure_file"], prov["structure_path"]) == (CIF_ZNO.name, None)
    assert params["structpath"] == CIF_ZNO.name
    #: written again without the source file: still not modified, same sha256
    g = FdmnesXasInput.from_yaml(jobdir / "job_params.yaml")
    assert _input_body(g) == _input_body(f)
    again = yaml.safe_load((g.write_input(outdir=tmp_path / "again") / "provenance.yaml").read_text())
    assert (again["modified"], again["modifications"]) == (False, [])
    assert again["structure_sha256"] == prov["structure_sha256"]
    g.xs.struct.apply_strain(0.02)
    assert g._is_modified()


def test_restored_crystal_as_cif_without_source(tmp_path):
    src, sims = _project(tmp_path)
    jobdir = FdmnesXasInput(src, absorber="Zn", outdir=sims).write_input()
    src.unlink()
    g = FdmnesXasInput.from_yaml(jobdir / "job_params.yaml")
    g.struct_type = "cif"
    again = g.write_input(outdir=tmp_path / "again")
    assert (again / "job_struct.cif").is_file()
    assert "job_struct.cif" in (again / "job.inp").read_text()


def test_restore_absolute_paths(tmp_path):
    """YAML files written before the relative paths"""
    src, sims = _project(tmp_path)
    f = FdmnesXasInput(src, absorber="Zn", outdir=sims)
    yamlpath = f.write_input() / "job_params.yaml"
    params = yaml.safe_load(yamlpath.read_text())
    params |= {"structpath": str(src), "outdir": "/somewhere/else"}
    yamlpath.write_text(yaml.dump(params))
    g = FdmnesXasInput.from_yaml(yamlpath)
    assert (g.structpath, g.outdir) == (src, sims)
    assert _input_body(g) == _input_body(f)


def test_relative_source():
    from larixite.fdmnes.input import relative_source

    assert relative_source(None, "/data/p/sims/job") is None
    assert relative_source("/data/p/structs/a.cif", "/data/p/sims/job") == "../../structs/a.cif"
    assert relative_source("/data/p/sims/job/a.cif", "/data/p/sims/job") == "a.cif"
    assert relative_source("/data/a.cif", "/data/1/2/job") == "../../../a.cif"
    assert relative_source("/data/a.cif", "/data/1/2/3/job") is None
    assert relative_source("/home/user/a.cif", "/scratch/job") is None  #: only the root in common


def test_provenance_unchanged_by_sbatch(tmp_path):
    f, jobdir = _write_zno_job(tmp_path)
    provpath = jobdir / "provenance.yaml"
    before = provpath.read_bytes()
    f.write_sbatch(jobdir)
    f.dump_params()
    completed = subprocess.CompletedProcess(args=[], returncode=0, stdout="12345\n")
    with mock.patch("larixite.fdmnes.input.subprocess.run", return_value=completed):
        assert f.run_sbatch(jobdir) == "12345"
    assert yaml.safe_load((jobdir / "status.yaml").read_text())["slurm_job_id"] == "12345"
    assert provpath.read_bytes() == before


def test_params_without_provenance(tmp_path):
    f, jobdir = _write_zno_job(tmp_path)
    params = yaml.safe_load((jobdir / f"{f.fileout_prefix}_params.yaml").read_text())
    assert not set(params) & (set(PROVENANCE_KEYS) - {"structure_path"})
    FdmnesXasInput.from_yaml(jobdir / f"{f.fileout_prefix}_params.yaml")



# --- structure stored with the job (pymatgen JSON) and exact restore ---


def _struct_section(f):
    return f.get_structure()


def test_unmodified_job_files(tmp_path):
    f = FdmnesXasInput(CIF_ZNO, absorber="Zn", struct_type="cif", outdir=tmp_path)
    jobdir = f.write_input()
    #: original CIF copied (byte for byte), no generated CIF
    assert (jobdir / CIF_ZNO.name).read_bytes() == CIF_ZNO.read_bytes()
    assert not (jobdir / f"{f.fileout_prefix}_struct.cif").exists()
    assert (jobdir / f"{f.fileout_prefix}_struct.json").exists()
    params = yaml.safe_load((jobdir / f"{f.fileout_prefix}_params.yaml").read_text())
    assert params["structure"]["modified"] is False
    assert f"Cif_file\n   {CIF_ZNO.name}" in (jobdir / f"{f.fileout_prefix}.inp").read_text()


def test_crystal_job_no_structure_copy(tmp_path):
    f = FdmnesXasInput(CIF_ZNO, absorber="Zn", struct_type="crystal", outdir=tmp_path)
    jobdir = f.write_input()
    assert not list(jobdir.glob("*.cif"))


def test_modify_copy_and_note():
    xs = get_structure(CIF_ZNO, "Zn")
    a0 = xs.struct.lattice.a
    xs2 = xs.modify("isotropic +2%", lambda s: s.apply_strain(0.02), label_suffix="exp2pc")
    assert xs.struct.lattice.a == a0  #: original untouched
    assert xs.modifications == []
    assert abs(xs2.struct.lattice.a - 1.02 * a0) < 1e-10
    assert xs2.modifications == ["isotropic +2%"]
    assert xs2.label.endswith("_exp2pc") and xs2.name == f"{xs2.label}.cif"
    assert xs2.molecule.cart_coords[1] == pytest.approx(xs2.structure.cart_coords[1])
    assert not xs.is_modified()
    assert xs2.is_modified()


def test_modify_label_suffix_chain():
    from larixite.struct import get_structure_from_pmg

    xs = get_structure(CIF_ZNO, "Zn")
    xs2 = xs.modify("+2%", lambda s: s.apply_strain(0.02), label_suffix="a")
    xs3 = xs2.modify("+1%", lambda s: s.apply_strain(0.01), label_suffix="b")
    xs4 = xs3.modify("no suffix", lambda s: None)
    assert xs3.label == f"{xs.label}_a_b" and xs3.name == f"{xs.label}_a_b.cif"
    assert xs4.label == xs3.label
    assert xs4.modifications == ["+2%", "+1%", "no suffix"]
    #: in-memory structure, label with dots: no spurious extension
    cl = get_structure_from_pmg(xs.cluster, "Zn", "Fe2.646Ti.354O4_cluster")
    cl2 = cl.modify("none", lambda m: None, label_suffix="dist")
    assert cl2.name == cl2.label == "Fe2.646Ti.354O4_cluster_dist"


def test_modify_rebuilds_sites():
    """moving a site without `modify()` leaves stale unique sites"""
    xs = get_structure(CIF_ZNO, "Zn")
    iox = [i for i, s in enumerate(xs.struct) if s.specie.symbol == "O"]
    xs2 = xs.modify("shift O along c", lambda s: s.translate_sites(iox, [0, 0, 0.01]))
    #: unique sites are atoms of the modified structure (not of the original one)
    for _, site, istruct, *_ in xs2.unique_sites:
        assert istruct is not None
        assert site.coords == pytest.approx(xs2.struct[istruct].coords, abs=1e-3)
    osite = next(u[1] for u in xs2.unique_sites if u[1].specie.symbol == "O")
    assert xs.get_idx_in_struct(osite.coords) is None


def test_modify_transformation():
    from pymatgen.transformations.standard_transformations import (
        SupercellTransformation,
    )

    xs = get_structure(CIF_ZNO, "Zn")
    trans = SupercellTransformation.from_scaling_factors(1, 1, 2)
    xs2 = xs.modify(None, trans)
    assert len(xs2.struct) == 2 * len(xs.struct)
    assert xs2.modifications == [
        "SupercellTransformation(scaling_matrix=[[1, 0, 0], [0, 1, 0], [0, 0, 2]])"
    ]
    with pytest.raises(ValueError):
        xs.modify(None, lambda s: None)


def test_restore_modified_crystal(tmp_path):
    xs = get_structure(CIF_ZNO, "Zn")
    xs2 = xs.modify("isotropic +2%", lambda s: s.apply_strain(0.02))
    f = FdmnesXasInput(xs2, absorber="Zn", struct_type="crystal", outdir=tmp_path, fileout_prefix="exp")
    jobdir = f.write_input()
    g = FdmnesXasInput.from_yaml(jobdir / "exp_params.yaml")
    assert g.xs.struct == xs2.struct
    assert g.xs.struct.lattice.matrix.tolist() == xs2.struct.lattice.matrix.tolist()
    assert g.xs.modifications == ["isotropic +2%"]
    assert g.xs.absorber_idx == xs2.absorber_idx
    assert _struct_section(g) == _struct_section(f)
    prov = yaml.safe_load((jobdir / "provenance.yaml").read_text())
    assert prov["modified"] is True
    assert prov["structure_sha256"] == hashlib.sha256(CIF_ZNO.read_bytes()).hexdigest()


def test_restore_without_source(tmp_path):
    """the job directory is self-contained: the source file is not read"""
    src = tmp_path / CIF_ZNO.name
    src.write_bytes(CIF_ZNO.read_bytes())
    f = FdmnesXasInput(src, absorber="Zn", struct_type="crystal", outdir=tmp_path / "jobs")
    jobdir = f.write_input()
    src.unlink()
    g = FdmnesXasInput.from_yaml(jobdir / f"{f.fileout_prefix}_params.yaml")
    assert g.xs.struct == f.xs.struct
    assert _struct_section(g) == _struct_section(f)


def test_modified_cif_job(tmp_path):
    xs = get_structure(CIF_ZNO, "Zn").modify("isotropic +2%", lambda s: s.apply_strain(0.02))
    f = FdmnesXasInput(xs, absorber="Zn", struct_type="cif", outdir=tmp_path, fileout_prefix="exp")
    jobdir = f.write_input()
    assert not (jobdir / CIF_ZNO.name).exists()
    cifgen = jobdir / "exp_struct.cif"
    assert cifgen.exists()
    assert "Cif_file\n   exp_struct.cif" in (jobdir / "exp.inp").read_text()
    #: the generated CIF is the modified structure (with its symmetry)
    xs_cif = get_structure(cifgen, "Zn")
    assert xs_cif.space_group == xs.space_group
    assert abs(xs_cif.struct.lattice.a - xs.struct.lattice.a) < 1e-6
    g = FdmnesXasInput.from_yaml(jobdir / "exp_params.yaml")
    assert g.get_structure() == f.get_structure()


def test_distorted_cluster(tmp_path):
    from larixite.struct import get_structure_from_pmg

    xs = get_structure(CIF_ZNO, "Zn")
    cl = get_structure_from_pmg(xs.cluster, "Zn", "ZnO4_cluster", source=xs.filepath)
    assert cl.absorber_idx == 0
    assert cl.is_modified()  #: a cluster is not its source CIF

    def stretch(mol):
        u = mol[1].coords / np.linalg.norm(mol[1].coords)
        mol.translate_sites([1], 0.1 * u)

    d0 = cl.struct.get_distance(0, 1)
    jt = cl.modify("Zn-O(1) +0.10 A", stretch)
    assert jt.struct.get_distance(0, 1) == pytest.approx(d0 + 0.1)
    f = FdmnesXasInput(jt, absorber="Zn", struct_type="molecule", radius=4, outdir=tmp_path, fileout_prefix="jt")
    jobdir = f.write_input()
    assert not list(jobdir.glob("*.xyz")) and not list(jobdir.glob("*.cif"))
    g = FdmnesXasInput.from_yaml(jobdir / "jt_params.yaml")
    assert g.xs.struct == jt.struct
    assert g.xs.modifications == ["Zn-O(1) +0.10 A"]
    assert g.get_structure() == f.get_structure()


def test_unrecorded_modification(tmp_path):
    xs = get_structure(CIF_ZNO, "Zn")
    xs.structure.apply_strain(0.02)  #: in place, no note
    xs.build_sites()
    f = FdmnesXasInput(xs, absorber="Zn", struct_type="crystal", outdir=tmp_path, fileout_prefix="un")
    jobdir = f.write_input()
    params = yaml.safe_load((jobdir / "un_params.yaml").read_text())
    assert params["structure"]["modified"] is True
    assert params["structure"]["modifications"] == ["unrecorded modification"]


def test_from_yaml_legacy_no_structure_record(tmp_path):
    f, jobdir = _write_zno_job(tmp_path)
    yamlpath = jobdir / f"{f.fileout_prefix}_params.yaml"
    params = yaml.safe_load(yamlpath.read_text())
    del params["structure"]
    params["structpath"] = str(CIF_ZNO)
    yamlpath.write_text(yaml.dump(params))
    g = FdmnesXasInput.from_yaml(yamlpath)
    assert g.xs.struct == f.xs.struct



# --- absorber atom identified by a site tag ---

CIF_FE3O4 = Path(__file__).parent / "structs" / "Fe3O4_cub_fracOcc_Levy2012_ICSD-183969.cif"


def _supercell_zn(nx=3, ny=3, nz=2):
    from pymatgen.transformations.standard_transformations import (
        SupercellTransformation,
    )

    xs = get_structure(CIF_ZNO, "Zn")
    return xs.modify(None, SupercellTransformation.from_scaling_factors(nx, ny, nz))


def test_absorber_tag_follows_sorting():
    xs = get_structure(CIF_FE3O4, "Fe")
    xs.absorber_idx = 1  #: second inequivalent Fe site (8a, tetrahedral, site 16)
    site = xs.absorber_site
    xs2 = xs.modify("sort", lambda s: s.get_sorted_structure(key=lambda x: -x.species.average_electroneg))
    assert xs2.absorber_idx != xs.absorber_idx  #: the index changed...
    assert xs2.absorber_site.frac_coords == pytest.approx(site.frac_coords)  #: ...the atom did not
    group = xs.unique_sites[xs.absorber_unique_idx]
    group2 = xs2.unique_sites[xs2.absorber_unique_idx]
    assert (group2[1].species_string, group2[4]) == (group[1].species_string, group[4])


def test_absorber_supercell_lowest_index():
    xs = _supercell_zn()
    assert len(xs.struct) == 72
    zn = [i for i, s in enumerate(xs.struct) if s.specie.symbol == "Zn"]
    assert xs.absorber_idx == zn[0]
    assert len(xs._tagged_indexes()) == 1


def test_doped_supercell_mn_absorber(tmp_path):
    """ZnO 3x3x2 supercell, one Zn -> Mn, Mn absorber"""
    sc = _supercell_zn()
    izn = [i for i, s in enumerate(sc.struct) if s.specie.symbol == "Zn"][5]  #: not the absorber
    assert izn != sc.absorber_idx
    mn = sc.modify(f"Zn{izn} -> Mn", lambda s: s.replace(izn, "Mn"), absorber="Mn")
    assert mn.absorber.symbol == "Mn"
    assert mn.absorber_idx == izn
    assert mn.cluster[0].specie.symbol == "Mn"
    assert mn.is_modified()
    #: replacing the absorber atom itself (the tag is dropped by `replace`)
    i0 = sc.absorber_idx
    mn0 = sc.modify("Zn -> Mn", lambda s: s.replace(i0, "Mn"), absorber="Mn")
    assert mn0.absorber_idx == i0
    #: the input refuses a structure with another absorber
    with pytest.raises(ValueError, match="differs"):
        FdmnesXasInput(mn, absorber="Zn", struct_type="crystal", outdir=tmp_path)
    f = FdmnesXasInput(mn, absorber="Mn", struct_type="molecule", radius=4, outdir=tmp_path, fileout_prefix="mn")
    jobdir = f.write_input()
    g = FdmnesXasInput.from_yaml(jobdir / "mn_params.yaml")
    assert g.xs.absorber.symbol == "Mn"
    assert g.xs.absorber_idx == izn
    assert g.get_structure() == f.get_structure()


def test_absorber_removed_is_an_error():
    sc = _supercell_zn()
    i0 = sc.absorber_idx
    with pytest.raises(ValueError, match="absorber_idx"):
        sc.modify("remove the absorber", lambda s: s.remove_sites([i0]))
    #: unless the new absorber is given
    xs = sc.modify("remove the absorber", lambda s: s.remove_sites([i0]), absorber_idx=0)
    assert xs.struct[xs.absorber_idx].specie.symbol == "Zn"


def test_absorber_site_only_crystal():
    lines = {}
    for abs_idx in (0, 1):  #: Fe 16d (octahedral, mixed valence) and 8a (tetrahedral)
        xs = get_structure(CIF_FE3O4, "Fe")
        xs.absorber_idx = abs_idx
        f = FdmnesXasInput(xs, absorber="Fe", struct_type="crystal", absorber_site_only=True)
        text = f.get_structure().splitlines()
        assert text[0] == "Absorber" and "Z_absorber" not in text
        iatom = int(text[1])
        atoms = text[text.index("Crystal") + 2 :]
        assert atoms[iatom - 1].split()[0] == "26"  #: Fe
        absite = xs.unique_sites[xs.absorber_unique_idx][1]
        assert float(atoms[iatom - 1].split()[1]) == pytest.approx(absite.a, abs=1e-8)
        lines[abs_idx] = iatom
    assert lines[0] != lines[1]
    f = FdmnesXasInput(CIF_FE3O4, absorber="Fe", struct_type="crystal")
    assert f.get_structure().splitlines()[0] == "Z_absorber"
    f = FdmnesXasInput(CIF_FE3O4, absorber="Fe", struct_type="cif", absorber_site_only=True)
    with pytest.raises(NotImplementedError):
        f.get_structure()


def test_absorber_site_only_restored(tmp_path):
    xs = get_structure(CIF_FE3O4, "Fe")
    xs.absorber_idx = 1
    f = FdmnesXasInput(xs, absorber="Fe", struct_type="crystal", absorber_site_only=True, outdir=tmp_path, fileout_prefix="oct")
    jobdir = f.write_input()
    g = FdmnesXasInput.from_yaml(jobdir / "oct_params.yaml")
    assert g.absorber_site_only is True
    assert g.xs.absorber_idx == xs.absorber_idx == 16
    assert g.get_structure() == f.get_structure()


def test_restore_json_without_tag(tmp_path):
    """JSON written before the absorber tag: the recorded index is used"""
    xs = get_structure(CIF_FE3O4, "Fe")
    xs.absorber_idx = 1
    f = FdmnesXasInput(xs, absorber="Fe", struct_type="crystal", outdir=tmp_path, fileout_prefix="old")
    jobdir = f.write_input()
    jsonpath = jobdir / "old_struct.json"
    from pymatgen.core import Structure

    s = Structure.from_str(jsonpath.read_text(), fmt="json")
    s.remove_site_property("larixite_absorber")
    jsonpath.write_text(s.to(fmt="json"))
    g = FdmnesXasInput.from_yaml(jobdir / "old_params.yaml")
    assert g.xs.absorber_idx == 16


@pytest.mark.parametrize(
    "x,expected",
    [
        (1.0, 0.0),
        (1.0 - 5e-8, 0.0),  #: within eps of 1 -> ~0 (FDMNES: -5e-8, written as 0)
        (0.0, 0.0),
        (-0.0, 0.0),
        (-1e-17, 0.0),
        (-0.25, 0.75),
        (0.5, 0.5),
        (1.25, 0.25),
        (0.9999998, 0.9999998),  #: farther than eps from 1: unchanged
    ],
)
def test_wrap_frac_coord(x, expected):
    from larixite.fdmnes.input import wrap_frac_coord

    assert wrap_frac_coord(x) == pytest.approx(expected, abs=1e-12)
    assert str(wrap_frac_coord(x)) != "-0.0"


def test_crystal_coords_wrapped():
    """Mn in a ZnO supercell: pymatgen gives c = 1.0 for the Mn site, written as 0.0"""
    from pymatgen.transformations.standard_transformations import (
        SupercellTransformation,
    )

    cif = Path(__file__).parent / "structs" / "ZnO_wurtzite_Weber1923_COD-1011259.cif"
    xs = get_structure(cif, "Zn")
    sc = xs.modify(None, SupercellTransformation.from_scaling_factors(3, 3, 2))
    i0 = sc.absorber_idx
    mn = sc.modify("Zn -> Mn", lambda s: s.replace(i0, "Mn"), absorber="Mn")
    #: the case is really there: a raw coordinate equal to 1.0
    assert max(x for _, s, *_ in mn.unique_sites for x in (s.a, s.b, s.c)) == 1.0
    f = FdmnesXasInput(mn, absorber="Mn", struct_type="crystal")
    lines = f.get_structure().splitlines()
    atoms = lines[lines.index("Crystal") + 2 :]
    for line in atoms:
        for x in map(float, line.split()[1:4]):
            assert 0.0 <= x < 1.0
    assert "1.0000000000" not in f.get_structure()

if __name__ == "__main__":
    test_fdmnes()
    test_green_scf_sync()
