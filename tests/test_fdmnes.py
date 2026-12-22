import hashlib
import subprocess
from pathlib import Path
from unittest import mock

import numpy as np
import pytest
import yaml

from larixite import get_amcsd, __version__ as larixite_version
from larixite.utils import get_logger
from larixite.struct import get_structure
from larixite.fdmnes import FdmnesXasInput

logger = get_logger("larixite.test")


def test_fdmnes():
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
            assert len(text) > 700  # TODO: find a better test
            #: test the inputs writes correctly to disk into a temporary directory
            outdir = f.write_input()
            assert outdir.exists()


def test_green_scf_sync():
    db = get_amcsd()
    cif = db.get_cif(4438)
    outfile = cif.write_cif(verbose=True)
    sg = get_structure(outfile, "Fe")

    f = FdmnesXasInput(sg, absorber="Fe", green=False, scf=True, optimize=False)
    assert f.green is False
    assert f.scf is True
    assert f.params["Green"] is False
    assert f.params["SCF"] is True

    f.green = True
    f.scf = False
    assert f.params["Green"] is True
    assert f.params["SCF"] is False


CIF_ZNO = Path(__file__).parent / "structs" / "ZnO_mp-2133.cif"


def _input_body(fdm):
    """FDMNES input text without the header lines (timestamp and versions)"""
    return fdm.get_input().split("\n")[3:]


def test_from_yaml_roundtrip_defaults(tmp_path):
    f = FdmnesXasInput(CIF_ZNO, absorber="Zn", outdir=tmp_path)
    yamlpath = f.dump_params(tmp_path / "job_params.yaml")
    params = yaml.safe_load(yamlpath.read_text())
    for key in ("vmax", "ecut", "gamma_hole", "gaussian", "estart"):
        assert params[key] is None, key
    g = FdmnesXasInput.from_yaml(yamlpath)
    assert g.params["Vmax"] is False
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
    assert g.params["Vmax"] is False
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


def test_provenance_written(tmp_path):
    _, jobdir = _write_zno_job(tmp_path)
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
    assert prov["structure_path"] == str(CIF_ZNO.resolve())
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
    yamlpath.write_text(yaml.dump(params))
    g = FdmnesXasInput.from_yaml(yamlpath)
    assert g.xs.struct == f.xs.struct


if __name__ == "__main__":
    test_fdmnes()
    test_green_scf_sync()
