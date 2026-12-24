"""Clusters (struct_type "molecule") of crystals with partially occupied sites"""

import hashlib
import logging
from collections import Counter
from pathlib import Path
from random import Random

import numpy as np
import pytest
import yaml
from pymatgen.core import Lattice, Molecule, Structure

from larixite.fdmnes import FdmnesXasInput
from larixite.struct import get_structure, get_structure_from_pmg
from larixite.struct.xas import XasStructure, draw_species, site_fractions

from fdmnes_reference import FE3O4, JAROSITE, MAGNETITE, STRUCTS, ZNO


def counts(mol: Molecule) -> Counter[str]:
    """Number of atoms of each element, without the absorber"""
    return Counter(site.species_string for site in mol[1:])


def same(mol1: Molecule, mol2: Molecule) -> bool:
    """Same atoms in the same order"""
    return [s.species_string for s in mol1] == [s.species_string for s in mol2] and np.allclose(
        mol1.cart_coords, mol2.cart_coords
    )


def body(f: FdmnesXasInput) -> list[str]:
    """Input without the header (time and versions)"""
    return f.get_input().split("\n")[3:]


def job(tmp_path: Path, **options: object) -> FdmnesXasInput:
    settings = {"struct_type": "molecule", "radius": 4, "outdir": tmp_path} | options
    return FdmnesXasInput(STRUCTS / MAGNETITE, "Fe", **settings)


@pytest.fixture
def magnetite() -> XasStructure:
    return get_structure(STRUCTS / MAGNETITE, "Fe")


@pytest.fixture
def jarosite() -> XasStructure:
    return get_structure(STRUCTS / JAROSITE, "Fe")


@pytest.mark.parametrize("seed", range(20))
def test_draw_integer_numbers(seed: int) -> None:
    drawn = draw_species({"Fe": 0.5, "Ti": 0.3, None: 0.2}, 10, Random(seed))
    assert Counter(drawn) == {"Fe": 5, "Ti": 3, None: 2}


def test_draw_average() -> None:
    """3.72 atoms: 3 or 4, exact on average"""
    rng = Random(1)
    numbers = [draw_species({"Fe": 0.93, None: 0.07}, 4, rng).count("Fe") for _ in range(20000)]
    assert set(numbers) == {3, 4}
    assert np.mean(numbers) == pytest.approx(3.72, abs=0.02)


def test_draw_positions_are_random() -> None:
    rng = Random(1)
    first = [draw_species({"Fe": 0.5, "Ti": 0.5}, 4, rng)[0] for _ in range(4000)]
    assert first.count("Fe") / 4000 == pytest.approx(0.5, abs=0.04)


def test_site_fractions() -> None:
    lattice = Lattice.cubic(4)

    def fractions(species: dict[str, float]) -> dict[str | None, float]:
        return site_fractions(Structure(lattice, [species], [[0, 0, 0]])[0])

    assert fractions({"Fe2+": 0.5, "Fe3+": 0.5}) == {"Fe": 1}
    assert fractions({"Fe": 0.93}) == pytest.approx({"Fe": 0.93, None: 0.07})
    assert fractions({"Fe": 0.333, "Ti": 0.333, "Mn": 0.333}) == pytest.approx(dict.fromkeys(("Fe", "Ti", "Mn"), 1 / 3))


@pytest.mark.parametrize(
    "filename, absorber, expected", [(ZNO, "Zn", False), (FE3O4, "Fe", False), (MAGNETITE, "Fe", True), (JAROSITE, "Fe", True)]
)
def test_has_partial_occupancy(filename: str, absorber: str, expected: bool) -> None:
    assert get_structure(STRUCTS / filename, absorber).has_partial_occupancy is expected


def test_cluster_composition(magnetite: XasStructure) -> None:
    """The number of Ti atoms is one of the two closest to the average"""
    full = magnetite.build_cluster(radius=6)
    nsites = sum("Ti" in str(site.label) for site in full[1:])
    average = 0.177 * nsites
    found = {counts(magnetite.build_cluster(radius=6, seed=seed))["Ti"] for seed in range(40)}
    assert found == {int(average), int(average) + 1}


def test_cluster_vacancies(jarosite: XasStructure) -> None:
    clusters = [jarosite.build_cluster(radius=6, seed=seed) for seed in range(200)]
    numbers = [counts(mol)["Fe"] for mol in clusters]
    assert set(numbers) == {3, 4}
    assert np.mean(numbers) == pytest.approx(4 * 0.93, abs=0.1)
    assert all(mol[0].species_string == "Fe" for mol in clusters)
    assert {counts(mol)["O"] for mol in clusters} == {40}


def test_cluster_seed(magnetite: XasStructure) -> None:
    assert same(magnetite.build_cluster(), magnetite.build_cluster())
    assert same(magnetite.build_cluster(seed=3), magnetite.build_cluster(seed=3))
    assert not same(magnetite.build_cluster(seed=3), magnetite.build_cluster(seed=4))
    magnetite.seed = 3
    assert same(magnetite.cluster, magnetite.build_cluster(seed=3))


def test_split_sites_warning(caplog: pytest.LogCaptureFixture) -> None:
    struct = Structure(Lattice.cubic(6), ["Fe", {"O": 0.5}, {"O": 0.5}], [[0, 0, 0], [0.3, 0, 0], [0.35, 0, 0]])
    xs = get_structure_from_pmg(struct, "Fe", "split")
    with caplog.at_level(logging.WARNING, logger="larixite.struct"):
        for seed in range(10):
            xs.build_cluster(radius=4, seed=seed)
    assert "split sites" in caplog.text


def test_input_seed(tmp_path: Path) -> None:
    f = job(tmp_path)
    assert f.seed == 0
    first = body(f)
    assert body(f) == first
    f.seed = 1
    assert body(f) != first
    f.seed = 0
    assert body(f) == first
    with pytest.raises(ValueError, match="seed"):
        f.seed = -1


def test_shared_structure(magnetite: XasStructure) -> None:
    """Two inputs with the same structure keep their own seed"""
    f = FdmnesXasInput(magnetite, "Fe", struct_type="molecule", radius=4, seed=1)
    first = body(f)
    FdmnesXasInput(magnetite, "Fe", struct_type="molecule", radius=4, seed=2)
    assert body(f) == first


def test_job_restored(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    f = job(tmp_path, seed=5)
    jobdir = f.write_input()
    clusterpath = jobdir / "job_cluster.json"
    params = yaml.safe_load((jobdir / "job_params.yaml").read_text())
    assert params["seed"] == 5
    assert params["structure"]["cluster_json"] == clusterpath.name
    prov = yaml.safe_load((jobdir / "provenance.yaml").read_text())
    assert prov["cluster_json_sha256"] == hashlib.sha256(clusterpath.read_bytes()).hexdigest()
    with caplog.at_level(logging.WARNING, logger="larixite.fdmnes"):
        g = FdmnesXasInput.from_yaml(jobdir / "job_params.yaml")
    assert "differs" not in caplog.text
    assert g.seed == 5
    assert body(g) == body(f)


def test_stored_cluster_is_used(tmp_path: Path) -> None:
    """The cluster is the stored one, not built again, until something is changed"""
    f = job(tmp_path)
    jobdir = f.write_input()
    other = job(tmp_path, seed=9)
    #: as if the seed gave another cluster (e.g. another version of pymatgen)
    (jobdir / "job_cluster.json").write_text(other.xs.cluster.to(fmt="json"))
    (jobdir / "job.inp").write_text(other.get_input())
    yamlpath = jobdir / "job_params.yaml"
    g = FdmnesXasInput.from_yaml(yamlpath)
    assert body(g) == body(other) != body(f)
    #: written and restored again
    again = g.write_input(outdir=tmp_path / "again")
    assert body(FdmnesXasInput.from_yaml(again / "job_params.yaml")) == body(other)
    #: built again if the radius or the seed change, stored one if they are set back
    g.seed = 1
    assert body(g) == body(job(tmp_path, seed=1))
    g.seed = 0
    assert body(g) == body(other)
    g.radius = 5
    assert body(g) == body(job(tmp_path, radius=5))
    g.radius = 4
    g.xs.modify("strain", lambda s: s.apply_strain(0.01), inplace=True)
    assert body(g) != body(other)


def test_cluster_file_missing(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    f = job(tmp_path)
    jobdir = f.write_input()
    (jobdir / "job_cluster.json").unlink()
    with caplog.at_level(logging.WARNING, logger="larixite.fdmnes"):
        g = FdmnesXasInput.from_yaml(jobdir / "job_params.yaml")
    assert "not found" in caplog.text
    assert body(g) == body(f)


@pytest.mark.parametrize("filename, struct_type", [(ZNO, "molecule"), (FE3O4, "molecule"), (MAGNETITE, "crystal")])
def test_no_cluster_file(tmp_path: Path, filename: str, struct_type: str) -> None:
    """Written only if the cluster is random"""
    absorber = "Zn" if filename == ZNO else "Fe"
    f = FdmnesXasInput(STRUCTS / filename, absorber, struct_type=struct_type, radius=4, outdir=tmp_path)
    jobdir = f.write_input()
    assert not (jobdir / "job_cluster.json").exists()
    assert "cluster_json" not in yaml.safe_load((jobdir / "provenance.yaml").read_text())
