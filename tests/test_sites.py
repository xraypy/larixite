"""Tests for absorber site selection (issue #19): exact element matching and 1-based site indexes."""

import pytest
from pymatgen.core import Element, Site

from larixite import cif2feffinp, cif_cluster
from larixite.cif_cluster import CIF_Cluster
from larixite.struct import get_structure_from_text
from larixite.struct.xas import XasStructure, site_has_element

#: synthetic structure with 'Co' and 'C': a substring match of 'C' would also select Co sites
#: sites: Co (pure), Co:0.7/C:0.3 (mixed), C (pure)
CIF_COC = """data_CoC_test
_symmetry_space_group_name_H-M   'P 1'
_symmetry_Int_Tables_number      1
_cell_length_a   4.0
_cell_length_b   4.0
_cell_length_c   4.0
_cell_angle_alpha   90
_cell_angle_beta    90
_cell_angle_gamma   90
loop_
_symmetry_equiv_pos_as_xyz
  'x, y, z'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Co1 Co 0.0 0.0 0.0 1.0
C1  C  0.5 0.5 0.5 1.0
Co2 Co 0.5 0.5 0.0 0.7
C2  C  0.5 0.5 0.0 0.3
"""


@pytest.fixture(scope="module")
def cluster_c() -> CIF_Cluster:
    return cif_cluster(ciftext=CIF_COC, absorber="C")


@pytest.fixture(scope="module")
def struct_c() -> XasStructure:
    return get_structure_from_text(CIF_COC, "C")


def _species(site: Site) -> set[str]:
    return {sp.symbol for sp in site.species}


# ── cif_cluster ────────────────────────────────────────────────


class TestCifCluster:
    def test_atom_sites_one_based(self, cluster_c: CIF_Cluster) -> None:
        nunique = len(cluster_c.unique_sites)
        for idxs in cluster_c.atom_sites.values():
            assert all(1 <= i <= nunique for i in idxs)

    def test_absorber_sites_match_atom_sites(self, cluster_c: CIF_Cluster) -> None:
        """absorber_sites uses the same 1-based indexes as atom_sites / absorber_site"""
        assert cluster_c.absorber_sites == cluster_c.atom_sites["C"]
        assert len(cluster_c.absorber_sites) == 2

    def test_absorber_sites_exact_match(self, cluster_c: CIF_Cluster) -> None:
        """'C' must not match the pure 'Co' site"""
        for i in cluster_c.absorber_sites:
            assert "C" in _species(cluster_c.unique_sites[i - 1][0])
        pure_co = [
            i + 1
            for i, dat in enumerate(cluster_c.unique_sites)
            if _species(dat[0]) == {"Co"}
        ]
        assert len(pure_co) == 1 and pure_co[0] not in cluster_c.absorber_sites

    def test_atom_site_labels(self, cluster_c: CIF_Cluster) -> None:
        assert len(cluster_c.atom_site_labels["C"]) == len(cluster_c.atom_sites["C"])

    @pytest.mark.parametrize("which", [0, 1])
    def test_cif2feffinp_absorber_site(
        self, cluster_c: CIF_Cluster, which: int
    ) -> None:
        """the indexes documented in cif2feffinp Note 3 are valid `absorber_site` values"""
        site = cluster_c.atom_sites["C"][which]
        text = cif2feffinp(CIF_COC, absorber="C", absorber_site=site, cluster_size=5)
        assert "<- absorber" in text

    def test_cif2feffinp_invalid_site(self, cluster_c: CIF_Cluster) -> None:
        pure_co = cluster_c.atom_sites["Co"][0]
        assert pure_co not in cluster_c.atom_sites["C"]
        with pytest.raises(ValueError):
            cif2feffinp(CIF_COC, absorber="C", absorber_site=pure_co, cluster_size=5)


# ── larixite.struct ────────────────────────────────────────────


class TestXasStructure:
    def test_site_has_element(self, struct_c: XasStructure) -> None:
        sites = {frozenset(_species(t[1])): t[1] for t in struct_c.unique_sites}
        co = sites[frozenset({"Co"})]
        mixed = sites[frozenset({"Co", "C"})]
        assert not site_has_element(co, "C")
        assert site_has_element(co, "Co")
        assert site_has_element(mixed, "C") and site_has_element(mixed, "Co")

    def test_absorber_sites_exact_match(self, struct_c: XasStructure) -> None:
        assert len(struct_c.absorber_sites) == 2
        assert all("C" in _species(t[1]) for t in struct_c.absorber_sites)

    def test_absorber_indexes_exact_match(self, struct_c: XasStructure) -> None:
        idxs = struct_c.get_absorber_indexes()
        assert len(idxs) == 2
        assert all("C" in _species(struct_c.get_site(i)) for i in idxs)

    def test_absorber_idx_rejects_co_site(self, struct_c: XasStructure) -> None:
        co_idx = next(
            i for i, s in enumerate(struct_c.struct.sites) if _species(s) == {"Co"}
        )
        with pytest.raises(IndexError):
            struct_c.absorber_idx = co_idx

    def test_occupancy_exact_match(self, struct_c: XasStructure) -> None:
        mixed = next(t[1] for t in struct_c.unique_sites if len(_species(t[1])) == 2)
        assert struct_c.get_occupancy(mixed) == pytest.approx(0.3)
        assert struct_c.get_occupancy(mixed, Element("Co")) == pytest.approx(0.7)
