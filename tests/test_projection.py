"""
Unit and property-based tests for core/projection.py (TP-08 through TP-12, TP-PB-2, TP-PB-3).
"""
from __future__ import annotations

from fractions import Fraction
import numpy as np
import pytest
from hypothesis import given, settings
import hypothesis.strategies as st

from lattice_generator.core.lattice import get_basis, generate_supercell
from lattice_generator.core.plane import unit_normal, validate_and_reduce
from lattice_generator.core.projection import (
    crystal_axis_projections,
    format_miller_direction,
    orthonormal_axis_directions,
    orthonormal_basis,
    project_2d,
    signed_distance_exact,
)


@st.composite
def hkl_strategy(draw):
    h = draw(st.integers(min_value=-5, max_value=5))
    k = draw(st.integers(min_value=-5, max_value=5))
    l = draw(st.integers(min_value=-5, max_value=5))
    if h == 0 and k == 0 and l == 0:
        h = 1
    return (h, k, l)


def test_tp08_orthonormal_basis_111():
    """TP-08 orthonormal_basis(1,1,1): |e1|=|e2|=1, e1·e2=0, e1·n=0, e2·n=0 to 1e-12."""
    e1, e2, n = orthonormal_basis(1, 1, 1)
    assert abs(np.linalg.norm(e1) - 1.0) < 1e-12
    assert abs(np.linalg.norm(e2) - 1.0) < 1e-12
    assert abs(np.dot(e1, e2)) < 1e-12
    assert abs(np.dot(e1, n)) < 1e-12
    assert abs(np.dot(e2, n)) < 1e-12


def test_tp09_right_handedness():
    """TP-09 e1 x e2 = n_hat for (1,1,1), (1,0,0), (1,1,0)."""
    for h, k, l in [(1, 1, 1), (1, 0, 0), (1, 1, 0)]:
        e1, e2, n = orthonormal_basis(h, k, l)
        cross = np.cross(e1, e2)
        assert np.allclose(cross, n, atol=1e-12)


@settings(max_examples=100)
@given(hkl=hkl_strategy())
def test_tp10_tp_pb2_orthonormal_property(hkl):
    """TP-10 / TP-PB-2 For 100 random (h,k,l): all orthonormality conditions hold to 1e-12."""
    h, k, l = hkl
    e1, e2, n = orthonormal_basis(h, k, l)
    assert abs(np.linalg.norm(e1) - 1.0) < 1e-12
    assert abs(np.linalg.norm(e2) - 1.0) < 1e-12
    assert abs(np.linalg.norm(n) - 1.0) < 1e-12
    assert abs(np.dot(e1, e2)) < 1e-12
    assert abs(np.dot(e1, n)) < 1e-12
    assert abs(np.dot(e2, n)) < 1e-12
    assert np.allclose(np.cross(e1, e2), n, atol=1e-12)


def test_tp11_tp_pb3_reconstruction():
    """TP-11 / TP-PB-3 3D reconstruction proj_x*e1 + proj_y*e2 + d*n_hat matches original to 1e-12."""
    for structure in ["fcc", "bcc"]:
        positions = generate_supercell(structure, 2)
        for h, k, l in [(1, 1, 1), (1, 1, 0), (1, 0, 0), (2, 1, 0)]:
            e1, e2, n = orthonormal_basis(h, k, l)
            proj = project_2d(positions, e1, e2)
            d = np.dot(positions, n)

            # Reconstruct 3D position
            recon = (
                proj[:, 0:1] * e1.reshape(1, 3)
                + proj[:, 1:2] * e2.reshape(1, 3)
                + d[:, np.newaxis] * n.reshape(1, 3)
            )
            assert np.allclose(recon, positions, atol=1e-12)

            # Invariant 2: n_hat . r_perp_3D = 0 to 1e-12
            r_perp_3d = proj[:, 0:1] * e1.reshape(1, 3) + proj[:, 1:2] * e2.reshape(1, 3)
            dot_residuals = np.dot(r_perp_3d, n)
            assert np.all(np.abs(dot_residuals) < 1e-12)


def test_tp12_signed_distance_exact_integer():
    """TP-12 signed_distance_exact: 2*(hx+ky+lz) is an exact integer for all basis atoms."""
    for structure in ["fcc", "bcc"]:
        basis = get_basis(structure)
        for h, k, l in [(1, 1, 1), (1, 1, 0), (1, 0, 0), (3, 2, 1), (-1, 2, 4)]:
            for atom in basis:
                d_prime = signed_distance_exact(atom, h, k, l)
                key_frac = Fraction(2, 1) * d_prime
                assert key_frac.denominator == 1
                assert isinstance(int(key_frac), int)


def test_orthonormal_axis_directions_canonical_planes():
    """Verify exact orthogonal integer [uvw] directions for u (+e1) and v (+e2 = n x u) on canonical planes."""
    # (1, 1, 1): t=(1,0,0) -> u=[2,-1,-1], v=n x u = [0,1,-1]
    u_111, v_111 = orthonormal_axis_directions(1, 1, 1)
    assert u_111 == (2, -1, -1)
    assert v_111 == (0, 1, -1)

    # (1, 0, 0): t=(0,1,0) -> u=[0,1,0], v=[0,0,1]
    assert orthonormal_axis_directions(1, 0, 0) == ((0, 1, 0), (0, 0, 1))

    # (0, 0, 1): t=(1,0,0) -> u=[1,0,0], v=[0,1,0]
    assert orthonormal_axis_directions(0, 0, 1) == ((1, 0, 0), (0, 1, 0))

    # (1, 1, 0): t=(0,0,1) -> u=[0,0,1], v=[1,-1,0]
    assert orthonormal_axis_directions(1, 1, 0) == ((0, 0, 1), (1, -1, 0))

    # (0, 1, 3): t=(1,0,0) -> u=[1,0,0], v=[0,3,-1]
    assert orthonormal_axis_directions(0, 1, 3) == ((1, 0, 0), (0, 3, -1))


def test_crystal_axis_projections_labels_match_basis():
    """Verify u_direction and v_direction formatting and exact alignment with e1, e2."""
    res_111 = crystal_axis_projections(1, 1, 1)
    assert res_111["u_direction"] == r"[2$\bar{1}$$\bar{1}$]"
    assert res_111["v_direction"] == r"[01$\bar{1}$]"

    res_110 = crystal_axis_projections(1, 1, 0)
    assert res_110["u_direction"] == "[001]"
    assert res_110["v_direction"] == r"[1$\bar{1}$0]"

    res_013 = crystal_axis_projections(0, 1, 3)
    assert res_013["u_direction"] == "[100]"
    assert res_013["v_direction"] == r"[03$\bar{1}$]"

    # Multi-digit Miller direction formatting stays unambiguous with spaces
    assert format_miller_direction((13, -2, -3)) == r"[13 $\bar{2}$ $\bar{3}$]"


@settings(max_examples=100)
@given(hkl=hkl_strategy())
def test_orthonormal_axis_directions_property(hkl):
    """For 100 random (h,k,l): integer u_vec and v_vec = n x u_vec match +e1 and +e2 to 1e-12."""
    import math

    h, k, l = hkl
    h_red, k_red, l_red = validate_and_reduce(h, k, l)
    e1, e2, n_hat = orthonormal_basis(h_red, k_red, l_red)
    proj = crystal_axis_projections(h_red, k_red, l_red)
    u_int = proj["u_indices"]
    v_int = proj["v_indices"]

    # Exact integer orthogonality in plane
    assert h_red * u_int[0] + k_red * u_int[1] + l_red * u_int[2] == 0
    assert h_red * v_int[0] + k_red * v_int[1] + l_red * v_int[2] == 0
    assert u_int[0] * v_int[0] + u_int[1] * v_int[1] + u_int[2] * v_int[2] == 0

    # Minimal GCD = 1
    assert math.gcd(math.gcd(abs(u_int[0]), abs(u_int[1])), abs(u_int[2])) == 1
    assert math.gcd(math.gcd(abs(v_int[0]), abs(v_int[1])), abs(v_int[2])) == 1

    # Exact match to +e1 and +e2 screen axes (positive alignment, not flipped)
    u_unit = np.array(u_int, dtype=np.float64)
    u_unit /= np.linalg.norm(u_unit)
    v_unit = np.array(v_int, dtype=np.float64)
    v_unit /= np.linalg.norm(v_unit)
    assert np.allclose(u_unit, e1, atol=1e-12)
    assert np.allclose(v_unit, e2, atol=1e-12)
    assert np.allclose(np.cross(u_unit, v_unit), n_hat, atol=1e-12)
