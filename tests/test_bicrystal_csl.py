"""
Tests for bicrystal CSL geometry, boundary classification, and coincident site density.

Validates core/bicrystal.py::build_bicrystal across canonical CSL presets:
Sigma 5 twist, Sigma 3 twist, Sigma 5 tilt, and CSL coincident site fraction.
"""
from __future__ import annotations

import math
import numpy as np
import pytest

from lattice_generator.core.bicrystal import (
    build_bicrystal,
    get_csl_preset,
    rodrigues_rotation,
    compute_sigma,
)
from lattice_generator.core.projection import project_2d


def test_sigma5_001_twist():
    """Sigma 5 (36.87 deg about [001]) on (001): returns sigma=5, boundary='twist'."""
    R = get_csl_preset("sigma5_001")
    res = build_bicrystal("fcc", 0, 0, 1, R, N=4)

    assert res["sigma"] == 5
    assert res["boundary_type"] == "twist"
    assert math.isclose(res["theta_deg"], 36.869897, abs_tol=1e-3)
    assert "coincident_mask" in res
    assert "csl_v1_3d" in res
    assert "csl_v2_3d" in res
    assert res["csl_v1_3d"].shape == (3,)
    assert res["csl_v2_3d"].shape == (3,)


def test_sigma3_111_twist():
    """Sigma 3 (60.00 deg about [111]) on (111): returns sigma=3, boundary='twist'."""
    R = get_csl_preset("sigma3_111")
    res = build_bicrystal("fcc", 1, 1, 1, R, N=4)

    assert res["sigma"] == 3
    assert res["boundary_type"] == "twist"
    assert math.isclose(res["theta_deg"], 60.0, abs_tol=1e-3)
    assert res["n_coincident"] > 0


def test_sigma5_100_tilt():
    """Sigma 5 (36.87 deg about [100]) on (001): returns sigma=5, boundary='tilt'."""
    R = get_csl_preset("sigma5_100")
    res = build_bicrystal("fcc", 0, 0, 1, R, N=4)

    assert res["sigma"] == 5
    assert res["boundary_type"] == "tilt"
    assert math.isclose(res["theta_deg"], 36.869897, abs_tol=1e-3)


def test_coincident_fraction_approx_one_over_sigma():
    """Coincident fraction approximately 1/sigma for large N."""
    R = get_csl_preset("sigma5_001")
    res = build_bicrystal("fcc", 0, 0, 1, R, N=6)

    total_atoms = len(res["positions"])
    coincident_atoms = res["n_coincident"]
    fraction = coincident_atoms / total_atoms

    # For Sigma 5, expected theoretical coincidence fraction is 1/5 = 0.20
    # Allow small finite-size boundary effect (+/- 0.05)
    assert math.isclose(fraction, 1.0 / 5.0, abs_tol=0.05)


@pytest.mark.parametrize(
    "structure,hkl,preset",
    [
        ("fcc", (0, 0, 1), "sigma5_001"),
        ("fcc", (1, 1, 1), "sigma3_111"),
        ("fcc", (1, 1, 1), "sigma7_111"),
        ("fcc", (1, 1, 0), "sigma9_110"),
        ("fcc", (1, 1, 0), "sigma11_110"),
        ("fcc", (0, 0, 1), "sigma5_100"),
        ("fcc", (0, 1, 3), "sigma5_100"),
        ("bcc", (0, 0, 1), "sigma5_001"),
        ("bcc", (1, 1, 1), "sigma3_111"),
        ("bcc", (1, 1, 1), "sigma7_111"),
        ("bcc", (1, 1, 0), "sigma9_110"),
        ("bcc", (1, 1, 0), "sigma11_110"),
        ("sc", (0, 0, 1), "sigma5_001"),
        ("sc", (1, 1, 1), "sigma3_111"),
        ("sc", (1, 1, 1), "sigma7_111"),
        ("sc", (1, 1, 0), "sigma9_110"),
    ],
)
def test_primitive_csl_2d_cell_corners_and_no_interior(structure, hkl, preset):
    """All 4 CSL 2D Cell corners land on Coincident CSL Sites with 0 interior CSL sites."""
    R = get_csl_preset(preset)
    res = build_bicrystal(structure, *hkl, R, N=4)

    e1, e2 = res["e1"], res["e2"]
    v1_2d = project_2d(res["csl_v1_3d"], e1, e2)
    v2_2d = project_2d(res["csl_v2_3d"], e1, e2)

    # Linear independence / nonzero area
    area = abs(float(v1_2d[0] * v2_2d[1] - v1_2d[1] * v2_2d[0]))
    assert area > 1e-4

    coin_2d = project_2d(res["positions"][res["coincident_mask"]], e1, e2)
    assert len(coin_2d) > 0

    # All 4 corners [0,0], v1, v1+v2, v2 must coincide with true Coincident CSL Sites
    corners = [
        np.array([0.0, 0.0]),
        v1_2d,
        v1_2d + v2_2d,
        v2_2d,
    ]
    for corner in corners:
        min_dist = float(np.min(np.linalg.norm(coin_2d - corner, axis=1)))
        assert min_dist < 1e-4, f"{structure} {hkl} {preset}: corner {corner} not on CSL site (dist={min_dist})"

    # Zero Coincident CSL Sites strictly inside the parallelogram
    mat = np.column_stack([v1_2d, v2_2d])
    ab = np.linalg.solve(mat, coin_2d.T).T
    a, b = ab[:, 0], ab[:, 1]
    interior = (a > 1e-4) & (a < 1.0 - 1e-4) & (b > 1e-4) & (b < 1.0 - 1e-4)
    assert not np.any(interior), f"{structure} {hkl} {preset}: found interior CSL sites {coin_2d[interior]}"
