"""
Unit tests for 2D primitive unit cell self-consistency.

Verifies primitive_cell_selfcheck across all canonical FCC and BCC planes:
rho * d_true == vol_density and A_2D * rho == 1.0.
"""
from __future__ import annotations

import math
import pytest

from lattice_generator.core.cell2d import primitive_cell_selfcheck


def test_fcc_111_selfcheck():
    """FCC (111): rho * d_true == 4.0 and A_2D * rho == 1.0."""
    res = primitive_cell_selfcheck("fcc", 1, 1, 1)
    assert res["passed"] is True
    assert res["expected_vol_density"] == 4
    assert math.isclose(res["product"], 4.0, rel_tol=1e-10)
    assert math.isclose(res["A_2D"] * res["rho"], 1.0, rel_tol=1e-10)


def test_fcc_100_selfcheck():
    """FCC (100): rho * d_true == 4.0 and A_2D * rho == 1.0."""
    res = primitive_cell_selfcheck("fcc", 1, 0, 0)
    assert res["passed"] is True
    assert res["expected_vol_density"] == 4
    assert math.isclose(res["product"], 4.0, rel_tol=1e-10)
    assert math.isclose(res["A_2D"] * res["rho"], 1.0, rel_tol=1e-10)


def test_fcc_110_selfcheck():
    """FCC (110): rho * d_true == 4.0 and A_2D * rho == 1.0."""
    res = primitive_cell_selfcheck("fcc", 1, 1, 0)
    assert res["passed"] is True
    assert res["expected_vol_density"] == 4
    assert math.isclose(res["product"], 4.0, rel_tol=1e-10)
    assert math.isclose(res["A_2D"] * res["rho"], 1.0, rel_tol=1e-10)


def test_bcc_110_selfcheck():
    """BCC (110): rho * d_true == 2.0 and A_2D * rho == 1.0."""
    res = primitive_cell_selfcheck("bcc", 1, 1, 0)
    assert res["passed"] is True
    assert res["expected_vol_density"] == 2
    assert math.isclose(res["product"], 2.0, rel_tol=1e-10)
    assert math.isclose(res["A_2D"] * res["rho"], 1.0, rel_tol=1e-10)


def test_bcc_100_selfcheck():
    """BCC (100): rho * d_true == 2.0 and A_2D * rho == 1.0."""
    res = primitive_cell_selfcheck("bcc", 1, 0, 0)
    assert res["passed"] is True
    assert res["expected_vol_density"] == 2
    assert math.isclose(res["product"], 2.0, rel_tol=1e-10)
    assert math.isclose(res["A_2D"] * res["rho"], 1.0, rel_tol=1e-10)


def test_bcc_111_selfcheck():
    """BCC (111): rho * d_true == 2.0 and A_2D * rho == 1.0."""
    res = primitive_cell_selfcheck("bcc", 1, 1, 1)
    assert res["passed"] is True
    assert res["expected_vol_density"] == 2
    assert math.isclose(res["product"], 2.0, rel_tol=1e-10)
    assert math.isclose(res["A_2D"] * res["rho"], 1.0, rel_tol=1e-10)
