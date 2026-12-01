"""
Tests for crystallographic stacking sequence and period identification.

Validates core/layers.py::stacking_period and stacking_sequence across canonical FCC/BCC planes,
testing period length, exact offset classes, and origin shift invariance.
"""
from __future__ import annotations

import pytest

from lattice_generator.core.layers import assign_layers, stacking_period, stacking_sequence
from lattice_generator.core.lattice import generate_supercell_exact
from lattice_generator.core.cell2d import find_inplane_vectors
from fractions import Fraction
import math


def test_fcc_111_stacking_period():
    """FCC (111) has period 'ABC' of length 3."""
    period_str, length, full_seq = stacking_period("fcc", 1, 1, 1)
    assert period_str == "ABC"
    assert length == 3
    assert len(full_seq) >= 7
    for i in range(len(full_seq) - 3):
        assert full_seq[i] == full_seq[i + 3]


def test_fcc_100_stacking_period():
    """FCC (100) has period 'AB' of length 2."""
    period_str, length, full_seq = stacking_period("fcc", 1, 0, 0)
    assert period_str == "AB"
    assert length == 2
    for i in range(len(full_seq) - 2):
        assert full_seq[i] == full_seq[i + 2]


def test_fcc_110_stacking_period():
    """FCC (110) has period 'AB' of length 2."""
    period_str, length, full_seq = stacking_period("fcc", 1, 1, 0)
    assert period_str == "AB"
    assert length == 2
    for i in range(len(full_seq) - 2):
        assert full_seq[i] == full_seq[i + 2]


def test_bcc_110_stacking_period():
    """BCC (110) has period 'AB' of length 2."""
    period_str, length, full_seq = stacking_period("bcc", 1, 1, 0)
    assert period_str == "AB"
    assert length == 2
    for i in range(len(full_seq) - 2):
        assert full_seq[i] == full_seq[i + 2]


def test_bcc_100_stacking_period():
    """BCC (100) has period 'AB' of length 2."""
    period_str, length, full_seq = stacking_period("bcc", 1, 0, 0)
    assert period_str == "AB"
    assert length == 2
    for i in range(len(full_seq) - 2):
        assert full_seq[i] == full_seq[i + 2]


def test_bcc_111_stacking_period():
    """BCC (111) has period 'ABC' of length 3 (3 interpenetrating sublattices)."""
    period_str, length, full_seq = stacking_period("bcc", 1, 1, 1)
    assert period_str == "ABC"
    assert length == 3
    for i in range(len(full_seq) - 3):
        assert full_seq[i] == full_seq[i + 3]


def test_stacking_period_invariance_n_periods():
    """stacking_period('fcc', 1,1,1, n_periods=3) == stacking_period('fcc', 1,1,1, n_periods=5) [same period]."""
    res3 = stacking_period("fcc", 1, 1, 1, n_periods=3)
    res5 = stacking_period("fcc", 1, 1, 1, n_periods=5)
    assert res3[0] == res5[0] == "ABC"
    assert res3[1] == res5[1] == 3
    assert res3 == res5


def test_fcc_111_origin_shift_invariance():
    """FCC (111) result does not change when we start from a different layer (origin shift)."""
    # Test starting from layer key 0, layer key 2, layer key 4
    atoms = generate_supercell_exact("fcc", 5)
    v1, v2 = find_inplane_vectors("fcc", 1, 1, 1)
    layers = assign_layers(atoms, 1, 1, 1)
    sorted_keys = sorted([k for k in layers.keys() if k >= 0])

    def dot_f(u, v):
        return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]

    g11 = dot_f(v1, v1)
    g12 = dot_f(v1, v2)
    g22 = dot_f(v2, v2)
    det = g11 * g22 - g12 * g12

    label_chars = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"

    # Start from 3 different origin layers
    for start_idx in [0, 1, 2]:
        keys = sorted_keys[start_idx:]
        r_start = atoms[layers[keys[0]][0]]
        class_map = {}
        class_seq = []
        for key in keys:
            rep = atoms[layers[key][0]]
            delta = (rep[0] - r_start[0], rep[1] - r_start[1], rep[2] - r_start[2])
            b1 = dot_f(v1, delta)
            b2 = dot_f(v2, delta)
            s1 = (b1 * g22 - b2 * g12) / det
            s2 = (g11 * b2 - g12 * b1) / det
            s1_mod = s1 - Fraction(math.floor(s1))
            s2_mod = s2 - Fraction(math.floor(s2))
            if s1_mod > Fraction(999, 1000):
                s1_mod = Fraction(0, 1)
            if s2_mod > Fraction(999, 1000):
                s2_mod = Fraction(0, 1)
            off = (s1_mod, s2_mod)
            if off not in class_map:
                class_map[off] = label_chars[len(class_map) % len(label_chars)]
            class_seq.append(class_map[off])

        p = None
        for cand_p in range(1, len(class_seq) // 2):
            if all(class_seq[i] == class_seq[i + cand_p] for i in range(len(class_seq) - cand_p)):
                p = cand_p
                break

        assert p == 3
        assert "".join(class_seq[:p]) == "ABC"


def test_stacking_sequence_wrapper():
    """stacking_sequence correctly maps period to layer dictionary."""
    atoms = generate_supercell_exact("fcc", 3)
    layers = assign_layers(atoms, 1, 1, 1)
    sorted_pos = [k for k in sorted(layers.keys()) if k >= 0][:5]
    subset_dict = {k: layers[k] for k in sorted_pos}
    v1, v2 = find_inplane_vectors("fcc", 1, 1, 1)

    labels = stacking_sequence(subset_dict, atoms, v1, v2, structure="fcc", h=1, k=1, l=1)
    assert labels == ["A", "B", "C", "A", "B"]
