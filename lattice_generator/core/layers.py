"""
Atomic layer assignment, filtering, and stacking sequence identification.

Groups atoms into discrete crystallographic layers using exact integer keys,
filters slabs by layer count or physical distance, and identifies stacking sequences
(e.g., ABC for FCC (111), AB for BCC (110)) via exact 2D lattice modulo reduction.
"""
from __future__ import annotations

from fractions import Fraction
import math
import numpy as np

from lattice_generator.core.cell2d import find_inplane_vectors
from lattice_generator.core.lattice import generate_supercell_exact
from lattice_generator.core.plane import validate_and_reduce


def _ensure_fraction_tuples(
    positions: list[tuple[Fraction, Fraction, Fraction]] | np.ndarray,
) -> list[tuple[Fraction, Fraction, Fraction]]:
    """Convert input positions to list of 3-tuples of Fractions."""
    if isinstance(positions, np.ndarray):
        result: list[tuple[Fraction, Fraction, Fraction]] = []
        for row in positions:
            result.append((
                Fraction(row[0]).limit_denominator(1000),
                Fraction(row[1]).limit_denominator(1000),
                Fraction(row[2]).limit_denominator(1000),
            ))
        return result
    elif isinstance(positions, list) and len(positions) > 0 and not isinstance(positions[0][0], Fraction):
        return [
            (
                Fraction(p[0]).limit_denominator(1000),
                Fraction(p[1]).limit_denominator(1000),
                Fraction(p[2]).limit_denominator(1000),
            )
            for p in positions
        ]
    return positions  # type: ignore[return-value]


def assign_layers(
    positions_frac: list[tuple[Fraction, Fraction, Fraction]] | np.ndarray,
    h: int,
    k: int,
    l: int,
) -> dict[int, list[int]]:
    """
    Group atom indices by exact layer key = 2*(h*x + k*y + l*z).

    Implements: MATH_SPEC §4: integer dot product 2d' = 2(hx + ky + lz) in Z.
    Units: Layer keys are exact dimensionless integers; positions in units of a.
    Exact: Exact integer arithmetic without float tolerances.

    Args:
        positions_frac: List of Fraction 3-tuples (or NumPy array) of atomic coordinates.
        h: Miller index h.
        k: Miller index k.
        l: Miller index l.

    Returns:
        Dict mapping integer layer key -> list of atom indices belonging to that layer.
    """
    h_red, k_red, l_red = validate_and_reduce(h, k, l)
    frac_positions = _ensure_fraction_tuples(positions_frac)

    fh = Fraction(h_red, 1)
    fk = Fraction(k_red, 1)
    fl = Fraction(l_red, 1)

    layer_dict: dict[int, list[int]] = {}
    for idx, pos in enumerate(frac_positions):
        val = Fraction(2, 1) * (fh * pos[0] + fk * pos[1] + fl * pos[2])
        if val.denominator != 1:
            raise ValueError(f"Atom coordinate {pos} produced non-integer layer key: {val}")
        key = int(val)
        layer_dict.setdefault(key, []).append(idx)

    return layer_dict


def filter_by_n_layers(
    layer_dict: dict[int, list[int]],
    positions_frac: list[tuple[Fraction, Fraction, Fraction]] | np.ndarray,
    h: int,
    k: int,
    l: int,
    n_layers: int,
) -> dict[int, list[int]]:
    """
    Filter layer dictionary to retain at most n_layers on each side of reference plane (d=0).

    Implements: MATH_SPEC §1.3, §13.2; FEATURES F-05.
    Units: Layer counts (integers).
    Exact: Exact key selection based on sign of layer_key.

    Args:
        layer_dict: Dict mapping layer_key -> atom_indices.
        positions_frac: Atomic positions in units of a.
        h: Miller index h.
        k: Miller index k.
        l: Miller index l.
        n_layers: Number of distinct layers to retain per side (d <= 0 and d > 0).

    Returns:
        Filtered dictionary mapping layer_key -> atom_indices.

    Raises:
        ValueError: If n_layers < 1 or if no layers match.
    """
    if n_layers < 1:
        raise ValueError(f"n_layers must be at least 1, got {n_layers}")

    sorted_keys = sorted(layer_dict.keys())
    neg_or_zero = [k for k in sorted_keys if k <= 0]
    pos = [k for k in sorted_keys if k > 0]

    selected_neg = neg_or_zero[-n_layers:] if len(neg_or_zero) > 0 else []
    selected_pos = pos[:n_layers] if len(pos) > 0 else []

    selected_keys = sorted(selected_neg + selected_pos)
    if not selected_keys:
        raise ValueError("No layers found for requested n_layers.")

    return {k: layer_dict[k] for k in selected_keys}


def filter_by_distance(
    layer_dict: dict[int, list[int]],
    positions_frac: list[tuple[Fraction, Fraction, Fraction]] | np.ndarray,
    h: int,
    k: int,
    l: int,
    d_min: float,
    d_max: float,
) -> dict[int, list[int]]:
    """
    Filter layers by signed physical distance d from reference plane: d_min <= d <= d_max.

    Implements: MATH_SPEC §4, §5: d = key / (2 * sqrt(h^2 + k^2 + l^2)).
    Units: Distances in units of lattice parameter a.
    Exact: Layer distance derived from exact integer key and plane norm.

    Args:
        layer_dict: Dict mapping layer_key -> atom_indices.
        positions_frac: Atomic positions in units of a.
        h: Miller index h.
        k: Miller index k.
        l: Miller index l.
        d_min: Minimum physical signed distance in units of a.
        d_max: Maximum physical signed distance in units of a.

    Returns:
        Filtered dictionary of layer_key -> atom_indices.

    Raises:
        ValueError: If d_min > d_max or no layers fall within the range.
    """
    if d_min > d_max:
        raise ValueError(f"d_min ({d_min}) cannot exceed d_max ({d_max})")

    h_red, k_red, l_red = validate_and_reduce(h, k, l)
    norm = math.sqrt(h_red * h_red + k_red * k_red + l_red * l_red)
    factor = 1.0 / (2.0 * norm)

    filtered: dict[int, list[int]] = {}
    for key, indices in layer_dict.items():
        d = key * factor
        if d_min - 1e-12 <= d <= d_max + 1e-12:
            filtered[key] = indices

    if not filtered:
        raise ValueError(f"No atoms found in distance range [{d_min}, {d_max}].")

    return filtered


def stacking_period(
    structure: str,
    h: int,
    k: int,
    l: int,
    n_periods: int = 3,
) -> tuple[str, int, list[str]]:
    """
    Compute intrinsic repeating stacking sequence, period length, and full class sequence.

    Implements: MATH_SPEC §9.1–9.3, FEATURES F-06.
    Units: Positions in units of lattice parameter a.
    Exact: Rational arithmetic via fractions.Fraction and Gram normal equations.

    Algorithm:
    1. Use find_inplane_vectors to get (v1, v2) in Fraction 3-tuples.
    2. Generate a fresh supercell of radius R=5, extract layers via assign_layers.
    3. Sort layers by ascending layer key (integer). Take the first n_periods*20
       layers minimum (or until 2 full periods + 1 detected).
    4. For each layer, pick one representative atom. Compute delta = rep - layer0_rep
       as Fraction 3-tuple. Solve Gram normal equations (exact Fraction) for (s1,s2).
       Reduce: s_mod = s - floor(s). Then if s_mod > Fraction(999,1000): s_mod = Fraction(0).
    5. Offset class = tuple (s1_mod, s2_mod). First seen = 'A', next new = 'B', etc.
    6. Detect period p: smallest p>=1 such that class_seq[i] == class_seq[i+p] for
       all i in 0..len(class_seq)-p-1. Must have at least 2*p+1 layers.
    7. Return (class_seq[:p joined as string], p, class_seq)

    Args:
        structure: Crystal structure identifier ('fcc', 'bcc', 'sc').
        h: Miller index h.
        k: Miller index k.
        l: Miller index l.
        n_periods: Target number of periods to explore (default: 3).

    Returns:
        Tuple of (period_string, period_length, full_class_sequence).

    Raises:
        ValueError: If structure is unknown, plane invalid, or vectors linearly dependent.
    """
    h_red, k_red, l_red = validate_and_reduce(h, k, l)
    v1, v2 = find_inplane_vectors(structure, h_red, k_red, l_red)

    # Supercell of radius R=5 per spec
    atoms = generate_supercell_exact(structure, 5)
    layer_dict = assign_layers(atoms, h_red, k_red, l_red)

    # Sort layers by ascending layer key >= 0 (or all if 0 not present)
    sorted_keys = sorted([key for key in layer_dict.keys() if key >= 0])
    if not sorted_keys:
        sorted_keys = sorted(layer_dict.keys())

    # Gram matrix entries for (v1, v2)
    def dot_f(u: tuple[Fraction, Fraction, Fraction], v: tuple[Fraction, Fraction, Fraction]) -> Fraction:
        return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]

    g11 = dot_f(v1, v1)
    g12 = dot_f(v1, v2)
    g22 = dot_f(v2, v2)
    det = g11 * g22 - g12 * g12

    if det == Fraction(0, 1):
        raise ValueError("In-plane vectors v1 and v2 must be linearly independent.")

    layer0_rep = atoms[layer_dict[0][0]] if 0 in layer_dict else atoms[layer_dict[sorted_keys[0]][0]]

    class_map: dict[tuple[Fraction, Fraction], str] = {}
    label_chars = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    class_seq: list[str] = []

    for k_val in sorted_keys:
        rep = atoms[layer_dict[k_val][0]]
        delta = (rep[0] - layer0_rep[0], rep[1] - layer0_rep[1], rep[2] - layer0_rep[2])
        b1 = dot_f(v1, delta)
        b2 = dot_f(v2, delta)

        # Solve Gram normal equations by Cramer's rule
        s1 = (b1 * g22 - b2 * g12) / det
        s2 = (g11 * b2 - g12 * b1) / det

        s1_mod = s1 - Fraction(math.floor(s1))
        s2_mod = s2 - Fraction(math.floor(s2))

        # Wrap-around tolerance per spec
        if s1_mod > Fraction(999, 1000):
            s1_mod = Fraction(0, 1)
        if s2_mod > Fraction(999, 1000):
            s2_mod = Fraction(0, 1)

        off = (s1_mod, s2_mod)
        if off not in class_map:
            class_map[off] = label_chars[len(class_map) % len(label_chars)]
        class_seq.append(class_map[off])

    # Detect period p
    p: int | None = None
    for cand_p in range(1, len(class_seq) // 2):
        if len(class_seq) >= 2 * cand_p + 1:
            if all(class_seq[i] == class_seq[i + cand_p] for i in range(len(class_seq) - cand_p)):
                p = cand_p
                break

    if p is None:
        p = len(class_map)

    # Trim full_seq to the largest multiple of p that is fully consistent.
    # Supercell boundary truncation can corrupt the last 1-2 entries of class_seq
    # (edge layers may have only one atom that happens to land on the wrong offset
    # class). Walk backward from the end, dropping incomplete or inconsistent periods.
    n_complete = (len(class_seq) // p) * p  # largest multiple of p <= len
    # Also verify the last complete period is consistent with the first; if not,
    # drop it too (keeps at least one full period).
    while n_complete > p:
        last_period = class_seq[n_complete - p: n_complete]
        first_period = class_seq[:p]
        if last_period == first_period:
            break
        n_complete -= p  # drop the last period

    class_seq = class_seq[:n_complete]

    period_string = "".join(class_seq[:p])
    return (period_string, p, class_seq)


def stacking_sequence(
    layers: dict[int, list[int]] | list[int],
    positions_frac: list[tuple[Fraction, Fraction, Fraction]] | np.ndarray,
    v1_frac: tuple[Fraction, Fraction, Fraction],
    v2_frac: tuple[Fraction, Fraction, Fraction],
    structure: str | None = None,
    h: int | None = None,
    k: int | None = None,
    l: int | None = None,
) -> list[str]:
    """
    Compute stacking labels ('A', 'B', 'C', ...) for atomic layers.

    Implements: MATH_SPEC §9: delegates to stacking_period for intrinsic period detection
    and maps the canonical period string back to individual layers.
    Units: Positions and vectors in units of lattice parameter a.
    Exact: Exact rational arithmetic via fractions.Fraction.

    Args:
        layers: Dictionary mapping layer_key -> atom_indices OR list of layer keys / atom indices.
        positions_frac: Atomic positions as Fraction 3-tuples (or NumPy array).
        v1_frac: First 2D primitive in-plane vector as Fraction 3-tuple.
        v2_frac: Second 2D primitive in-plane vector as Fraction 3-tuple.
        structure: Optional crystal structure identifier ('fcc', 'bcc', 'sc').
        h: Optional Miller index h.
        k: Optional Miller index k.
        l: Optional Miller index l.

    Returns:
        List of single-character strings ('A', 'B', 'C', ...) for each layer in ascending order.
    """
    frac_positions = _ensure_fraction_tuples(positions_frac)

    # Determine structure if not provided
    if structure is None:
        has_bcc_atom = any(
            a[0].denominator == 2 and a[1].denominator == 2 and a[2].denominator == 2
            for a in frac_positions
        )
        has_fcc_atom = any(
            (a[0].denominator == 2 and a[1].denominator == 2 and a[2].denominator == 1)
            or (a[0].denominator == 2 and a[1].denominator == 1 and a[2].denominator == 2)
            or (a[0].denominator == 1 and a[1].denominator == 2 and a[2].denominator == 2)
            for a in frac_positions
        )
        structure = "bcc" if has_bcc_atom else ("fcc" if has_fcc_atom else "sc")

    # Determine (h, k, l) from cross product of (v1, v2) if not provided
    if h is None or k is None or l is None:
        cross = (
            v1_frac[1] * v2_frac[2] - v1_frac[2] * v2_frac[1],
            v1_frac[2] * v2_frac[0] - v1_frac[0] * v2_frac[2],
            v1_frac[0] * v2_frac[1] - v1_frac[1] * v2_frac[0],
        )
        lcm_den = math.lcm(cross[0].denominator, cross[1].denominator, cross[2].denominator)
        c_int = [int(cross[i] * lcm_den) for i in range(3)]
        g = math.gcd(math.gcd(abs(c_int[0]), abs(c_int[1])), abs(c_int[2]))
        if g == 0:
            c_red = [1, 1, 1]
        else:
            c_red = [c // g for c in c_int]
        if c_red[0] < 0 or (c_red[0] == 0 and c_red[1] < 0) or (c_red[0] == 0 and c_red[1] == 0 and c_red[2] < 0):
            c_red = [-x for x in c_red]
        h, k, l = c_red[0], c_red[1], c_red[2]

    period_str, period_len, _ = stacking_period(structure, h, k, l)

    if isinstance(layers, dict):
        sorted_keys = sorted(layers.keys())
        num_layers = len(sorted_keys)
    else:
        num_layers = len(layers)

    return [period_str[i % period_len] for i in range(num_layers)]
