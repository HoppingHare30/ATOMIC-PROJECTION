"""
Orthogonal projection onto crystallographic planes.

Calculates exact signed distance quantities, constructs right-handed
orthonormal in-plane frames (e1, e2, n_hat), and projects 3D atomic coordinates.
"""
from __future__ import annotations

from fractions import Fraction
import math
import numpy as np

from lattice_generator.core.plane import unit_normal, validate_and_reduce


def signed_distance_exact(
    pos_frac: tuple[Fraction, Fraction, Fraction],
    h: int,
    k: int,
    l: int,
) -> Fraction:
    """
    Compute exact un-normalized signed distance h*x + k*y + l*z as a Fraction.

    Implements: MATH_SPEC §4: d' = hx + ky + lz.
    Units: Units of a (proportional to physical signed distance d * sqrt(h^2+k^2+l^2)).
    Exact: Exact rational arithmetic via fractions.Fraction.

    Args:
        pos_frac: Atomic position as 3-tuple of Fractions in units of a.
        h: Miller index h.
        k: Miller index k.
        l: Miller index l.

    Returns:
        Fraction equal to h*pos_frac[0] + k*pos_frac[1] + l*pos_frac[2].
    """
    h_red, k_red, l_red = validate_and_reduce(h, k, l)
    return Fraction(h_red) * pos_frac[0] + Fraction(k_red) * pos_frac[1] + Fraction(l_red) * pos_frac[2]


def orthonormal_basis(
    h: int,
    k: int,
    l: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Construct right-handed orthonormal in-plane basis vectors (e1, e2, n_hat).

    Implements: MATH_SPEC §6.1 Gram-Schmidt construction using the smallest component of n_hat.
    Units: Dimensionless orthonormal unit vectors.
    Exact: Float64 vectors with orthonormality |e1|=|e2|=1, e1.e2=0, e1 x e2 = n_hat to 1e-12.

    Args:
        h: Miller index h.
        k: Miller index k.
        l: Miller index l.

    Returns:
        Tuple (e1, e2, n_hat) of NumPy arrays of shape (3,).

    Raises:
        ValueError: If (h, k, l) == (0, 0, 0).
    """
    n_hat = unit_normal(h, k, l)

    # Choose non-parallel trial vector t along axis of smallest component
    ax, ay, az = abs(n_hat[0]), abs(n_hat[1]), abs(n_hat[2])
    if ax <= ay and ax <= az:
        t = np.array([1.0, 0.0, 0.0], dtype=np.float64)
    elif ay <= az:
        t = np.array([0.0, 1.0, 0.0], dtype=np.float64)
    else:
        t = np.array([0.0, 0.0, 1.0], dtype=np.float64)

    # Gram-Schmidt to find e1
    e1_raw = t - np.dot(t, n_hat) * n_hat
    e1 = e1_raw / np.linalg.norm(e1_raw)

    # Right-hand rule: e2 = n_hat x e1 so that e1 x e2 = n_hat
    e2 = np.cross(n_hat, e1)
    e2 = e2 / np.linalg.norm(e2)

    return (e1, e2, n_hat)


def project_2d(
    positions: np.ndarray,
    e1: np.ndarray,
    e2: np.ndarray,
) -> np.ndarray:
    """
    Project 3D Cartesian coordinates onto the 2D plane defined by basis (e1, e2).

    Implements: MATH_SPEC §6.2: r_perp = (r.e1, r.e2).
    Units: Input and output positions in units of lattice parameter a.
    Exact: Standard float64 dot product.

    Args:
        positions: NumPy array of shape (N, 3) or (3,).
        e1: First in-plane unit basis vector of shape (3,).
        e2: Second in-plane unit basis vector of shape (3,).

    Returns:
        NumPy array of shape (N, 2) or (2,) with projected 2D coordinates.
    """
    pos = np.asarray(positions, dtype=np.float64)
    if pos.ndim == 1:
        return np.array([np.dot(pos, e1), np.dot(pos, e2)], dtype=np.float64)
    proj_x = np.dot(pos, e1)
    proj_y = np.dot(pos, e2)
    return np.column_stack([proj_x, proj_y])


def format_miller_direction(
    vec: tuple[int | Fraction, int | Fraction, int | Fraction],
) -> str:
    """
    Format a 3D crystallographic direction vector [uvw] with overbars for negatives.

    Implements: MATH_SPEC §6.1, docs/axes.md §2.2.
    Units: Dimensionless crystallographic direction indices.
    Exact: Exact rational-to-integer scaling via LCM and GCD reduction.

    Args:
        vec: 3-tuple of ints or Fractions representing a crystallographic direction.

    Returns:
        LaTeX-formatted Miller direction string, e.g. '[2$\\bar{1}$$\\bar{1}$]'.

    Raises:
        ValueError: If the direction vector is the zero vector (0, 0, 0).
    """
    fracs = [v if isinstance(v, Fraction) else Fraction(int(v), 1) for v in vec]
    lcm_den = math.lcm(fracs[0].denominator, fracs[1].denominator, fracs[2].denominator)
    ints = [int(fracs[i] * lcm_den) for i in range(3)]
    g = math.gcd(math.gcd(abs(ints[0]), abs(ints[1])), abs(ints[2]))
    if g == 0:
        raise ValueError("Direction vector cannot be (0, 0, 0).")
    ints = [x // g for x in ints]
    parts = [rf"$\bar{{{abs(x)}}}$" if x < 0 else str(x) for x in ints]
    sep = " " if any(abs(x) >= 10 for x in ints) else ""
    return f"[{sep.join(parts)}]"


def orthonormal_axis_directions(
    h: int,
    k: int,
    l: int,
) -> tuple[tuple[int, int, int], tuple[int, int, int]]:
    """
    Compute exact minimal integer Miller directions (u_vec, v_vec) for the orthonormal frame (e1, e2).

    Implements: MATH_SPEC §6.1:
      u_raw = (h^2 + k^2 + l^2)*t - (t . n)*n  (parallel to +e1)
      v_raw = n x u_int                        (parallel to +e2 = n_hat x e1)
    Units: Dimensionless minimal integer Miller direction indices.
    Exact: Exact integer arithmetic reduced by GCD; matches orthonormal_basis(h, k, l) +e1/+e2 directions.

    Args:
        h: Miller index h.
        k: Miller index k.
        l: Miller index l.

    Returns:
        Tuple (u_int, v_int) of reduced 3-tuples of integers satisfying:
        u_int . n = 0, v_int . n = 0, u_int . v_int = 0, and n x u_int parallel to +v_int.

    Raises:
        ValueError: If (h, k, l) == (0, 0, 0).
    """
    h_red, k_red, l_red = validate_and_reduce(h, k, l)

    # Exact same smallest-component trial vector rule as orthonormal_basis
    ah, ak, al = abs(h_red), abs(k_red), abs(l_red)
    if ah <= ak and ah <= al:
        t_int = (1, 0, 0)
    elif ak <= al:
        t_int = (0, 1, 0)
    else:
        t_int = (0, 0, 1)

    s_norm_sq = h_red * h_red + k_red * k_red + l_red * l_red
    t_dot_n = t_int[0] * h_red + t_int[1] * k_red + t_int[2] * l_red

    u_raw = (
        s_norm_sq * t_int[0] - t_dot_n * h_red,
        s_norm_sq * t_int[1] - t_dot_n * k_red,
        s_norm_sq * t_int[2] - t_dot_n * l_red,
    )
    g_u = math.gcd(math.gcd(abs(u_raw[0]), abs(u_raw[1])), abs(u_raw[2]))
    u_int = (u_raw[0] // g_u, u_raw[1] // g_u, u_raw[2] // g_u)

    # Cross product v_raw = n x u_int, matching e2 = n_hat x e1 (+v screen direction)
    v_raw = (
        k_red * u_int[2] - l_red * u_int[1],
        l_red * u_int[0] - h_red * u_int[2],
        h_red * u_int[1] - k_red * u_int[0],
    )
    g_v = math.gcd(math.gcd(abs(v_raw[0]), abs(v_raw[1])), abs(v_raw[2]))
    v_int = (v_raw[0] // g_v, v_raw[1] // g_v, v_raw[2] // g_v)

    return (u_int, v_int)


def crystal_axis_projections(h: int, k: int, l: int) -> dict:
    """
    Project [100], [010], [001] crystal axes onto the (hkl) plane.

    Implements: MATH_SPEC §6.2, §13.5.
    Units: Output coordinates (u_comp, v_comp) in units of lattice parameter a.
    Exact: Uses exact reduction of Miller indices and exact integer axis directions
    matching the orthonormal in-plane frame (e1, e2).

    Args:
        h: Miller index h.
        k: Miller index k.
        l: Miller index l.

    Returns:
        dict: {'[100]': (u_comp, v_comp), '[010]': ..., '[001]': ...}
        where (u_comp, v_comp) are floats in units of a.
        If a crystal axis is parallel to n_hat (dot product > 1-1e-10),
        its projection is (0,0) and it is marked as 'normal to plane'.
        Also returns 'u_direction': [uvw] string of the orthonormal +u axis (e1),
        'v_direction': [uvw] string of the orthonormal +v axis (e2 = n_hat x e1),
        'u_indices': integer 3-tuple for +u, and 'v_indices': integer 3-tuple for +v.
    """
    h_red, k_red, l_red = validate_and_reduce(h, k, l)
    e1, e2, n_hat = orthonormal_basis(h_red, k_red, l_red)

    u_int, v_int = orthonormal_axis_directions(h_red, k_red, l_red)
    u_dir = format_miller_direction(u_int)
    v_dir = format_miller_direction(v_int)

    axes = {
        "[100]": np.array([1.0, 0.0, 0.0], dtype=np.float64),
        "[010]": np.array([0.0, 1.0, 0.0], dtype=np.float64),
        "[001]": np.array([0.0, 0.0, 1.0], dtype=np.float64),
    }

    result: dict = {
        "u_direction": u_dir,
        "v_direction": v_dir,
        "u_indices": u_int,
        "v_indices": v_int,
        "e1": e1,
        "e2": e2,
        "n_hat": n_hat,
    }

    for name, vec in axes.items():
        dot_n = abs(float(np.dot(vec, n_hat)))
        if dot_n > 1.0 - 1e-10:
            result[name] = (0.0, 0.0)
            result[f"{name}_status"] = "normal to plane"
        else:
            u_comp = float(np.dot(vec, e1))
            v_comp = float(np.dot(vec, e2))
            result[name] = (u_comp, v_comp)
            result[f"{name}_status"] = "in plane"

    return result
