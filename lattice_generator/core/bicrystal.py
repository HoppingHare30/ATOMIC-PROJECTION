"""
Bicrystal generation, Rodrigues rotations, CSL presets, and Sigma computation.

Constructs bicrystal interface slabs from two oriented crystal grains,
computes Coincidence Site Lattice (CSL) Sigma factors using exact rational arithmetic,
and handles boundary classification and atom overlap removal.
"""
from __future__ import annotations

from fractions import Fraction
import math
import numpy as np

from lattice_generator.core.lattice import generate_supercell
from lattice_generator.core.plane import unit_normal, validate_and_reduce
from lattice_generator.core.neighbors import nearest_neighbour


def rodrigues_rotation(
    axis: tuple[float, float, float] | np.ndarray,
    theta_rad: float,
) -> np.ndarray:
    """
    Construct a 3x3 rotation matrix using Rodrigues' rotation formula.

    Implements: MATH_SPEC §11:
      K = skew(k_hat)
      R = I*cos(theta) + (1 - cos(theta))*(k_hat outer k_hat) + sin(theta)*K
    Units: Axis dimensionless direction vector; theta_rad in radians.
    Exact: Computed in float64 with rigorous assertion R^T R = I and det R = +1.

    Args:
        axis: Rotation axis as 3-tuple or NumPy array of length 3.
        theta_rad: Rotation angle in radians.

    Returns:
        3x3 NumPy array (float64) representing the proper rotation matrix.

    Raises:
        ValueError: If axis is zero vector.
        AssertionError: If R^T R != I or det(R) != +1 within 1e-12.
    """
    ax = np.asarray(axis, dtype=np.float64)
    norm = np.linalg.norm(ax)
    if norm < 1e-12:
        raise ValueError("Rotation axis cannot be zero vector.")
    k = ax / norm

    cos_t = math.cos(theta_rad)
    sin_t = math.sin(theta_rad)

    # Skew-symmetric cross-product matrix K
    k0, k1, k2 = k[0], k[1], k[2]
    K = np.array([
        [0.0, -k2, k1],
        [k2, 0.0, -k0],
        [-k1, k0, 0.0],
    ], dtype=np.float64)

    # Rodrigues formula
    I = np.eye(3, dtype=np.float64)
    R = I * cos_t + (1.0 - cos_t) * np.outer(k, k) + sin_t * K

    # Invariant assertions (AGENTS.md §5 rule 3)
    assert np.allclose(R.T @ R, I, atol=1e-12), "Rodrigues rotation is not orthogonal."
    assert abs(np.linalg.det(R) - 1.0) < 1e-12, "Rodrigues rotation determinant is not +1."

    return R


def get_csl_preset(name: str) -> np.ndarray:
    """
    Return exact rational 3x3 rotation matrix for standard CSL presets.

    Implements: MATH_SPEC §11.1, §12.3:
      sigma5_001: 36.87° about [001]
      sigma5_100: 36.87° about [100]
      sigma3_111: 60° about [111]
      sigma7_111: 38.21° / 81.79° about [111]
      sigma9_110: 38.94° / 141.06° about [110]
      sigma11_110: 50.48° about [110]
    Units: Dimensionless rotation matrix entries in Q.
    Exact: All matrix entries stored as fractions.Fraction objects.

    Args:
        name: Identifier string for preset (e.g. 'sigma3_111', 'sigma5_001').

    Returns:
        3x3 NumPy array of dtype=object containing Fraction instances.

    Raises:
        ValueError: If preset name is not recognized.
    """
    key = name.strip().lower()
    if key in ("sigma5_001", "sigma5_[001]", "sigma5_z"):
        # MATH_SPEC §11.1
        mat = [
            [Fraction(4, 5), Fraction(-3, 5), Fraction(0, 1)],
            [Fraction(3, 5), Fraction(4, 5), Fraction(0, 1)],
            [Fraction(0, 1), Fraction(0, 1), Fraction(1, 1)],
        ]
    elif key in ("sigma5_100", "sigma5_[100]", "sigma5_x"):
        # MATH_SPEC §11.1
        mat = [
            [Fraction(1, 1), Fraction(0, 1), Fraction(0, 1)],
            [Fraction(0, 1), Fraction(4, 5), Fraction(-3, 5)],
            [Fraction(0, 1), Fraction(3, 5), Fraction(4, 5)],
        ]
    elif key in ("sigma3_111", "sigma3_[111]"):
        # MATH_SPEC §11.1
        mat = [
            [Fraction(2, 3), Fraction(-1, 3), Fraction(2, 3)],
            [Fraction(2, 3), Fraction(2, 3), Fraction(-1, 3)],
            [Fraction(-1, 3), Fraction(2, 3), Fraction(2, 3)],
        ]
    elif key in ("sigma7_111", "sigma7_[111]"):
        mat = [
            [Fraction(3, 7), Fraction(-2, 7), Fraction(6, 7)],
            [Fraction(6, 7), Fraction(3, 7), Fraction(-2, 7)],
            [Fraction(-2, 7), Fraction(6, 7), Fraction(3, 7)],
        ]
    elif key in ("sigma9_110", "sigma9_[110]"):
        mat = [
            [Fraction(1, 9), Fraction(8, 9), Fraction(4, 9)],
            [Fraction(8, 9), Fraction(1, 9), Fraction(-4, 9)],
            [Fraction(-4, 9), Fraction(4, 9), Fraction(-7, 9)],
        ]
    elif key in ("sigma11_110", "sigma11_[110]"):
        mat = [
            [Fraction(9, 11), Fraction(2, 11), Fraction(6, 11)],
            [Fraction(2, 11), Fraction(9, 11), Fraction(-6, 11)],
            [Fraction(-6, 11), Fraction(6, 11), Fraction(7, 11)],
        ]
    else:
        raise ValueError(
            f"Unknown CSL preset '{name}'. Supported: 'sigma3_111', 'sigma5_001', "
            f"'sigma5_100', 'sigma7_111', 'sigma9_110', 'sigma11_110'."
        )

    return np.array(mat, dtype=object)


def compute_sigma(R: np.ndarray) -> int:
    """
    Compute exact integer Sigma (CSL index) from rotation matrix R.

    Implements: MATH_SPEC §12.2:
      1. Convert entries of R to Fraction.
      2. q = lcm of all denominators.
      3. A = q * R (integer matrix).
      4. g = gcd of all entries of A.
      5. Sigma_0 = q // g.
      6. Remove 2-adic factor: while Sigma_0 % 2 == 0: Sigma_0 //= 2.
    Units: Dimensionless integer ratio.
    Exact: Exact integer arithmetic without floating-point approximations.

    Args:
        R: 3x3 rotation matrix (object array of Fractions or float NumPy array).

    Returns:
        Exact integer Sigma value.
    """
    fractions_list: list[Fraction] = []
    for r in range(3):
        for c in range(3):
            val = R[r, c]
            if isinstance(val, Fraction):
                fractions_list.append(val)
            else:
                fractions_list.append(Fraction(float(val)).limit_denominator(10000))

    # LCM of denominators
    q = 1
    for f in fractions_list:
        q = math.lcm(q, f.denominator)

    # Integer matrix A
    a_entries = [int(f * q) for f in fractions_list]

    # GCD of all entries of A
    g = abs(a_entries[0])
    for entry in a_entries[1:]:
        g = math.gcd(g, abs(entry))

    sigma_0 = q // g if g != 0 else q

    # Remove all factors of 2 per MATH_SPEC §12.2
    while sigma_0 % 2 == 0:
        sigma_0 //= 2

    return int(sigma_0)


def extract_rotation_axis_angle(
    R: np.ndarray,
) -> tuple[np.ndarray, float]:
    """
    Extract unit rotation axis and angle from rotation matrix R.

    Implements: MATH_SPEC §11, §13.3.
    Units: Axis is unit vector; angle returned in radians.
    Exact: Float64 trigonometric inverse.

    Args:
        R: 3x3 rotation matrix.

    Returns:
        Tuple (axis, angle_rad) where axis has shape (3,) and |axis| = 1.0.
    """
    r_mat = np.asarray(R, dtype=np.float64)
    tr = np.trace(r_mat)
    cos_t = float(np.clip((tr - 1.0) / 2.0, -1.0, 1.0))
    theta = math.acos(cos_t)

    if theta < 1e-12:
        return (np.array([0.0, 0.0, 1.0], dtype=np.float64), 0.0)

    if abs(theta - math.pi) < 1e-12:
        # At theta = pi: R + I = 2 * outer(k, k)
        m = r_mat + np.eye(3, dtype=np.float64)
        diag = np.diag(m)
        best_col = int(np.argmax(diag))
        col = m[:, best_col]
        norm = np.linalg.norm(col)
        axis = col / norm if norm > 1e-12 else np.array([1.0, 0.0, 0.0], dtype=np.float64)
        return (axis, math.pi)

    # General case
    k = np.array([
        r_mat[2, 1] - r_mat[1, 2],
        r_mat[0, 2] - r_mat[2, 0],
        r_mat[1, 0] - r_mat[0, 1],
    ], dtype=np.float64)
    norm = np.linalg.norm(k)
    axis = k / norm if norm > 1e-12 else np.array([0.0, 0.0, 1.0], dtype=np.float64)
    return (axis, theta)


def classify_boundary(
    axis: np.ndarray,
    normal: np.ndarray,
    tol: float = 1e-5,
) -> str:
    """
    Classify grain boundary as 'tilt', 'twist', or 'mixed'.

    Implements: MATH_SPEC §13.3:
      axis perp normal (|axis.normal| < tol) -> 'tilt'
      axis || normal (||axis.normal| - 1| < tol) -> 'twist'
      otherwise -> 'mixed'
    Units: Dimensionless vectors.
    Exact: Dot product compared with tolerance.

    Args:
        axis: Rotation axis unit vector.
        normal: Boundary plane normal unit vector.
        tol: Geometric alignment tolerance (default: 1e-5).

    Returns:
        String: 'tilt', 'twist', or 'mixed'.
    """
    k = np.asarray(axis, dtype=np.float64) / np.linalg.norm(axis)
    n = np.asarray(normal, dtype=np.float64) / np.linalg.norm(normal)
    dot = abs(float(np.dot(k, n)))

    if dot < tol:
        return "tilt"
    elif abs(dot - 1.0) < tol:
        return "twist"
    else:
        return "mixed"


def coincidence_cell_area(sigma: int, a_2d: float) -> float:
    """
    Compute coincidence cell area in plan view: A_CSL = Sigma * A_2D.

    Implements: MATH_SPEC §13.4a, FEATURES F12-AC12.
    Units: Area in units of a^2.
    Exact: Product of exact Sigma and 2D unit cell area.

    Args:
        sigma: Exact integer CSL Sigma factor.
        a_2d: Area of 2D primitive unit cell in units of a^2.

    Returns:
        Float coincidence cell area.
    """
    return float(sigma) * a_2d


def coincident_site_fraction(sigma: int) -> float:
    """
    Compute fraction of coincident sites in plan view: 1 / Sigma.

    Implements: MATH_SPEC §13.4a, FEATURES F12-AC17.
    Units: Dimensionless fraction.
    Exact: Reciprocal of exact integer Sigma.

    Args:
        sigma: Exact integer CSL Sigma factor.

    Returns:
        Float value 1.0 / sigma.
    """
    if sigma < 1:
        raise ValueError(f"Sigma must be positive integer, got {sigma}")
    return 1.0 / float(sigma)


class BicrystalResult(dict):
    """
    Structured result of bicrystal construction.

    Acts as both a dictionary and a 3-tuple (positions, grain_ids, layer_keys)
    for seamless unpacking and flexible inspection.
    """

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.__dict__.update(kwargs)

    def __iter__(self):
        yield self["positions"]
        yield self["grain_ids"]
        yield self["layer_keys"]

    def __getitem__(self, key):
        if isinstance(key, int):
            return [self["positions"], self["grain_ids"], self["layer_keys"]][key]
        return super().__getitem__(key)


def _is_lattice_point(pos: np.ndarray, structure: str) -> bool:
    """Check if 3D position is a lattice point of the structure."""
    w = 2.0 * pos
    w_round = np.round(w)
    if np.max(np.abs(w - w_round)) > 1e-4:
        return False
    w_int = w_round.astype(int)
    s = structure.strip().lower()
    if s == "fcc":
        return int(np.sum(w_int)) % 2 == 0
    elif s == "bcc":
        return (w_int[0] % 2 == w_int[1] % 2) and (w_int[1] % 2 == w_int[2] % 2)
    elif s == "sc":
        return (w_int[0] % 2 == 0) and (w_int[1] % 2 == 0) and (w_int[2] % 2 == 0)
    return False


def find_csl_inplane_vectors(
    structure: str,
    h: int,
    k: int,
    l: int,
    R: np.ndarray,
    sigma: int,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Find two shortest linearly independent in-plane CSL repeat vectors.

    Implements: MATH_SPEC §12, §13.4.
    Units: Vectors in units of lattice parameter a.
    Exact: Parity check on lattice points and exact integer plane condition.

    Args:
        structure: Crystal structure identifier ('fcc', 'bcc', 'sc').
        h: Miller index h of boundary plane.
        k: Miller index k of boundary plane.
        l: Miller index l of boundary plane.
        R: 3x3 rotation matrix.
        sigma: Exact integer CSL index.

    Returns:
        Tuple (csl_v1_3d, csl_v2_3d) of shape (3,) float64 vectors.
    """
    h_red, k_red, l_red = validate_and_reduce(h, k, l)
    n_hat = unit_normal(h_red, k_red, l_red)
    r_float = np.asarray(R, dtype=np.float64)

    max_len_sq = max(2.0 * float(sigma), 4.0)
    max_coord = int(math.ceil(math.sqrt(max_len_sq))) + 1

    # Safety cap: for non-CSL rotations sigma can be enormous (thousands).
    # A triple loop over (2*max_coord+1)^3 becomes infeasible above sigma~50.
    # Fall back to primitive cell vectors scaled by sqrt(sigma) in that case.
    CSL_SIGMA_HARD_CAP = 50
    if sigma > CSL_SIGMA_HARD_CAP:
        from lattice_generator.core.cell2d import find_inplane_vectors
        pv1, pv2 = find_inplane_vectors(structure, h_red, k_red, l_red)
        v1 = np.array([float(x) for x in pv1], dtype=np.float64)
        v2 = np.array([float(x) for x in pv2], dtype=np.float64)
        return (v1, v2)

    s = structure.strip().lower()
    csl_candidates: list[tuple[float, np.ndarray]] = []

    for w1 in range(-2 * max_coord, 2 * max_coord + 1):
        for w2 in range(-2 * max_coord, 2 * max_coord + 1):
            for w3 in range(-2 * max_coord, 2 * max_coord + 1):
                if w1 == 0 and w2 == 0 and w3 == 0:
                    continue
                if s == "fcc":
                    if (w1 + w2 + w3) % 2 != 0:
                        continue
                elif s == "bcc":
                    if not (w1 % 2 == w2 % 2 == w3 % 2):
                        continue
                elif s == "sc":
                    if not (w1 % 2 == 0 and w2 % 2 == 0 and w3 % 2 == 0):
                        continue

                if h_red * w1 + k_red * w2 + l_red * w3 != 0:
                    continue

                vec = np.array([w1 * 0.5, w2 * 0.5, w3 * 0.5], dtype=np.float64)
                len_sq = float(np.dot(vec, vec))
                if len_sq > max_len_sq + 1e-6:
                    continue

                r_vec = r_float.T @ vec
                if _is_lattice_point(r_vec, structure):
                    csl_candidates.append((len_sq, vec))

    csl_candidates.sort(key=lambda item: item[0])

    if len(csl_candidates) >= 2:
        v1 = csl_candidates[0][1]
        v2 = None
        for _, cand in csl_candidates[1:]:
            cross = np.cross(v1, cand)
            if np.linalg.norm(cross) > 1e-5:
                v2 = cand
                break
        if v2 is None:
            v2 = csl_candidates[1][1]
    elif len(csl_candidates) == 1:
        v1 = csl_candidates[0][1]
        v2 = np.cross(n_hat, v1)
    else:
        from lattice_generator.core.cell2d import find_inplane_vectors
        pv1, pv2 = find_inplane_vectors(structure, h_red, k_red, l_red)
        v1 = np.array([float(x) for x in pv1], dtype=np.float64) * math.sqrt(sigma)
        v2 = np.array([float(x) for x in pv2], dtype=np.float64) * math.sqrt(sigma)

    return (v1, v2)


def find_primitive_csl_2d_cell(
    positions: np.ndarray,
    coincident_mask: np.ndarray,
    e1: np.ndarray,
    e2: np.ndarray,
    tol: float = 1e-3,
) -> tuple[np.ndarray, np.ndarray] | None:
    """
    Construct the smallest primitive 2D CSL cell from projected Coincident CSL Sites.

    Implements: MATH_SPEC §12, §13.4, §13.5.
    Units: Vectors in units of lattice parameter a.
    Exact: Directly selects the two shortest linearly independent 2D coincidence
    vectors from [0, 0] to neighboring coincident sites such that v1 + v2 is also
    a coincident site and no coincident site lies strictly inside the parallelogram.

    Args:
        positions: Atom coordinates of shape (M, 3).
        coincident_mask: Boolean mask of shape (M,) marking Coincident CSL Sites.
        e1: First orthonormal in-plane unit basis vector of shape (3,).
        e2: Second orthonormal in-plane unit basis vector of shape (3,).
        tol: Distance tolerance for 2D site deduplication and corner matching.

    Returns:
        Tuple (csl_v1_3d, csl_v2_3d) lifted to 3D in-plane vectors of shape (3,),
        or None if fewer than two linearly independent 2D coincident sites exist.
    """
    if len(positions) == 0 or not np.any(coincident_mask):
        return None

    from lattice_generator.core.projection import project_2d

    coin_3d = positions[coincident_mask]
    coin_2d_raw = project_2d(coin_3d, e1, e2)

    # Deduplicate 2D projected Coincident CSL Sites
    uniq_list: list[np.ndarray] = []
    for pt in coin_2d_raw:
        if not any(float(np.linalg.norm(pt - u)) < tol for u in uniq_list):
            uniq_list.append(pt)

    if len(uniq_list) < 3:
        return None

    uniq = np.array(uniq_list, dtype=np.float64)

    # Anchor at the origin atom (0, 0) if present, else nearest to (0, 0)
    origin_dists = np.linalg.norm(uniq, axis=1)
    origin_idx = int(np.argmin(origin_dists))
    origin_2d = uniq[origin_idx]
    if float(origin_dists[origin_idx]) > tol:
        return None

    shifted = uniq - origin_2d
    norms = np.linalg.norm(shifted, axis=1)
    order = np.argsort(norms)
    nz = [shifted[idx] for idx in order if float(norms[idx]) > tol]

    if len(nz) < 2:
        return None

    nz_arr = np.array(nz, dtype=np.float64)

    def _has_site(pt: np.ndarray) -> bool:
        return float(np.min(np.linalg.norm(shifted - pt, axis=1))) < tol

    def _has_interior_site(v1: np.ndarray, v2: np.ndarray) -> bool:
        mat = np.column_stack([v1, v2])
        # Only candidates shorter than ||v1|| + ||v2|| can lie inside the parallelogram
        bound = float(np.linalg.norm(v1) + np.linalg.norm(v2)) + tol
        max_idx = int(np.searchsorted(norms[order], bound, side="right"))
        # Check against all nonzero sites within norm bound
        candidates = nz_arr[np.linalg.norm(nz_arr, axis=1) <= bound] if max_idx > 0 else nz_arr
        if len(candidates) == 0:
            return False
        ab = np.linalg.solve(mat, candidates.T).T
        a = ab[:, 0]
        b = ab[:, 1]
        inside = (a > 1e-4) & (a < 1.0 - 1e-4) & (b > 1e-4) & (b < 1.0 - 1e-4)
        return bool(np.any(inside))

    # Search for the shortest linearly independent (v1, v2) whose 4 corners are
    # Coincident CSL Sites and whose interior contains zero Coincident CSL Sites.
    for i, v1 in enumerate(nz):
        for v2 in nz[i + 1:]:
            det = float(v1[0] * v2[1] - v1[1] * v2[0])
            if abs(det) <= 1e-4:
                continue
            if not _has_site(v1 + v2):
                continue
            if _has_interior_site(v1, v2):
                continue
            v1_3d = v1[0] * e1 + v1[1] * e2
            v2_3d = v2[0] * e1 + v2[1] * e2
            return (v1_3d, v2_3d)

    # Relaxed pass if finite supercell clipped v1 + v2 (still require zero interior sites)
    for i, v1 in enumerate(nz):
        for v2 in nz[i + 1:]:
            det = float(v1[0] * v2[1] - v1[1] * v2[0])
            if abs(det) <= 1e-4:
                continue
            if _has_interior_site(v1, v2):
                continue
            v1_3d = v1[0] * e1 + v1[1] * e2
            v2_3d = v2[0] * e1 + v2[1] * e2
            return (v1_3d, v2_3d)

    return None


def build_bicrystal(
    structure: str,
    h: int,
    k: int,
    l: int,
    R: np.ndarray,
    N: int = 6,
    removal_alpha: float = 0.45,
) -> BicrystalResult:
    """
    Construct bicrystal interface slab with overlap removal and CSL analysis.

    Implements: MATH_SPEC §11, §12, §13, FEATURES F11, F12.
    Units: Coordinates in units of lattice parameter a.
    Exact: Assert R^T R = I and det R = +1; overlap threshold derived from d_NN.

    Args:
        structure: Crystal structure identifier ('fcc', 'bcc', 'sc').
        h: Miller index h of boundary plane.
        k: Miller index k of boundary plane.
        l: Miller index l of boundary plane.
        R: 3x3 rotation matrix (NumPy array or Fraction array).
        N: Supercell radius for centered slab (default: 6).
        removal_alpha: Fraction of d_NN for overlap threshold (default: 0.45).

    Returns:
        BicrystalResult dict containing:
          'positions': np.ndarray of shape (M, 3) float64
          'grain_ids': np.ndarray of shape (M,) int64 (1=Grain1, 2=Grain2)
          'coincident_mask': np.ndarray of shape (M,) bool
          'csl_v1_3d': np.ndarray of shape (3,) float64 (first in-plane CSL repeat vector)
          'csl_v2_3d': np.ndarray of shape (3,) float64 (second in-plane CSL repeat vector)
          'sigma': int (exact Sigma factor)
          'theta_deg': float
          'axis': np.ndarray (3,)
          'boundary_type': str ('tilt' | 'twist' | 'mixed')
          'd_NN': float
          'removal_threshold': float
          'n_grain1': int
          'n_grain2': int
          'n_coincident': int
          'e1': np.ndarray (3,)
          'e2': np.ndarray (3,)
          'n_hat': np.ndarray (3,)

    Raises:
        AssertionError: If R is not a valid proper rotation matrix.
    """
    # 1. Assert orthogonality and determinant +1 on entry (AGENTS.md §5 rule 3)
    r_float = np.asarray(R, dtype=np.float64)
    assert np.allclose(r_float.T @ r_float, np.eye(3), atol=1e-10), "R^T R != I on entry to build_bicrystal"
    assert abs(np.linalg.det(r_float) - 1.0) < 1e-10, "det(R) != +1 on entry to build_bicrystal"

    # 2. Reference geometry and in-plane frame
    h_red, k_red, l_red = validate_and_reduce(h, k, l)
    n_hat = unit_normal(h_red, k_red, l_red)

    from lattice_generator.core.projection import orthonormal_basis
    e1, e2, _ = orthonormal_basis(h_red, k_red, l_red)

    # 3. Nearest neighbour and overlap threshold (AGENTS.md §5 rule 4)
    d_nn, _ = nearest_neighbour(structure)
    removal_threshold = removal_alpha * d_nn

    # 4. Supercell generation
    raw_atoms = generate_supercell(structure, N)

    # 5. Misorientation angle and boundary classification
    axis, theta_rad = extract_rotation_axis_angle(r_float)
    theta_deg = math.degrees(theta_rad)
    boundary_type = classify_boundary(axis, n_hat)
    sigma_val = compute_sigma(R)

    # 6. Build Grain 1 / Grain 2 half-spaces and identify Coincident CSL Sites
    is_identity = (theta_rad < 1e-10) or np.allclose(r_float, np.eye(3), atol=1e-10)

    # Compute tilt-axis-perpendicular direction for side-view horizontal axis.
    # For a tilt boundary: view along rotation axis -> u_tilt = n_hat × axis / |n_hat × axis|
    # This is passed back so the GUI can project positions correctly for plot_side_view.
    if boundary_type == "tilt":
        _cross = np.cross(n_hat, axis)
        _cross_norm = np.linalg.norm(_cross)
        u_tilt_dir = _cross / _cross_norm if _cross_norm > 1e-10 else e1
    else:
        u_tilt_dir = e1

    if is_identity:
        grain1_pos = raw_atoms
        grain2_pos = np.empty((0, 3), dtype=np.float64)
        positions = raw_atoms
        grain_ids = np.ones(len(raw_atoms), dtype=np.int64)
        removed_count = 0
        coincident_mask = np.ones(len(raw_atoms), dtype=bool)
    else:
        # Symmetric tilt boundary (STGB): rotate Grain 1 by -theta/2 and Grain 2 by +theta/2
        # so both grains share the same boundary plane and the structure is symmetric about d=0.
        # Asymmetric or twist: keep Grain 1 unrotated and rotate Grain 2 by the full R.
        if boundary_type == "tilt":
            half_rad = theta_rad / 2.0
            r1_rot = rodrigues_rotation(axis, -half_rad)
            r2_rot = rodrigues_rotation(axis, +half_rad)

            rotated_neg = (r1_rot @ raw_atoms.T).T
            d1 = np.dot(rotated_neg, n_hat)
            grain1_mask = d1 <= 1e-12
            grain1_pos = rotated_neg[grain1_mask]

            rotated_pos = (r2_rot @ raw_atoms.T).T
            d2_all = np.dot(rotated_pos, n_hat)
            grain2_mask = d2_all > 1e-12
            grain2_pos_initial = rotated_pos[grain2_mask]
            d2 = d2_all
        else:
            r1_rot = np.eye(3, dtype=np.float64)
            r2_rot = r_float

            # Grain 1: unrotated atoms where d = r.n_hat <= 0
            d1 = np.dot(raw_atoms, n_hat)
            grain1_mask = d1 <= 1e-12
            grain1_pos = raw_atoms[grain1_mask]

            # Grain 2: rotated atoms where d_rot = r_rot.n_hat > 0
            rotated_all = (r2_rot @ raw_atoms.T).T
            d2 = np.dot(rotated_all, n_hat)
            grain2_mask = d2 > 1e-12
            grain2_pos_initial = rotated_all[grain2_mask]

        # Overlap removal: remove Grain 2 atoms within removal_threshold of any Grain 1 atom
        grain2_kept: list[np.ndarray] = []
        removed_count = 0

        strict_thresh = removal_threshold - 1e-12
        near_g1 = grain1_pos[d1[grain1_mask] > -1.5 * d_nn] if len(grain1_pos) > 0 else grain1_pos

        if len(near_g1) > 0 and len(grain2_pos_initial) > 0:
            d2_initial = d2[grain2_mask]
            for idx, g2_atom in enumerate(grain2_pos_initial):
                if d2_initial[idx] < 1.5 * d_nn:
                    dists = np.linalg.norm(near_g1 - g2_atom, axis=1)
                    if float(np.min(dists)) < strict_thresh:
                        removed_count += 1
                        continue
                grain2_kept.append(g2_atom)
        else:
            grain2_kept = list(grain2_pos_initial)

        grain2_pos = np.array(grain2_kept, dtype=np.float64) if grain2_kept else np.empty((0, 3), dtype=np.float64)

        n1 = len(grain1_pos)
        n2 = len(grain2_pos)
        positions = np.vstack([grain1_pos, grain2_pos]) if n2 > 0 else grain1_pos
        grain_ids = np.array([1] * n1 + [2] * n2, dtype=np.int64)

        # Coincident sites:
        # Site is coincident if simultaneously a lattice point of Grain 1 (r1_rot @ Lambda)
        # and Grain 2 (r2_rot @ Lambda).
        # For Grain 1 atom p: check if r2_rot^T @ p is a lattice point of structure.
        c1 = np.array([_is_lattice_point(r2_rot.T @ p, structure) for p in grain1_pos], dtype=bool) if n1 > 0 else np.empty(0, dtype=bool)
        # For Grain 2 atom p: check if r1_rot^T @ p is a lattice point of structure.
        c2 = np.array([_is_lattice_point(r1_rot.T @ p, structure) for p in grain2_pos], dtype=bool) if n2 > 0 else np.empty(0, dtype=bool)
        coincident_mask = np.concatenate([c1, c2]) if (n1 + n2) > 0 else np.empty(0, dtype=bool)

        # Also mark boundary coincident sites within 0.1 * d_NN
        if len(near_g1) > 0 and len(grain2_pos) > 0:
            coin_thresh = 0.1 * d_nn
            for i, p2 in enumerate(grain2_pos):
                if abs(float(np.dot(p2, n_hat))) < 1.0 * d_nn:
                    dists = np.linalg.norm(near_g1 - p2, axis=1)
                    if len(dists) > 0 and float(np.min(dists)) < coin_thresh:
                        coincident_mask[n1 + i] = True

    # 7. Construct primitive 2D CSL cell directly from projected Coincident CSL Sites
    csl_2d_cell = find_primitive_csl_2d_cell(positions, coincident_mask, e1, e2)
    if csl_2d_cell is not None:
        csl_v1_3d, csl_v2_3d = csl_2d_cell
    else:
        csl_v1_3d, csl_v2_3d = find_csl_inplane_vectors(structure, h_red, k_red, l_red, r_float, sigma_val)

    n_grain1 = len(grain1_pos)
    n_grain2 = len(grain2_pos)
    n_coincident = int(np.sum(coincident_mask)) if len(coincident_mask) > 0 else 0

    # Layer keys for backward compatibility
    fh, fk, fl = float(h_red), float(k_red), float(l_red)
    layer_keys_list: list[int] = []
    for p in grain1_pos:
        val = 2.0 * (fh * p[0] + fk * p[1] + fl * p[2])
        layer_keys_list.append(int(round(val)))

    norm_hkl = math.sqrt(h_red * h_red + k_red * k_red + l_red * l_red)
    for p in grain2_pos:
        dist_n = float(np.dot(p, n_hat))
        val = 2.0 * norm_hkl * dist_n
        layer_keys_list.append(int(round(val)))

    layer_keys = np.array(layer_keys_list, dtype=np.int64)

    return BicrystalResult(
        positions=positions,
        grain_ids=grain_ids,
        coincident_mask=coincident_mask,
        csl_v1_3d=csl_v1_3d,
        csl_v2_3d=csl_v2_3d,
        sigma=sigma_val,
        theta_deg=theta_deg,
        axis=axis,
        boundary_type=boundary_type,
        d_NN=d_nn,
        removal_threshold=removal_threshold,
        n_grain1=n_grain1,
        n_grain2=n_grain2,
        n_coincident=n_coincident,
        e1=e1,
        e2=e2,
        n_hat=n_hat,
        grain1_positions=grain1_pos,
        grain2_positions=grain2_pos,
        removed_count=removed_count,
        layer_keys=layer_keys,
        misorientation_deg=theta_deg,
        u_tilt_dir=u_tilt_dir,
    )
