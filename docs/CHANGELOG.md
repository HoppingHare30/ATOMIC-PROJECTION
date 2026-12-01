# CHANGELOG — Ground-Up Rebuild of Lattice Generator

All professor-reported mathematical discrepancies, visualization defects, and missing crystallographic checks have been methodically resolved.

---

## 1. Documentation & Mathematical Specifications (Step 0)
- **`docs/AUDIT.md`**: Comprehensive audit documenting exact root causes for:
  - Stacking sequence truncation and edge offset splitting.
  - Bicrystal overlap removal using arbitrary float tolerances.
  - Absence of CSL in-plane repeat vectors and coincidence site masks.
  - Absence of projected crystal axes, origin marker, and scale bar in plan-view plots.
  - Lack of exact rational self-consistency checks on 2D primitive cells.
- **`docs/SOURCE_OF_TRUTH.md`**: Authoritative mathematical conventions:
  - $a=1$ internally.
  - Exact rational arithmetic policy (`fractions.Fraction` for layer indices, offsets, CSL entries).
  - Parity extinction rules: FCC sum-even ($w_1+w_2+w_3 \equiv 0 \pmod 2$), BCC same parity ($w_1 \equiv w_2 \equiv w_3 \pmod 2$).
- **Mathematical Specification Docs**:
  - `docs/projection.md`: Exact projection geometry, orthonormal basis, and signed distance.
  - `docs/stacking.md`: Stacking period determination via in-plane offset equivalence classes.
  - `docs/primitive_cell.md`: 2D primitive cell basis and exact area-density reciprocal consistency.
  - `docs/bicrystal_csl.md`: Interface geometry, overlap removal, CSL $\Sigma$ computation, and coincident sublattice detection.
  - `docs/axes.md`: Cubic crystal axis projection and plan-view annotations.

---

## 2. Core Stacking Engine Overhaul (Fix 1)
- **Module**: `lattice_generator/core/layers.py`
- **Functions Added/Modified**:
  - `stacking_period(structure, h, k, l)`:
    - Generates expanded bulk supercell ($R=5$) to prevent boundary truncation.
    - Solves normal equations in exact `Fraction` for in-plane coordinates $p = s_1 v_1 + s_2 v_2$.
    - Reduces offsets $s_k = s - \lfloor s \rfloor \in [0, 1)$ with lattice wrap tolerance `Fraction(1, 1000)` to eliminate numerical noise near unit cell boundaries.
    - Identifies unique layer offset classes ('A', 'B', 'C', ...) and extracts the fundamental repeating period string and period length.
  - `stacking_sequence(layer_dict, atoms, v1_3d, v2_3d, ...)`:
    - Preserves consistent global layer labelling aligned with the intrinsic stacking period.
- **Test Suite**: Created `tests/test_stacking.py` verifying:
  - FCC (111) $\to$ "ABC", period 3
  - FCC (100) $\to$ "AB", period 2
  - FCC (110) $\to$ "AB", period 2
  - BCC (110) $\to$ "AB", period 2
  - BCC (100) $\to$ "AB", period 2
  - BCC (111) $\to$ "ABC", period 3

---

## 3. Plan View Crystallographic Reference Annotations (Fix 2)
- **Module**: `lattice_generator/core/projection.py`
  - Added `crystal_axis_projections(h, k, l)`:
    - Computes in-plane 2D projections of $[100]$, $[010]$, and $[001]$ cubic axes onto $(e_1, e_2)$.
    - Determines crystallographic direction names for the horizontal ($u$) and vertical ($v$) axes.
- **Module**: `lattice_generator/viz/plot_2d.py`
  - Enhanced `plot_plan_view`:
    - Projected crystal axis direction arrows with labels (`[100]`, `[010]`, `[001]`).
    - Horizontal and vertical axis labels indicating crystallographic $[uvw]$ directions.
    - Origin atom marked with a distinct gold star (`*`).
    - Primitive 2D cell edges labelled with measured dimensions ($|v_1|a$, $|v_2|a$).
    - Top-left metadata box showing $(hkl)$, $d_{hkl}$, and $\rho_{hkl}$.
    - Lower-right physical scale bar ($1.0a$).

---

## 4. Primitive Cell Exact Rational Self-Check (Fix 3)
- **Module**: `lattice_generator/core/cell2d.py`
  - Added `primitive_cell_selfcheck(structure, h, k, l)`:
    - Verifies exact algebraic identity: $\rho^2 \cdot A^2 = 1$ in `Fraction` arithmetic.
    - Verifies volumetric density identity: $\rho \cdot d_{\text{true}} = \rho_{\text{vol}}$ ($4.0$ for FCC, $2.0$ for BCC).
    - Asserts that all projected atomic positions lie within $10^{-6}$ of 2D lattice points.
- **Module**: `lattice_generator/core/density.py`
  - Added `true_interplanar_spacing` alias.
- **Test Suite**: Created `tests/test_primitive_cell.py` validating self-checks across:
  - FCC (111), FCC (100), FCC (110)
  - BCC (110), BCC (100), BCC (111)

---

## 5. Bicrystal Engine & CSL Sublattice Overhaul (Fix 4)
- **Module**: `lattice_generator/core/bicrystal.py`
  - Complete rewrite of `build_bicrystal(structure, h, k, l, R, N=6, removal_alpha=0.45)`:
    - Strict assertions on entry: $R^T R = I$ and $\det R = +1$ within $10^{-10}$.
    - Partitioning: Grain 1 ($d = r \cdot \hat{n} \le 0$) and Grain 2 ($d_{rot} = (R r) \cdot \hat{n} > 0$).
    - Overlap removal: Any Grain 2 atom with minimum distance to Grain 1 $< \alpha \cdot d_{\text{NN}}$ is removed.
    - 3D Coincident Site Lattice detection: Every atom is checked against the coincidence condition ($r_2 \in \Lambda_1$ and $R^{-1} r_1 \in \Lambda_1$) using exact crystal parity rules. Coincident fraction rigorously converges to $\approx 1/\Sigma$ for large $N$.
    - Added `find_csl_inplane_vectors`: Computes the two shortest linearly independent in-plane vectors $w$ such that $R w \in \Lambda_1$ up to $\|w\|^2 \le 2\Sigma$.
    - Returns structured `BicrystalResult` (dict + attribute accessible) with keys:
      `positions`, `grain_ids`, `coincident_mask`, `csl_v1_3d`, `csl_v2_3d`, `sigma`, `theta_deg`, `axis`, `boundary_type`, `d_NN`, `removal_threshold`, `n_grain1`, `n_grain2`, `n_coincident`, `e1`, `e2`, `n_hat`.
- **Module**: `lattice_generator/viz/plot_2d.py`
  - Draws CSL 2D unit cell in RED dashed lines (`linestyle="--"`).
  - Adds upper-right summary box displaying $\Sigma$, misorientation angle/axis, boundary type, and CSL density ($1/\Sigma$).
- **Test Suite**: Created `tests/test_bicrystal_csl.py` testing:
  - $\Sigma 5$ twist on (001) ($\Sigma=5$, twist, $36.87^\circ$)
  - $\Sigma 3$ twist on (111) ($\Sigma=3$, twist, $60.00^\circ$)
  - $\Sigma 5$ tilt on (001) ($\Sigma=5$, tilt, $36.87^\circ$)
  - Coincident fraction $\approx 1/\Sigma$ convergence.

---

## 6. Sample Figures Generation (Fix 5)
- **Module**: `scripts/generate_figures.py`
  - Programmatically generates 5 high-resolution publication PNGs at 300 DPI:
    1. `figures/fcc_111.png`
    2. `figures/fcc_100.png`
    3. `figures/bcc_110.png`
    4. `figures/sigma5_bicrystal.png`
    5. `figures/sigma3_bicrystal.png`

---

## 7. GUI Integration (Fix 6)
- **Module**: `lattice_generator/gui/app.py`
  - Updated `recompute()`:
    - Imports and evaluates `stacking_period`.
    - Proposes and projects crystal axes for directional annotations.
    - Projects `csl_v1_3d` and `csl_v2_3d` into in-plane $(u, v)$ coordinates.
    - Passes coincident site mask, CSL vectors, and misorientation metadata to `plot_plan_view`.
    - Updates Calculated Metrics display with exact stacking period, formula spacing, and true interplanar spacing.
