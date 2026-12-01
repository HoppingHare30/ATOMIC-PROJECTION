# SOURCE OF TRUTH — Lattice Generator

> **Authoritative Specification and Engineering Constitution**
> This file defines canonical conventions, mathematical ground truths, and the project status log.

---

## 1. Non-Negotiable Mathematical Conventions

1. **Lattice parameter normalization:**
   $a = 1$ internally across all modules. All lengths are measured in units of $a$, areas in $a^2$, volume in $a^3$, densities in $a^{-2}$ or $a^{-3}$. Physical dimension scaling is applied only at user export boundaries.
2. **Fractional vs. Float coordinates:**
   - Atomic basis positions and supercell coordinates are represented as exact `fractions.Fraction` 3-tuples.
   - Float coordinates (`numpy.float64`) are strictly permitted only for final rendering, matplotlib plotting, and visualization.
3. **Layer Key Definition:**
   - Discrete layer key is the exact integer:
     $$\text{key} = 2(h x + k y + l z) \in \mathbb{Z}$$
   - Plane membership and layer grouping must never use floating-point comparisons or tolerances.
4. **Stacking Sequence by In-Plane Offset Class:**
   - Stacking sequence is assigned by the 2D in-plane offset class $(s_1 \pmod 1, s_2 \pmod 1)$ relative to the 2D primitive basis vectors $(v_1, v_2)$, never by layer index.
   - Wrap-around tolerance for rational modulo reduction:
     $$\text{If } s_{\text{mod}} > \text{Fraction}(999, 1000) \implies s_{\text{mod}} = \text{Fraction}(0, 1)$$
5. **Volume Densities (atoms per $a^3$):**
   - FCC: $\rho_V = 4$
   - BCC: $\rho_V = 2$
   - SC: $\rho_V = 1$
6. **Rodrigues Rotation Formula:**
   $$R_{ij} = \cos(\theta)\delta_{ij} + (1 - \cos(\theta))k_i k_j - \sin(\theta)\varepsilon_{ijk}k_k$$
   In matrix notation:
   $$R = I \cos\theta + (1 - \cos\theta)(\hat{k} \otimes \hat{k}) + \sin\theta\, K, \quad K = \operatorname{skew}(\hat{k})$$
   $R^T R = I$ and $\det R = +1$ must be asserted on entry and exit.
7. **CSL Sigma Definition:**
   $\Sigma$ is the smallest odd positive integer such that $\Sigma \cdot R$ is an integer matrix for cubic lattices (obtained by clearing denominators via LCM, dividing by GCD, and stripping factors of 2).

---

## 2. Canonical Reference Values

### 2.1 Nearest-Neighbor Distances & Coordination Numbers
| Structure | $d_{\text{NN}}$ | Coordination Number (CN) |
|:---:|:---:|:---:|
| FCC | $a / \sqrt{2} \approx 0.70710678$ | 12 |
| BCC | $a \sqrt{3} / 2 \approx 0.86602540$ | 8 |

### 2.2 Canonical Plane Metrics
| Structure | Plane $(hkl)$ | Interplanar Spacing $d_{\text{true}}$ | Planar Density $\rho$ | $A_{2D}$ | $\rho \cdot d_{\text{true}}$ |
|:---:|:---:|:---:|:---:|:---:|:---:|
| FCC | (111) | $a / \sqrt{3}$ | $4 / \sqrt{3}$ | $\sqrt{3} / 4$ | 4 |
| FCC | (100) | $a / 2$ | 2 | $1/2$ | 4 |
| FCC | (110) | $a / (2\sqrt{2})$ | $\sqrt{2}$ | $1 / \sqrt{2}$ | 4 |
| BCC | (110) | $a / \sqrt{2}$ | $\sqrt{2}$ | $1 / \sqrt{2}$ | 2 |
| BCC | (100) | $a / 2$ | 1 | 1 | 2 |
| BCC | (111) | $a / (2\sqrt{3})$ | $1 / \sqrt{3}$ | $\sqrt{3}$ | 2 |

### 2.3 Stacking Periods
- FCC (111): Period `'ABC'`, length 3
- FCC (100): Period `'AB'`, length 2
- FCC (110): Period `'AB'`, length 2
- BCC (110): Period `'AB'`, length 2
- BCC (100): Period `'AB'`, length 2
- BCC (111): Period `'ABC'`, length 3

### 2.4 CSL Boundary Presets
- $\Sigma 3$ (60.00° / [111]): $R = \frac{1}{3}\begin{pmatrix} 2 & -1 & 2 \\ 2 & 2 & -1 \\ -1 & 2 & 2 \end{pmatrix}$
- $\Sigma 5$ (36.87° / [001]): $R = \frac{1}{5}\begin{pmatrix} 4 & -3 & 0 \\ 3 & 4 & 0 \\ 0 & 0 & 5 \end{pmatrix}$
- $\Sigma 5$ (36.87° / [100]): $R = \frac{1}{5}\begin{pmatrix} 5 & 0 & 0 \\ 0 & 4 & -3 \\ 0 & 3 & 4 \end{pmatrix}$
- $\Sigma 7$ (38.21° / [111]): $\Sigma = 7$
- $\Sigma 9$ (38.94° / [110]): $\Sigma = 9$
- $\Sigma 11$ (50.48° / [110]): $\Sigma = 11$

---

## 3. Architecture & Boundary Enforcements

- `core/`: Pure mathematics only. Imports `numpy`, `fractions`, `math`, `typing`. **Zero** imports of `matplotlib` or `PySide6`.
- `viz/`: Visualization logic using `matplotlib`. Imports `core/`. **Zero** imports of `PySide6`.
- `export/`: Data output (`csv`, `xyz`, `json`, `png`, `svg`).
- `gui/`: Thin user interface using `PySide6`. No heavy mathematical calculations.
- `tests/`: Automated test suite with `pytest` and `hypothesis`.

---

## 4. Status Log

### Status Log Entry: 2026-11-15 (Ground-Up Rebuild)
- Audit completed: `docs/AUDIT.md`, `docs/SOURCE_OF_TRUTH.md`, and technical specifications (`projection.md`, `stacking.md`, `primitive_cell.md`, `bicrystal_csl.md`, `axes.md`) established.
- Ground-up rebuild initiated across `core/layers.py`, `core/projection.py`, `core/cell2d.py`, `core/bicrystal.py`, `viz/plot_2d.py`, and test suites.
