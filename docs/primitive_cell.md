# Specification: 2D Primitive Unit Cell and Self-Consistency Check

## 1. Overview
Every crystallographic plane $(hkl)$ in a 3D Bravais lattice forms a 2D planar lattice.
This specification details the extraction of the shortest independent basis vectors $(v_1, v_2)$, Minkowski-Gauss reduction, 2D unit cell area computation, and the exact self-consistency relation $\rho \cdot d_{\text{true}} = \rho_V$.

---

## 2. In-Plane Basis Extraction & Minkowski-Gauss Reduction

### 2.1 Integer Parity Constraints
In-plane lattice vectors $v = \frac{1}{2}(w_1, w_2, w_3)^T$ with $w_i \in \mathbb{Z}$ must satisfy perpendicularity to $(h, k, l)$:
$$h w_1 + k w_2 + l w_3 = 0$$
and structure-specific parity rules:
- **SC:** $w_1, w_2, w_3$ all even ($w_i \equiv 0 \pmod 2$).
- **FCC:** $(w_1 + w_2 + w_3) \equiv 0 \pmod 2$ (sum-even).
- **BCC:** $w_1 \equiv w_2 \equiv w_3 \pmod 2$ (all same parity).

### 2.2 Minkowski-Gauss 2D Lattice Reduction
Given two initial independent vectors $v_1, v_2$:
1. If $\|v_2\|^2 < \|v_1\|^2$, swap $(v_1, v_2)$.
2. Compute the projection factor $\mu = \frac{v_1 \cdot v_2}{\|v_1\|^2}$.
3. Shift $\mu$ into $(-1/2, 1/2]$:
   $$n = \left\lceil \mu - \frac{1}{2} \right\rceil, \quad v_2 \leftarrow v_2 - n v_1$$
4. If $\|v_2\|^2 < \|v_1\|^2$, repeat step 1; otherwise terminate.

The resulting basis satisfies $\|v_1\| \le \|v_2\|$ and $|\cos\theta| \le \frac{1}{2} \frac{\|v_1\|}{\|v_2\|}$.

---

## 3. Cell Area and Planar Density Self-Consistency

### 3.1 2D Primitive Cell Area
The cell area in units of $a^2$ is:
$$A_{2D} = \|v_1 \times v_2\| = \sqrt{(v_1 \cdot v_1)(v_2 \cdot v_2) - (v_1 \cdot v_2)^2}$$
In exact rational arithmetic:
$$A^2_{2D} = (v_1 \cdot v_1)(v_2 \cdot v_2) - (v_1 \cdot v_2)^2 \in \mathbb{Q}$$

### 3.2 Planar Density and True Interplanar Spacing
Planar density $\rho$ is the number of atoms per unit area in a single plane:
$$\rho = \frac{1}{A_{2D}}$$
Consequently, in exact arithmetic:
$$A^2_{2D} \cdot \rho^2 = 1$$

The 3D volumetric density $\rho_V$ is related to planar density and the true physical interplanar spacing $d_{\text{true}}$ by:
$$\rho_V = \rho \cdot d_{\text{true}}$$
where:
$$\rho_V = \begin{cases} 4 & \text{for FCC} \\ 2 & \text{for BCC} \\ 1 & \text{for SC} \end{cases}$$
The self-check function `primitive_cell_selfcheck(structure, h, k, l)` enforces $|\rho \cdot d_{\text{true}} - \rho_V| < 10^{-10}$.
