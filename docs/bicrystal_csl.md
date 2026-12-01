# Specification: Bicrystals, Rodrigues Rotations, and Coincidence Site Lattices (CSL)

## 1. Overview
Bicrystals model planar grain boundary interfaces formed by joining two misoriented semi-infinite crystal grains.
This specification details proper 3D rotation representations, exact CSL $\Sigma$-factor computation, half-space geometry generation, atom overlap removal, coincident site identification, and in-plane CSL cell vector enumeration.

---

## 2. Proper 3D Rotations

### 2.1 Rodrigues Rotation Formula
For a unit rotation axis $\hat{k} = (\hat{k}_x, \hat{k}_y, \hat{k}_z)^T$ and misorientation angle $\theta$:
$$R = I \cos\theta + (1 - \cos\theta)(\hat{k} \otimes \hat{k}) + \sin\theta\, K$$
where $K$ is the skew-symmetric cross-product matrix:
$$K = \begin{pmatrix} 0 & -\hat{k}_z & \hat{k}_y \\ \hat{k}_z & 0 & -\hat{k}_x \\ -\hat{k}_y & \hat{k}_x & 0 \end{pmatrix}$$
Every rotation matrix satisfies:
$$R^T R = I, \quad \det R = +1$$

### 2.2 Boundary Classification
Given rotation axis $\hat{k}$ and boundary plane normal $\hat{n}$:
- **Tilt boundary:** $\hat{k} \cdot \hat{n} = 0$ (rotation axis lies within the boundary plane).
- **Twist boundary:** $|\hat{k} \cdot \hat{n}| = 1$ (rotation axis is normal to the boundary plane).
- **Mixed boundary:** $0 < |\hat{k} \cdot \hat{n}| < 1$.

---

## 3. Coincidence Site Lattice (CSL) & Sigma ($\Sigma$) Factor

### 3.1 Exact Sigma Algorithm
Given rotation matrix $R$:
1. Convert each matrix entry $R_{ij}$ to an exact fraction $\frac{p_{ij}}{q_{ij}}$.
2. Compute the least common multiple of all denominators:
   $$q = \operatorname{lcm}(q_{11}, q_{12}, \dots, q_{33})$$
3. Form the integer matrix $A = q \cdot R$.
4. Compute the greatest common divisor of all entries of $A$:
   $$g = \operatorname{gcd}(|A_{11}|, |A_{12}|, \dots, |A_{33}|)$$
5. Form $\Sigma_0 = q / g$.
6. For cubic lattices, strip powers of 2 (2-adic reduction):
   $$\text{while } \Sigma_0 \equiv 0 \pmod 2: \quad \Sigma_0 \leftarrow \Sigma_0 / 2$$
   The resulting odd integer is $\Sigma$.

### 3.2 Coincident Site Density & CSL 2D Cell
- Coincident site fraction: $f_{\text{CSL}} = \frac{1}{\Sigma}$.
- CSL unit cell area: $A_{\text{CSL}} = \Sigma \cdot A_{2D}$.
- **CSL In-Plane Repeat Vectors:**
  For the 2D plan view, construct the smallest primitive 2D CSL unit cell $(v_{1,\text{csl}}, v_{2,\text{csl}})$ directly from the projected 2D Coincident CSL Sites in the $(e_1, e_2)$ plane: pick the two shortest linearly independent vectors from $[0, 0]$ to neighboring Coincident CSL Sites such that $v_{1,\text{csl}} + v_{2,\text{csl}}$ is also a Coincident CSL Site and no Coincident CSL Site lies strictly inside the open parallelogram $\{(a v_{1,\text{csl}} + b v_{2,\text{csl}}) : 0 < a, b < 1\}$. Fall back to enumerating Grain 1 in-plane lattice vectors $w$ with $R^T w \in \Lambda_1$ and $\|w\|^2 \le 2\Sigma$ when fewer than two linearly independent 2D coincident sites exist.

---

## 4. Bicrystal Construction Algorithm

1. **Grain 1 Generation:** Centered supercell $N \times N \times N$. Retain atoms where the physical signed distance:
   $$d = r \cdot \hat{n} \le 0$$
2. **Grain 2 Generation:** Same supercell, rotate all positions $r' = R r$, retain atoms with:
   $$d = r' \cdot \hat{n} > 0$$
3. **Overlap Removal:** For each Grain 2 atom $r'_j$, compute distance to all Grain 1 atoms. If:
   $$\min_i \|r'_j - r_i\| < \alpha \cdot d_{\text{NN}}$$
   (default $\alpha = 0.45$), atom $r'_j$ is removed as an overlap site.
4. **Coincident Sites:** Identify Grain 2 atoms within $0.1 \cdot d_{\text{NN}}$ of Grain 1 lattice sites.
