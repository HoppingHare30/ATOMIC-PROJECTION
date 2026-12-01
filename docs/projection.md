# Specification: Crystallographic Plane Projection

## 1. Overview
This module governs the orthogonal projection of 3D crystal lattices onto arbitrary $(hkl)$ Miller planes.
It defines exact signed distance calculations, orthonormal in-plane frames $(e_1, e_2, \hat{n})$, and planar coordinate transformations.

---

## 2. Mathematical Formalism

### 2.1 Miller Indices Reduction & Normal Vector
Given integer indices $(h, k, l) \neq (0, 0, 0)$:
$$g = \gcd(|h|, |k|, |l|), \quad (h_{\text{red}}, k_{\text{red}}, l_{\text{red}}) = (h/g, k/g, l/g)$$
If $h_{\text{red}} < 0$, or ($h_{\text{red}}=0$ and $k_{\text{red}} < 0$), or ($h_{\text{red}}=k_{\text{red}}=0$ and $l_{\text{red}} < 0$), the signs can be canonically oriented if desired, though antipodal planes $(-h, -k, -l)$ describe opposite normal directions.
The unit normal $\hat{n}$ is:
$$\hat{n} = \frac{h_{\text{red}} \hat{x} + k_{\text{red}} \hat{y} + l_{\text{red}} \hat{z}}{\sqrt{h_{\text{red}}^2 + k_{\text{red}}^2 + l_{\text{red}}^2}}$$

### 2.2 Exact Un-normalized Signed Distance
For an atomic site $r = (x, y, z)$ given in units of $a$ with exact `Fraction` coordinates:
$$d' = h x + k y + l z \in \mathbb{Q}$$
The discrete layer key is given by:
$$\text{key} = 2 d' = 2(hx + ky + lz) \in \mathbb{Z}$$
For FCC ($2r \in \mathbb{Z}^3$, $\sum 2r_i \equiv 0 \pmod 2$) and BCC ($2r \in \mathbb{Z}^3$, $2r_1 \equiv 2r_2 \equiv 2r_3 \pmod 2$), $2d'$ is guaranteed to be an integer.

### 2.3 Orthonormal In-Plane Basis $(e_1, e_2)$
To avoid numerical instability, select a non-parallel trial vector $t$ along the Cartesian axis corresponding to the smallest absolute component of $\hat{n}$:
$$t = \begin{cases}
(1, 0, 0)^T & \text{if } |\hat{n}_x| \le |\hat{n}_y| \text{ and } |\hat{n}_x| \le |\hat{n}_z| \\
(0, 1, 0)^T & \text{elif } |\hat{n}_y| \le |\hat{n}_z| \\
(0, 0, 1)^T & \text{otherwise}
\end{cases}$$
Gram-Schmidt orthogonalization yields $e_1$:
$$e_1 = \frac{t - (t \cdot \hat{n})\hat{n}}{\|t - (t \cdot \hat{n})\hat{n}\|}$$
The right-handed basis is completed by:
$$e_2 = \hat{n} \times e_1$$
This guarantees:
$$e_1 \cdot e_1 = 1, \quad e_2 \cdot e_2 = 1, \quad e_1 \cdot e_2 = 0, \quad e_1 \times e_2 = \hat{n}$$

### 2.4 Planar Projection
Every atomic coordinate $r \in \mathbb{R}^3$ projects onto $(u, v) \in \mathbb{R}^2$ via:
$$u = r \cdot e_1, \quad v = r \cdot e_2$$
Physical perpendicular distance from the reference plane $d = 0$ is:
$$d = r \cdot \hat{n} = \frac{\text{key}}{2\sqrt{h^2 + k^2 + l^2}}$$
