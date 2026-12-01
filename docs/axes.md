# Specification: Crystallographic Reference Axes and Planar Annotation

## 1. Overview
Planar projections require clear crystallographic orientation markers so that the user immediately knows how the in-plane axes $(u, v)$ relate to the conventional cubic lattice directions $[100]$, $[010]$, and $[001]$.

---

## 2. Reference Axis Projections

### 2.1 Cubic Axes Projection
The conventional cubic crystal axes are the unit vectors:
$$c_1 = [1, 0, 0]^T, \quad c_2 = [0, 1, 0]^T, \quad c_3 = [0, 0, 1]^T$$
Given the orthonormal in-plane basis vectors $e_1, e_2$ and normal $\hat{n}$:
For each cubic axis $c_i$:
1. Check parallelism to normal: if $|c_i \cdot \hat{n}| > 1 - 10^{-10}$, the projection is $(0, 0)$ and it is marked as `'normal to plane'`.
2. Otherwise, project into the 2D frame:
   $$u_i = c_i \cdot e_1, \quad v_i = c_i \cdot e_2$$
   The resulting tuple $(u_i, v_i)$ is recorded.

### 2.2 Direction Strings for Orthonormal In-Plane Axes $(u, v)$
Given reduced plane indices $n = (h, k, l)$ and the trial axis $t$ along the smallest-magnitude component of $n$ (matching `orthonormal_basis`):
1. The exact integer direction parallel to $+e_1$ (the horizontal $+u$ screen direction) is:
   $$u_{\text{raw}} = (h^2 + k^2 + l^2)\,t - (t \cdot n)\,n$$
   reduced by dividing by $\gcd(|u_x|, |u_y|, |u_z|)$ to obtain minimal integers $u_{\text{int}} = [u_x, u_y, u_z]$.
2. The exact integer direction parallel to $+e_2 = \hat{n} \times e_1$ (the vertical $+v$ screen direction, orthogonal to both $n$ and $u_{\text{int}}$) is:
   $$v_{\text{raw}} = n \times u_{\text{int}}$$
   reduced by dividing by $\gcd(|v_x|, |v_y|, |v_z|)$ to obtain minimal integers $v_{\text{int}} = [v_x, v_y, v_z]$.
3. Negative components are formatted with overbars: e.g. for $(1\,1\,1)$, $u_{\text{int}} = [2\bar{1}\bar{1}]$ and $v_{\text{int}} = [01\bar{1}]$.
4. The plan-view axis labels are formatted as:
   $$r"\$u\$ \text{ along } [u_x u_y u_z] \ (a)", \qquad r"\$v\$ \text{ along } [v_x v_y v_z] \ (a)"$$

---

## 3. Plan View Annotations

### 3.1 Crystal Axes Arrows
Draw arrows for $[100]$, $[010]$, $[001]$ using Matplotlib's `ax.annotate` with `arrowprops` from a corner of the plot or a designated reference inset, labeling each arrow with its direction string.

### 3.2 Origin Atom Marker
Identify the atom whose projected coordinates $(u, v)$ have minimal Euclidean distance $\sqrt{u^2 + v^2}$ to the origin.
Mark this atom prominently with a gold star marker ($\star$).

### 3.3 2D Cell Vectors & Labels
Draw the 2D primitive unit cell parallelogram and annotate the edge vectors $v_1, v_2$ with their $[uvw]$ indices and lengths.

### 3.4 Metadata Box & Scale Bar
Include a formatted text box containing:
- Plane: $(hkl)$
- Formula spacing: $d_{\text{formula}}$
- True spacing: $d_{\text{true}}$
- Planar density: $\rho_{hkl}$
Add a physical scale bar of length $1.0a$ in the lower-right quadrant.
