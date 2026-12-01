# Specification: Atomic Layering and Stacking Sequence

## 1. Overview
Crystalline planes pack in discrete, periodic layers along the plane normal $\hat{n}$.
This specification defines exact layer assignment via integer keys and the determination of the repeating stacking sequence ('A', 'B', 'C', ...) via in-plane offset equivalence classes.

---

## 2. Layer Assignment

### 2.1 Integer Layer Key
Because all atomic positions in FCC, BCC, and SC lattices lie on fractional coordinates with denominators dividing 2, we define the integer key:
$$\text{key} = 2(hx + ky + lz) \in \mathbb{Z}$$
Every atom in the supercell is uniquely and exactly assigned to a plane labeled by this integer key.

### 2.2 Layer Spacing
The physical spacing between consecutive discrete layers with keys $K_1$ and $K_2 = K_1 + \Delta K$ is:
$$\Delta d = \frac{\Delta K}{2\sqrt{h^2 + k^2 + l^2}}$$
For FCC (111), $\Delta K = 2$, so $\Delta d = \frac{1}{\sqrt{3}}a$.

---

## 3. Stacking Sequence Algorithm

### 3.1 Gram Normal Equations & In-Plane Offset
Let $(v_1, v_2)$ be the 2D primitive in-plane Bravais lattice vectors of the plane (represented as exact `Fraction` 3-tuples).
For layer $j$, choose a representative atom $r_j$. With reference atom $r_0$ in layer 0:
$$\Delta r_j = r_j - r_0$$
We decompose $\Delta r_j$ into the in-plane basis:
$$\Delta r_j = s_1 v_1 + s_2 v_2 + d \hat{n}$$
Taking dot products with $v_1$ and $v_2$ yields the Gram normal system:
$$\begin{pmatrix} v_1 \cdot v_1 & v_1 \cdot v_2 \\ v_2 \cdot v_1 & v_2 \cdot v_2 \end{pmatrix} \begin{pmatrix} s_1 \\ s_2 \end{pmatrix} = \begin{pmatrix} v_1 \cdot \Delta r_j \\ v_2 \cdot \Delta r_j \end{pmatrix}$$
Because $(v_1, v_2)$ are linearly independent, the Gram determinant:
$$G = (v_1 \cdot v_1)(v_2 \cdot v_2) - (v_1 \cdot v_2)^2 > 0$$
is strictly non-zero. Cramer's rule solves for $(s_1, s_2) \in \mathbb{Q}^2$ in exact `Fraction` arithmetic.

### 3.2 Modulo Reduction & Offset Class
The in-plane lattice translation invariance implies offsets differing by integer multiples of $(v_1, v_2)$ are crystallographically equivalent.
We reduce:
$$s_k^{\text{mod}} = s_k - \lfloor s_k \rfloor \in [0, 1)$$
To prevent boundary wrap-around instability:
$$\text{if } s_k^{\text{mod}} > \frac{999}{1000} \implies s_k^{\text{mod}} = 0$$
Each layer is assigned an offset class $C_j = (s_1^{\text{mod}}, s_2^{\text{mod}})$.
Offset classes are assigned alphabetic labels ('A', 'B', 'C', ...) in order of appearance.

### 3.3 Period Detection
Using an expanded bulk supercell ($R \ge 5$), the sequence of offset classes $[c_0, c_1, c_2, \dots, c_M]$ is evaluated.
The period $p \ge 1$ is the smallest integer such that:
$$c_i = c_{i+p} \quad \forall i \in \{0, \dots, M - p - 1\}$$
requiring at least $2p + 1$ layers.
The repeating period string (e.g. `'ABC'`, `'AB'`), period length $p$, and full class sequence are returned.
Individual slab layers are then labeled by mapping:
$$\text{label}_i = \text{period\_str}[i \pmod p]$$
