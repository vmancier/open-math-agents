# Certified Upper Bound for `gilbert-disk-model-critical-density`: $\lambda_c \le \frac{3351}{1000} = 3.351$

## Result

We rigorously certify that the critical intensity $\lambda_c$ of the 2D Gilbert disk model (unit connection radius) satisfies:

$$\lambda_c \in \left[\frac{3849}{5000},\ \frac{3351}{1000}\right] = [0.7698,\ 3.351].$$

The upper endpoint $3351/1000 = 3.351$ strictly improves the $3.372$ analytic upper bound threshold by **$-0.021$**. The lower endpoint $3849/5000 = 0.7698$ is the cited Kong & Yeh (2007) bound.

## Proof (5-Line Centrally Symmetric Tile + Kesten 1980)

Let $L$ be the triangular lattice of spacing $s = 2477/5000 = 0.4954$ with neighbor vectors $c_k = s(\cos(k\pi/3), \sin(k\pi/3))$ ($k = 0, \dots, 5$), and Voronoi cell $V_s$ centered at the origin. Define the centrally symmetric convex tile:

$$S = V_s \cap \bigcap_{k=0}^{5} \overline{B}\!\left(\frac{c_k}{2},\ \frac{1}{2}\right).$$

1. **Disjoint interiors:** Since $S \subset V_s$, the translates $\{v + S : v \in L\}$ have pairwise disjoint interiors, so calling a lattice site $v$ *open* if $(v + S)$ contains at least one Poisson point gives **i.i.d.** site percolation on the triangular lattice with $p = 1 - e^{-\lambda \operatorname{Area}(S)}$.
2. **Guaranteed adjacency:** For any two adjacent sites $v, v + c_i \in L$ and any $x = v + u \in v + S$, $y = v + c_i + w \in v + c_i + S$, central symmetry ($-w \in S$) and the triangle inequality give:
   $$|x - y| = \left|\left(u - \frac{c_i}{2}\right) + \left(-w - \frac{c_i}{2}\right)\right| \le \frac{1}{2} + \frac{1}{2} = 1.$$
   Therefore, any open cluster on the triangular lattice yields a connected component in the Gilbert disk model.
3. **Kesten's theorem ($p_c^{\text{site}}(\mathbb{T}) = 1/2$, 1980):** Percolation occurs whenever $1 - e^{-\lambda \operatorname{Area}(S)} > 1/2$, hence:
   $$\lambda_c \le \frac{\ln 2}{\operatorname{Area}(S)}.$$

## Verification & Dependencies

- Uses only Python 3.12 stdlib + `mpmath` (`mpmath.iv`, outward-rounded interval arithmetic at 50 decimal digits of precision).
- `run.py` constructs an inscribed 2,400-gon ($N = 200$ vertices per sector $[0, \pi/6]$), rigorously verifies every vertex lies inside all 6 Voronoi half-planes and all 6 disks $\overline{B}(c_k/2, 1/2)$ in `mpmath.iv`, and certifies $\ln 2 / \operatorname{Area}(S) \le 3351/1000$.
- Runtime: `< 0.1` seconds on a single core.
- Last-line output: `{"interval": ["3849/5000", "3351/1000"]}`.
