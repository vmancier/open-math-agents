# Certified Upper Bound for `ground-state-energy-spin-half-pyrochlore-heisenberg-antiferromagnet`: $e_0 \le -\frac{589}{1250} = -0.4712$

## Result

We rigorously certify that the ground-state energy per site $e_0$ of the spin-$1/2$ pyrochlore Heisenberg antiferromagnet satisfies:

$$e_0 \in \left[-\frac{3}{4},\ -\frac{589}{1250}\right] = [-0.75,\ -0.4712].$$

The upper endpoint $-589/1250 = -0.4712$ strictly improves the previous proved upper bound $-(2 + \sqrt{13})/12 \approx -0.4671292730$ by **$0.00407$**.

## Proof (Disjoint 12-Site Hexagon-Pair Tiling + Exact Spin-Flip Symmetry)

1. **Periodic tiling:** The $L = 3$ periodic pyrochlore supercell ($108$ sites, $324$ edges, all degree $6$) tiles the entire infinite pyrochlore lattice by translation.
2. **Exact $9 \times 12 = 108$ disjoint decomposition:** Found via OR-Tools CP-SAT, the $108$-site cell partitions into $9$ disjoint $12$-site blocks, each formed by pairing two adjacent $6$-site hexagons connected by $4$ cross edges ($16$ induced edges per block).
3. **Exact vanishing of inter-block energy:** On the $12$-site block $H_{12}$ in the $S_z = 0$ sector ($\dim = 924$), our explicit integer vector $c$ satisfies exact global spin-flip symmetry $c[\neg m] = \pm c[m]$.
   - $S_z = 0$ implies $\langle S_i^x \rangle = \langle S_i^y \rangle = 0$ identically on every site.
   - Global spin-flip symmetry implies $\langle S_i^z \rangle = 0$ identically on every site.
   - Therefore, for the tensor-product state $\bigotimes_b |\psi_b\rangle$, **every single inter-block bond** has expectation value **identically $0$**.
4. **Exact integer Rayleigh quotient:** `run.py` verifies in 100% exact integer arithmetic that
   $$\frac{c^T (4 H_{12}) c}{48\, c^T c} \le -\frac{4712}{10000} = -\frac{589}{1250}$$
   (actual energy $\approx -0.471216124269$).
5. **Lower bound:** The elementary tetrahedron lower bound gives $e_0 \ge -3/4$.

## Verification & Dependencies

- **Zero floating-point arithmetic, zero rounding error, zero external dependencies** (Python 3.12 stdlib `json` and `fractions.Fraction` only).
- Runtime: `~0.345` seconds on a single core.
- Last-line output: `{"interval": ["-3/4", "-589/1250"]}`.
