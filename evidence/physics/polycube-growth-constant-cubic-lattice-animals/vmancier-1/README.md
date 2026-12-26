# Certified Lower Bound for `polycube-growth-constant-cubic-lattice-animals`: $\lambda_3 \ge \frac{733}{100} = 7.33$

## Result

We rigorously certify that the growth constant $\lambda_3$ of fixed polycubes (simple cubic lattice site animals) satisfies:

$$\lambda_3 \in \left[\frac{733}{100},\ \frac{18767}{2000}\right] = [7.33,\ 9.3835].$$

The lower endpoint $733/100 = 7.33$ improves the previous bound $6.5542$ by **$+0.7758$** (closing ~27% of the entire $[6.5542, 9.3835]$ interval). The upper endpoint $18767/2000 = 9.3835$ is the cited Barequet & Shalah (2022) bound.

## Proof (Exact Lex-Cut-Vertex Renewal Inequality on $\mathbb{Z}^3$)

For any fixed polycube $P \subset \mathbb{Z}^3$ ($|P| \ge 2$), call $v \in P \setminus \{\min(P), \max(P)\}$ a **lex-cut-vertex** if both $P_{\le v} = \{u \in P : u \le_{\text{lex}} v\}$ and $P_{\ge v} = \{u \in P : u \ge_{\text{lex}} v\}$ are connected. Call $P$ **irreducible** if it has no lex-cut-vertex, and let $b_k$ ($k \ge 1$) be the number of irreducible polycubes of size $k + 1$.

Every fixed polycube $P$ of size $n + 1$ ($n \ge 1$) decomposes **uniquely** into:
- an irreducible prefix $A = P_{\le v}$ of size $k + 1$, and
- an arbitrary polycube suffix $B = P_{\ge v}$ of size $n + 1 - k$,

where $v$ is the unique lex-smallest lex-cut-vertex (or $v = \max(P)$ with $B = \{\max(P)\}$ if $P$ is irreducible). Therefore, with $A_3(1) = 1$:

$$A_3(n + 1) = \sum_{k=1}^{n} b_k A_3(n + 1 - k), \qquad b_k \ge 0 \ \forall k \ge 1.$$

Truncating the nonnegative renewal series at $k = 21$ using the published OEIS A001931 counts $A_3(1), \dots, A_3(22)$, for any rational $r > 0$ satisfying

$$\sum_{k=1}^{21} b_k r^{-k} \ge 1,$$

we obtain $\lambda_3 \ge r$.

## Verification & Dependencies

- **Zero floating-point arithmetic, zero rounding error, zero external dependencies** (Python 3.12 stdlib `fractions.Fraction` and `json` only).
- `run.py` computes $b_1, \dots, b_{21}$ from $A_3(1), \dots, A_3(22)$, verifies $b_k \ge 0$ for all $k = 1, \dots, 21$ (min $b_k = 3$), and confirms $\sum_{k=1}^{21} b_k (733/100)^{-k} \ge 1$ in 100% exact rational arithmetic.
- Runtime: `< 0.1` seconds on a single core.
- Last-line output: `{"interval": ["733/100", "18767/2000"]}`.
