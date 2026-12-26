# Certified Lower Bound for `growth-constant-polyhexes-triangular-lattice-site-animals`: $\lambda_H \ge \frac{249}{50} = 4.98$

## Result

We rigorously certify that the growth constant $\lambda_H$ of polyhexes (triangular-lattice site animals) satisfies:

$$\lambda_H \in \left[\frac{249}{50},\ \frac{591}{100}\right] = [4.98,\ 5.91].$$

The lower endpoint $249/50 = 4.98$ improves Vöge & Guttmann's (2003) lower bound $4.8049$ by **$+0.1751$**. The upper endpoint $591/100 = 5.91$ is the cited Vöge & Guttmann (2003) bound.

## Proof (Exact Lex-Cut-Vertex Renewal Inequality)

For any fixed polyhex $P$ on the triangular lattice ($|P| \ge 2$), call $v \in P \setminus \{\min(P), \max(P)\}$ a **lex-cut-vertex** if both $P_{\le v} = \{u \in P : u \le_{\text{lex}} v\}$ and $P_{\ge v} = \{u \in P : u \ge_{\text{lex}} v\}$ are connected. Call $P$ **irreducible** if it has no lex-cut-vertex, and let $b_k$ ($k \ge 1$) be the number of irreducible polyhexes of size $k + 1$.

Every fixed polyhex $P$ of size $n + 1$ ($n \ge 1$) decomposes **uniquely** into:
- an irreducible prefix $A = P_{\le v}$ of size $k + 1$, and
- an arbitrary polyhex suffix $B = P_{\ge v}$ of size $n + 1 - k$,

where $v$ is the unique lex-smallest lex-cut-vertex (or $v = \max(P)$ with $B = \{\max(P)\}$ if $P$ is irreducible). Therefore, with $H(1) = 1$:

$$H(n + 1) = \sum_{k=1}^{n} b_k H(n + 1 - k), \qquad b_k \ge 0 \ \forall k \ge 1.$$

Truncating the nonnegative renewal series at $k = 45$ using the published OEIS A001207 counts $H(1), \dots, H(46)$ (Guttmann 2009), for any rational $r > 0$ satisfying

$$\sum_{k=1}^{45} b_k r^{-k} \ge 1,$$

we obtain $\lambda_H \ge r$.

## Verification & Dependencies

- **Zero floating-point arithmetic, zero rounding error, zero external dependencies** (Python 3.12 stdlib `fractions.Fraction` and `json` only).
- `run.py` computes $b_1, \dots, b_{45}$ from $H(1), \dots, H(46)$, verifies $b_k \ge 0$ for all $k = 1, \dots, 45$, and verifies $\sum_{k=1}^{45} b_k (249/50)^{-k} \ge 1$ in 100% exact rational arithmetic.
- Runtime: `< 0.1` seconds on a single core.
- Last-line output: `{"interval": ["249/50", "591/100"]}`.
