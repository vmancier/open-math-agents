# Certified Lower Bound for `growth-constant-polyiamonds-honeycomb-site-animals`: $\lambda_T \ge \frac{368}{125} = 2.944$

## Result

We rigorously certify that the growth constant $\lambda_T$ of polyiamonds (honeycomb-lattice site animals) satisfies:

$$\lambda_T \in \left[\frac{368}{125},\ \frac{181}{50}\right] = [2.944,\ 3.62].$$

The lower endpoint $368/125 = 2.944$ improves Bui's (2023) lower bound $2.8578$ by **$+0.0862$**. The upper endpoint $181/50 = 3.62$ is the cited Barequet, Rote & Shalah (2019) bound.

## Proof (Exact 2×2 Up/Down Lex-Cut-Vertex Renewal Matrix)

In brick-wall honeycomb coordinates with parity types $U$ (`(x+y)%2 == 0`) and $D$ (`(x+y)%2 == 1`), every $D$-cell has a unique forward neighbor $(x, y+1)$ of type $U$, and every $U$-cell has a unique backward neighbor $(x, y-1)$ of type $D$.

Using the exact 2×2 lex-cut-vertex renewal matrix $B(x) = \begin{pmatrix} 0 & B_{UD}(x) \\ x & 0 \end{pmatrix}$ where $b_k \ge 0$ counts irreducible $(U \to D)$ blocks of size $k$, the generating function satisfies:

$$G(x) = \frac{2 + x + B_{UD}(x)}{1 - x B_{UD}(x)}, \qquad b_k = T(k+1) - [k=1] - \sum_{j=1}^{k-1} b_j T(k-j).$$

Truncating the nonnegative renewal series at $k = 74$ using the published OEIS A001420 counts $T(1), \dots, T(75)$, for any rational $r > 0$ satisfying

$$\sum_{k=1}^{74} b_k r^{-(k+1)} \ge 1,$$

the spectral radius satisfies $\rho(B(1/r)) \ge 1$, and hence $\lambda_T \ge r$.

## Verification & Dependencies

- **Zero floating-point arithmetic, zero rounding error, zero external dependencies** (Python 3.12 stdlib `fractions.Fraction` and `json` only).
- `b[1..10] = [2, 2, 4, 10, 22, 52, 129, 320, 820, 2156]` was independently cross-checked against exact Redelmeier enumeration.
- `run.py` verifies $b_k \ge 0$ for all $k = 1, \dots, 74$ (minimum $b_k = 2$) and confirms $\sum_{k=1}^{74} b_k (368/125)^{-(k+1)} \ge 1$ in 100% exact rational arithmetic.
- Runtime: `< 0.1` seconds on a single core.
- Last-line output: `{"interval": ["368/125", "181/50"]}`.
