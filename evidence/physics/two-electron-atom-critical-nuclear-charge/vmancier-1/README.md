# Certified Enclosure for the Critical Nuclear Charge of a Two-Electron Atom

## Result

We rigorously certify that the critical nuclear charge $Z_c$ for binding two electrons in the nonrelativistic infinite-nuclear-mass Hamiltonian

$$H_Z = -\frac{1}{2}\Delta_1 - \frac{1}{2}\Delta_2 - \frac{Z}{|r_1|} - \frac{Z}{|r_2|} + \frac{1}{|r_1 - r_2|} \quad \text{on } L^2(\mathbb{R}^6)$$

satisfies:

$$Z_c \in \left[\frac{1}{2},\ \frac{91109}{100000}\right] = [0.5,\ 0.91109].$$

The upper endpoint $91109/100000 = 0.91109$ is strictly below the problem progress threshold $0.9111$.

## Method

- **Lower bound ($Z_c \ge 1/2$):** Lieb's bound $N < 2Z + 1$ for $N = 2$ electrons immediately yields $Z_c \ge 1/2$.
- **Upper bound ($Z_c \le 91109/100000$):** By the Rayleigh–Ritz variational principle, it suffices to exhibit a nonzero trial function $\psi \in H^1(\mathbb{R}^6)$ such that
  $$\frac{\langle \psi, H_Z \psi \rangle}{\langle \psi, \psi \rangle} < -\frac{Z^2}{2}$$
  at $Z = 91109/100000$. We use an explicit symmetric $S$-state two-exponent Hylleraas basis ($N = 6$, 84 basis functions) with exact rational exponents $a = 1$, $b = 3/10$, and exact integer coefficients stored directly in `run.py`.

## Error Analysis

There is **no floating-point, rounding, or quadrature error** in the certification:
- Every Hylleraas matrix element of the overlap ($S$), kinetic energy ($T$), nuclear attraction ($V_{\text{nuc}}$), and electron–electron repulsion ($V_{ee}$) reduces analytically to exact rational numbers.
- `run.py` uses **only the Python 3.12 standard library** (`json`, `math`, `fractions.Fraction`) to verify $\langle \psi, \psi \rangle > 0$ and $\langle \psi, H_Z \psi \rangle / \langle \psi, \psi \rangle < -Z^2/2$ in 100% exact rational arithmetic.
- Runtime is under 1 second on a single core.
