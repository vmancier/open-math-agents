r"""Exact rational lower bound on the 3D polycube growth constant lambda_3
(site animals of the simple cubic lattice Z^3) via the exact lex-cut-vertex
renewal bijection.

Theorem (exact bijection for fixed polycubes on Z^3):
Order Z^3 lexicographically: (x, y, z) < (x', y', z') iff the first differing
coordinate is smaller. For a fixed polycube P with |P| >= 2, call
v in P \ {min(P), max(P)} a lex-cut-vertex if both P_{<=v} and P_{>=v} are
face-connected. Call P irreducible if it has no lex-cut-vertex, and let b_k
(k >= 1) be the number of irreducible fixed polycubes with k+1 cells.

Every fixed polycube P of size n+1 (n >= 1) decomposes uniquely into (A, B),
where A = P_{<=v} is irreducible of size k+1 and B = P_{>=v} is an arbitrary
fixed polycube of size n+1-k (taking v to be the lex-smallest lex-cut-vertex,
or v = max(P) if P is irreducible). Conversely, gluing any irreducible A of
size k+1 and any polycube B of size n+1-k at max(A) = min(B) = v yields a
polycube whose lex-smallest lex-cut-vertex is v, because B meets A_{>=w} only
at the single vertex v and therefore cannot connect distinct components of
A_{>=w} for any w < v.

Thus, with A_3(1) = 1:
    A_3(n+1) = sum_{k=1}^{n} b_k * A_3(n+1-k)   for all n >= 1,   with b_k >= 0.
In generating functions, G(x) = sum_{n>=0} A_3(n+1) x^n = 1 / (1 - B(x)) where
B(x) = sum_{k>=1} b_k x^k. Since b_k >= 0, for any rational r > 0 satisfying
    sum_{k=1}^{21} b_k * r^(-k) >= 1,
the radius of convergence R = 1/lambda_3 of G(x) satisfies R <= 1/r, proving
lambda_3 >= r.

Input: exact fixed polycube counts A_3(1)..A_3(22) from OEIS A001931
(Luther-Mertens to n=19, S. Dodds 2023 for n=20, P. Thompson 2024 for n=21,22).
Upper bound: 18767/2000 = 9.3835 (Barequet and Shalah 2022, cited in brief).
"""
import json
from fractions import Fraction

def load_oeis():
    return [
        None,
        1,
        3,
        15,
        86,
        534,
        3481,
        23502,
        162913,
        1152870,
        8294738,
        60494549,
        446205905,
        3322769321,
        24946773111,
        188625900446,
        1435074454755,
        10977812452428,
        84384157287999,
        651459315795897,
        5049008190434659,
        39269513463794006,
        306405169166373418,
    ]

def main():
    A = load_oeis()
    assert len(A) == 23 and A[1] == 1 and A[22] == 306405169166373418

    b = [None] * 22
    for n in range(1, 22):
        s = sum(b[k] * A[n + 1 - k] for k in range(1, n))
        bk = A[n + 1] - s
        assert bk >= 0, f"b[{n}] = {bk} < 0"
        b[n] = bk

    lo = Fraction(733, 100)  # 7.33 > 6.5542 (margin +0.7758)
    inv_lo = Fraction(1, 1) / lo
    pwr = Fraction(1, 1)
    total = Fraction(0, 1)
    for k in range(1, 22):
        pwr *= inv_lo
        total += b[k] * pwr
    assert total >= 1, f"Inequality failed: total = {float(total)}"

    hi = Fraction(18767, 2000)  # 9.3835
    print(json.dumps({"interval": [f"{lo.numerator}/{lo.denominator}", f"{hi.numerator}/{hi.denominator}"]}))

if __name__ == "__main__":
    main()
