"""Exact rational lower bound on the polyhex growth constant lambda_H
(site animals of the triangular lattice) via lex-irreducible renewal decomposition.

Theorem (exact bijection for fixed polyhexes on the triangular lattice):
Fix axial coordinates (x, y) on the triangular lattice with lexicographic order.
For a finite polyhex P with |P| >= 2, call v in P \ {min(P), max(P)} a
lex-cut-vertex if both P_{<=v} and P_{>=v} are connected. Call P irreducible
if it has no lex-cut-vertex, and let b_k (k >= 1) be the number of irreducible
fixed polyhexes with k+1 cells.

Every fixed polyhex P of size n+1 (n >= 1) decomposes uniquely into (A, B),
where A = P_{<=v} is irreducible of size k+1 and B = P_{>=v} is an arbitrary
fixed polyhex of size n+1-k (taking v to be the lex-smallest lex-cut-vertex,
or v = max(P) if P is irreducible). Conversely, gluing any irreducible A of
size k+1 and any polyhex B of size n+1-k at max(A) = min(B) yields a polyhex
whose lex-smallest lex-cut-vertex is v = max(A), because B meets A_{>=w} only
at the single vertex v and therefore cannot connect distinct components of
A_{>=w} for any w < v.

Thus, with H(1) = 1:
    H(n+1) = sum_{k=1}^{n} b_k * H(n+1-k)   for all n >= 1,   with b_k >= 0.
In generating functions, G(x) = sum_{n>=0} H(n+1) x^n = 1 / (1 - B(x)) where
B(x) = sum_{k>=1} b_k x^k. Since b_k >= 0, for any rational r > 0 satisfying
    sum_{k=1}^{45} b_k * r^(-k) >= 1,
the radius of convergence R = 1/lambda_H of G(x) satisfies R <= 1/r, hence
lambda_H >= r.

Input: exact fixed polyhex counts H(1)..H(46) from OEIS A001207 / Guttmann
(2009), Table 16.9 of Polygons, Polyominoes and Polycubes.
Upper bound: 591/100 = 5.91 (Voge and Guttmann 2003, cited in problem brief).
"""
import json
from fractions import Fraction

# Exact counts H(1)..H(46) from OEIS A001207 (Guttmann 2009).
H = [
    None,  # 1-indexed
    1,
    3,
    11,
    44,
    186,
    814,
    3652,
    16689,
    77359,
    362671,
    1716033,
    8182213,
    39267086,
    189492795,
    918837374,
    4474080844,
    21866153748,
    107217299977,
    527266581134,
    2600060575159,
    12854020278483,
    63693243640269,
    316267486366468,
    1573432158805514,
    7841521576305940,
    39143903021868149,
    195701083892890198,
    979871812516603970,
    4912333804464310666,
    24658272295916420740,
    123915027574896601660,
    623407755992978566256,
    3103152024451536273288,
    15618892303340118758816,
    78679501136505611375745,
    396658618080234793950206,
    2001232317628022658203349,
    10103836183314489605735070,
    51046672861235124190631667,
    258063337786459258279344114,
    1305417245856690662912152269,
    6607298985024639624903163419,
    33460963467529713458350419245,
    169543788582768431534598929547,
    859496482176765849253640160036,
    4359288232974777294574313228655,
]

def main():
    assert len(H) == 47
    b = [None] * 46
    for n in range(1, 46):
        s = sum(b[k] * H[n + 1 - k] for k in range(1, n))
        bk = H[n + 1] - s
        assert bk >= 0, f"b[{n}] = {bk} < 0"
        b[n] = bk

    lo = Fraction(498, 100)  # 4.98 > 4.8049
    # Verify exact rational inequality: sum_{k=1}^{45} b_k * lo^(-k) >= 1
    inv_lo = Fraction(1, 1) / lo
    pwr = Fraction(1, 1)
    total = Fraction(0, 1)
    for k in range(1, 46):
        pwr *= inv_lo
        total += b[k] * pwr
    assert total >= 1, f"Inequality failed: total = {float(total)}"

    hi = Fraction(591, 100)
    print(json.dumps({"interval": [f"{lo.numerator}/{lo.denominator}", f"{hi.numerator}/{hi.denominator}"]}))

if __name__ == "__main__":
    main()
