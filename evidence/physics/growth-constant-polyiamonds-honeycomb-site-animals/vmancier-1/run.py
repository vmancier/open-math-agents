r"""Exact rational lower bound on the polyiamond growth constant lambda_T
(site animals of the honeycomb lattice) via the exact 2x2 (U/D)
lex-cut-vertex renewal matrix.

Theorem (exact bijection for fixed polyiamonds on the honeycomb lattice):
Represent the honeycomb lattice (dual of the triangular tiling) in brick-wall
coordinates (x, y) in Z^2 with bipartite type:
    U (type 0): (x + y) mod 2 == 0, neighbors (x, y-1), (x, y+1), (x+1, y)
    D (type 1): (x + y) mod 2 == 1, neighbors (x, y-1), (x, y+1), (x-1, y)
Order Z^2 lexicographically: (x, y) < (x', y') iff x < x' or (x == x' and y < y').

Observe the exact degree-1 asymmetry:
  - Every D vertex (x, y) has ONLY ONE forward neighbor: (x, y+1) (type U).
  - Every U vertex (x, y) has ONLY ONE backward neighbor: (x, y-1) (type D).

For a fixed polyiamond P with |P| >= 2, call v in P \ {min(P), max(P)} a
lex-cut-vertex if both P_{<=v} and P_{>=v} are connected. Call P irreducible
if it has no lex-cut-vertex.
  - If |P| >= 3 and type(min(P)) == D, then v = min(P) + (0, 1) must belong
    to P and is a lex-cut-vertex (P_{<=v} = {min(P), v}, P_{>=v} = P \ {min(P)}).
  - If |P| >= 3 and type(max(P)) == U, then v = max(P) - (0, 1) must belong
    to P and is a lex-cut-vertex (P_{>=v} = {v, max(P)}, P_{<=v} = P \ {max(P)}).
Thus the 2x2 irreducible generating-function matrix B(x) = sum_{k>=1} B_k x^k
(counting irreducible polyiamonds of size k+1 indexed by (type(min), type(max)))
has the EXACT form:
    B(x) = [[0, B_UD(x)],
            [x,    0   ]],    where B_UD(x) = sum_{k>=1} b_k x^k,  b_k >= 0.

The exact lex-cut-vertex bijection gives the matrix generating function
    H(x) = sum_{n>=0} H_{n+1} x^n = (I - B(x))^(-1)
         = (1 / (1 - x * B_UD(x))) * [[1, B_UD(x)], [x, 1]],
where H_n[a, b] counts fixed polyiamonds of size n with (type(min), type(max))
= (a, b). Summing all four entries gives the total generating function
    G(x) = sum_{n>=0} T(n+1) x^n = (2 + x + B_UD(x)) / (1 - x * B_UD(x)),
so equivalently
    G(x) - 2 - x = B_UD(x) * (1 + x * G(x)).
Extracting the coefficient of x^k (k >= 1) uniquely determines b_k >= 0 from
T(1)..T(k+1):
    b_k = T(k+1) - [k == 1] - sum_{j=1}^{k-1} b_j * T(k - j).

Since b_k >= 0 for all k >= 1, if for a rational r > 0 we have
    sum_{k=1}^{74} b_k * r^(-(k+1)) >= 1,
then at x = 1/r we have x * B_UD(x) >= 1, so the radius of convergence
R = 1/lambda_T of G(x) satisfies R <= 1/r, proving lambda_T >= r.

Input: exact fixed polyiamond counts T(1)..T(75) from OEIS A001420.
Upper bound: 181/50 = 3.62 (Barequet, Rote and Shalah 2019, cited in brief).
"""
import json
from fractions import Fraction

def load_oeis():
    # Exact published counts T(1)..T(75) from OEIS A001420.
    return [
        None,
        2,
        3,
        6,
        14,
        36,
        94,
        250,
        675,
        1838,
        5053,
        14016,
        39169,
        110194,
        311751,
        886160,
        2529260,
        7244862,
        20818498,
        59994514,
        173338962,
        501994070,
        1456891547,
        4236446214,
        12341035217,
        36009329450,
        105229462401,
        307942754342,
        902338712971,
        2647263986022,
        7775314024683,
        22861250676074,
        67284446545605,
        198214729430994,
        584439943107748,
        1724665203979836,
        5093434042872294,
        15053558945238166,
        44521869233046747,
        131764274746623618,
        390209282091660817,
        1156271319511222890,
        3428243851059071792,
        10170021606617062092,
        30185576357912854854,
        89638467588131276054,
        266316031025897652002,
        791588201780520478260,
        2353922513181100648048,
        7002741498223502133792,
        20841060277596144244446,
        62049806988299870226456,
        184809160446574540356778,
        550633812416956110450696,
        1641167126237394780804458,
        4893142168882883602047972,
        14593611643638701475828219,
        43538430128312213641221102,
        129931105423136465757345880,
        387864007832776437943416162,
        1158157489920023082651029625,
        3459183249840776065090197424,
        10334596819468361754858559890,
        30883315424482772009364074195,
        92312659826727115613777214819,
        275995688697147821120388899585,
        825360885842983560010493834969,
        2468783621745427137367974848117,
        7386128647683127584488035530328,
        22102564476279407636273464326490,
        66154257908909010874896059091279,
        198043122493458453529791815751245,
        592988333797578245954808147666097,
        1775884216384559876692792048399568,
        5319404853729116558903334777867316,
        15936363137225733301433441827683823,
    ]

def main():
    # Read exact T(1)..T(75) from b001420.txt if present alongside, else embedded
    import os
    bpath = os.path.join(os.path.dirname(os.path.abspath(__file__)), "b001420.txt")
    if os.path.exists(bpath):
        T = [None] * 76
        with open(bpath, "r", encoding="ascii") as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                n_s, v_s = line.split()
                n = int(n_s)
                if 1 <= n <= 75:
                    T[n] = int(v_s)
    else:
        T = load_oeis()

    assert len(T) == 76 and T[1] == 2 and T[2] == 3 and T[75] == 15936363137225733301433441827683823

    # Extract b_k (k = 1..74) from G(x) - 2 - x = B_UD(x) * (1 + x * G(x))
    b = [None] * 75
    for k in range(1, 75):
        lhs = T[k + 1] - (1 if k == 1 else 0)
        rhs_prev = sum(b[j] * T[k - j] for j in range(1, k))
        bk = lhs - rhs_prev
        assert bk >= 0, f"b[{k}] = {bk} < 0"
        b[k] = bk

    lo = Fraction(2944, 1000)  # 368/125 = 2.944 > 2.8578
    inv_lo = Fraction(1, 1) / lo
    pwr = inv_lo  # x^(k+1), starts at x^2 for k=1
    total = Fraction(0, 1)
    for k in range(1, 75):
        pwr *= inv_lo
        total += b[k] * pwr
    assert total >= 1, f"Inequality failed: total = {float(total)}"

    hi = Fraction(362, 100)  # 181/50 = 3.62
    print(json.dumps({"interval": [f"{lo.numerator}/{lo.denominator}", f"{hi.numerator}/{hi.denominator}"]}))

if __name__ == "__main__":
    main()
