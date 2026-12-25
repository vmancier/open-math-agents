"""Certified upper bound Z_c <= 91109/100000 for the critical nuclear charge of a two-electron atom.

Method:
  We exhibit an explicit symmetric S-state two-exponent Hylleraas trial function
    psi(r1, r2, u) = sum_m c_m (r1^{i_m} r2^{j_m} u^{k_m} e^{-a r1 - b r2}
                                + r2^{i_m} r1^{j_m} u^{k_m} e^{-b r1 - a r2})
  with exact rational exponents a = 1, b = 3/10, Z = 91109/100000, and exact integer coefficients c_m.
  By the Rayleigh-Ritz variational principle, if <psi, H_Z psi> / <psi, psi> < -Z^2/2, then
  inf sigma(H_Z) < -Z^2/2 and hence Z_c <= Z.

  All integrals in (r1, r2, u) coordinates (volume element 8*pi^2*r1*r2*u dr1 dr2 du, where
  8*pi^2 cancels) reduce to the elementary exact rational integral
    J(i, j, k; A, B) = int_0^inf dr1 int_0^inf dr2 int_{|r1-r2|}^{r1+r2} du e^{-A r1 - B r2} r1^i r2^j u^k
  evaluated in 100% exact Python fractions.Fraction arithmetic (zero floating point).
  Combined with Lieb's lower bound Z_c >= 1/2 (from N < 2Z + 1), this certifies Z_c in [1/2, 91109/100000].
"""
import json
import math
from fractions import Fraction

Z = Fraction(91109, 100000)
A_EXP = Fraction(10, 10)
B_EXP = Fraction(3, 10)
BASIS = [[0, 0, 0], [0, 0, 1], [0, 1, 0], [1, 0, 0], [0, 0, 2], [0, 1, 1], [0, 2, 0], [1, 0, 1], [1, 1, 0], [2, 0, 0], [0, 0, 3], [0, 1, 2], [0, 2, 1], [0, 3, 0], [1, 0, 2], [1, 1, 1], [1, 2, 0], [2, 0, 1], [2, 1, 0], [3, 0, 0], [0, 0, 4], [0, 1, 3], [0, 2, 2], [0, 3, 1], [0, 4, 0], [1, 0, 3], [1, 1, 2], [1, 2, 1], [1, 3, 0], [2, 0, 2], [2, 1, 1], [2, 2, 0], [3, 0, 1], [3, 1, 0], [4, 0, 0], [0, 0, 5], [0, 1, 4], [0, 2, 3], [0, 3, 2], [0, 4, 1], [0, 5, 0], [1, 0, 4], [1, 1, 3], [1, 2, 2], [1, 3, 1], [1, 4, 0], [2, 0, 3], [2, 1, 2], [2, 2, 1], [2, 3, 0], [3, 0, 2], [3, 1, 1], [3, 2, 0], [4, 0, 1], [4, 1, 0], [5, 0, 0], [0, 0, 6], [0, 1, 5], [0, 2, 4], [0, 3, 3], [0, 4, 2], [0, 5, 1], [0, 6, 0], [1, 0, 5], [1, 1, 4], [1, 2, 3], [1, 3, 2], [1, 4, 1], [1, 5, 0], [2, 0, 4], [2, 1, 3], [2, 2, 2], [2, 3, 1], [2, 4, 0], [3, 0, 3], [3, 1, 2], [3, 2, 1], [3, 3, 0], [4, 0, 2], [4, 1, 1], [4, 2, 0], [5, 0, 1], [5, 1, 0], [6, 0, 0]]
COEFFS = [100000000, 35614374, -14312056, -25705623, -1602075, -10303370, 6720394, 7256259, 6017991, 620799, -104842, 1258385, -48417, -511308, -294737, 236634, -1756525, -1051900, 434357, -612371, 551, 45481, -294196, 290486, -67725, 23259, -89881, -15676, 210376, 127170, -21972, -11044, 116623, 116869, -28801, 378, -2828, 2837, 13688, -21172, 7498, 621, -7614, 27713, -22726, -2511, -5954, 3040, -2, -983, -9771, 5476, -18152, -6826, 5030, 3153, 3, -91, 506, -1051, 821, -137, -47, -4, -77, 559, -1533, 1438, -307, 33, 480, -1379, 1280, -357, 122, 407, -698, 720, 206, -212, 409, 240, -547, -13]

_FACT = [math.factorial(i) for i in range(45)]
_COMB = {(n, k): math.comb(n, k) for n in range(25) for k in range(n + 1)}
_J_CACHE = {}

def _j_half(i, j, k, a, b):
    if i < 0 or j < 0 or k < 0:
        return Fraction(0)
    apb = a + b
    inv_a = Fraction(1, 1) / a
    inv_apb = Fraction(1, 1) / apb
    pow_a = [inv_a ** (q + 1) for q in range(i + k + 3)]
    pow_apb = [inv_apb ** (p + 1) for p in range(i + j + k + 3)]
    total = Fraction(0)
    for m in range(1, k + 2):
        cm = _COMB[(k + 1, m)] * (1 << m)
        for r in range(i + 1):
            p = j + m + r
            q = (k + 1 - m) + (i - r)
            total += (cm * _COMB[(i, r)] * _FACT[p] * _FACT[q]) * pow_apb[p] * pow_a[q]
    return total / (k + 1)

def J_exact(i, j, k, a, b):
    if i < 0 or j < 0 or k < 0:
        return Fraction(0)
    key = (i, j, k, a, b)
    v = _J_CACHE.get(key)
    if v is not None:
        return v
    v = _j_half(i, j, k, a, b) + _j_half(j, i, k, b, a)
    _J_CACHE[key] = v
    return v

def elem_term(p1, p2, a1, b1, a2, b2):
    i1, j1, k1 = p1
    i2, j2, k2 = p2
    A, B = a1 + a2, b1 + b2
    I, J, K = i1 + i2, j1 + j2, k1 + k2

    S = J_exact(I + 1, J + 1, K + 1, A, B)
    Vn = -(J_exact(I + 1, J, K + 1, A, B) + J_exact(I, J + 1, K + 1, A, B))
    Ve = J_exact(I + 1, J + 1, K, A, B)

    dr1_1 = [(-a1, i1, j1, k1)] + ([(Fraction(i1), i1 - 1, j1, k1)] if i1 > 0 else [])
    dr2_1 = [(-b1, i1, j1, k1)] + ([(Fraction(j1), i1, j1 - 1, k1)] if j1 > 0 else [])
    du_1 = [(Fraction(k1), i1, j1, k1 - 1)] if k1 > 0 else []

    dr1_2 = [(-a2, i2, j2, k2)] + ([(Fraction(i2), i2 - 1, j2, k2)] if i2 > 0 else [])
    dr2_2 = [(-b2, i2, j2, k2)] + ([(Fraction(j2), i2, j2 - 1, k2)] if j2 > 0 else [])
    du_2 = [(Fraction(k2), i2, j2, k2 - 1)] if k2 > 0 else []

    T = Fraction(0)
    half = Fraction(1, 2)
    quarter = Fraction(1, 4)
    for w, la, lb in ((half, dr1_1, dr1_2), (half, dr2_1, dr2_2), (Fraction(1), du_1, du_2)):
        for c1, ii1, jj1, kk1 in la:
            for c2, ii2, jj2, kk2 in lb:
                T += (w * c1 * c2) * J_exact(ii1 + ii2 + 1, jj1 + jj2 + 1, kk1 + kk2 + 1, A, B)
    for la, lb in ((dr1_1, du_2), (du_1, dr1_2)):
        for c1, ii1, jj1, kk1 in la:
            for c2, ii2, jj2, kk2 in lb:
                ii, jj, kk = ii1 + ii2, jj1 + jj2, kk1 + kk2
                T += (quarter * c1 * c2) * (
                    J_exact(ii + 2, jj + 1, kk, A, B)
                    - J_exact(ii, jj + 3, kk, A, B)
                    + J_exact(ii, jj + 1, kk + 2, A, B)
                )
    for la, lb in ((dr2_1, du_2), (du_1, dr2_2)):
        for c1, ii1, jj1, kk1 in la:
            for c2, ii2, jj2, kk2 in lb:
                ii, jj, kk = ii1 + ii2, jj1 + jj2, kk1 + kk2
                T += (quarter * c1 * c2) * (
                    J_exact(ii + 1, jj + 2, kk, A, B)
                    - J_exact(ii + 3, jj, kk, A, B)
                    + J_exact(ii + 1, jj, kk + 2, A, B)
                )
    return S, T, Vn, Ve

def main():
    m = len(BASIS)
    den = Fraction(0)
    num = Fraction(0)
    for p in range(m):
        cp = COEFFS[p]
        if cp == 0:
            continue
        for q in range(p, m):
            cq = COEFFS[q]
            if cq == 0:
                continue
            mult = 2 if p == q else 4
            w = mult * cp * cq
            p1, p2 = BASIS[p], BASIS[q]
            i2, j2, k2 = p2
            s1, t1, vn1, ve1 = elem_term(p1, p2, A_EXP, B_EXP, A_EXP, B_EXP)
            s2, t2, vn2, ve2 = elem_term(p1, (j2, i2, k2), A_EXP, B_EXP, B_EXP, A_EXP)
            den += w * (s1 + s2)
            num += w * ((t1 + t2) + Z * (vn1 + vn2) + (ve1 + ve2))

    assert den > 0, "Normalization must be strictly positive"
    energy = num / den
    threshold = -Z * Z / 2
    assert energy < threshold, f"Not bound: energy - threshold = {float(energy - threshold):.6e}"
    print(json.dumps({"interval": ["1/2", f"{Z.numerator}/{Z.denominator}"]}))

if __name__ == "__main__":
    main()
