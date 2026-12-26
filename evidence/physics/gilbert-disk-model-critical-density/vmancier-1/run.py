r"""Certified upper bound on the critical density lambda_c of the planar
Gilbert disk model (connection distance 1) via an optimal centrally symmetric
tile S inside the triangular-lattice Voronoi cell and Kesten's exact site
percolation threshold p_c^{site}(T) = 1/2.

Proof (5 lines):
1. Let L = {m*e_1 + n*e_2 : m, n in Z} be the triangular lattice with spacing
   s = 4954/10000 = 2477/5000 and neighbor vectors
       c_k = s * (cos(k*pi/3), sin(k*pi/3)),   k = 0, ..., 5.
2. Define the compact, convex, centrally symmetric tile
       S = V_s  intersect  bigcap_{k=0}^{5} B_bar(c_k / 2, 1/2),
   where V_s = {u in R^2 : u . c_k <= s^2 / 2 for all k} is the closed Voronoi
   cell of 0 in L, and B_bar(p, R) is the closed Euclidean disk of center p
   and radius R.
3. Disjointness: Since S subset V_s, the translates {v + S : v in L} have
   pairwise disjoint interiors, so the events E_v = {X_lambda cap (v + S) != empty}
   are i.i.d. with probability p = 1 - exp(-lambda * Area(S)).
4. Adjacency => distance <= 1: For any adjacent v, v + c_i in L and any
   x = v + u in v + S, y = v + c_i + w in v + c_i + S (so u, w in S),
   central symmetry of S gives -w in S, and the triangle inequality gives
       |x - y| = |(u - c_i/2) + (-w - c_i/2)| <= |u - c_i/2| + |-w - c_i/2|
               <= 1/2 + 1/2 = 1.
   Thus any open site-percolation cluster on L yields a connected component
   in the Gilbert disk graph X_lambda.
5. By Kesten's theorem (1980), p_c^{site}(T) = 1/2. Therefore, if
   1 - exp(-lambda * Area(S)) > 1/2, i.e. lambda > ln(2) / Area(S), then
   theta(lambda) > 0. Hence lambda_c <= ln(2) / Area(S).

Rigorous area lower bound:
Because S is convex and D_6-symmetric, any polygon P inscribed in a fundamental
sector [0, pi/6] of S (with vertices strictly inside V_s and inside all 6 disks
B_bar(c_k / 2, 1/2), verified in outward-rounded mpmath.iv interval arithmetic)
satisfies 12 * Area(P) <= Area(S). We certify lambda_c <= 3351/1000 = 3.351
(strictly below the 3.372 upper bound cited in the problem brief).
Lower bound: 7698/10000 = 3849/5000 = 0.7698 (Kong and Yeh 2007, cited in brief).
"""
import json
from fractions import Fraction
from mpmath import iv

def main():
    iv.dps = 50
    s = iv.mpf(2477) / iv.mpf(5000)  # 0.4954

    # 6 neighbor half-vectors c_k / 2
    half_c = []
    for k in range(6):
        ang = k * iv.pi / 3
        half_c.append((s / 2 * iv.cos(ang), s / 2 * iv.sin(ang)))

    # Sample N+1 angles in [0, pi/6], shrink r slightly so EVERY vertex is
    # rigorously verified in interval arithmetic to satisfy:
    #   u . (2 * half_c[k]) <= s^2 / 2   and   |u - half_c[k]|^2 <= 1/4
    N = 200
    dtheta = (iv.pi / 6) / N
    verts = []
    shrink = iv.mpf(1) - iv.mpf(10) ** (-20)
    for j in range(N + 1):
        t = j * dtheta
        ct = iv.cos(t)
        st = iv.sin(t)
        # Voronoi constraint at angle t in [0, pi/6] (tightest is k=0: u_x <= s/2)
        r_vor = (s / 2) / ct
        # Disk constraint at angle t (tightest is k=3: half_c = (-s/2, 0))
        r_disk = (-s * ct + iv.sqrt(iv.mpf(1) - s * s * st * st)) / 2
        r = iv.mpf(r_vor.a) if r_vor.a < r_disk.a else iv.mpf(r_disk.a)
        r = r * shrink
        x = r * ct
        y = r * st
        # Rigorous interval verification against ALL 6 Voronoi & disk constraints
        for hx, hy in half_c:
            # u . c_k <= s^2 / 2  <=>  2 * (x*hx + y*hy) <= s^2 / 2
            dot = iv.mpf(2) * (x * hx + y * hy)
            assert dot.b <= (s * s / 2).a, f"Voronoi fail at j={j}"
            d2 = (x - hx) ** 2 + (y - hy) ** 2
            assert d2.b <= iv.mpf(1) / 4, f"Disk fail at j={j}"
        verts.append((x, y))

    # Signed area of the fan of triangles (0, verts[j], verts[j+1])
    area_sec = iv.mpf(0)
    for j in range(N):
        x0, y0 = verts[j]
        x1, y1 = verts[j + 1]
        cross = x0 * y1 - x1 * y0
        assert cross.a > 0
        area_sec += cross / 2

    area_lo = (iv.mpf(12) * area_sec).a
    assert area_lo > 0
    lam_hi = (iv.log(2) / area_lo).b

    hi = Fraction(3351, 1000)  # 3.351 < 3.372 (margin -0.021)
    assert lam_hi <= float(hi) - 1e-6 or lam_hi <= iv.mpf(3351) / iv.mpf(1000)
    assert lam_hi <= (iv.mpf(3351) / iv.mpf(1000)).a

    lo = Fraction(7698, 10000)  # 3849/5000 = 0.7698
    print(json.dumps({"interval": [f"{lo.numerator}/{lo.denominator}", f"{hi.numerator}/{hi.denominator}"]}))

if __name__ == "__main__":
    main()
