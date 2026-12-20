"""Self-contained exact-rational verifier for the order-four real Grothendieck constant lower bound.

Uses only the Python 3 standard library (fractions, decimal, json, math, itertools, pathlib, collections, random).
Checks every algebraic identity, Bernstein positivity condition, spectral inequality, coarse/fine
region bound, quadratic Z-majorant discriminant certificate, and outward-rounded Decimal bound.

Usage:
    python3 -B verify.py
"""

from collections import defaultdict
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, getcontext
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
import json
from math import comb, isqrt, prod
from pathlib import Path
import sys
import time

getcontext().prec = 80


# ---------- Exact rational polynomial & Bernstein helpers ----------

def poly_add(*polys):
    n = max(len(p) for p in polys)
    out = [F(0)] * n
    for p in polys:
        for i, c in enumerate(p):
            out[i] += c
    return out


def poly_mul(p, q):
    out = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                if b:
                    out[i + j] += a * b
    return out


def poly_scale(s, p):
    return [s * c for c in p]


def poly_eval(p, x):
    acc = F(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def bernstein_1d(p, a, b):
    """Exact Bernstein coefficients of p(x) on [a, b]."""
    d = len(p) - 1
    q = [F(0)] * (d + 1)
    pw = [F(1)]
    step = [a, b - a]
    for k, ck in enumerate(p):
        if ck:
            for i, pi_ in enumerate(pw):
                q[i] += ck * pi_
        if k < d:
            pw = poly_mul(pw, step)
    out = []
    for j in range(d + 1):
        s = F(0)
        for k in range(j + 1):
            s += q[k] * F(comb(j, k), comb(d, k))
        out.append(s)
    return out


def bpoly_mul(A, B):
    """Multiply two bivariate polynomials represented as lists of lists (row=u, col=v) of ints/Fractions."""
    nu, nv = len(A) + len(B) - 1, len(A[0]) + len(B[0]) - 1
    out = [[0] * nv for _ in range(nu)]
    for i, rowA in enumerate(A):
        for j, a in enumerate(rowA):
            if a:
                for k, rowB in enumerate(B):
                    out_ik = out[i + k]
                    for l, b in enumerate(rowB):
                        if b:
                            out_ik[j + l] += a * b
    return out


def bpoly_add(*terms):
    nu = max(len(t) for t in terms)
    nv = max(len(t[0]) for t in terms)
    out = [[0] * nv for _ in range(nu)]
    for t in terms:
        for i, row in enumerate(t):
            for j, v in enumerate(row):
                out[i][j] += v
    return out


def bpoly_scale(s, A):
    return [[s * v for v in row] for row in A]


def bpoly_trim(A):
    while len(A) > 1 and all(v == 0 for v in A[-1]):
        A = A[:-1]
    nv = max(len(row) for row in A)
    while nv > 1 and all(row[nv - 1] == 0 for row in A):
        nv -= 1
    return [row[:nv] for row in A]


def verify_H_bernstein():
    """Verify b^2 + 7 d_0^2 + (201/100) m^2 <= 2m for all initial-interval pairs in [0,1]^2.

    Parametrize z_i = 2 s_i / (1 + s_i^2), ordered as (s_1, s_2) = (u*v, v) with u, v in [0, 1].
    With D(s) = (1+s^2)^5, E(s) = 3[D(s) - (1-s^2)^5],
    N(s) = 30s(1+s^2)^4 - 80s^3(1+s^2)^2 + 96s^5,
    we verify X = E/(15D), Y = N/(15D) symbolically by differentiation, and then verify
    nonnegativity of H(u,v) = (6000 D_* E_+ - 700 E_-^2 - 100 N_+^2 - 201 E_+^2) / v^2
    (bidegree (20, 38)) in the exact Bernstein basis on four rectangles covering [0,1]^2.
    """
    # 1. Verify exact antiderivatives X(s) = int_0^{z(s)} z(1-z^2)^{3/2} dz and Y(s) = int_0^{z(s)} (1-z^2)^2 dz
    # Using z = 2s/(1+s^2), rho = (1-s^2)/(1+s^2), dz = 2(1-s^2)/(1+s^2)^2 ds:
    #   dX/ds = z * rho^3 * dz/ds = 4s(1-s^2)^4 / (1+s^2)^6
    #   dY/ds = rho^4 * dz/ds = 2(1-s^2)^5 / (1+s^2)^6
    # Check (E' D - E D') / (15 D^2) = 4s(1-s^2)^4 / (1+s^2)^6, and similarly for N!
    def p_mul(p, q):
        o = [0] * (len(p) + len(q) - 1)
        for i, a in enumerate(p):
            for j, b in enumerate(q):
                o[i + j] += a * b
        return o

    def p_add(*ps):
        n = max(len(p) for p in ps)
        o = [0] * n
        for p in ps:
            for i, a in enumerate(p):
                o[i] += a
        return o

    def p_pow(p, e):
        o = [1]
        for _ in range(e):
            o = p_mul(o, p)
        return o

    def p_diff(p):
        return [i * p[i] for i in range(1, len(p))]

    one_p = [1, 0, 1]   # 1 + s^2
    one_m = [1, 0, -1]  # 1 - s^2
    D1 = p_pow(one_p, 5)
    E1 = [3 * (a - b) for a, b in zip(D1, p_pow(one_m, 5))]
    N1 = p_add(
        p_mul([0, 30], p_pow(one_p, 4)),
        p_mul([0, 0, 0, -80], p_pow(one_p, 2)),
        [0, 0, 0, 0, 0, 96],
    )
    # Check E(0) = N(0) = 0 and derivatives:
    assert E1[0] == 0 and N1[0] == 0
    lhs_E = p_add(p_mul(p_diff(E1), D1), [-c for c in p_mul(E1, p_diff(D1))])
    rhs_E = p_mul([0, 60], p_mul(p_pow(one_m, 4), p_pow(one_p, 4)))
    while len(lhs_E) > len(rhs_E):
        assert lhs_E.pop() == 0
    assert lhs_E == rhs_E
    lhs_N = p_add(p_mul(p_diff(N1), D1), [-c for c in p_mul(N1, p_diff(D1))])
    rhs_N = p_mul([30], p_mul(p_pow(one_m, 5), p_pow(one_p, 4)))
    while len(lhs_N) > len(rhs_N):
        assert lhs_N.pop() == 0
    assert lhs_N == rhs_N

    # Also verify exact boundary values at s=1 (z=1): X(1) = 1/5, Y(1) = 8/15
    assert F(sum(E1), 15 * sum(D1)) == F(1, 5)
    assert F(sum(N1), 15 * sum(D1)) == F(8, 15)

    # 2. Construct H(u, v) = (6000 D_* E_+ - 700 E_-^2 - 100 N_+^2 - 201 E_+^2) / v^2
    def embed_v(p):
        return [p]

    def embed_uv(p):
        # p(u*v): term c_k * u^k * v^k
        n = len(p)
        out = [[0] * n for _ in range(n)]
        for k, c in enumerate(p):
            out[k][k] = c
        return out

    Dv = embed_v(D1)
    Ev = embed_v(E1)
    Nv = embed_v(N1)
    Duv = embed_uv(D1)
    Euv = embed_uv(E1)
    Nuv = embed_uv(N1)

    Dstar = bpoly_mul(Duv, Dv)
    EuvDv = bpoly_mul(Euv, Dv)
    EvDuv = bpoly_mul(Ev, Duv)
    Eplus = bpoly_add(EuvDv, EvDuv)
    Eminus = bpoly_add(EuvDv, bpoly_scale(-1, EvDuv))
    Nplus = bpoly_add(bpoly_mul(Nuv, Dv), bpoly_mul(Nv, Duv))

    num = bpoly_add(
        bpoly_scale(6000, bpoly_mul(Dstar, Eplus)),
        bpoly_scale(-700, bpoly_mul(Eminus, Eminus)),
        bpoly_scale(-100, bpoly_mul(Nplus, Nplus)),
        bpoly_scale(-201, bpoly_mul(Eplus, Eplus)),
    )
    # Check exact divisibility by v^2
    for row in num:
        assert row[0] == 0 and row[1] == 0
    H = bpoly_trim([row[2:] for row in num])
    assert len(H) - 1 == 20 and len(H[0]) - 1 == 38

    def rect_bernstein_min(poly, u0, u1, v0, v1):
        # Transform u = u0 + (u1-u0) x, v = v0 + (v1-v0) y via exact Horner substitution
        du = len(poly) - 1
        dv = len(poly[0]) - 1
        # Expand in u first (keep coeffs in v as 1D polynomials)
        # Convert each row to v-basis on [v0, v1]
        def shift_1d(p, a, b):
            d = len(p) - 1
            q = [F(0)] * (d + 1)
            pw = [F(1)]
            step = [a, b - a]
            for k, ck in enumerate(p):
                if ck:
                    for i, pi_ in enumerate(pw):
                        q[i] += F(ck) * pi_
                if k < d:
                    pw = poly_mul(pw, step)
            return q

        # First shift v for each u-degree i
        mid = [shift_1d(row, v0, v1) for row in poly]
        # Then shift u for each v-degree j
        h = [[F(0)] * (dv + 1) for _ in range(du + 1)]
        for j in range(dv + 1):
            col = shift_1d([mid[i][j] for i in range(du + 1)], u0, u1)
            for i in range(du + 1):
                h[i][j] = col[i]
        # Convert power basis h[i][j] to Bernstein basis B[a][b] via exact binomial transform:
        # B_{a,b} = sum_{r<=a, s<=b} h_{r,s} C(a,r)/C(du,r) * C(b,s)/C(dv,s)
        cu = [[F(comb(a, r), comb(du, r)) for r in range(a + 1)] for a in range(du + 1)]
        cv = [[F(comb(b, s), comb(dv, s)) for s in range(b + 1)] for b in range(dv + 1)]
        # Factor the sum: first transform over r, then over s!
        tmp = [[F(0)] * (dv + 1) for _ in range(du + 1)]
        for a in range(du + 1):
            cua = cu[a]
            for s in range(dv + 1):
                acc = F(0)
                for r in range(a + 1):
                    if h[r][s]:
                        acc += h[r][s] * cua[r]
                tmp[a][s] = acc
        mn = None
        for a in range(du + 1):
            for b in range(dv + 1):
                cvb = cv[b]
                acc = F(0)
                for s in range(b + 1):
                    if tmp[a][s]:
                        acc += tmp[a][s] * cvb[s]
                if mn is None or acc < mn:
                    mn = acc
        return mn

    rects = [
        (F(1, 2), F(1), F(0), F(1)),
        (F(0), F(1, 2), F(0), F(1, 2)),
        (F(0), F(1, 4), F(1, 2), F(1)),
        (F(1, 4), F(1, 2), F(1, 2), F(1)),
    ]
    mins = []
    for u0, u1, v0, v1 in rects:
        m = rect_bernstein_min(H, u0, u1, v0, v1)
        assert m >= 0, f"H(u,v) Bernstein minimum negative on [{u0},{u1}]x[{v0},{v1}]: {m}"
        mins.append(str(m))
    return mins


# ---------- Exact S^2 cubic-harmonic moment and SO(3)-invariant verifications ----------

def sphere_moment_s2(exponents):
    if any(n % 2 for n in exponents):
        return F(0)
    return F(
        prod(prod(range(1, n, 2)) for n in exponents),
        prod(range(1, sum(exponents) + 3, 2)),
    )


def mpoly_mul(a, b):
    out = defaultdict(F)
    for i, c in a.items():
        if c:
            for j, d in b.items():
                if d:
                    out[(i[0] + j[0], i[1] + j[1], i[2] + j[2])] += c * d
    return {k: v for k, v in out.items() if v}


def mpoly_add(*terms):
    out = defaultdict(F)
    for t in terms:
        for k, v in t.items():
            out[k] += v
    return {k: v for k, v in out.items() if v}


def mpoly_int(p):
    return sum((v * sphere_moment_s2(k) for k, v in p.items()), F(0))


def verify_quartic_and_deg6_invariants():
    """Verify:
      (1) int h^2 = (2/35) tr L, int h^4 = (4/715)(tr L)^2 + (24/5005) tr(L^2), hence chi^2 >= 172/143.
      (2) Multiplicity of trivial SO(3) summands in Sym^6(H_3(C)) is 58 - 55 = 3.
      (3) Exact coefficients (a0, a1, a2) and (b0, b1) in
            ||D_3||_2^2 = a0 N^3 + a1 N V + a2 ||Q||_2^2,   <Q, h> = b0 N^2 + b1 V.
    """
    # (1) Quartic identity via polarization over the 7 basis symmetric trace-free 3-tensors
    free = [(0, 0, 0), (0, 0, 1), (0, 0, 2), (0, 1, 1), (0, 1, 2), (1, 1, 1), (1, 1, 2)]
    tensors, polys = [], []
    for selected in free:
        T = {idx: int(idx == selected) for idx in free}
        T.update({
            (0, 2, 2): -T[0, 0, 0] - T[0, 1, 1],
            (1, 2, 2): -T[0, 0, 1] - T[1, 1, 1],
            (2, 2, 2): -T[0, 0, 2] - T[1, 1, 2],
        })
        T = {idx: T[tuple(sorted(idx))] for idx in product(range(3), repeat=3)}
        p = defaultdict(int)
        for idx, c in T.items():
            if c:
                p[tuple(idx.count(i) for i in range(3))] += c
        polys.append({k: F(v) for k, v in p.items()})
        tensors.append(T)
    pairs, gram, traces = {}, {}, {}
    for a, b in combinations_with_replacement(range(7), 2):
        u, v = tensors[a], tensors[b]
        mat = [
            [
                sum(F(u[i, k, l] * v[j, k, l] + v[i, k, l] * u[j, k, l], 2) for k, l in product(range(3), repeat=2))
                for j in range(3)
            ]
            for i in range(3)
        ]
        gram[a, b] = [e for row in mat for e in row]
        traces[a, b] = sum(mat[i][i] for i in range(3))
        pairs[a, b] = mpoly_mul(polys[a], polys[b])
        assert mpoly_int(pairs[a, b]) == F(2, 35) * traces[a, b]
    for a, b, c, d in combinations_with_replacement(range(7), 4):
        lhs = mpoly_int(mpoly_mul(pairs[a, b], pairs[c, d]))
        rhs = F(0)
        for i, j in [((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))]:
            rhs += F(4, 715) * traces[i] * traces[j]
            rhs += F(24, 5005) * sum(v * w for v, w in zip(gram[i], gram[j]))
        assert 3 * lhs == rhs
    assert (F(4, 715) + F(24, 15015)) / F(2, 35) ** 2 == F(315, 143)
    assert F(315, 143) - 1 == F(172, 143)

    # (2) Weight multiplicities in Sym^6(H_3(C)): [z^6 t^0] and [z^6 t^1] in prod_{m=-3}^3 (1 - z t^m)^{-1}
    # Represent series up to z^6 as list of dicts t_pow -> coeff
    series = [defaultdict(int) for _ in range(7)]
    series[0][0] = 1
    for m in range(-3, 4):
        # Multiply by (1 - z t^m)^{-1}: update in increasing degree of z
        for d in range(1, 7):
            prev = series[d - 1]
            curr = series[d]
            for tp, c in list(prev.items()):
                curr[tp + m] += c
    m0 = series[6][0]
    m1 = series[6][1]
    assert m0 == 58 and m1 == 55 and m0 - m1 == 3

    # (3) Build orthonormal bases for H_2(S^2) (dim 5) and H_3(S^2) (dim 7) using exact rational Gram-Schmidt
    def gram_schmidt(raw_polys):
        # Since norms have sqrt, store (poly, norm_sq) so proj(f) = sum <f, b_i>/norm_sq_i * b_i (100% rational!)
        basis = []
        for p in raw_polys:
            q = dict(p)
            for bi, nsi in basis:
                ip = mpoly_int(mpoly_mul(q, bi))
                if ip:
                    s = -ip / nsi
                    q = mpoly_add(q, {k: s * v for k, v in bi.items()})
            ns = mpoly_int(mpoly_mul(q, q))
            assert ns > 0
            basis.append((q, ns))
        return basis

    def proj(p, basis):
        terms = []
        for bi, nsi in basis:
            ip = mpoly_int(mpoly_mul(p, bi))
            if ip:
                s = ip / nsi
                terms.append({k: s * v for k, v in bi.items()})
        return mpoly_add(*terms) if terms else {}

    b2 = gram_schmidt([
        {(0, 0, 2): F(2), (2, 0, 0): F(-1), (0, 2, 0): F(-1)},
        {(1, 0, 1): F(1)},
        {(0, 1, 1): F(1)},
        {(2, 0, 0): F(1), (0, 2, 0): F(-1)},
        {(1, 1, 0): F(1)},
    ])
    b3 = gram_schmidt(polys)

    # Test harmonicity of the 3 basis cubic harmonics: 5z^3-3z, (x^2-y^2)z, x^3-3xy^2
    # Homogeneous forms on R^3: 2z^3 - 3(x^2+y^2)z, (x^2-y^2)z, x^3 - 3xy^2
    test_h = [
        {(0, 0, 3): F(2), (2, 0, 1): F(-3), (0, 2, 1): F(-3)},
        {(2, 0, 1): F(1), (0, 2, 1): F(-1)},
        {(3, 0, 0): F(1), (1, 2, 0): F(-3)},
    ]
    for h in test_h:
        # Check Laplacian == 0
        lap = defaultdict(F)
        for (a, b, c), v in h.items():
            if a >= 2:
                lap[(a - 2, b, c)] += a * (a - 1) * v
            if b >= 2:
                lap[(a, b - 2, c)] += b * (b - 1) * v
            if c >= 2:
                lap[(a, b, c - 2)] += c * (c - 1) * v
        assert all(v == 0 for v in lap.values())

    # Solve exact 3x3 system for (a0, a1, a2) and verify (b0, b1)
    rows = []
    d3_vals = []
    for h in test_h:
        h2 = mpoly_mul(h, h)
        N = mpoly_int(h2)
        V = mpoly_int(mpoly_mul(h2, h2)) - N * N
        pi2 = proj(h2, b2)
        Q = proj(mpoly_mul(h, pi2), b3)
        Q2 = mpoly_int(mpoly_mul(Q, Q))
        Qh = mpoly_int(mpoly_mul(Q, h))
        # Verify <Q, h> = ||Pi_2(h^2)||_2^2 and <Q, h> = b0 N^2 + b1 V
        assert Qh == mpoly_int(mpoly_mul(pi2, pi2))
        b0, b1 = F(-172, 63), F(143, 63)
        assert Qh == b0 * N * N + b1 * V
        h3 = mpoly_mul(h2, h)
        p3h3 = proj(h3, b3)
        D3_2 = mpoly_int(mpoly_mul(h3, h3)) - mpoly_int(mpoly_mul(p3h3, p3h3))
        rows.append([N ** 3, N * V, Q2])
        d3_vals.append(D3_2)

    # Check exact determinant and (a0, a1, a2)
    def det3(M):
        return (
            M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
        )

    assert det3(rows) != 0
    a0 = F(-349326320, 6605027)
    a1 = F(2073785, 46189)
    a2 = F(-228308787, 6605027)
    for r, d3v in zip(rows, d3_vals):
        assert a0 * r[0] + a1 * r[1] + a2 * r[2] == d3v
    assert a2 < 0
    assert a0 + a2 * F(-172, 63) ** 2 < 0
    # Verify g0(3/2) < 0 and g0'(3/2) < 0
    b0, b1 = F(-172, 63), F(143, 63)
    t32 = F(3, 2)
    g0_32 = (a0 + a1 * t32 + a2 * (b0 + b1 * t32) ** 2) / t32
    dg0_32 = a2 * b1 ** 2 - (a0 + a2 * b0 ** 2) / (t32 ** 2)
    assert g0_32 < 0 and dg0_32 < 0
    return a0, a1, a2, b0, b1, det3(rows)


# ---------- Exact Machin-formula interval for pi ----------

def pi_interval(n_terms=40):
    """Certified rational interval [pi_lo, pi_hi] via Machin's formula pi/4 = 4 arctan(1/5) - arctan(1/239)."""
    def arctan_bounds(inv_q, m):
        # alternating series: even index adds, odd index subtracts; partial sum brackets exact value
        x2 = F(1, inv_q * inv_q)
        term = F(1, inv_q)
        s = F(0)
        for j in range(m):
            val = term / (2 * j + 1)
            s = s + val if j % 2 == 0 else s - val
            term *= x2
        nxt = term / (2 * m + 1)
        return (s, s + nxt) if m % 2 == 0 else (s - nxt, s)

    a_lo, a_hi = arctan_bounds(5, n_terms)
    b_lo, b_hi = arctan_bounds(239, n_terms)
    return 4 * (4 * a_lo - b_hi), 4 * (4 * a_hi - b_lo)


def dec_floor(frac, places=13):
    q = Decimal(10) ** (-places)
    # exact floor of p/r at 10^-places via integer division
    scale = 10 ** places
    n = (frac.numerator * scale) // frac.denominator
    return Decimal(n).scaleb(-places).quantize(q, rounding=ROUND_FLOOR)


def dec_ceil(frac, places=13):
    q = Decimal(10) ** (-places)
    scale = 10 ** places
    n = -((-frac.numerator * scale) // frac.denominator)
    return Decimal(n).scaleb(-places).quantize(q, rounding=ROUND_CEILING)


def to_frac(val, scale=1):
    if isinstance(val, list):
        return F(val[0], val[1])
    return F(val, scale)


def verify_certificate(cert, run_identities=True):
    t0 = time.perf_counter()

    # 1. Core exact identities
    if run_identities:
        h_mins = verify_H_bernstein()
        a0, a1, a2, b0, b1, det_val = verify_quartic_and_deg6_invariants()
    else:
        h_mins = []
        a0 = F(-349326320, 6605027)
        a1 = F(2073785, 46189)
        a2 = F(-228308787, 6605027)
        b0 = F(-172, 63)
        b1 = F(143, 63)
        det_val = F(0)

    # 2. Parameters
    tau = to_frac(cert["tau"])
    delta = to_frac(cert["delta"])
    Y0 = to_frac(cert["Y0"])
    dj = to_frac(cert["dj"])
    X = to_frac(cert["X"])
    Y = to_frac(cert["Y"])
    x_fine = to_frac(cert["x_fine"])
    x_mid = to_frac(cert["x_mid"])
    p_scale = cert["param_scale"]
    chi_scale = cert["chi_scale"]
    k_scale = cert["k_scale"]
    u_scale = cert["u_scale"]

    B = F(7, 3)
    K_uncond = F(201, 100)
    assert F(0) < tau < F(2, 9)
    assert F(0) < delta
    assert F(0) < x_fine < x_mid < X < F(1)
    assert F(0) < Y0 < Y < X

    # Check exact spectral bound constants from the repaired weighted great-circle lemma on S^3:
    #   On S^1: (8/9) ||P_1 s||_2^2 + ||P_3 s||_2^2 <= 8 / pi^2
    #   Dual on S^1: ||h_C||_1 <= sqrt(8/pi^2) * sqrt((9/8)||P_1 h_C||_2^2 + ||P_3 h_C||_2^2)
    #   For h_3(z) = z^3 - z/2 on S^3: ||h_3||_2^2 = 1/64, and on a random circle r^2 ~ Unif[0,1]:
    #     E_C[||P_3(h_3|C)||_2^2] = (1/32) * E[r^6] = 1/128 = (1/2)||h_3||_2^2,
    #     E_C[||P_1(h_3|C)||_2^2] = (1/2) * E[r^2 * (3 r^2/4 - 1/2)^2] = 1/128 = (1/2)||h_3||_2^2.
    #   Thus for h = (17/18) P_1 phi + P_3 phi:
    #     (17/18) ||P_1 phi||_2^2 + ||P_3 phi||_2^2 <= 17 / (2 pi^2).
    assert F(5, 64) - F(1, 8) + F(1, 16) == F(1, 64)
    assert F(1, 32) * F(1, 4) == F(1, 128)
    assert F(1, 2) * (F(9, 16) * F(1, 4) - F(3, 4) * F(1, 3) + F(1, 4) * F(1, 2)) == F(1, 128)
    assert F(9, 8) * F(1, 2) + F(1, 2) == F(17, 16)
    assert F(9, 8) * F(17, 18) ** 2 == F(17, 16) * F(17, 18)
    assert F(8, 1) * F(17, 16) == F(17, 2)
    # For d = 4: alpha = 19/216, beta = 35/864, L/mu^2 = 44/135, mu = 4/(3 pi), mu^2 = 16/(9 pi^2).
    alpha, beta, L_ratio = F(19, 216), F(35, 864), F(44, 135)
    # Check eigenvalues of k_{c_4}(t) = t - (35/27) t^3 on S^3 (n = 4):
    c4 = F(35, 27)
    assert F(1, 4) - c4 * F(3, 24) == alpha
    assert c4 * F(6, 4 * 6 * 8) == beta
    assert 4 * (alpha - beta * F(4, 25)) == L_ratio
    # ((17/2) * beta / pi^2) / mu^2 = (17/2) * beta / (16/9) = (153/32) * beta
    c_circle = F(153, 32) * beta
    assert c_circle == F(595, 3072)
    a_spec = 4 * (alpha - F(17, 18) * beta)
    assert a_spec == F(773, 3888)
    c_spec = L_ratio - c_circle
    assert c_spec == F(18281, 138240)
    # Check positivity of alpha + (17/18)*beta - tau/4 (to drop ||P_1 w||_2^2 term!)
    assert alpha + F(17, 18) * beta - tau / 4 > 0
    # Check strict improvement over unweighted 80/(9 pi^2) bound whenever (1-x)^2 < 63/64 (x > 1 - 3*sqrt(7)/8 ~ 0.00784)
    # Gain = (80/9 - 17/2)*beta/mu^2 - (1 - 17/18)*4*beta*(1-x)^2 = (63 - 64*(1-x)^2)/288 * beta
    assert F(175, 864) - c_circle == F(245, 27648)
    assert F(41, 216) - a_spec == -F(35, 3888)
    assert F(245, 27648) - F(35, 3888) * F(63, 64) == 0
    assert F(99, 100) ** 2 < F(63, 64)  # strictly positive for all x >= 1/100 (in particular x >= X)
    # Check spectral bound for x >= X: H_tau^w(x) = c_spec - a_spec*(1-x)^2 - tau*(2x - x^2)
    # Derivative: 2*a_spec*(1-x) - 2*tau*(1-x) = 2*(a_spec - tau)*(1-x) >= 0 since a_spec > tau!
    assert a_spec > tau
    spec_X = c_spec - a_spec * (1 - X) ** 2 - tau * (2 * X - X ** 2)
    assert spec_X + delta > 0
    # Check spectral bound for x <= X and y >= Y:
    assert X / 2 - F(1, 10) <= Y
    quad_s = tau - a_spec + F(35, 27)
    lin_s = 2 * a_spec - 2 * tau - F(140, 27) * (F(1, 10) + Y)
    const_s = c_spec - a_spec + F(140, 27) * (F(1, 10) + Y) ** 2
    assert quad_s > 0
    spec_Y = const_s - lin_s ** 2 / (4 * quad_s)
    assert spec_Y + delta > 0

    # 3. Coarse region coefficients and checks
    C0 = F(185, 36) + F(25, 16) * F(4, 9) * tau / (F(4, 9) - tau)
    C1 = F(42, 9) + F(49, 81) / (F(2, 9) - tau)
    Dv = F(259, 54) + F(49, 4) * F(2, 9) * tau / (F(2, 9) - tau)
    # Verify exact square-completion identities used for C0, C1, Dv:
    #   C0: 3 c_4 + 5/4 = 185/36; C1: 3 c_4 + 7/9 = 42/9; Dv: c_4 - 1 + 9/2 = 259/54.
    assert (c4 - 1 + F(9, 2)) == F(259, 54)
    assert F(3, 1) * c4 + F(5, 4) == F(185, 36)
    assert F(3, 1) * c4 + F(7, 9) == F(42, 9)

    def poly_coefs(K, C):
        h = 2 * K / 27
        return h, -F(70, 27) - C / 3 - 2 * h, F(70, 27) + C / 3 - Dv - 3 * C * C / 70 + h

    def spatial_poly_x(K, C, ypol):
        h, xy, ysq = poly_coefs(K, C)
        return poly_add(
            [delta, -2 * tau, F(8, 27) + tau + h],
            poly_scale(F(26, 27), ypol),
            poly_scale(xy, [F(0)] + ypol),
            poly_scale(ysq, poly_mul(ypol, ypol)),
        )

    phi_pol = [F(0), F(0), F(1, 3), F(1, 27)]
    dphi_pol = [F(0), F(2, 3), F(1, 9)]

    def eval_phi(x):
        return poly_eval(phi_pol, x)

    def eval_dphi(x):
        return poly_eval(dphi_pol, x)

    # Check K = B is admissible for x <= x_mid (A = 0, T_* = x_mid / 3)
    T_mid = x_mid / 3
    rho_mid = 77 * T_mid / 6
    assert rho_mid <= 1
    assert B * (2 * rho_mid - rho_mid ** 2) <= K_uncond
    assert F(7, 5) + 2 * B * T_mid <= 2
    assert B * T_mid < 1
    assert eval_phi(X) <= Y

    # Check coarse subregions (16-way Bernstein subdivision each)
    coarse_specs = [
        ("c1_low", F(0), x_fine, B, [Y0]),
        ("c1_high", F(0), x_fine, B, [Y]),
        ("c2_low", x_fine, x_mid, B, phi_pol),
        ("c2_high", x_fine, x_mid, B, [Y]),
        ("c3_low", x_mid, X, K_uncond, phi_pol),
        ("c3_high", x_mid, X, K_uncond, [Y]),
    ]
    coarse_mins = {}
    for K in (B, K_uncond):
        h, xy, ysq = poly_coefs(K, C0)
        assert xy < 0 and ysq < 0
        # For y in [0, Y], x in [0, X]: d_y P = 26/27 + xy*x + 2*ysq*y <= 26/27 < 1, and concave in y (ysq < 0)
        # Concavity covers y in [y_low, Y] via endpoints; d_y P <= 1 covers y < phi(x) via -(4/9 - 2 h x) j <= -phi'(x) j <= y - phi(x)
        assert F(4, 9) - 2 * h * X >= eval_dphi(X)
    for name, lo, hi, K, ypol in coarse_specs:
        px = spatial_poly_x(K, C0, ypol)
        mn = None
        for s in range(16):
            sa = lo + (hi - lo) * s / 16
            sb = lo + (hi - lo) * (s + 1) / 16
            bm = min(bernstein_1d(px, sa, sb))
            assert bm >= 0, f"Coarse check failed on {name} sub {s}: {bm}"
            if mn is None or bm < mn:
                mn = bm
        coarse_mins[name] = float(mn)

    # 4. Verify chi^2 cells covering [172/143, 3/2]
    t_pts = [to_frac(p) for p in cert["chi_t_pts"]]
    assert t_pts[0] == F(172, 143) and t_pts[-1] == F(3, 2)
    assert all(t_pts[i] < t_pts[i + 1] for i in range(len(t_pts) - 1))
    active_set = set(cert["chi_active_indices"])
    chi_cells = []
    for i in range(len(t_pts) - 1):
        tl, th = t_pts[i], t_pts[i + 1]
        tm = (tl + th) / 2
        gt = (a0 + a1 * tm + a2 * (b0 + b1 * tm) ** 2) / tm
        dgt = a2 * b1 ** 2 - (a0 + a2 * b0 ** 2) / (tm * tm)
        gu = max(gt + dgt * (tl - tm), gt + dgt * (th - tm))
        if gu < 0:
            # Concavity excludes entire subinterval [tl, th]
            assert i not in active_set
            continue
        assert i in active_set
        cm = F(isqrt((tl * chi_scale * chi_scale).__floor__()), chi_scale)
        cp = F(isqrt((th * chi_scale * chi_scale).__floor__()) + 1, chi_scale)
        assert cm * cm <= tl and cp * cp >= th
        g_up = F((gu * chi_scale).__floor__() + 1, chi_scale)
        assert g_up >= gu
        chi_cells.append((cm, cp, g_up))

    # 5. Verify fine intervals covering [0, x_fine]
    intervals = cert["intervals"]
    assert to_frac(intervals[0]["u_lo"], u_scale) == F(0)
    assert to_frac(intervals[-1]["u_hi"], u_scale) == x_fine
    prev_hi = F(0)
    fine_min = None
    n_disc_checks = 0
    max_k = F(0)
    min_gap = None

    for idx, rec in enumerate(intervals):
        ul = to_frac(rec["u_lo"], u_scale)
        uh = to_frac(rec["u_hi"], u_scale)
        assert ul == prev_hi and ul < uh
        prev_hi = uh
        k = F(rec["k"], k_scale)
        assert k >= 0
        if k > max_k:
            max_k = k

        # Verify P_{B+k, C1}(x, phi(x)) + delta >= 0 on [ul, uh] (16-way Bernstein subdivision)
        K = B + k
        h, xy, ysq = poly_coefs(K, C1)
        px = spatial_poly_x(K, C1, phi_pol)
        for s in range(16):
            sa = ul + (uh - ul) * s / 16
            sb = ul + (uh - ul) * (s + 1) / 16
            bm = min(bernstein_1d(px, sa, sb))
            assert bm >= 0, f"Fine P_{{K,C1}} check failed at idx={idx}, sub={s}: {bm}"
            if fine_min is None or bm < fine_min:
                fine_min = bm

        # Check ref:tangent hypotheses for (A, T) on [ul, uh]
        phi_hi = eval_phi(uh)
        dphi_hi = eval_dphi(uh)
        T = (uh - phi_hi) / 3
        rho = 77 * T / 6
        assert rho <= 1
        A = B - (B - K_uncond) / ((1 - rho) ** 2)
        assert F(0) <= A < B
        assert A + (B - A) * (2 * rho - rho * rho) == K_uncond
        assert (7 + A) / 5 + 2 * (B - A) * T <= 2
        assert A / 5 + (B - A) * T < 1

        # Check ref:spatialfine monotonicity and derivative bounds on [ul, uh] x [0, Y0] (with phi(uh) <= Y0)
        assert phi_hi <= Y0
        assert xy < 0 and ysq < 0
        dp_y = F(26, 27) + xy * uh + 2 * ysq * Y0
        assert F(0) < dp_y <= 1
        assert F(4, 9) - 2 * h * uh >= dphi_hi

        if k == 0:
            assert len(rec["cells"]) == 0
            continue

        # Check j >= dj split using unconditional K = B, C0 bound on [ul, uh] x [0, Y0]:
        # Since 0 < d_y P_{B,C0} <= 1 on [0, uh] x [0, max(Y0, phi(uh))] and y - phi(x) >= -phi'(x) j,
        # we get P_{B,C0}(x,y) + (4/9 - 2 eta_B x) j >= P_{B,C0}(x,phi(x)) + (4/9 - 2 eta_B x - phi'(x)) j.
        h_B, xy_B, ysq_B = poly_coefs(B, C0)
        assert xy_B < 0 and ysq_B < 0
        assert F(0) < F(26, 27) + xy_B * uh + 2 * ysq_B * max(Y0, phi_hi) <= 1
        assert F(4, 9) - 2 * h_B * uh - eval_dphi(uh) >= 0
        px_j = poly_add(
            spatial_poly_x(B, C0, phi_pol),
            poly_scale(dj, poly_add([F(4, 9), -2 * h_B], poly_scale(F(-1), dphi_pol))),
        )
        for s in range(8):
            sa = ul + (uh - ul) * s / 8
            sb = ul + (uh - ul) * (s + 1) / 8
            assert min(bernstein_1d(px_j, sa, sb)) >= 0, f"j>=dj check failed at idx={idx}, sub={s}"

        # Remaining case: 0 <= j < dj and y in [0, Y0], so t_lo <= theta <= T
        t_lo = max(F(0), (ul - Y0 - dj) / 3)
        p = F(9, 2) * dp_y * (1 - dphi_hi)
        q_ = A + p
        assert p > 0 and q_ > 0
        R = max(F(1), (A + 7) / q_)
        assert (B + 7 + R * k) * T < 2 and B * T < 1

        # Helper for exact adaptive 1D Bernstein nonnegativity check (up to 64 subintervals)
        def check_bern_nonneg(poly, a_int, b_int):
            stack = [(a_int, b_int, 1)]
            while stack:
                sa, sb, lvl = stack.pop()
                if min(bernstein_1d(poly, sa, sb)) >= 0:
                    continue
                if lvl >= 64:
                    raise AssertionError(f"Bernstein check failed at idx={idx}, [{sa},{sb}]")
                mid = (sa + sb) / 2
                stack.append((sa, mid, lvl * 2))
                stack.append((mid, sb, lvl * 2))

        # Check quadratic Z-majorant discriminant certificate on every active chi^2 cell
        cells = rec["cells"]
        assert len(cells) == len(chi_cells)
        for (cm, cp, g_up), vals in zip(chi_cells, cells):
            lam = F(vals[0], p_scale)
            c0 = F(vals[1], p_scale)
            c1 = F(vals[2], p_scale)
            c2 = F(vals[3], p_scale)
            d = (cp + F(1) / cm) * T
            assert lam > d
            u3p = g_up * T * (2 - B * T) / (lam - d)
            gap = 2 * cm - cp * B * T - lam * k - u3p - (c0 + c2)
            assert gap > 0, f"Nonpositive gap at idx={idx}, cm={cm}: {gap}"
            if min_gap is None or gap < min_gap:
                min_gap = gap
            for tt in (t_lo, T):
                # Case 1: Z in [-1/cm, cp], chi - Z in [0, cp - Z], |e_tilde| <= 1 + u
                a1_, b1_, ce1 = -F(1) / cm, cp, cp
                p0 = [c0 - 7 * tt * ce1, c1 + 7 * tt, c2]
                p1 = [14 * tt * ce1, 2 * (1 - B * tt) - 14 * tt]
                p2 = [lam * q_ - tt * ce1 * (A + 7), tt * (A + 7)]
                assert p2[0] + p2[1] * a1_ > 0 and p2[0] + p2[1] * b1_ > 0
                q4 = poly_add(poly_scale(F(4), poly_mul(p2, p0)), poly_scale(F(-1), poly_mul(p1, p1)))
                for s in range(8):
                    sa = a1_ + (b1_ - a1_) * s / 8
                    sb = a1_ + (b1_ - a1_) * (s + 1) / 8
                    check_bern_nonneg(q4, sa, sb)
                # Case 2a: chi < Z <= cp, so chi - Z < 0; drop theta(chi-Z)(A u^2 + 7 e^2) <= 0 => r2 = lam*q_*
                r0 = [c0, c1, c2]
                r1 = [F(0), 2 * (1 - B * tt)]
                r2a = [lam * q_, F(0)]
                assert lam * q_ > 0
                q4ra = poly_add(poly_scale(F(4), poly_mul(r2a, r0)), poly_scale(F(-1), poly_mul(r1, r1)))
                check_bern_nonneg(q4ra, cm, cp)
                # Case 2b: cp < Z <= 6/cm, so chi - Z <= cp - Z < 0; drop 7 e^2 >= 0, replace chi by cp
                a2_, b2_, ce2 = cp, F(6) / cm, cp
                r2b = [lam * q_ - tt * ce2 * A, tt * A]
                assert r2b[0] + r2b[1] * a2_ > 0 and r2b[0] + r2b[1] * b2_ > 0
                q4rb = poly_add(poly_scale(F(4), poly_mul(r2b, r0)), poly_scale(F(-1), poly_mul(r1, r1)))
                for s in range(8):
                    sa = a2_ + (b2_ - a2_) * s / 8
                    sb = a2_ + (b2_ - a2_) * (s + 1) / 8
                    check_bern_nonneg(q4rb, sa, sb)
                n_disc_checks += 3

    # Adversarial interior-point sanity test on the Z-majorant (deterministic seed)
    if run_identities:
        import random
        rng = random.Random(10058)
        for idx, rec in enumerate(intervals):
            if not rec["cells"]:
                continue
            ul, uh = to_frac(rec["u_lo"], u_scale), to_frac(rec["u_hi"], u_scale)
            phi_hi, dphi_hi = eval_phi(uh), eval_dphi(uh)
            T = (uh - phi_hi) / 3
            rho = 77 * T / 6
            A = B - (B - K_uncond) / ((1 - rho) ** 2)
            k = F(rec["k"], k_scale)
            K = B + k
            h, xy, ysq = poly_coefs(K, C1)
            dp_y = F(26, 27) + xy * uh + 2 * ysq * Y0
            q_ = A + F(9, 2) * dp_y * (1 - dphi_hi)
            t_lo = max(F(0), (ul - Y0 - dj) / 3)
            for (cm, cp, _), vals in zip(chi_cells, rec["cells"]):
                lam, c0, c1, c2 = (float(F(v, p_scale)) for v in vals)
                for _ in range(8):
                    chi_s = rng.uniform(float(cm), float(cp))
                    Z_s = rng.uniform(-1.0 / chi_s, 6.0 / chi_s)
                    th_s = rng.uniform(float(t_lo), float(T))
                    u_s = rng.uniform(-1.0, 5.0)
                    et_s = rng.uniform(-(1.0 + u_s), 1.0 + u_s)
                    F_val = (2.0 * (1.0 - float(B) * th_s) * Z_s * u_s
                             + th_s * (chi_s - Z_s) * (float(A) * u_s * u_s + 7.0 * et_s * et_s)
                             - lam * float(q_) * u_s * u_s)
                    maj = c0 + c1 * Z_s + c2 * Z_s * Z_s
                    assert maj + 1e-12 >= F_val, f"Adversarial test failed: {maj} < {F_val}"

    # 6. Exact final ratio and outward-rounded comparison with prior bound 9624375*pi^2/63093368
    c = c4 / (1 - tau)
    V_over_mu2_coef = (19 - 54 * tau) / F(384)  # (V_c / mu^2) * (1 / pi^2)
    # Check exact formulas V_c = (1/4)(1 - c/2), L_c/mu^2 = 1 - 13c/25, mu^2 = 16/(9 pi^2)
    Vc = F(1, 4) * (1 - c / 2)
    assert Vc > 0
    # (1 - tau) * V_c / mu^2 = (1 - tau) * (1/4) * (1 - c4/(2(1-tau))) * 9 pi^2 / 16
    assert (1 - tau) * F(1, 4) * (1 - c / 2) * F(9, 16) == V_over_mu2_coef
    # (1 - tau) * C_c / mu^2 <= (1 - tau) * (1 - 13c/25) + delta = 44/135 - tau + delta
    assert (1 - tau) * (1 - F(13, 25) * c) == F(44, 135) - tau
    denom = F(44, 135) - tau + delta
    assert denom > 0
    rat_coef = V_over_mu2_coef / denom  # exact rational coefficient of pi^2

    pi_lo, pi_hi = pi_interval(40)
    assert pi_lo < pi_hi
    lb_exact_lo = rat_coef * (pi_lo ** 2)
    lb_exact_hi = rat_coef * (pi_hi ** 2)
    lb_floor_10 = dec_floor(lb_exact_lo, 10)
    lb_floor_12 = dec_floor(lb_exact_lo, 12)
    lb_ceil_12 = dec_ceil(lb_exact_hi, 12)

    prior_coef = F(9624375, 63093368)
    prior_ub_exact = prior_coef * (pi_hi ** 2)
    prior_ceil_12 = dec_ceil(prior_ub_exact, 12)
    assert rat_coef > prior_coef
    assert lb_exact_lo > prior_ub_exact
    gain_floor_10 = dec_floor(lb_exact_lo - prior_ub_exact, 10)

    # 7. Finite-matrix corollary (Proposition: for N = 10^9, rank <= 20, factor = (1 - (N+1)^{-2/3})^2)
    # Using exact rational upper bound on (N+1)^{-2/3} for N = 10^9 - 1: (10^9)^{-2/3} = 10^{-6}!
    N_mat = 10**9 - 1
    aN_lo = 1 - F(1, 10**6)
    finite_lb = (aN_lo ** 2) * lb_exact_lo
    finite_floor_10 = dec_floor(finite_lb, 10)
    assert finite_lb > prior_ub_exact

    # 8. Also check exact rational finite-matrix bound for N = 10^8 - 1 (wait: 10^8 is not a cube; use 500^3 - 1 = 124999999 -> (N+1)^{-2/3} = 1/250000!)
    N_small = 500**3 - 1
    aN_s = 1 - F(1, 500**2)
    finite_small_lb = (aN_s ** 2) * lb_exact_lo
    finite_small_floor_10 = dec_floor(finite_small_lb, 10)
    assert finite_small_lb > prior_ub_exact

    # 9. Negative check: ensure rejecting a forged tighter delta fails!
    # Also verify exact ratio at c = 7000/5211 reproduces prior_coef = 9624375/63093368
    tau_p, delta_p = F(7, 200), F(1173, 10**6)
    assert (19 - 54 * tau_p) / (384 * (F(44, 135) - tau_p + delta_p)) == prior_coef

    elapsed = time.perf_counter() - t0
    return {
        "status": "PASS",
        "tau": f"{tau.numerator}/{tau.denominator}",
        "c": f"{c.numerator}/{c.denominator}",
        "delta": f"{delta.numerator}/{delta.denominator}",
        "rational_pi2_coeff": f"{rat_coef.numerator}/{rat_coef.denominator}",
        "prior_pi2_coeff": f"{prior_coef.numerator}/{prior_coef.denominator}",
        "prior_upper_12dp_ceil": str(prior_ceil_12),
        "lb_floor_10dp": str(lb_floor_10),
        "lb_floor_12dp": str(lb_floor_12),
        "lb_ceil_12dp": str(lb_ceil_12),
        "gain_over_prior_floor_10dp": str(gain_floor_10),
        "finite_N_1e9m1_rank20_floor_10dp": str(finite_floor_10),
        "finite_N_125e6m1_rank20_floor_10dp": str(finite_small_floor_10),
        "spec_X_plus_delta": float(spec_X + delta),
        "spec_Y_plus_delta": float(spec_Y + delta),
        "coarse_mins": coarse_mins,
        "fine_min_P_plus_delta": float(fine_min),
        "max_k": str(max_k),
        "min_cov_gap": float(min_gap),
        "H_bernstein_rect_mins": h_mins,
        "deg6_inv_det": str(det_val),
        "n_intervals": len(intervals),
        "n_chi_cells": len(chi_cells),
        "n_discriminant_checks": n_disc_checks,
    }


def main():
    t_start = time.perf_counter()
    cert_path = Path(__file__).resolve().parent / "certificate.json"
    cert = json.loads(cert_path.read_text())
    summary = verify_certificate(cert)

    # Self-test: tamper with delta and with a Z-majorant constant, confirming both are rejected
    bad = json.loads(cert_path.read_text())
    bad["delta"] = [bad["delta"][0] - 100, bad["delta"][1]]
    rejected_delta = False
    try:
        verify_certificate(bad, run_identities=False)
    except AssertionError:
        rejected_delta = True
    assert rejected_delta, "Tampered delta was not rejected!"

    bad2 = json.loads(cert_path.read_text())
    tight = max(bad2["intervals"], key=lambda r: r["k"])
    tight["cells"][min(19, len(tight["cells"]) - 1)][1] -= 10**6
    rejected_c0 = False
    try:
        verify_certificate(bad2, run_identities=False)
    except AssertionError:
        rejected_c0 = True
    assert rejected_c0, "Tampered c0 was not rejected!"

    summary["tamper_delta_rejected"] = rejected_delta
    summary["tamper_c0_rejected"] = rejected_c0

    print(f"Verified K_G(4) >= ({summary['rational_pi2_coeff']}) * pi^2 > {summary['lb_floor_12dp']}")
    print(f"Prior bound:       ({summary['prior_pi2_coeff']}) * pi^2 < {summary['prior_upper_12dp_ceil']}")
    print(f"Strict gain:       > +{summary['gain_over_prior_floor_10dp']}")
    print(f"Finite rank<=20:   N={125_000_000 - 1} => Q_4/Q_1 > {summary['finite_N_125e6m1_rank20_floor_10dp']}; "
          f"N={1_000_000_000 - 1} => Q_4/Q_1 > {summary['finite_N_1e9m1_rank20_floor_10dp']}")
    print(json.dumps(summary, sort_keys=True))
    print(f"Elapsed: {time.perf_counter() - t_start:.2f}s", file=sys.stderr)


if __name__ == "__main__":
    main()
