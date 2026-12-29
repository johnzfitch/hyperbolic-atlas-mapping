#!/usr/bin/env python3
"""Exact checks for the composition table of
"A Mapping Calculus for the Hyperbolic Atlas" (Section "Composition rules").

Every check is exact: integer, rational or symbolic arithmetic with sympy.
Run:  python3 composition_table_checks.py > composition_table_checks_output.txt
"""
import random
from fractions import Fraction as Fr

import sympy as sp

random.seed(20261227)
I = sp.I
OK = []


def check(name, cond):
    OK.append(bool(cond))
    print(("PASS  " if cond else "FAIL  ") + name)


# ---------------------------------------------------------------------------
# 1. The substitutions N1, N3 and the embedding iota_n (families M3, M5, M1)
# ---------------------------------------------------------------------------
print("== 1. M1, M3, M5 as matrices on C^{n+1} ==")


def N1(n):
    return sp.diag(1, *([I] * n))


def N3(n):
    return sp.diag(*([1] * n), I)


def iota(n):
    """C^{n+1} -> C^{n+2}: add the coordinate x_{n+1} = 0."""
    m = sp.zeros(n + 2, n + 1)
    for k in range(n + 1):
        m[k, k] = 1
    return m


def swap_last_two(n):
    """Permutation matrix on C^{n+2} that exchanges x_n and x_{n+1}."""
    m = sp.eye(n + 2)
    m[n, n] = m[n + 1, n + 1] = 0
    m[n, n + 1] = m[n + 1, n] = 1
    return m


def Qform(n, p_last_negative=0):
    """diag(-1, 1, ..., 1) of size n+1."""
    return sp.diag(-1, *([1] * n))


for n in range(2, 8):
    i_n = iota(n)
    s = swap_last_two(n)
    c1 = N1(n + 1) * i_n == i_n * N1(n)                 # M1-M3: exact
    c2 = N3(n + 1) * i_n == i_n                           # M5 after M1 moves nothing
    c3 = N3(n + 1) * i_n != i_n * N3(n)                   # so M1-M5 is not exact
    c4 = N3(n + 1) * (s * i_n) == (s * i_n) * N3(n)       # exact after the swap
    c5 = N1(n) * N3(n) == N3(n) * N1(n)                   # M3-M5
    c6 = (N1(n) ** 2) * N3(n) == N3(n) * (N1(n) ** 2)     # M4 = N1^2 with M5
    c7 = s.T * Qform(n + 1) * s == Qform(n + 1)           # the swap is an isometry
    c8 = (s * sp.Matrix([1] + [0] * (n + 1))) == sp.Matrix([1] + [0] * (n + 1))
    check(f"n={n}: N1 iota = iota N1; N3 iota = iota != iota N3; "
          f"N3 (swap iota) = (swap iota) N3; N1 N3 = N3 N1; N1^2 N3 = N3 N1^2; "
          f"swap in O(n+1,1), fixes the base point",
          c1 and c2 and c3 and c4 and c5 and c6 and c7 and c8)

# signatures at the four vertices of the square, and the weight kappa = (p-q)/2
print("\n== 2. Signatures and weights at the four vertices ==")


def signature(M):
    d = [sp.nsimplify(M[k, k]) for k in range(M.shape[0])]
    assert M == sp.diag(*d)
    return (sum(1 for x in d if x > 0), sum(1 for x in d if x < 0))


def kappa(p, q):
    return Fr(p - q, 2)


for n in range(2, 8):
    Qm = Qform(n)
    sig = {
        "H": signature(Qm),
        "S": signature(N1(n).T * Qm * N1(n)),
        "AdS": signature(N3(n).T * Qm * N3(n)),
        "dS": signature((N1(n) * N3(n)).T * Qm * (N1(n) * N3(n))),
    }
    want = {"H": (n, 1), "S": (0, n + 1), "AdS": (n - 1, 2), "dS": (1, n)}
    k = {v: kappa(*sig[v]) for v in sig}
    wantk = {"H": Fr(n - 1, 2), "S": -Fr(n + 1, 2), "AdS": Fr(n - 3, 2), "dS": -Fr(n - 1, 2)}
    check(f"n={n}: signatures {sig}, weights "
          + ", ".join(f"{v}:{k[v]}" for v in k), sig == want and k == wantk)

# ---------------------------------------------------------------------------
# 3. rho, the reflections, and the weights along the ladders
# ---------------------------------------------------------------------------
print("\n== 3. rho, reflections and weights along M1 and M2 ==")


def rho(d, n):
    """rho of H^n_F, d = dim_R F: (m_alpha + 2 m_2alpha)/2, m_alpha = d(n-1), m_2alpha = d-1."""
    return Fr(d * (n - 1) + 2 * (d - 1), 2)


def kappaF(d, n):
    """weight of the real form of F^{n+1}: signature (dn, d)."""
    return kappa(d * n, d)


check("rho: (n-1)/2, n, 2n+1 for R, C, H and 11 for the octonionic plane",
      all(rho(1, n) == Fr(n - 1, 2) and rho(2, n) == n and rho(4, n) == 2 * n + 1
          for n in range(2, 30)) and rho(8, 2) == 11)
s_ = sp.symbols("s")


def R(d, n):
    return lambda s: 2 * rho(d, n) - s


check("M1-M4: R_{n+1} R_n is s -> s + d on the ladder over F (d = 1, 2, 4)",
      all(sp.simplify(R(d, n + 1)(R(d, n)(s_)) - (s_ + d)) == 0
          for d in (1, 2, 4) for n in range(2, 12)))
check("M2-M4: R_C R_R is s -> s + n + 1, R_H R_C is s -> s + 2n + 2, and s -> s + 12 for H, O at n = 2",
      all(sp.simplify(R(2, n)(R(1, n)(s_)) - (s_ + n + 1)) == 0
          and sp.simplify(R(4, n)(R(2, n)(s_)) - (s_ + 2 * n + 2)) == 0 for n in range(2, 12))
      and sp.simplify(R(8, 2)(R(4, 2)(s_)) - (s_ + 12)) == 0)
check("opening example: on H^3, s = 1/2: reflect then restrict gives 3/2, restrict then reflect gives 1/2",
      R(1, 3)(Fr(1, 2)) == Fr(3, 2) and R(1, 2)(Fr(1, 2)) == Fr(1, 2))
check("M1-M7: M1 raises the weight by d/2, the same step as rho",
      all(kappaF(d, n + 1) - kappaF(d, n) == Fr(d, 2) == rho(d, n + 1) - rho(d, n)
          for d in (1, 2, 4) for n in range(2, 12)))
check("M7: the weight is rho_n on the real ladder, rho - 1 on the complex, rho - 3 on the quaternionic one",
      all(kappaF(1, n) == rho(1, n) and kappaF(2, n) == rho(2, n) - 1
          and kappaF(4, n) == rho(4, n) - 3 for n in range(2, 12)))
check("M2-M7: each step of M2 doubles the weight: (n-1)/2, n-1, 2(n-1)",
      all(kappaF(1, n) == Fr(n - 1, 2) and kappaF(2, n) == n - 1 and kappaF(4, n) == 2 * (n - 1)
          for n in range(2, 12)))
check("M3-M7: N1 turns the signature (dn, d) into (0, dn + d), the weight d(n-1)/2 into -d(n+1)/2",
      all(kappaF(d, n) == Fr(d * (n - 1), 2) and kappa(0, d * n + d) == -Fr(d * (n + 1), 2)
          and kappa(0, d * n + d) != kappaF(d, n) for d in (1, 2, 4) for n in range(2, 12)))
check("M5-M7: (p,q) -> (p-1,q+1) lowers the weight by 1; (4,1) -> 3/2, (3,2) -> 1/2",
      all(kappa(p - 1, q + 1) - kappa(p, q) == -1 for p in range(1, 9) for q in range(0, 9))
      and kappa(4, 1) == Fr(3, 2) and kappa(3, 2) == Fr(1, 2))
check("M6-M7: the weights at the two ends of a Hopf map agree: (2d,d) and (d+1,1) both give d/2",
      all(kappaF(d, 2) == kappa(d + 1, 1) == Fr(d, 2) for d in (1, 2, 4)))
print("      2 rho at the two ends of the Hopf maps, d = 1, 2, 4, 8:",
      [(str(2 * rho(d, 2)), str(2 * rho(1, d + 1))) for d in (1, 2, 4, 8)])
check("M4-M6: 2 rho is 1, 4, 10, 22 on H^2_F and d = 1, 2, 4, 8 on H^{d+1}_R",
      [2 * rho(d, 2) for d in (1, 2, 4, 8)] == [1, 4, 10, 22]
      and [2 * rho(1, d + 1) for d in (1, 2, 4, 8)] == [1, 2, 4, 8])
check("M4-M6: the two reflections differ by the translation by 2 rho - d = 2(d-1) = 0, 2, 6, 14",
      [2 * rho(d, 2) - 2 * rho(1, d + 1) for d in (1, 2, 4, 8)] == [0, 2, 6, 14])
check("M1-M6: dim of the boundary of H^3_F is 2, 5, 11, never 1, 3, 7 or 15",
      [3 * d - 1 for d in (1, 2, 4)] == [2, 5, 11]
      and not set([2, 5, 11]) & {1, 3, 7, 15})

# ---------------------------------------------------------------------------
# 4. Plane waves on the four quadrics (M4 with M3 and M5)
# ---------------------------------------------------------------------------
print("\n== 4. Plane waves: -Laplace b(x,xi)^(-s) = s(n-1-s) b(x,xi)^(-s) on {b = -1} ==")


def laplace_ratio(eps, xi, u0):
    """Quadric {b(x,x) = -1}, b = diag(eps), as a graph x_0 = x_0(u) over u = (x_1..x_n).
    Returns (Laplace-Beltrami f)/f for f = b(x,xi)^(-s), at the point u0, as a polynomial in s.
    The Laplace-Beltrami operator is div grad of the metric induced by b."""
    n = len(eps) - 1
    u = sp.symbols(f"u1:{n + 1}")
    s = sp.symbols("s")
    x0 = sp.sqrt((-1 - sum(eps[k + 1] * u[k] ** 2 for k in range(n))) / eps[0])
    x = [x0] + list(u)
    g = sp.zeros(n, n)
    for a in range(n):
        for b in range(n):
            g[a, b] = sum(eps[k] * sp.diff(x[k], u[a]) * sp.diff(x[k], u[b]) for k in range(n + 1))
    ginv = g.inv()
    detg = g.det()
    L = sum(eps[k] * x[k] * xi[k] for k in range(n + 1))    # b(x, xi)
    # f = L^(-s):  f_a/f = -s L_a/L,  and div grad f / f is assembled without powers
    # sqrt|g| is replaced by a branch w of sqrt(det g) or sqrt(-det g); the ratio does not depend on it
    w2 = detg
    total = 0
    for a in range(n):
        for b in range(n):
            # (1/w) d_a ( w g^{ab} f_b ) / f
            # = g^{ab} (f_ab/f) + d_a(g^{ab}) f_b/f + (d_a w / w) g^{ab} f_b/f,  d_a w / w = d_a(w2)/(2 w2)
            Lb = sp.diff(L, u[b])
            La = sp.diff(L, u[a])
            Lab = sp.diff(L, u[a], u[b])
            fb = -s * Lb / L
            fab = s * (s + 1) * La * Lb / L ** 2 - s * Lab / L
            total += ginv[a, b] * fab + sp.diff(ginv[a, b], u[a]) * fb \
                + sp.diff(w2, u[a]) / (2 * w2) * ginv[a, b] * fb
    val = total.subs(dict(zip(u, u0)))
    return sp.expand(sp.nsimplify(sp.simplify(val))), s


def null_vector(eps):
    """A null vector of diag(eps) with Gaussian rational entries (real if the form is indefinite)."""
    n1 = len(eps)
    pos = [k for k in range(n1) if eps[k] > 0]
    neg = [k for k in range(n1) if eps[k] < 0]
    xi = [sp.Integer(0)] * n1
    if pos and neg:
        # 3^2 + 4^2 = 5^2 spread over one or two coordinates of each sign
        if len(pos) >= 2:
            xi[pos[0]], xi[pos[1]], xi[neg[0]] = 3, 4, 5
        elif len(neg) >= 2:
            xi[neg[0]], xi[neg[1]], xi[pos[0]] = 3, 4, 5
        else:
            xi[pos[0]], xi[neg[0]] = 1, 1
    else:
        xi[0], xi[1] = 1, I
        if n1 > 2:
            xi[2] = 0
    assert sp.simplify(sum(eps[k] * xi[k] ** 2 for k in range(n1))) == 0
    return xi


def rational_point(eps):
    """A rational point of {sum eps x^2 = -1} with x_0 > 0, by projection from the point e_0
    (all four forms have eps_0 = -1). Returns u0 = (x_1, ..., x_n)."""
    n = len(eps) - 1
    assert eps[0] == -1
    while True:
        v = [sp.Rational(random.randint(-9, 9), random.randint(1, 5)) for _ in range(n + 1)]
        bvv = sum(eps[k] * v[k] ** 2 for k in range(n + 1))
        bpv = eps[0] * v[0]
        if bvv == 0 or bpv == 0:
            continue
        t = -2 * bpv / bvv
        x = [(1 if k == 0 else 0) + t * v[k] for k in range(n + 1)]
        if x[0] < 0:
            x = [-c for c in x]
        assert sum(eps[k] * x[k] ** 2 for k in range(n + 1)) == -1
        if x[0] > 0 and any(c != 0 for c in x[1:]):
            return x[1:]


for n in (2, 3, 4):
    Qd = [-1] + [1] * n
    forms = {
        "H^n  (Q)": Qd,
        "S^n  (Q after N1)": [-1] * (n + 1),
        "AdS_n (Q after N3)": [-1] + [1] * (n - 1) + [-1],
        "dS_n (Q after N1 N3)": [-1] * n + [1],
    }
    for name, eps in forms.items():
        xi = null_vector(eps)
        good = True
        for trial in range(2):
            u0 = rational_point(eps)
            ratio, s = laplace_ratio(eps, xi, u0)
            good = good and sp.expand(-ratio - s * (n - 1 - s)) == 0
        check(f"n={n}, {name}, signature {(sum(e > 0 for e in eps), sum(e < 0 for e in eps))}: "
              f"-Laplace f = s(n-1-s) f at 2 rational points", good)

# the plane wave with xi = (1, 0, ..., 0, 1) is y^s in upper half-space coordinates
for n in (2, 3, 4, 5):
    yv = sp.symbols("y", positive=True)
    uv = sp.symbols(f"v1:{n}", real=True)
    r2 = sum(t * t for t in uv)
    X = [(r2 + yv ** 2 + 1) / (2 * yv)] + [t / yv for t in uv] + [(r2 + yv ** 2 - 1) / (2 * yv)]
    onq = sp.simplify(-X[0] ** 2 + sum(t * t for t in X[1:]) + 1) == 0
    check(f"n={n}: upper half-space point (v, y) is on the hyperboloid, and x_0 - x_n = 1/y",
          onq and sp.simplify(X[0] - X[n] - 1 / yv) == 0)

# ---------------------------------------------------------------------------
# 5. The Hopf maps h(a,b) = (|a|^2 - |b|^2, 2 a conj(b)) over R, C, H, O
# ---------------------------------------------------------------------------
print("\n== 5. Hopf maps (M6) with M2, M3, M5 ==")


def cd_mul(x, y):
    """Cayley-Dickson product; x, y lists of length 1, 2, 4, 8.
    (a,b)(c,d) = (ac - conj(d) b, d a + b conj(c)). Length 2: C, 4: H, 8: O."""
    k = len(x)
    if k == 1:
        return [sp.expand(x[0] * y[0])]
    h = k // 2
    a, b, c, d = x[:h], x[h:], y[:h], y[h:]
    first = [p - q for p, q in zip(cd_mul(a, c), cd_mul(cd_conj(d), b))]
    second = [p + q for p, q in zip(cd_mul(d, a), cd_mul(b, cd_conj(c)))]
    return [sp.expand(t) for t in first + second]


def cd_conj(x):
    return [x[0]] + [-t for t in x[1:]]


def nsq(x):
    return sp.expand(sum(t * t for t in x))


def hopf(a, b):
    return [nsq(a) - nsq(b)] + [2 * t for t in cd_mul(a, cd_conj(b))]


# sanity of the algebras: norm is multiplicative, H associative, O alternative and not associative
for d in (1, 2, 4, 8):
    xs = sp.symbols(f"x0:{d}")
    ys = sp.symbols(f"y0:{d}")
    check(f"d={d}: |xy|^2 = |x|^2 |y|^2 (identity of polynomials)",
          sp.expand(nsq(cd_mul(list(xs), list(ys))) - nsq(list(xs)) * nsq(list(ys))) == 0)

for d in (1, 2, 4, 8):
    a = list(sp.symbols(f"a0:{d}"))
    b = list(sp.symbols(f"b0:{d}"))
    h = hopf(a, b)
    check(f"d={d}: |h(a,b)|^2 = (|a|^2+|b|^2)^2, so h maps S^(2d-1) to S^d",
          sp.expand(nsq(h) - (nsq(a) + nsq(b)) ** 2) == 0)
    # M3: N1 multiplies all real coordinates of a and b by i
    hN1 = [t.subs({**{v: I * v for v in a}, **{v: I * v for v in b}}, simultaneous=True) for t in h]
    check(f"d={d}: h(ia, ib) = -h(a,b), and the equation of the boundary becomes -|a|^2-|b|^2 = 1 (M3)",
          all(sp.expand(p + q) == 0 for p, q in zip(hN1, h))
          and sp.expand((nsq(a) + nsq(b)).subs({**{v: I * v for v in a}, **{v: I * v for v in b}},
                                                 simultaneous=True) + nsq(a) + nsq(b)) == 0)
    # M5: Wick rotation of the F-coordinate b (its d real coordinates)
    hW = [t.subs({v: I * v for v in b}, simultaneous=True) for t in h]
    hreal = [nsq(a) + nsq(b)] + [2 * t for t in cd_mul(a, cd_conj(b))]
    c_a = sp.expand(hW[0] - hreal[0]) == 0
    c_b = all(sp.expand(p - I * q) == 0 for p, q in zip(hW[1:], hreal[1:]))
    c_c = sp.expand(hreal[0] ** 2 - nsq(hreal[1:]) - (nsq(a) - nsq(b)) ** 2) == 0
    check(f"d={d}: h(a, ib) = (t, i w) with (t, w) = (|a|^2+|b|^2, 2 a conj(b)) real, "
          f"and t^2 - |w|^2 = (|a|^2-|b|^2)^2 (M5)", c_a and c_b and c_c)

# fibres: for b = m a the value depends only on m
for d in (1, 2, 4, 8):
    a = list(sp.symbols(f"a0:{d}"))
    m = list(sp.symbols(f"m0:{d}"))
    b = cd_mul(m, a)
    h = hopf(a, b)
    want = [nsq(a) * (1 - nsq(m))] + [2 * nsq(a) * t for t in cd_conj(m)]
    check(f"d={d}: h(a, m a) = |a|^2 (1 - |m|^2, 2 conj(m)): the fibres are the lines b = m a",
          all(sp.expand(p - q) == 0 for p, q in zip(h, want)))
for d in (2, 4):
    a = list(sp.symbols(f"a0:{d}"))
    b = list(sp.symbols(f"b0:{d}"))
    q = list(sp.symbols(f"q0:{d}"))
    h1 = hopf(cd_mul(a, q), cd_mul(b, q))
    h0 = hopf(a, b)
    check(f"d={d}: h(aq, bq) = |q|^2 h(a,b): the fibres are the orbits of the unit scalars (M4-M6)",
          all(sp.expand(p - nsq(q) * r) == 0 for p, r in zip(h1, h0)))

# M2-M6: the subalgebra F in F' is spanned by the first d units; h_{F'} restricts to h_F
for d, d2 in ((1, 2), (2, 4), (4, 8), (1, 8)):
    a = list(sp.symbols(f"a0:{d}"))
    b = list(sp.symbols(f"b0:{d}"))
    pad = [sp.Integer(0)] * (d2 - d)
    big = hopf(a + pad, b + pad)
    small = hopf(a, b)
    check(f"d={d} in d'={d2}: h_F' restricted to F^2 is h_F followed by R+F in R+F'",
          all(sp.expand(p - q) == 0 for p, q in zip(big[:d + 1], small))
          and all(sp.expand(t) == 0 for t in big[d + 1:]))

# octonions are not associative, so the fibres over O are not orbits of unit scalars
e = [[1 if k == j else 0 for k in range(8)] for j in range(8)]
check("O is not associative: (e1 e2) e4 = -e1 (e2 e4)",
      cd_mul(cd_mul(e[1], e[2]), e[4]) == [-t for t in cd_mul(e[1], cd_mul(e[2], e[4]))]
      and any(t != 0 for t in cd_mul(cd_mul(e[1], e[2]), e[4])))
a8 = [sp.Integer(random.randint(-5, 5)) for _ in range(8)]
b8 = [sp.Integer(random.randint(-5, 5)) for _ in range(8)]
q8 = [sp.Integer(random.randint(-5, 5)) for _ in range(8)]
lhs = hopf(cd_mul(a8, q8), cd_mul(b8, q8))
rhs = [nsq(q8) * t for t in hopf(a8, b8)]
check("O: h(aq, bq) != |q|^2 h(a,b) for a sample (a, b, q) with integer coordinates", lhs != rhs)

# ---------------------------------------------------------------------------
# 6. K contains the unit scalars (M4-M6), and the maps of M2 after M3 or M5
# ---------------------------------------------------------------------------
print("\n== 6. Unit scalars in K, and the points x and -x ==")
th = sp.symbols("theta", real=True)
al = sp.exp(I * th / 3)
A = al * sp.eye(2)
lam = al ** (-2)
check("C: (A, lambda) = (alpha 1, alpha^-2), alpha^3 = e^{i theta}, lies in S(U(2) x U(1)) "
      "and acts on the boundary by v -> e^{i theta} v",
      sp.simplify(A.det() * lam - 1) == 0 and sp.simplify(al / lam - sp.exp(I * th)) == 0)
# R in C: on H^n we have x_0^2 = 1 + x_1^2 + ... + x_n^2 >= 1, so the sheet x_0 > 0 holds one of
# x, -x. On S^n and AdS_n there are points with x_0 = 0, so no such choice separates x from -x.
for n in range(2, 6):
    on_sphere = [0, 1] + [0] * (n - 1)
    on_ads = [0] * n + [1]
    form_s = [-1] * (n + 1)
    form_ads = [-1] + [1] * (n - 1) + [-1]
    check(f"n={n}: S^n and AdS_n have a point with x_0 = 0",
          sum(e * c * c for e, c in zip(form_s, on_sphere)) == -1
          and sum(e * c * c for e, c in zip(form_ads, on_ads)) == -1)
# C in H: if x and x q have complex coordinates and x is not 0, then q is complex
c0, c1 = sp.symbols("c0 c1")
q = list(sp.symbols("q0:4"))
prod = cd_mul([c0, c1, 0, 0], q)
check("C in H: the part of c q outside C has norm^2 |c|^2 (q_2^2 + q_3^2), so c q in C forces q in C",
      sp.expand(prod[2] ** 2 + prod[3] ** 2 - (c0 ** 2 + c1 ** 2) * (q[2] ** 2 + q[3] ** 2)) == 0)

# ---------------------------------------------------------------------------
# 7. M2 with M4: e^{-s b} on the complex space and on its real points
# ---------------------------------------------------------------------------
print("\n== 7. Restriction from H^n_C to H^n_R keeps s (n = 2, 3) ==")


def siegel_check(n):
    """H^n_C as the Siegel domain {(z, u): y = Im z - |u|^2 > 0}, u in C^(n-1), with the metric
    h = d dbar(-log y). On the line u = 0 it is |dz|^2 / (4 y^2), of curvature -4, and e^{-b} = y^(1/2).
    The real points z = i q, u real, are the fixed points of the isometry (z, u) -> (-conj z, conj u).
    Returns the eigenvalue of y^sigma on H^n_C and on the real points, both for the Laplacian
    -div grad, as polynomials in sigma."""
    sg = sp.symbols("sigma")
    pr, q = sp.symbols("p q", real=True)
    ar = sp.symbols(f"a1:{n}", real=True)
    br = sp.symbols(f"b1:{n}", real=True)
    re = [pr] + list(ar)
    im = [q] + list(br)
    y = q - sum(a * a + b * b for a, b in zip(ar, br))

    def dz(f, k):
        return (sp.diff(f, re[k]) - I * sp.diff(f, im[k])) / 2

    def dzb(f, k):
        return (sp.diff(f, re[k]) + I * sp.diff(f, im[k])) / 2

    H = sp.Matrix(n, n, lambda j, k: sp.simplify(dzb(dz(-sp.log(y), j), k)))
    Hinv = H.inv()
    # complex space: div grad f = 4 sum Hinv[k, j] d_j dbar_k f; f = y^sigma, computed as a ratio
    lap = 0
    for j in range(n):
        for k in range(n):
            fjk = sg * (sg - 1) * dz(y, j) * dzb(y, k) / y ** 2 + sg * dzb(dz(y, j), k) / y
            lap += 4 * Hinv[k, j] * fjk
    eig_complex = sp.factor(sp.simplify(-lap))
    # real points: p = 0, b = 0, coordinates (q, a_1, ..)
    sub0 = {pr: 0, **{b: 0 for b in br}}
    coords = [q] + list(ar)
    vec = [sp.Matrix([I] + [0] * (n - 1))] + \
          [sp.Matrix([0] * (k + 1) + [1] + [0] * (n - 2 - k)) for k in range(n - 1)]
    H0 = H.subs(sub0)
    g = sp.Matrix(n, n, lambda a, b: sp.simplify(sp.re(sp.expand(
        sum(H0[j, k] * vec[a][j] * sp.conjugate(vec[b][k]) for j in range(n) for k in range(n))))))
    ginv = g.inv()
    w2 = g.det()
    y0 = y.subs(sub0)
    tot = 0
    for a in range(n):
        for b in range(n):
            ya, yb = sp.diff(y0, coords[a]), sp.diff(y0, coords[b])
            yab = sp.diff(y0, coords[a], coords[b])
            fb = sg * yb / y0
            fab = sg * (sg - 1) * ya * yb / y0 ** 2 + sg * yab / y0
            tot += ginv[a, b] * fab + sp.diff(ginv[a, b], coords[a]) * fb \
                + sp.diff(w2, coords[a]) / (2 * w2) * ginv[a, b] * fb
    eig_real = sp.factor(sp.simplify(-tot))
    return sg, eig_complex, eig_real


for n in (2, 3):
    sg, ec, er = siegel_check(n)
    s2 = 2 * sg                                          # y^sigma = e^{-s b} with s = 2 sigma
    check(f"n={n}: y^sigma = e^(-s b), s = 2 sigma, has the eigenvalue s(2n - s) on H^n_C "
          f"and s(n - 1 - s) on its real points: the same s, and rho = n and (n-1)/2",
          sp.expand(ec - s2 * (2 * n - s2)) == 0 and sp.expand(er - s2 * (n - 1 - s2)) == 0)

print()
print(f"{sum(OK)} of {len(OK)} checks passed")
raise SystemExit(0 if all(OK) else 1)
