"""Exact rational engine for YM-283 (no floating point anywhere).

Notation of the paper (paper/main.tex):
  C_m f(x)  = (m / x^m) int_0^x f(t) (x - t)^(m-1) dt          (Cesaro operator of order m)
  C*_m f(x) = m int_x^oo f(t) t^(-m) (t - x)^(m-1) dt           (Copson operator of order m)
For a finite atomic measure f = sum_i g_i delta_{s_i} these are
  C_m f(x)  = m x^(-m)  sum_i g_i (x - s_i)_+^(m-1)
  C*_m f(x) = m         sum_i g_i s_i^(-1) (1 - x/s_i)_+^(m-1)
and for integer m >= 1 and integer p >= 2 the p-th powers of their L^p norms are rational
numbers.  They are computed here exactly, piece by piece, with Fractions.

Constants:
  C(n,k,p)  = (n/(n+k))^p B((n-1)p+1, p-1) / B((n+k-1)p+1, p-1)   (Cesaro, reverse)
  C*(n,k,p) = (n/(n+k))^p (p(n+k-1)+1) / (p(n-1)+1)              (Copson, reverse)
"""
from fractions import Fraction as Fr

# ------------------------------------------------------------------ polynomials


def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else Fr(0)) + (b[i] if i < len(b) else Fr(0)) for i in range(n)]


def pscale(a, c):
    return [c * x for x in a]


def pmul(a, b):
    if not a or not b:
        return []
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def ppow(a, e):
    out = [Fr(1)]
    for _ in range(e):
        out = pmul(out, a)
    return out


def binom(n, k):
    if k < 0 or k > n:
        return 0
    num = 1
    den = 1
    for i in range(k):
        num *= n - i
        den *= i + 1
    return num // den


def linpow(c0, c1, e):
    """(c0 + c1 x)^e as a coefficient list."""
    return [Fr(binom(e, j)) * Fr(c0) ** (e - j) * Fr(c1) ** j for j in range(e + 1)]


def peval(a, x):
    s = Fr(0)
    for c in reversed(a):
        s = s * x + c
    return s


def pint(a, lo, hi):
    """int_lo^hi a(x) dx for a polynomial a."""
    prim = [Fr(0)] + [c / (j + 1) for j, c in enumerate(a)]
    return peval(prim, hi) - peval(prim, lo)


# ------------------------------------------------------------------ Beta function


def fact(n):
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def B_int(a, b):
    """Beta function B(a,b) for positive integers a, b (exact rational)."""
    assert a >= 1 and b >= 1
    return Fr(fact(a - 1) * fact(b - 1), fact(a + b - 1))


def C_const(n, k, p):
    """Reverse Cesaro constant C(n,k,p) for positive integers n, k and integer p >= 2."""
    return Fr(n, n + k) ** p * B_int((n - 1) * p + 1, p - 1) / B_int((n + k - 1) * p + 1, p - 1)


def Cstar_const(n, k, p):
    """Reverse Copson constant C*(n,k,p) (rational for rational n, k, p)."""
    n, k, p = Fr(n), Fr(k), Fr(p)
    assert p.denominator == 1
    return (n / (n + k)) ** int(p) * (p * (n + k - 1) + 1) / (p * (n - 1) + 1)


def misprint_const(n, k, p):
    """The third formula of the conjecture exactly as printed in arXiv:2609.22964 (Section 5):
    (n/(n+k))^p B(p(n-1)+1, 1) / B(p(n+k-1)+1, 1) = (n/(n+k))^p (p(n+k-1)+1)/(p(n-1)+1)."""
    return Cstar_const(n, k, p)


# ------------------------------------------------------------------ exact norms of atomic measures


def cesaro_pnorm_p(m, p, atoms):
    """||C_m f||_p^p for f = sum g_i delta_{s_i}, integer m >= 1, integer p >= 2, s_i > 0.

    On each interval between consecutive atoms, (C_m f)^p = m^p x^(-mp) P(x)^p with P a
    polynomial of degree <= m-1; every monomial x^(j - mp) has exponent <= -p <= -2, so the
    antiderivative is rational and the integral over the last (unbounded) piece converges."""
    assert m >= 1 and p >= 2
    atoms = sorted((Fr(s), Fr(g)) for s, g in atoms)
    total = Fr(0)
    P = []
    for idx, (s, g) in enumerate(atoms):
        P = padd(P, pscale(linpow(-s, 1, m - 1), g))
        lo = s
        hi = atoms[idx + 1][0] if idx + 1 < len(atoms) else None
        Q = ppow(P, p)
        for j, c in enumerate(Q):
            if c == 0:
                continue
            e = j - m * p          # exponent of x
            assert e <= -2
            # int x^e = x^(e+1)/(e+1)
            up = Fr(0) if hi is None else hi ** (e + 1) / (e + 1)
            total += c * (up - lo ** (e + 1) / (e + 1))
    return Fr(m) ** p * total


def copson_pnorm_p(m, p, atoms):
    """||C*_m f||_p^p for f = sum g_i delta_{t_i}, integer m >= 1, integer p >= 1, t_i > 0.

    C*_m f(x) = m sum_{t_i > x} g_i t_i^(-1) (1 - x/t_i)^(m-1) is a polynomial in x on each
    interval between consecutive atoms (and vanishes for x > max t_i)."""
    assert m >= 1 and p >= 1
    atoms = sorted((Fr(t), Fr(g)) for t, g in atoms)
    total = Fr(0)
    prev = Fr(0)
    for idx, (t, _) in enumerate(atoms):
        P = []
        for t2, g2 in atoms[idx:]:
            P = padd(P, pscale(linpow(1, -1 / t2, m - 1), g2 / t2))
        total += pint(ppow(P, p), prev, t)
        prev = t
    return Fr(m) ** p * total


# ------------------------------------------------------------------ Beta transference (Lemma 2.1)


def beta_transfer_lhs(alpha, kappa, u):
    """int_0^1 (1 - u/v)_+^(alpha-1) v^(alpha-1) (1-v)^(kappa-1) dv for integers alpha, kappa >= 1
    and rational 0 <= u < 1; equals int_u^1 (v-u)^(alpha-1) (1-v)^(kappa-1) dv."""
    u = Fr(u)
    poly = pmul(linpow(-u, 1, alpha - 1), linpow(1, -1, kappa - 1))
    return pint(poly, u, Fr(1))


def beta_transfer_rhs(alpha, kappa, u):
    return B_int(alpha, kappa) * (1 - Fr(u)) ** (alpha + kappa - 1)


# ------------------------------------------------------------------ the Minkowski step (Section 4)


def minkowski_step(n, k, p, hs):
    """Exact values (L, R) with
         L = E_V[ (sum_i h_i (1 - s_i/V)_+^(n-1))^p ],   V ~ Beta((n-1)p+1, kp),
         R = (sum_i h_i (1 - s_i)_+^(n+k-1))^p,
    for integers n, k >= 1, p >= 2 and pairs hs = [(s_i, h_i)] with 0 <= s_i.
    The paper proves L <= R (Minkowski in L^p(V) and Lemma 2.1)."""
    alpha, kappa = (n - 1) * p + 1, k * p
    hs = sorted((Fr(s), Fr(h)) for s, h in hs)
    # v^(alpha-1) (sum h (1-s/v)^(n-1))^p = (sum h (v-s)^(n-1))^p  on v > all active s
    L = Fr(0)
    cuts = [s for s, _ in hs if s < 1] + [Fr(1)]
    for j in range(len(cuts) - 1):
        lo, hi = cuts[j], cuts[j + 1]
        P = []
        for s, h in hs:
            if s <= lo:
                P = padd(P, pscale(linpow(-s, 1, n - 1), h))
        L += pint(pmul(ppow(P, p), linpow(1, -1, kappa - 1)), lo, hi)
    L /= B_int(alpha, kappa)
    R = sum((h * (1 - s) ** (n + k - 1) for s, h in hs if s < 1), Fr(0)) ** p
    return L, R


def geometric_tail(y, m):
    """Upper bound for sum_{j >= m} |y|^j with the mandatory guard.  No geometric series occurs
    in the YM-283 verification; the helper is kept (and tested) for protocol compliance."""
    y = Fr(y)
    assert abs(y) < 1
    r = max(Fr(1), Fr(1)) * abs(y)
    assert r < 1
    return r ** m / (1 - r)
