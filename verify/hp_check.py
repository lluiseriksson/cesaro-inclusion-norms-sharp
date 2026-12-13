"""YM-283 layer (b): 50 digit mpmath checks for real (non integer) parameters.

H1  Lemma 2.1 (Beta transference) for real alpha, kappa.
H2  Subordination (3.1): Theta_{n+k}(x) = E[Theta_n(xU)], U ~ Beta(n,k).
H3  Theorem 1.4 (Cesaro, weighted) and Theorem 1.5 (Copson) for real n, k, p and atomic f.
H4  Sharpness: f_eps = eps^{-1} 1_[1,1+eps], ratio increases to C(n,k,p,b).
H5  Phase transition: for n <= 1/p' the ratio for f_eps is unbounded.
H6  Forward inequality (Theorem 1.3) and sharpness via Mellin symbols.
H7  Theorem 1.7: two sided Laplace bounds and N_m increasing to N_infinity.
H8  Theorem 1.8: C(n,k,p)^(1/p) -> L(n,k) as p -> infinity.
H9  Remark 1.6: the printed third formula is not the norm for p != 2 (real p).
"""
from mpmath import mp, mpf, quad, beta, gamma, exp, inf

mp.dps = 50
TOL = mpf(10) ** (-30)
COUNT = [0]
Q = 4


def check(name, ok):
    COUNT[0] += 1
    print(("PASS " if ok else "FAIL ") + name, flush=True)
    if not ok:
        raise SystemExit("FAILED: " + name)


def Cconst(n, k, p, b=None):
    b = p - 1 if b is None else b
    return (n / (n + k)) ** p * beta((n - 1) * p + 1, b) / beta((n + k - 1) * p + 1, b)


def pquad(F, knots, Qt=4):
    """Integrate F over the union of [knots[i], knots[i+1]] (last knot may be inf).

    F(anchor, off) evaluates the integrand at x = anchor + off; the integrand must form
    differences x - s as (anchor - s) + off, so that no cancellation occurs near the
    integrable singularities sitting at the knots."""
    tot = mpf(0)
    for a, c in zip(knots[:-1], knots[1:]):
        if c == inf:
            aq = a ** (mpf(1) / Q)
            tot += quad(lambda w: Q * w ** (Q - 1) * F(a, w ** Q), [0, aq])
            tot += quad(lambda t: F(a, t), [a, 10 * a])  # x in [2a, 11a]
            # tail x = 1/y, y = w^Q: algebraic decay x^{-c}, c > 1, becomes a mild endpoint power
            yq = (1 / (11 * a)) ** (mpf(1) / Qt)
            tot += quad(lambda w: Qt * w ** (Qt - 1) * w ** (-2 * Qt) * F(0 * a, 1 / w ** Qt), [0, yq])
        else:
            # off = w^Q removes the integrable endpoint singularities d^e, e > -1
            hq = ((c - a) / 2) ** (mpf(1) / Q)
            tot += quad(lambda w: Q * w ** (Q - 1) * F(a, w ** Q), [0, hq])
            tot += quad(lambda w: Q * w ** (Q - 1) * F(c, -w ** Q), [0, hq])
    return tot


def cesaro_norm(m, p, sig, at):
    """int_0^infty x^{-sig} (C_m f)^p dx, f = sum g delta_s."""
    pts = sorted(s for s, _ in at)

    def F(anc, off):
        x = anc + off
        v = mpf(0)
        for s, g in at:
            d = (anc - s) + off
            if d > 0:
                v += g * d ** (m - 1)
        return (m * x ** (-m) * v) ** p * x ** (-sig)

    # integrand decays like x^{-(p+sig)}; choose the tail substitution so it becomes smooth
    return pquad(F, pts + [inf], Qt=max(4, int(2 / (p + sig - 1)) + 1))


def copson_norm(m, p, at):
    """int_0^infty (C*_m f)^p dx, f = sum g delta_t."""
    pts = sorted(s for s, _ in at)

    def F(anc, off):
        v = mpf(0)
        for t, g in at:
            d = (t - anc) - off
            if d > 0:
                v += g * t ** (-m) * d ** (m - 1)
        return (m * v) ** p

    return pquad(F, [mpf(0)] + pts)


def H1():
    for al, ka in [(mpf('0.3'), mpf('1.7')), (mpf('2.5'), mpf('0.4')), (mpf('4.2'), mpf('3.1'))]:
        for u in [mpf('0.1'), mpf('0.55'), mpf('0.9')]:
            lhs = pquad(lambda anc, off: ((anc - u) + off) ** (al - 1) * ((1 - anc) - off) ** (ka - 1), [u, mpf(1)])
            rhs = beta(al, ka) * (1 - u) ** (al + ka - 1)
            check("H1 Lemma 2.1 alpha=%s kappa=%s u=%s" % (al, ka, u), abs(lhs - rhs) < TOL)


def H2():
    def theta(m, x, at):
        return sum(g * (1 - s / x) ** (m - 1) for s, g in at if s < x)

    at = [(mpf(1), mpf(1)), (mpf('2.3'), mpf('0.7'))]
    for n, k in [(mpf('0.6'), mpf('1.3')), (mpf('2.2'), mpf('0.5'))]:
        x = mpf(5)
        # E[Theta_n(xU)] = sum_s g E[(1-s/(xU))_+^{n-1}], U ~ Beta(n,k)
        lhs = sum(g * pquad(lambda anc, off: ((anc - s / x) + off) ** (n - 1) * ((1 - anc) - off) ** (k - 1),
                            [s / x, mpf(1)]) for s, g in at) / beta(n, k)
        check("H2 subordination n=%s k=%s" % (n, k), abs(lhs - theta(n + k, x, at)) < TOL)


def H3():
    at = [(mpf(1), mpf(1)), (mpf('1.7'), mpf('0.6')), (mpf(4), mpf('2.5'))]
    for (n, k, p) in [(mpf('0.8'), mpf('0.45'), mpf(3)), (mpf('1.3'), mpf('2.1'), mpf('1.5')),
                      (mpf('2.7'), mpf('0.3'), mpf('2.5')), (mpf('0.5'), mpf('1.5'), mpf('1.25'))]:
        assert n > 1 - 1 / p
        for sig in [mpf(0), mpf('0.4'), mpf('-0.2')]:
            if p - 1 + sig <= 0:
                continue
            b = p - 1 + sig
            L = cesaro_norm(n, p, sig, at)
            R = cesaro_norm(n + k, p, sig, at)
            c = Cconst(n, k, p, b)
            check("H3 Cesaro n=%s k=%s p=%s sigma=%s ratio/C=%s" % (n, k, p, sig, mp.nstr(L / (c * R), 12)),
                  L < c * R * (1 - mpf(10) ** (-6)))
            one = [(mpf(2), mpf(1))]
            L1, R1 = cesaro_norm(n, p, sig, one), cesaro_norm(n + k, p, sig, one)
            check("H3 Cesaro single atom equality", abs(L1 - c * R1) < TOL * R1)
        cs = (n / (n + k)) ** p * (p * (n + k - 1) + 1) / (p * (n - 1) + 1)
        Ls, Rs = copson_norm(n, p, at), copson_norm(n + k, p, at)
        check("H3 Copson n=%s k=%s p=%s ratio/C*=%s" % (n, k, p, mp.nstr(Ls / (cs * Rs), 12)),
              Ls < cs * Rs * (1 - mpf(10) ** (-6)))
        # Copson = weighted Cesaro with sigma = 2-p (b = 1)
        check("H3 Copson constant equals C(n,k,p,b=1)", abs(cs - Cconst(n, k, p, mpf(1))) < TOL)


def step_norm(m, p, eps):
    """int (C_m f_eps)^p, f_eps = eps^{-1} 1_[1,1+eps]; C_m f = x^{-m} ((x-1)_+^m - (x-1-eps)_+^m)/eps."""
    def F(anc, off):
        x = anc + off
        d1 = (anc - 1) + off
        d2 = (anc - 1 - eps) + off
        v = d1 ** m - (d2 ** m if d2 > 0 else 0)
        return (x ** (-m) * v / eps) ** p

    return pquad(F, [mpf(1), 1 + eps, inf])


def H4():
    for (n, k, p) in [(mpf('0.9'), mpf('0.7'), mpf('2.5')), (mpf('1.6'), mpf('1.2'), mpf('1.5'))]:
        c = Cconst(n, k, p)
        prev = mpf(0)
        ok = True
        for eps in [mpf('0.5'), mpf('0.1'), mpf('0.01'), mpf('0.001')]:
            r = step_norm(n, p, eps) / step_norm(n + k, p, eps)
            ok = ok and prev < r < c
            prev = r
        check("H4 sharpness n=%s k=%s p=%s: ratio -> C, final gap %s" % (n, k, p, mp.nstr(1 - prev / c, 5)),
              ok and 1 - prev / c < mpf('0.01'))


def H5():
    p = mpf(3)  # 1/p' = 2/3
    for n in [mpf('0.5'), mpf(2) / 3]:
        k = mpf(1)
        rs = [step_norm(n, p, eps) / step_norm(n + k, p, eps) for eps in [mpf('0.1'), mpf('0.01'), mpf('0.001')]]
        check("H5 phase transition n=%s p=3: ratios %s unbounded" % (n, [mp.nstr(r, 5) for r in rs]),
              rs[0] < rs[1] < rs[2] and rs[2] > 2 * rs[0])


def H6():
    at = [(mpf(1), mpf(1)), (mpf('1.9'), mpf('0.4')), (mpf(3), mpf(2))]
    for (n, k, p) in [(mpf('0.75'), mpf('0.9'), mpf(3)), (mpf('1.5'), mpf('2.5'), mpf('1.5'))]:
        assert n > 1 - 1 / p
        F = beta(n + 1 - 1 / p, k) / beta(n + 1, k)
        a = cesaro_norm(n + k, p, 0, at) ** (1 / p)
        bb = cesaro_norm(n, p, 0, at) ** (1 / p)
        check("H6 forward n=%s k=%s p=%s ratio/F=%s" % (n, k, p, mp.nstr(a / (F * bb), 10)), a < F * bb)
        # Mellin symbol of t^{-1/p}: C_m t^{-g} = m B(1-g, m) x^{-g}
        g = 1 / p
        sym = (n + k) * beta(1 - g, n + k) / (n * beta(1 - g, n))
        check("H6 forward constant = Mellin symbol ratio at gamma=1/p", abs(sym - F) < TOL)


def H7():
    at = [(mpf(1), mpf(1)), (mpf('1.7'), mpf('0.6')), (mpf(4), mpf('2.5'))]

    def lap(p, b):
        return quad(lambda mu: mu ** (b - 1) * sum(g * exp(-mu * s) for s, g in at) ** p, [0, 1, 10, inf])

    for p in [mpf('1.5'), mpf(3)]:
        for sig in [mpf(0), mpf('0.4')]:
            b = p - 1 + sig
            Lb = lap(p, b)
            for n in [mpf('0.9'), mpf(2)]:
                if (n - 1) * p + 1 <= 0 or n <= 1 - (1 - sig) / p:
                    continue
                al = (n - 1) * p + 1
                up = n ** p * gamma(al) * p ** b / gamma(al + b) * Lb
                lo = (gamma(n + 1) / gamma(n + b / p)) ** p * Lb
                c = cesaro_norm(n, p, sig, at)
                check("H7 Laplace bounds p=%s sigma=%s n=%s" % (p, sig, n), lo < c < up)
    p = mpf('2.5')
    b = p - 1
    Ninf = p ** b / gamma(b) * lap(p, b)
    prev = mpf(0)
    ok = True
    for m in [mpf('0.7'), 1, 2, 5, 20, 80]:
        m = mpf(m)
        N = cesaro_norm(m, p, 0, at) / (m ** p * beta((m - 1) * p + 1, b))
        ok = ok and prev < N < Ninf
        prev = N
    check("H7 N_m increasing in m, N_80=%s < N_inf=%s" % (mp.nstr(prev, 10), mp.nstr(Ninf, 10)),
          ok and (Ninf - prev) / Ninf < mpf('0.005'))


def H8():
    for n, k in [(mpf(2), mpf('1.5')), (mpf('1.25'), mpf('0.5'))]:
        L = (n - 1) ** (n - 1) * (n + k) ** (n + k - 1) / (n ** (n - 1) * (n + k - 1) ** (n + k - 1))
        prev = mpf(0)
        ok = True
        for p in [10, 100, 1000, 10000, 100000]:
            r = Cconst(n, k, mpf(p)) ** (1 / mpf(p))
            ok = ok and prev < r < L
            prev = r
        check("H8 C(n,k,p)^(1/p) -> L(n,k) n=%s k=%s, gap %s" % (n, k, mp.nstr(L - prev, 5)),
              ok and L - prev < mpf('0.001'))


def H9():
    for p in [mpf('1.5'), mpf('2.5'), mpf(4)]:
        for n, k in [(mpf(1), mpf(1)), (mpf('1.5'), mpf('0.7'))]:
            printed = (n / (n + k)) ** p * beta(p * (n - 1) + 1, 1) / beta(p * (n + k - 1) + 1, 1)
            check("H9 printed formula != C at p=%s n=%s k=%s" % (p, n, k),
                  abs(printed - Cconst(n, k, p)) > mpf('0.01'))


if __name__ == "__main__":
    H1()
    H2()
    H3()
    H4()
    H5()
    H6()
    H7()
    H8()
    H9()
    print("HP_ALL_PASS (%d checks)" % COUNT[0])
