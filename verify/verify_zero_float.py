"""YM-283 layer (a): zero-float verification with exact Fractions and Arb balls.

Checks the computational content of paper/main.tex:

  (A1) Lemma 2.1 (Beta transference), exactly, for all integers 1 <= alpha, kappa <= 12 and
       a rational grid of u in [0, 1].
  (A2) Constant identities: B(a,c)/B(a+b,c) = B(a,b)/B(a+c,b) (used in Section 4), the
       semigroup law C(n,k1,p) C(n+k1,k2,p) = C(n,k1+k2,p), agreement with Theorems 2.2,
       2.3, 2.4, 2.5 of Ben Said and Monsalve-Lopez, and the misprint: the third
       printed formula differs from the true constant for every integer p >= 3 (Remark 1.6).
  (A3) Theorems 1.4 and 1.5, exact instances: ||C_n f||_p^p <= C(n,k,p) ||C_{n+k} f||_p^p and
       ||C*_n f||_p^p <= C*(n,k,p) ||C*_{n+k} f||_p^p for 400 atomic measures, equality for
       one atom, strict inequality for two or more atoms.
  (A4) The Minkowski step (4.1) of Section 4, exact instances.
  (A5) Sharpness: two atoms merging, the ratio increases to the constant.
  (A6) Arb balls: the same identities for real (non integer) parameters, the misprint for
       real p, the limit p -> infinity of C(n,k,p)^(1/p) (Theorem 1.8) and the Laplace
       normalisation (Theorem 1.7).

No float literal, no float() call and no math/numpy/mpmath import occurs in this file or in
core.py; this is checked by the AST audit at the end ("AST (0, 0, 0)").
"""
import ast
import os
import random
import sys
from fractions import Fraction as Fr

from flint import arb, fmpq, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from core import (B_int, C_const, Cstar_const, misprint_const, cesaro_pnorm_p,  # noqa: E402
                  copson_pnorm_p, beta_transfer_lhs, beta_transfer_rhs, minkowski_step,
                  geometric_tail)

ctx.prec = 256
RESULTS = []


def check(name, ok):
    RESULTS.append((name, bool(ok)))
    print(("PASS " if ok else "FAIL ") + name, flush=True)
    if not ok:
        raise SystemExit("FAILED: " + name)


# ------------------------------------------------------------------ A1


def A1():
    grid = [Fr(j, 13) for j in range(13)] + [Fr(1, 1000), Fr(999, 1000)]
    cnt = 0
    for al in range(1, 13):
        for ka in range(1, 13):
            for u in grid:
                assert beta_transfer_lhs(al, ka, u) == beta_transfer_rhs(al, ka, u)
                cnt += 1
    check("A1 Lemma 2.1 exact for alpha,kappa in [1,12], %d cases" % cnt, True)


# ------------------------------------------------------------------ A2


def A2():
    cnt = 0
    for a in range(1, 9):
        for b in range(1, 9):
            for c in range(1, 9):
                assert B_int(a, c) / B_int(a + b, c) == B_int(a, b) / B_int(a + c, b)
                cnt += 1
    check("A2a Beta ratio identity B(a,c)/B(a+b,c) = B(a,b)/B(a+c,b), %d cases" % cnt, True)
    cnt = 0
    for n in range(1, 6):
        for k1 in range(1, 5):
            for k2 in range(1, 5):
                for p in range(2, 6):
                    assert C_const(n, k1, p) * C_const(n + k1, k2, p) == C_const(n, k1 + k2, p)
                    assert Cstar_const(n, k1, p) * Cstar_const(n + k1, k2, p) == Cstar_const(n, k1 + k2, p)
                    cnt += 1
    check("A2b semigroup law of C and C*, %d cases" % cnt, True)
    ok = True
    for n in range(1, 8):
        for k in range(1, 8):
            # BSML Theorem 2.2 (p = 2): (n/(n+k))^2 B(2n-1,1)/B(2n+2k-1,1)
            ok &= C_const(n, k, 2) == Fr(n, n + k) ** 2 * Fr(2 * n + 2 * k - 1, 2 * n - 1)
            # BSML Theorem 2.3 (p = 2) for C*
            ok &= Cstar_const(n, k, 2) == Fr(n, n + k) ** 2 * Fr(2 * (n + k - 1) + 1, 2 * (n - 1) + 1)
    for p in range(2, 12):
        # BSML Theorem 2.4: 2^(-p) B(1,p-1)/B(p+1,p-1);  Theorem 2.5: (p+1)/2^p
        ok &= C_const(1, 1, p) == Fr(1, 2 ** p) * B_int(1, p - 1) / B_int(p + 1, p - 1)
        ok &= Cstar_const(1, 1, p) == Fr(p + 1, 2 ** p)
    check("A2c agreement with Theorems 2.2-2.5 of arXiv:2609.22964", ok)
    ok = True
    for n in range(1, 6):
        for k in range(1, 6):
            ok &= misprint_const(n, k, 2) == C_const(n, k, 2)
            for p in range(3, 9):
                ok &= misprint_const(n, k, p) < C_const(n, k, p)
    check("A2d printed third formula: equal to C at p=2, strictly below C for p=3..8", ok)
    check("A2e misprint at (n,k,p)=(1,1,3): printed 1/2, true value 5/4",
          misprint_const(1, 1, 3) == Fr(1, 2) and C_const(1, 1, 3) == Fr(5, 4))


# ------------------------------------------------------------------ A3


def random_atoms(rng, natoms):
    atoms = []
    for _ in range(natoms):
        s = Fr(rng.randrange(1, 60), rng.randrange(1, 12)) + 1
        g = Fr(rng.randrange(1, 40), rng.randrange(1, 9))
        atoms.append((s, g))
    return atoms


def A3():
    rng = random.Random(283)
    cnt = 0
    min_gap = None
    for trial in range(400):
        n = rng.randrange(1, 5)
        k = rng.randrange(1, 4)
        p = rng.randrange(2, 5)
        natoms = 1 + trial % 4
        atoms = random_atoms(rng, natoms)
        if len(set(s for s, _ in atoms)) < natoms:
            continue
        L = cesaro_pnorm_p(n, p, atoms)
        R = cesaro_pnorm_p(n + k, p, atoms)
        Ls = copson_pnorm_p(n, p, atoms)
        Rs = copson_pnorm_p(n + k, p, atoms)
        c, cs = C_const(n, k, p), Cstar_const(n, k, p)
        if natoms == 1:
            assert L == c * R and Ls == cs * Rs
        else:
            assert L < c * R and Ls < cs * Rs
            gap = min(1 - L / (c * R), 1 - Ls / (cs * Rs))
            min_gap = gap if min_gap is None else min(min_gap, gap)
        cnt += 1
    check("A3 Theorems 1.4/1.5 exact on %d atomic measures (equality iff one atom), min relative gap %s"
          % (cnt, min_gap), cnt >= 390 and min_gap > 0)


# ------------------------------------------------------------------ A4


def A4():
    rng = random.Random(1665)
    cnt = 0
    for trial in range(300):
        n = rng.randrange(1, 4)
        k = rng.randrange(1, 3)
        p = rng.randrange(2, 4)
        hs = [(Fr(rng.randrange(0, 30), 31), Fr(rng.randrange(1, 9), rng.randrange(1, 5)))
              for _ in range(1 + trial % 3)]
        L, R = minkowski_step(n, k, p, hs)
        assert L <= R
        if len(hs) == 1:
            assert L == R
        cnt += 1
    check("A4 Minkowski step (4.1) exact, %d instances, equality for one atom" % cnt, True)


# ------------------------------------------------------------------ A5


def A5():
    ok = True
    for (n, k, p) in [(1, 1, 3), (2, 1, 2), (2, 3, 4), (3, 1, 3)]:
        c = C_const(n, k, p)
        prev = Fr(0)
        for e in [Fr(1, 2), Fr(1, 10), Fr(1, 100), Fr(1, 1000)]:
            at = [(Fr(1), Fr(1)), (1 + e, Fr(1))]
            r = cesaro_pnorm_p(n, p, at) / cesaro_pnorm_p(n + k, p, at)
            ok &= prev < r < c
            prev = r
        ok &= c - prev < Fr(1, 100) * c
    check("A5 sharpness: merging two atoms, ratio increases to C(n,k,p)", ok)


# ------------------------------------------------------------------ A6 (Arb balls)


def A(q):
    q = Fr(q)
    return arb(fmpq(q.numerator, q.denominator))


def Bb(a, b):
    return a.gamma() * b.gamma() / (a + b).gamma()


def Cb(n, k, p, b=None):
    if b is None:
        b = p - 1
    return (n / (n + k)) ** p * Bb((n - 1) * p + 1, b) / Bb((n + k - 1) * p + 1, b)


def A6():
    params = [(Fr(7, 10), Fr(1, 3), Fr(3, 2)), (Fr(5, 4), Fr(9, 4), Fr(5, 2)),
              (Fr(13, 5), Fr(1, 7), Fr(17, 4)), (Fr(2, 3), Fr(5, 2), Fr(7, 3))]
    ok = True
    for (n, k, p) in params:
        n_, k_, p_ = A(n), A(k), A(p)
        assert (n - 1) * p + 1 > 0
        al, ka = (n_ - 1) * p_ + 1, k_ * p_
        for b_ in [p_ - 1, A(1), A(Fr(2, 5))]:
            lhs = (n_ / (n_ + k_)) ** p_ * Bb(al, ka) / Bb(al + b_, ka)
            ok &= (lhs - Cb(n_, k_, p_, b_)).contains(0)
            # forward constant: ((n+k)/n) B(n+b/p,k)/B(n,k) = B(n+b/p,k)/B(n+1,k)
            f1 = (n_ + k_) / n_ * Bb(n_ + b_ / p_, k_) / Bb(n_, k_)
            ok &= (f1 - Bb(n_ + b_ / p_, k_) / Bb(n_ + 1, k_)).contains(0)
            # Laplace normalisation: n^p Gamma(al) p^b / Gamma(al+b) * Gamma(b) p^(-b) = n^p B(al,b)
            lap = n_ ** p_ * al.gamma() * p_ ** b_ / (al + b_).gamma() * b_.gamma() * p_ ** (-b_)
            ok &= (lap - n_ ** p_ * Bb(al, b_)).contains(0)
        # semigroup for real parameters
        k2 = A(Fr(3, 5))
        ok &= (Cb(n_, k_, p_) * Cb(n_ + k_, k2, p_) - Cb(n_, k_ + k2, p_)).contains(0)
        # Copson constant is the b = 1 case
        cs = (n_ / (n_ + k_)) ** p_ * (p_ * (n_ + k_ - 1) + 1) / (p_ * (n_ - 1) + 1)
        ok &= (cs - Cb(n_, k_, p_, A(1))).contains(0)
    check("A6a Arb: Beta ratio, forward constant, Laplace normalisation, semigroup, Copson = (b=1)", ok)
    ok = True
    for p in [Fr(3, 2), Fr(5, 2), Fr(7, 2), Fr(11, 3)]:
        p_ = A(p)
        printed = (A(1) / 2) ** p_ * (p_ * (1 + 1 - 1) + 1) / (p_ * (1 - 1) + 1)
        true_ = Cb(A(1), A(1), p_)
        diff = true_ - printed
        ok &= (diff > 0) if p > 2 else (diff < 0)
    check("A6b Arb: printed third formula differs from C(1,1,p) for p in {3/2,5/2,7/2,11/3}", ok)
    ok = True
    n_, k_ = A(2), A(Fr(3, 2))
    L = (n_ - 1) ** (n_ - 1) * (n_ + k_) ** (n_ + k_ - 1) / (n_ ** (n_ - 1) * (n_ + k_ - 1) ** (n_ + k_ - 1))
    prev = arb(0)
    for p in [10, 100, 1000, 10000]:
        p_ = A(p)
        r = Cb(n_, k_, p_) ** (1 / p_)
        ok &= bool(r > prev) and bool(r < L)
        prev = r
    ok &= bool(L - prev < A(Fr(1, 1000)))
    check("A6c Arb: C(2,3/2,p)^(1/p) increases with p towards L(2,3/2) = %s" % L.str(12), ok)


# ------------------------------------------------------------------ geometric tails


def A7():
    check("A7 geometric tail guard (vacuous: no geometric series in YM-283)",
          geometric_tail(Fr(1, 2), 3) == Fr(1, 4))


# ------------------------------------------------------------------ AST audit


def ast_audit():
    nf = ncall = nmath = 0
    for fn in ["verify_zero_float.py", "core.py"]:
        with open(os.path.join(HERE, fn), encoding="utf-8") as fh:
            tree = ast.parse(fh.read())
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, float):
                nf += 1
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "float":
                ncall += 1
            if isinstance(node, (ast.Import, ast.ImportFrom)):
                names = [a.name for a in node.names]
                if isinstance(node, ast.ImportFrom) and node.module:
                    names.append(node.module)
                if any(x in ("math", "numpy", "cmath", "mpmath", "scipy") for x in names):
                    nmath += 1
    return (nf, ncall, nmath)


def main():
    A1()
    A2()
    A3()
    A4()
    A5()
    A6()
    A7()
    a = ast_audit()
    print("AST %s" % (a,))
    if a != (0, 0, 0):
        raise SystemExit("AST audit failed")
    print("ALL_PASS (%d checks)" % len(RESULTS))


if __name__ == "__main__":
    main()
