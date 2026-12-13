"""YM-283 layer (c): positive checks and adversarial negative controls (pytest -W error)."""
import ast
import os
import subprocess
import sys
from fractions import Fraction as Fr

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "verify"))

import core  # noqa: E402
import hp_check as hp  # noqa: E402
from mpmath import mpf, beta  # noqa: E402

ATOMS = [(Fr(1), Fr(1)), (Fr(5, 2), Fr(3, 4)), (Fr(4), Fr(2))]


@pytest.mark.parametrize("n,k,p", [(1, 1, 2), (1, 2, 3), (2, 1, 3), (3, 2, 4), (2, 2, 2)])
def test_reverse_inequality_exact(n, k, p):
    for C, norm in [(core.C_const, core.cesaro_pnorm_p), (core.Cstar_const, core.copson_pnorm_p)]:
        L, R = norm(n, p, ATOMS), norm(n + k, p, ATOMS)
        assert L < C(n, k, p) * R


@pytest.mark.parametrize("n,k,p", [(1, 1, 3), (2, 1, 3), (1, 2, 4), (3, 1, 2)])
def test_constant_cannot_be_lowered(n, k, p):
    """Negative control: C(1 - 10^-6) is violated by a single atom (sharpness)."""
    one = [(Fr(3), Fr(1))]
    for C, norm in [(core.C_const, core.cesaro_pnorm_p), (core.Cstar_const, core.copson_pnorm_p)]:
        L, R = norm(n, p, one), norm(n + k, p, one)
        assert L == C(n, k, p) * R
        assert not L <= C(n, k, p) * (1 - Fr(1, 10 ** 6)) * R


@pytest.mark.parametrize("p", [3, 4, 5])
def test_printed_formula_is_not_the_cesaro_norm(p):
    """Negative control: the literally printed third formula fails as a Cesaro bound."""
    one = [(Fr(2), Fr(1))]
    L, R = core.cesaro_pnorm_p(1, p, one), core.cesaro_pnorm_p(2, p, one)
    assert L > core.misprint_const(1, 1, p) * R


def test_wrong_beta_exponent_fails():
    """Negative controls: B(.,p-2) in place of B(.,p-1) is violated by a single atom;
    B(.,p) gives a valid but non sharp constant (the single atom ratio stays strictly below)."""
    n, k, p = 2, 1, 3
    one = [(Fr(1), Fr(1))]
    L, R = core.cesaro_pnorm_p(n, p, one), core.cesaro_pnorm_p(n + k, p, one)

    def wrong(e):
        return Fr(n, n + k) ** p * core.B_int((n - 1) * p + 1, e) / core.B_int((n + k - 1) * p + 1, e)

    assert wrong(p - 2) < core.C_const(n, k, p) and L > wrong(p - 2) * R
    assert wrong(p) > core.C_const(n, k, p) and L / R == core.C_const(n, k, p) < wrong(p)


def test_forward_constant_cannot_be_lowered():
    """Negative control: the Mellin symbol at gamma -> 1/p reaches the forward constant."""
    n, k, p = mpf("1.5"), mpf("0.5"), mpf(3)
    F = beta(n + 1 - 1 / p, k) / beta(n + 1, k)
    for g in [1 / p - mpf("0.01"), 1 / p - mpf("0.0001")]:
        sym = (n + k) * beta(1 - g, n + k) / (n * beta(1 - g, n))
        assert sym < F
        assert sym > F * (1 - 20 * (1 / p - g))
    assert not (F * (1 - mpf(10) ** -3)) > (n + k) * beta(1 - (1 / p - mpf(10) ** -6), n + k) / (
        n * beta(1 - (1 / p - mpf(10) ** -6), n))


def test_phase_transition_blowup():
    """For n <= 1/p' no finite constant exists: f_eps ratios grow without bound."""
    p = mpf(3)
    r = [hp.step_norm(mpf("0.5"), p, e) / hp.step_norm(mpf("1.5"), p, e) for e in [mpf("0.1"), mpf("0.001")]]
    assert r[1] > 10 * r[0]


def test_phase_transition_negative_control():
    """Above the threshold the f_eps ratios stay below the finite constant."""
    n, k, p = mpf("0.9"), mpf(1), mpf(3)
    c = hp.Cconst(n, k, p)
    for e in [mpf("0.1"), mpf("0.001")]:
        assert hp.step_norm(n, p, e) / hp.step_norm(n + k, p, e) < c


def test_strictness_two_atoms():
    for n, k, p in [(1, 1, 2), (2, 3, 3)]:
        at = [(Fr(1), Fr(1)), (Fr(1) + Fr(1, 10 ** 4), Fr(1))]
        assert core.cesaro_pnorm_p(n, p, at) < core.C_const(n, k, p) * core.cesaro_pnorm_p(n + k, p, at)


def test_geometric_tail_guard():
    assert core.geometric_tail(Fr(1, 3), 2) == Fr(1, 9) / (1 - Fr(1, 3))
    with pytest.raises(AssertionError):
        core.geometric_tail(Fr(1), 2)
    with pytest.raises(AssertionError):
        core.geometric_tail(Fr(-3, 2), 2)


def test_ast_zero_float():
    for fn in ["verify_zero_float.py", "core.py"]:
        with open(os.path.join(ROOT, "verify", fn), encoding="utf-8") as fh:
            tree = ast.parse(fh.read())
        for node in ast.walk(tree):
            assert not (isinstance(node, ast.Constant) and isinstance(node.value, float))
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                assert node.func.id != "float"


def test_lean_file_hygiene():
    with open(os.path.join(ROOT, "lean", "YM283.lean"), encoding="utf-8") as fh:
        src = fh.read()
    for bad in ["sorry", "admit", "native_decide"]:
        assert bad not in src
    assert not any(line.startswith("import") for line in src.splitlines())
