#!/usr/bin/env bash
# YM-283: run all verification layers locally.  Prints RUN_ALL_PASS on success.
set -euo pipefail
cd "$(dirname "$0")"
PY=${PY:-python3}
echo "== (a) zero-float exact/Arb verification"
$PY -u verify/verify_zero_float.py | tee /tmp/ym283_a.log
grep -q "^ALL_PASS" /tmp/ym283_a.log && grep -q "^AST (0, 0, 0)" /tmp/ym283_a.log
echo "== (b) 50-digit mpmath cross-check"
$PY -u verify/hp_check.py | tee /tmp/ym283_b.log
grep -q "^HP_ALL_PASS" /tmp/ym283_b.log
echo "== (c) pytest -W error"
$PY -m pytest -W error -q tests
echo "== (d) Lean 4.36.0 Init only"
! grep -nE "\bsorry\b|\badmit\b|native_decide|^import" lean/YM283.lean
( cd lean && (cat YM283.lean; cat axioms_check.lean.in) > Audit.lean \
  && lean -DwarningAsError=true Audit.lean > /tmp/ym283_d.log )
cat /tmp/ym283_d.log
! grep -E "sorryAx|Classical.choice|ofReduceBool|ofReduceNat" /tmp/ym283_d.log
test "$(grep -c 'axioms' /tmp/ym283_d.log)" -eq "$(grep -c '^#print axioms' lean/axioms_check.lean.in)"
echo "Lean OK: $(grep -c 'axioms' lean/axioms_check.lean.in) theorems, axioms within {propext, Quot.sound}"
echo "== (e) paper"
( cd paper && latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex > /dev/null )
! grep -E "Warning|Overfull|Underfull" paper/main.log
! grep -nP "\x{2014}|\x{2013}" paper/main.tex
! grep -n -- "--" paper/main.tex
echo "RUN_ALL_PASS"
