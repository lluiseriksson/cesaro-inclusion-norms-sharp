# Sharp norms of inclusions between Cesàro and Copson spaces of real order

**YM-283.** Proof of the conjecture of A. Ben Said and M. Monsalve-López
([arXiv:2609.22964](https://arxiv.org/abs/2609.22964), Section 5) on the norms of the
inclusions between the spaces `Λ^p_m = {f : ||C_m|f| ||_p < ∞}` and their Copson analogues,
where `C_m f(x) = m x^{-m} ∫_0^x f(t)(x-t)^{m-1} dt` and
`C*_m f(x) = m ∫_x^∞ f(t) t^{-m}(t-x)^{m-1} dt`.

## Results (paper/main.pdf)

For `1 < p < ∞` and real `n, k > 0`:

* **Forward inclusions** (Theorem 1.3): `||C_{n+k} f||_p ≤ B(n+1/p', k)/B(n+1, k) ||C_n f||_p` and
  the Copson analogue with `B(n+1/p, k)`. Both constants are sharp for all real `n, k > 0`.
* **Reverse inclusions** (Theorems 1.4, 1.5): for `n > 1/p'`,
  `||C_n f||_p^p ≤ C(n,k,p) ||C_{n+k} f||_p^p` with
  `C(n,k,p) = (n/(n+k))^p B((n-1)p+1, p-1)/B((n+k-1)p+1, p-1)`, and
  `||C*_n f||_p^p ≤ C*(n,k,p) ||C*_{n+k} f||_p^p` with
  `C*(n,k,p) = (n/(n+k))^p (p(n+k-1)+1)/(p(n-1)+1)`. The constants are sharp and never attained.
  For `0 < n ≤ 1/p'` both reverse inclusions fail (**phase transition**).
* Weighted versions (`x^{-σ}` weights) of all of the above.
* **Remark 1.6:** the third conjectured formula, as printed, equals `C*` rather than `C`.
  It contradicts Theorem 2.4 of the source paper whenever `p ≠ 2`, so it is a misprint. The
  table in the source paper uses the correct `C(n,k,p)`.
* **Theorem 1.7:** `N_m(f) = ||C_m f||_p^p / ||C_m δ_1||_p^p` is nondecreasing in `m`. Its limit
  as `m → ∞` is a weighted `L^p` norm of the Laplace transform of `f`. The paper also proves sharp
  two-sided Laplace bounds.
* **Theorem 1.8:** at `p = ∞` with real orders, the norm is
  `(n-1)^{n-1}(n+k)^{n+k-1}/(n^{n-1}(n+k-1)^{n+k-1})` for `n ≥ 1` and infinite for `n < 1`.

The key tool is the *Beta transference* identity (Lemma 2.1):
`∫_0^1 (1-u/v)_+^{α-1} v^{α-1}(1-v)^{κ-1} dv = B(α,κ)(1-u)_+^{α+κ-1}`.

## Verification layers

| layer | file | what |
|---|---|---|
| (a) | `verify/verify_zero_float.py`, `verify/core.py` | exact `Fraction` and Arb ball checks, zero floats (AST audit `(0, 0, 0)`) |
| (b) | `verify/hp_check.py` | 50 digit mpmath quadrature for real parameters |
| (c) | `tests/` | `pytest -W error`, adversarial negative controls |
| (d) | `lean/YM283.lean` | Lean 4.36.0, Init only, no `sorry`/`native_decide`, axioms within `{propext, Quot.sound}` |
| (e) | `paper/main.tex` | LaTeX, zero warnings |

Run everything with `./run_all.sh`. It needs Python 3.12 with `requirements.txt`, Lean 4.36.0
and latexmk.

License: MIT.
