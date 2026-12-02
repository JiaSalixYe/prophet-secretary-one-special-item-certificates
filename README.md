# Numerical certificates for n IID + one fixed item

This is companion code for a theoretical result. The paper proves the LP matching
and model-transfer theorems; this code verifies the final numerical inequalities.
It neither searches for an optimum nor assumes that an optimizer found one.

## Claims

* **Single threshold:** for the exact rational `Gamma = 0.72228181114`,
  `J(c) < 0` for every `0 < c < 1`. This establishes feasibility, not optimality
  within the single-threshold family.
* **Two thresholds:** the variational constant in the paper satisfies
  `0.722635375 <= Gamma_opt <= 0.722635384393573`.
  The lower bound covers every parameter and value profile; the upper bound
  controls the optimal online reward on one legal auxiliary input.

These are auxiliary numerical claims. The original finite-n guarantees and
asymptotic optimality additionally use the paper's mathematical theorems.
The lower certificate follows Appendix A.6: explicit outer policies, a central
curvature bound, and a validated evaluation of the value and slope at 0.40714.

## Run

Use Python 3.10+ on a machine with sufficient time; only the standard library is
needed. Tested here with CPython 3.14.5. From this directory:

```sh
python3 -B verify.py single
python3 -B verify.py lower
python3 -B verify.py upper
python3 -B tests/check.py
```

The first three commands verify the mathematical claims. Tests are supplementary.
A claim succeeds only when the command exits with code zero and prints the final
JSON with `verified: true`. Any exception, interruption, or unfinished progress
is not a certificate. Do not disable assertions with `-O` or `PYTHONOPTIMIZE`.

Every run recomputes its claim from scratch: no checkpoints, cached margins,
optimization packages, network access, or generated files are required.
See [the proof note](docs/proof.md) for the mathematical role of each check.

## Read the code

* `two/outer.py` checks the scalar outer bounds and the ordinary-only tail policy.
* `two/curvature.py` checks the opening order and curvature on the whole central window.
* `two/local_gate.py` encloses the value and slope at one point by Taylor integration.
* `two/check_upper.py` verifies the optimal-reward bound for `two/upper_input.json`.
* `two/dyadic.py` implements outward-rounded interval arithmetic.
* `single/` contains the single-threshold certificate and its verifier.

The earlier piecewise affine lower certificate is available at revision `5e07325`.

## Published rules on the upper-bound instance

Run `python3 two/compare_policies.py` with NumPy and SciPy installed to reproduce
the comparison in Appendix C. It reads the same 513-class profile as the upper
certificate and evaluates expected rewards divided by the prophet reward for
three finite sizes and the Poisson limit. The limiting ratios are 0.70350 for
Chen et al. (one admissible schedule), 0.71024 for Feng et al., and 0.71750
for Li. The Chen ceiling column optimizes the special gate with the ordinary
rates fixed. The script integrates the rare top class directly and compares
two quadrature orders. These are floating-point evaluations on one input
family, separate from the interval certificates above.
