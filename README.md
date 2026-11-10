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
The large-parameter lower bound uses CFHOV (2021), Theorem 2;
[the proof note](docs/proof.md) explains this dependency and the conservative
IID constant `37/50` checked by the program.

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
Runtimes on the preparation machine were about 2–4 minutes for `single`,
6 minutes for `lower`, and 10 seconds for `upper`; speed depends on the machine.
Redirect stdout to a file if a transcript is wanted.

## Read the code

```text
verify.py            Three entry points and exact target checks
single/checker/      Single-threshold formulas and Decimal interval arithmetic
single/certificate/ Frozen seven-part certificate and interval rows
two/verify_lower.py  Fresh curve checks, adjacent-parameter coverage, IID constant
two/checker_prefix.py, continuous_kernel.py, dyadic.py
                     Continuous rank/time bounds with outward integer intervals
two/check_upper.py   Controlled reward plus a rigorous optimality-defect bound
two/cover.json       Ordered parameter/curve list (no cached numerical results)
two/curves/, two/upper_input.json
                     Frozen witnesses
tests/               Regression cases, including the independent audit's counterexamples
docs/proof.md        Why the finite checks imply the continuous inequalities
docs/series.md       Exact series recurrences used by the single-threshold checker
```

The mathematical computation functions and witnesses are retained from the
reviewed research workspace. Redundant internal command-line interfaces have
been removed; verification uses only the three commands above. Global parameter
orchestration has also been simplified. See [SOURCES.md](SOURCES.md) for provenance and review scope.
This is a private review version. Public release is planned after the paper and
certificates are aligned. It is not a declaration that the entire paper has
received a formal or exhaustive software verification.
