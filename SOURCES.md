# Sources and scope

Prepared from the local `numerical_certification_20261110` workspace after the
Astra review fixes of 2026-11-10. All mathematical computation functions and witness files are unchanged.
Three redundant internal command-line interfaces were removed; before/after
syntax-tree comparison confirms the retained functions are identical. `two/cover.json` retains only the sorted
parameter/curve pairs; the new checker recomputes all margins and checks every
adjacent pair. Historical results are never inputs to the verifier.

The parent workspace retains original files, exact copy hashes, historical runs,
review reports and backups. They are research records, not runtime dependencies.
The standalone regression fixtures retain the complete counterexamples found in
independent review, including the corresponding root boxes.

The earlier independent review checked the principal numerical arguments and
found two single-threshold validation defects. Both were fixed; an independent
follow-up accepted those fixes. This does not certify all paper theorems or make
the new orchestration automatically correct; it is separately reviewed and tested.

The organization follows the useful separation of mathematical reduction,
frozen parameters and a small checker in Shi Li's SODA 2025 paper,
[Approximating Unrelated Machine Weighted Completion Time Using Iterative Rounding
and Computer Assisted Proofs](https://arxiv.org/abs/2404.04773), especially §4.6.
[Reference source, fixed commit](https://github.com/shili1986/WeightedCompletionTime/tree/b1157bb0ba1847c6c7c319fcbb401d9c02c4adac).
No code from that repository is included here. Our computations use directed
intervals rather than copying its floating-point tolerance.

The large-parameter bound cites Correa, Foncea, Hoeksma, Oosterwijk and Vredeveld,
[Posted Price Mechanisms and Optimal Threshold Strategies for Random Arrivals](https://doi.org/10.1287/moor.2020.1105),
Mathematics of Operations Research 46(4), 2021, Theorem 2. This code verifies a
scalar consequence of that theorem, not the theorem itself.

Before public release, the authors must choose the code license, reconcile the
paper's numerical-method description, and freeze the final source and witnesses.
The repository is kept private during review; no public release is made yet.
