# Sources and scope

The single-threshold and hard-input verifiers are retained from revision `5e07325`. The current lower verifier implements the equalizing curves in Appendix A.6. The earlier curve witnesses and their verifier remain reproducible at that revision.

The organization follows the useful separation of mathematical reduction,
frozen parameters and a small checker in Shi Li's SODA 2025 paper,
[Approximating Unrelated Machine Weighted Completion Time Using Iterative Rounding
and Computer Assisted Proofs](https://arxiv.org/abs/2404.04773), especially §4.6.
[Reference source, fixed commit](https://github.com/shili1986/WeightedCompletionTime/tree/b1157bb0ba1847c6c7c319fcbb401d9c02c4adac).
No code from that repository is included here. Our computations use directed
intervals rather than copying its floating-point tolerance.
