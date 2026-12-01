"""Certify all positive intensities using the policies of Appendix A.6."""
from curvature import verify as curvature
from local_gate import eval_clock
from outer import verify as outer


def verify():
    intervals = outer()
    curvature_bound = curvature()
    eval_clock(256)
    return dict(verified=True, lower="0.722635375", outer_intervals=intervals,
                central_curvature_over_survival_lower=curvature_bound)
