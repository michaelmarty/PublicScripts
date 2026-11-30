"""Pairwise comparisons of group means."""

import numpy as np
from scipy.stats import ttest_ind


def welch_mean_test(left, right):
    """Return the two-sided Welch test, or no result when variance is undefined."""
    left = np.asarray(left, dtype=float)
    right = np.asarray(right, dtype=float)
    if min(left.size, right.size) < 2 or (np.ptp(left) == 0 and np.ptp(right) == 0):
        return {}
    result = ttest_ind(right, left, equal_var=False)
    if np.isfinite(result.pvalue):
        return {"t statistic": result.statistic, "Denominator df": result.df,
                "p-value": result.pvalue}
    return {}
