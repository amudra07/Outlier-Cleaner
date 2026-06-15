"""
outlier_methods.py

Statistical outlier flagging methods for PK plasma concentration data.

Two methods are implemented:

1. Dixon's Q test (Q10 / "r10" variant)
   - Designed for small sample sizes (commonly n = 3 to ~30), which is the
     typical group size in animal PK studies.
   - Tests whether the highest and/or lowest value in a set is an outlier,
     based on the ratio of the "gap" to its nearest neighbor versus the
     total range of the data.
   - Critical values below are taken from commonly published extended
     tables (e.g. Rorabacher, 1991). VERIFY against a validated reference
     table before relying on this for regulated deliverables.

2. Modified Z-score (MAD-based)
   - Robust, distribution-free method based on the median absolute
     deviation (MAD) rather than the mean/SD, so it is less distorted by
     the outlier(s) it is trying to detect.
   - Default flagging threshold |Mz| > 3.5 follows Iglewicz & Hoaglin (1993).

Both methods are intended to be applied WITHIN groups of comparable
observations -- i.e. all animals belonging to the same Treatment group, at
the same Nominal Time point. Concentrations are NOT compared across
different timepoints of the same animal's profile.
"""

import numpy as np


# ---------------------------------------------------------------------------
# Dixon's Q test critical values (two-sided), "r10" statistic.
# Keys: alpha -> {n -> critical value}
#
# NOTE: For n > ~10 the formally "correct" Dixon statistic switches to
# r11 / r21 / r22 depending on n. The values below are extended/approximate
# and intended for SCREENING purposes only. Cross-check against a validated
# table before use in GLP/regulatory deliverables.
# ---------------------------------------------------------------------------
DIXON_Q_CRITICAL = {
    0.10: {3: 0.941, 4: 0.765, 5: 0.642, 6: 0.560, 7: 0.507, 8: 0.468, 9: 0.437,
           10: 0.412, 11: 0.392, 12: 0.376, 13: 0.361, 14: 0.349, 15: 0.338,
           16: 0.329, 17: 0.320, 18: 0.313, 19: 0.306, 20: 0.300, 21: 0.295,
           22: 0.290, 23: 0.285, 24: 0.281, 25: 0.277, 26: 0.273, 27: 0.269,
           28: 0.266, 29: 0.263, 30: 0.260},
    0.05: {3: 0.970, 4: 0.829, 5: 0.710, 6: 0.625, 7: 0.568, 8: 0.526, 9: 0.493,
           10: 0.466, 11: 0.444, 12: 0.426, 13: 0.410, 14: 0.396, 15: 0.384,
           16: 0.374, 17: 0.365, 18: 0.356, 19: 0.349, 20: 0.342, 21: 0.337,
           22: 0.331, 23: 0.326, 24: 0.321, 25: 0.317, 26: 0.312, 27: 0.308,
           28: 0.305, 29: 0.301, 30: 0.300},
    0.01: {3: 0.994, 4: 0.926, 5: 0.821, 6: 0.740, 7: 0.680, 8: 0.634, 9: 0.598,
           10: 0.568, 11: 0.542, 12: 0.522, 13: 0.503, 14: 0.488, 15: 0.475,
           16: 0.463, 17: 0.452, 18: 0.442, 19: 0.433, 20: 0.425, 21: 0.418,
           22: 0.411, 23: 0.404, 24: 0.399, 25: 0.393, 26: 0.388, 27: 0.384,
           28: 0.380, 29: 0.376, 30: 0.372},
}


def dixons_q_test(values, alpha=0.05):
    """
    Apply Dixon's Q test to a 1-D array of values.

    Returns a boolean array of the same length, flagging the minimum and/or
    maximum value as an outlier if its Q statistic exceeds the critical
    value for the given sample size and alpha.

    Returns all-False if n < 3 or n > 30 (test not defined / not reliable
    at that sample size) or if all values are identical.
    """
    values = np.asarray(values, dtype=float)
    n = len(values)
    flags = np.zeros(n, dtype=bool)

    if n < 3 or n > 30:
        return flags

    q_crit = DIXON_Q_CRITICAL.get(alpha, {}).get(n)
    if q_crit is None:
        return flags

    order = np.argsort(values)
    sorted_vals = values[order]
    data_range = sorted_vals[-1] - sorted_vals[0]

    if data_range == 0:
        return flags  # all values identical, nothing to test

    q_low = (sorted_vals[1] - sorted_vals[0]) / data_range
    q_high = (sorted_vals[-1] - sorted_vals[-2]) / data_range

    if q_low > q_crit:
        flags[order[0]] = True
    if q_high > q_crit:
        flags[order[-1]] = True

    return flags


def modified_z_scores(values):
    """
    Compute the MAD-based modified Z-score for a 1-D array of values.

        Mz_i = 0.6745 * (x_i - median(x)) / MAD(x)

    Returns an array of zeros if MAD == 0 (all values identical).
    """
    values = np.asarray(values, dtype=float)
    median = np.median(values)
    mad = np.median(np.abs(values - median))

    if mad == 0:
        return np.zeros(len(values))

    return 0.6745 * (values - median) / mad


def flag_outliers(df, value_col, group_cols, alpha=0.05, mz_threshold=3.5):
    """
    Apply Dixon's Q test and the modified Z-score test to `value_col`,
    independently within each group defined by `group_cols`.

    Returns a copy of `df` with the following columns added:
        - Dixon_Flag : bool  - True if flagged by Dixon's Q test
        - ModZ_Score : float - the modified Z-score
        - ModZ_Flag  : bool  - True if |ModZ_Score| > mz_threshold
        - Any_Flag   : bool  - True if either method flags the point
        - Group_N    : int   - number of observations in that group
                       (useful context, since both tests are sensitive
                       to small n)
    """
    df = df.copy()
    df['Dixon_Flag'] = False
    df['ModZ_Score'] = np.nan
    df['ModZ_Flag'] = False
    df['Group_N'] = np.nan

    for _, group in df.groupby(group_cols):
        idx = group.index
        values = group[value_col].to_numpy()

        dixon_flags = dixons_q_test(values, alpha=alpha)
        modz = modified_z_scores(values)
        modz_flags = np.abs(modz) > mz_threshold

        df.loc[idx, 'Dixon_Flag'] = dixon_flags
        df.loc[idx, 'ModZ_Score'] = modz
        df.loc[idx, 'ModZ_Flag'] = modz_flags
        df.loc[idx, 'Group_N'] = len(values)

    df['Any_Flag'] = df['Dixon_Flag'] | df['ModZ_Flag']
    return df
