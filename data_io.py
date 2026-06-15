"""
data_io.py

Sample data generation and WinNonlin-format export helpers.
"""

import numpy as np
import pandas as pd


def generate_sample_data(seed=42, n_per_group=6):
    """
    Generate a synthetic plasma concentration dataset with three treatment
    groups (Control, Low Dose, High Dose), each with `n_per_group` animals
    sampled at a common set of nominal timepoints. A handful of artificial
    outliers are injected so the outlier-detection logic has something to
    flag in the demo.

    Returns a long-format DataFrame with columns:
        Subject, Treatment, Nominal_Time, Concentration
    """
    rng = np.random.default_rng(seed)

    timepoints = [0, 0.5, 1, 2, 4, 8, 12, 24]

    group_params = {
        "Control":   dict(dose=0,  ka=1.0, ke=0.15, vd=5),
        "Low Dose":  dict(dose=10, ka=1.0, ke=0.15, vd=5),
        "High Dose": dict(dose=50, ka=1.0, ke=0.12, vd=5),
    }

    records = []
    subject_counter = 1
    for treatment, p in group_params.items():
        for _ in range(n_per_group):
            subject_id = f"A{subject_counter:03d}"
            subject_counter += 1
            for t in timepoints:
                if p["dose"] == 0:
                    conc = abs(rng.normal(0, 0.02))
                else:
                    ka, ke, vd, dose = p["ka"], p["ke"], p["vd"], p["dose"]
                    base = (dose * ka) / (vd * (ka - ke)) * (
                        np.exp(-ke * t) - np.exp(-ka * t)
                    )
                    conc = max(0.0, base * rng.normal(1.0, 0.12))

                records.append({
                    "Subject": subject_id,
                    "Treatment": treatment,
                    "Nominal_Time": t,
                    "Concentration": round(conc, 3),
                })

    df = pd.DataFrame(records)

    # Inject a few artificial outliers (skip t=0 to keep things sensible)
    candidates = df[df["Nominal_Time"] > 0].index
    outlier_idx = rng.choice(candidates, size=3, replace=False)
    for idx in outlier_idx:
        factor = rng.choice([4.0, 0.15])
        df.loc[idx, "Concentration"] = round(df.loc[idx, "Concentration"] * factor, 3)

    return df


def to_winnonlin_format(df, subject_col, treatment_col, time_col, conc_col,
                         exclude_col, reason_col=None):
    """
    Reshape a flagged long-format DataFrame into a layout suitable for
    import into Phoenix WinNonlin's NCA module.

    Output columns:
        Subject, Treatment, Time, Concentration, Exclude [, Exclude_Reason]

    'Exclude' is coded as 1/0. In Phoenix WinNonlin this column can be
    mapped as an "Exclude" variable so flagged points are omitted from NCA
    calculations while remaining visible (and traceable) in the dataset --
    no data is physically deleted.

    NOTE: column names/order here follow a generic convention. Adjust to
    match your site's specific WinNonlin dataset template if it differs
    (e.g. additional Dose, Sex, or Sequence columns).
    """
    out = df[[subject_col, treatment_col, time_col, conc_col, exclude_col]].copy()
    out.columns = ["Subject", "Treatment", "Time", "Concentration", "Exclude"]
    out["Exclude"] = out["Exclude"].astype(int)

    if reason_col is not None and reason_col in df.columns:
        out["Exclude_Reason"] = df[reason_col].values

    out = out.sort_values(["Treatment", "Subject", "Time"]).reset_index(drop=True)
    return out
