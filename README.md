# PK Outlier Flagging & WinNonlin Export (Preliminary)

A small Streamlit dashboard for the workflow: load PK plasma concentration
data -> flag statistical outliers -> review/override flags interactively ->
export a WinNonlin-ready dataset with an `Exclude` column (no data deleted).

## Files

- `app.py` - the Streamlit dashboard
- `outlier_methods.py` - Dixon's Q test (Q10) and MAD-based modified
  Z-score, applied within each Treatment x Nominal Time group
- `data_io.py` - synthetic sample data generator + WinNonlin export formatter
- `sample_pk_data.csv` - example input (3 groups x 6 animals x 8 timepoints,
  with 3 injected outliers) matching the expected input layout
- `requirements.txt` - dependencies

## Running it

```bash
pip install -r requirements.txt
streamlit run app.py
```

This opens a local web page. In the sidebar:

1. Choose "Use sample data" (to try it immediately) or upload your own
   CSV/Excel file.
2. Map your columns to Subject / Treatment / Nominal Time / Concentration.
   The app works with a "long" format: one row per
   (animal, timepoint) observation.
3. Adjust Dixon's Q alpha and the modified Z-score threshold.

The dashboard then shows:

- A summary count of flagged points by each method
- A concentration-time plot with flagged points marked in red
- An editable table where you can confirm/override each flag
- A WinNonlin-format export (Subject, Treatment, Time, Concentration,
  Exclude, Exclude_Reason) as a downloadable CSV

## Design notes / things to revisit

- **Input format**: currently expects a single "long" table with one row
  per observation. If your raw data comes as one sheet per group/animal
  (wide format), a loader/reshaping step should be added before this stage.
- **Dixon's Q critical values**: the table in `outlier_methods.py` covers
  n = 3-30 and alpha = 0.10/0.05/0.01, sourced from commonly published
  extended tables. Verify against a primary reference before relying on
  this for any regulated deliverable.
- **Grouping**: both tests are applied within Treatment x Nominal Time
  groups (across animals at the same dose/timepoint) - not across an
  individual animal's own concentration-time profile.
- **No silent deletion**: flagged points are never removed from the data.
  The export keeps every row and adds an `Exclude` (1/0) flag, which
  Phoenix WinNonlin can map as an "Exclude" variable so flagged points are
  omitted from NCA calculations while remaining visible/traceable.
- **WinNonlin column convention**: `to_winnonlin_format()` currently
  outputs `Subject, Treatment, Time, Concentration, Exclude,
  Exclude_Reason`. Adjust the column names/order in `data_io.py` to match
  your site's specific dataset template (e.g. add Dose, Sex, Nominal vs.
  Actual time, etc.).
- **Audit trail**: for traceability, consider also exporting the full
  `df_flagged` table (with Dixon/ModZ scores and the reviewer's final
  Exclude decisions) as a separate "outlier review log" file alongside the
  WinNonlin export.
