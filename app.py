"""
app.py

Streamlit dashboard for flagging outliers in PK plasma concentration data
and exporting a WinNonlin-format dataset.

Run with:
    streamlit run app.py
"""

import streamlit as st
import pandas as pd
import plotly.graph_objects as go

from outlier_methods import flag_outliers
from data_io import generate_sample_data, to_winnonlin_format


st.set_page_config(page_title="PK Outlier Review & WinNonlin Export", layout="wide")
st.title("PK Data \u2014 Outlier Flagging & WinNonlin Export")

# ---------------------------------------------------------------------------
# 1. Load data
# ---------------------------------------------------------------------------
st.sidebar.header("1. Load data")
data_source = st.sidebar.radio("Data source", ["Use sample data", "Upload file"])

if data_source == "Upload file":
    uploaded = st.sidebar.file_uploader("CSV or Excel file", type=["csv", "xlsx"])
    if uploaded is None:
        st.info("Upload a file in the sidebar, or switch to sample data to explore the tool.")
        st.stop()
    df_raw = pd.read_csv(uploaded) if uploaded.name.endswith(".csv") else pd.read_excel(uploaded)
else:
    df_raw = generate_sample_data()
    st.caption(
        "Showing synthetic demo data (3 treatment groups, 6 animals each, "
        "with a few injected outliers)."
    )

st.subheader("Raw data preview")
st.dataframe(df_raw.head(20), use_container_width=True)

# ---------------------------------------------------------------------------
# 2. Map columns
# ---------------------------------------------------------------------------
st.sidebar.header("2. Map columns")
cols = df_raw.columns.tolist()


def _default_index(name, fallback=0):
    return cols.index(name) if name in cols else fallback


subject_col = st.sidebar.selectbox("Subject / Animal ID", cols, index=_default_index("Subject"))
treatment_col = st.sidebar.selectbox("Treatment / Group", cols, index=_default_index("Treatment"))
time_col = st.sidebar.selectbox("Nominal time", cols, index=_default_index("Nominal_Time"))
conc_col = st.sidebar.selectbox("Concentration", cols, index=_default_index("Concentration"))

# ---------------------------------------------------------------------------
# 3. Outlier detection settings
# ---------------------------------------------------------------------------
st.sidebar.header("3. Outlier detection settings")
alpha = st.sidebar.selectbox("Dixon's Q test alpha", [0.10, 0.05, 0.01], index=1)
mz_threshold = st.sidebar.slider("Modified Z-score threshold", 2.0, 5.0, 3.5, 0.1)

st.sidebar.caption(
    "Both tests are applied within each Treatment x Nominal Time group "
    "(i.e. across animals at the same dose and timepoint), not across "
    "an individual animal's own time-concentration profile."
)

# ---------------------------------------------------------------------------
# Run detection
# ---------------------------------------------------------------------------
df_flagged = flag_outliers(
    df_raw,
    value_col=conc_col,
    group_cols=[treatment_col, time_col],
    alpha=alpha,
    mz_threshold=mz_threshold,
)

st.subheader("Flagging summary")
c1, c2, c3 = st.columns(3)
c1.metric("Flagged by Dixon's Q", int(df_flagged["Dixon_Flag"].sum()))
c2.metric("Flagged by Modified Z", int(df_flagged["ModZ_Flag"].sum()))
c3.metric("Total flagged points", int(df_flagged["Any_Flag"].sum()))

small_groups = df_flagged.loc[df_flagged["Group_N"] < 3, [treatment_col, time_col]].drop_duplicates()
if not small_groups.empty:
    st.warning(
        "Some Treatment x Time groups have fewer than 3 observations \u2014 "
        "Dixon's Q test is not applied to these groups (n too small)."
    )

# ---------------------------------------------------------------------------
# 4. Visualization
# ---------------------------------------------------------------------------
st.subheader("Concentration-time profiles")

treatments = df_flagged[treatment_col].unique().tolist()
selected = st.multiselect("Treatment groups to display", treatments, default=treatments)

plot_df = df_flagged[df_flagged[treatment_col].isin(selected)]

fig = go.Figure()
for (_, subject), grp in plot_df.groupby([treatment_col, subject_col]):
    grp = grp.sort_values(time_col)
    fig.add_trace(go.Scatter(
        x=grp[time_col], y=grp[conc_col],
        mode="lines+markers",
        name=f"{subject}",
        line=dict(width=1),
        opacity=0.5,
        showlegend=False,
    ))

flagged = plot_df[plot_df["Any_Flag"]]
fig.add_trace(go.Scatter(
    x=flagged[time_col], y=flagged[conc_col],
    mode="markers",
    name="Flagged",
    marker=dict(color="red", size=11, symbol="x"),
))

fig.update_layout(
    xaxis_title="Nominal time",
    yaxis_title="Concentration",
    height=500,
    margin=dict(t=30),
)
st.plotly_chart(fig, use_container_width=True)

# ---------------------------------------------------------------------------
# 5. Interactive review
# ---------------------------------------------------------------------------
st.subheader("Review flagged points")
st.markdown(
    "The **Exclude** checkbox is pre-set from the automatic flags above, but "
    "can be overridden for any point. No rows are deleted \u2014 the exported "
    "dataset keeps every observation, with `Exclude = 1` marking points to "
    "omit from NCA calculations in WinNonlin."
)

review_df = df_flagged.copy()
review_df["Exclude"] = review_df["Any_Flag"]

reason_parts = []
for _, row in review_df.iterrows():
    reasons = []
    if row["Dixon_Flag"]:
        reasons.append("Dixon Q")
    if row["ModZ_Flag"]:
        reasons.append(f"Mod Z={row['ModZ_Score']:.2f}")
    reason_parts.append("; ".join(reasons))
review_df["Exclude_Reason"] = reason_parts

display_cols = [subject_col, treatment_col, time_col, conc_col,
                 "Dixon_Flag", "ModZ_Score", "ModZ_Flag", "Exclude", "Exclude_Reason"]

edited_df = st.data_editor(
    review_df[display_cols],
    column_config={
        "Exclude": st.column_config.CheckboxColumn("Exclude from NCA"),
        "ModZ_Score": st.column_config.NumberColumn("Mod Z", format="%.2f"),
    },
    disabled=[subject_col, treatment_col, time_col, conc_col,
              "Dixon_Flag", "ModZ_Score", "ModZ_Flag", "Exclude_Reason"],
    use_container_width=True,
    height=400,
    hide_index=True,
)

# ---------------------------------------------------------------------------
# 6. Export
# ---------------------------------------------------------------------------
st.subheader("Export WinNonlin-format dataset")

export_df = df_flagged.copy()
export_df["Exclude"] = edited_df["Exclude"].to_numpy()
export_df["Exclude_Reason"] = edited_df["Exclude_Reason"].to_numpy()

winnonlin_df = to_winnonlin_format(
    export_df,
    subject_col=subject_col,
    treatment_col=treatment_col,
    time_col=time_col,
    conc_col=conc_col,
    exclude_col="Exclude",
    reason_col="Exclude_Reason",
)

st.dataframe(winnonlin_df.head(20), use_container_width=True)

csv_bytes = winnonlin_df.to_csv(index=False).encode("utf-8")
st.download_button(
    "Download WinNonlin CSV",
    data=csv_bytes,
    file_name="winnonlin_export.csv",
    mime="text/csv",
)
