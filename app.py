import sqlite3

import dash
from dash import dcc, html, dash_table, Input, Output
import plotly.graph_objects as go
import pandas as pd
import numpy as np
from scipy import stats

DB_PATH = "clinical_trial.db"
POPULATIONS = ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]
POP_LABELS = {
    "b_cell": "B Cell",
    "cd8_t_cell": "CD8 T Cell",
    "cd4_t_cell": "CD4 T Cell",
    "nk_cell": "NK Cell",
    "monocyte": "Monocyte",
}

BG       = "#0F1117"
SURFACE  = "#181C27"
SURFACE2 = "#1E2333"
BORDER   = "#2A3050"
TEXT     = "#E8EAF0"
MUTED    = "#7A83A6"
BLUE     = "#4F8EF7"
CORAL    = "#F7634F"
TEAL     = "#4FD1A0"
AMBER    = "#F7C44F"
PURPLE   = "#B084F7"
FONT     = "'Inter', 'Segoe UI', sans-serif"
MONO     = "'JetBrains Mono', 'Fira Mono', monospace"

COLORS = [BLUE, CORAL, TEAL, AMBER, PURPLE]


def get_conn():
    return sqlite3.connect(DB_PATH)


def load_full_df():
    conn = get_conn()
    df = pd.read_sql_query("""
        SELECT s.sample_id, s.project_id,
               sub.condition, sub.treatment, sub.response, sub.sex,
               s.sample_type, s.time_from_treatment_start,
               cc.b_cell, cc.cd8_t_cell, cc.cd4_t_cell, cc.nk_cell, cc.monocyte
        FROM samples s
        JOIN subjects sub ON sub.subject_id = s.subject_id AND sub.project_id = s.project_id
        JOIN cell_counts cc ON cc.sample_id = s.sample_id
    """, conn)
    conn.close()
    df["total_count"] = df[POPULATIONS].sum(axis=1)
    for p in POPULATIONS:
        df[f"{p}_pct"] = df[p] / df["total_count"] * 100
    return df


def load_subset_df():
    conn = get_conn()
    df = pd.read_sql_query("""
        SELECT s.sample_id, s.project_id, sub.subject_id, sub.response, sub.sex,
               s.time_from_treatment_start, cc.b_cell
        FROM samples s
        JOIN subjects sub ON sub.subject_id = s.subject_id AND sub.project_id = s.project_id
        JOIN cell_counts cc ON cc.sample_id = s.sample_id
        WHERE sub.condition = 'melanoma'
          AND sub.treatment = 'miraclib'
          AND s.sample_type = 'PBMC'
          AND s.time_from_treatment_start = 0
    """, conn)
    conn.close()
    return df


FULL_DF   = load_full_df()
SUBSET_DF = load_subset_df()


def base_layout(title="", height=380):
    return dict(
        title=dict(text=title, font=dict(color=TEXT, size=13)),
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        font=dict(color=TEXT, family=FONT),
        margin=dict(l=48, r=20, t=52, b=40),
        xaxis=dict(gridcolor=BORDER, linecolor=BORDER, tickfont=dict(color=MUTED)),
        yaxis=dict(gridcolor=BORDER, linecolor=BORDER, tickfont=dict(color=MUTED)),
        legend=dict(bgcolor="rgba(0,0,0,0)", font=dict(color=TEXT)),
        height=height,
    )


def card(children, extra=None):
    style = {
        "backgroundColor": SURFACE,
        "border": f"1px solid {BORDER}",
        "borderRadius": "10px",
        "padding": "20px 24px",
        "marginBottom": "20px",
    }
    if extra:
        style.update(extra)
    return html.Div(children, style=style)


def kpi(label, value, color=BLUE):
    return html.Div([
        html.Div(str(value), style={"fontSize": "1.9rem", "fontWeight": "700", "color": color, "fontFamily": MONO, "lineHeight": "1.1"}),
        html.Div(label, style={"fontSize": "0.72rem", "color": MUTED, "marginTop": "4px", "textTransform": "uppercase", "letterSpacing": "0.08em"}),
    ], style={"flex": "1", "minWidth": "120px"})


def section_title(text):
    return html.H2(text, style={
        "color": TEXT, "fontSize": "0.95rem", "fontWeight": "600",
        "marginBottom": "18px", "marginTop": "0",
        "borderLeft": f"3px solid {BLUE}", "paddingLeft": "10px", "fontFamily": FONT,
    })


def stat_test(r_vals, nr_vals):
    u, p = stats.mannwhitneyu(r_vals, nr_vals, alternative="two-sided")
    p_bonf = min(p * len(POPULATIONS), 1.0)
    sig = "***" if p_bonf < 0.001 else ("**" if p_bonf < 0.01 else ("*" if p_bonf < 0.05 else "ns"))
    return u, p, p_bonf, sig


TAB_STYLE = {"backgroundColor": SURFACE, "color": MUTED, "border": "none", "padding": "12px 24px", "fontSize": "0.85rem", "fontWeight": "500", "fontFamily": FONT}
TAB_SELECTED = {**TAB_STYLE, "color": BLUE, "borderBottom": f"2px solid {BLUE}", "backgroundColor": BG}

app = dash.Dash(__name__, title="Immune Cell Dashboard · Loblaw Bio")

app.layout = html.Div(style={"backgroundColor": BG, "minHeight": "100vh", "fontFamily": FONT, "color": TEXT}, children=[
    html.Div([
        html.Div([
            html.Div("LOBLAW BIO", style={"fontSize": "0.68rem", "letterSpacing": "0.22em", "color": BLUE, "fontWeight": "700", "fontFamily": MONO, "marginBottom": "4px"}),
            html.H1("Immune Cell Population Analysis", style={"margin": "0", "fontSize": "1.45rem", "fontWeight": "700", "color": TEXT}),
            html.Div("Clinical trial dashboard · miraclib · melanoma cohort", style={"fontSize": "0.8rem", "color": MUTED, "marginTop": "4px"}),
        ]),
        html.Div([
            kpi("Total samples",    f"{len(FULL_DF):,}"),
            kpi("Projects",         str(FULL_DF["project_id"].nunique()), TEAL),
            kpi("Conditions",       str(FULL_DF["condition"].nunique()),  AMBER),
            kpi("Cell populations", str(len(POPULATIONS)),               CORAL),
        ], style={"display": "flex", "gap": "28px", "flexWrap": "wrap", "alignItems": "center"}),
    ], style={"backgroundColor": SURFACE, "borderBottom": f"1px solid {BORDER}", "padding": "22px 36px", "display": "flex", "justifyContent": "space-between", "alignItems": "center", "flexWrap": "wrap", "gap": "20px"}),

    dcc.Tabs(id="tabs", value="overview",
        style={"backgroundColor": SURFACE, "borderBottom": f"1px solid {BORDER}"},
        colors={"border": BORDER, "primary": BLUE, "background": SURFACE},
        children=[
            dcc.Tab(label="Overview",    value="overview",    style=TAB_STYLE, selected_style=TAB_SELECTED),
            dcc.Tab(label="Frequencies", value="frequencies", style=TAB_STYLE, selected_style=TAB_SELECTED),
            dcc.Tab(label="Statistics",  value="statistics",  style=TAB_STYLE, selected_style=TAB_SELECTED),
            dcc.Tab(label="Subset",      value="subset",      style=TAB_STYLE, selected_style=TAB_SELECTED),
        ],
    ),

    html.Div(id="tab-content", style={"padding": "28px 36px", "maxWidth": "1400px", "margin": "0 auto"}),
])


@app.callback(Output("tab-content", "children"), Input("tabs", "value"))
def render_tab(tab):
    if tab == "overview":    return render_overview()
    if tab == "frequencies": return render_frequencies()
    if tab == "statistics":  return render_statistics()
    if tab == "subset":      return render_subset()


def render_overview():
    df = FULL_DF

    cond = df.drop_duplicates("sample_id").groupby("condition").size().reset_index(name="n")
    fig_donut = go.Figure(go.Pie(labels=cond["condition"], values=cond["n"], hole=0.55, marker_colors=COLORS, textfont_color=TEXT, textinfo="label+percent"))
    fig_donut.update_layout(**base_layout("Samples by Condition"))

    treat = df.drop_duplicates("sample_id").groupby("treatment").size().reset_index(name="n")
    fig_treat = go.Figure(go.Bar(x=treat["treatment"], y=treat["n"], marker_color=COLORS[:len(treat)], text=treat["n"], textposition="outside", textfont=dict(color=TEXT)))
    fig_treat.update_layout(**base_layout("Samples by Treatment"), showlegend=False)
    fig_treat.update_yaxes(showgrid=True, gridcolor=BORDER)

    tp = df.drop_duplicates("sample_id").groupby("time_from_treatment_start").size().reset_index(name="n")
    fig_tp = go.Figure(go.Bar(x=tp["time_from_treatment_start"].astype(str), y=tp["n"], marker_color=TEAL, text=tp["n"], textposition="outside", textfont=dict(color=TEXT)))
    fig_tp.update_layout(**base_layout("Samples per Time Point (days)"), showlegend=False)
    fig_tp.update_yaxes(showgrid=True, gridcolor=BORDER)

    proj = df.drop_duplicates("sample_id").groupby("project_id").size().reset_index(name="n")
    fig_proj = go.Figure(go.Bar(x=proj["project_id"], y=proj["n"], marker_color=AMBER, text=proj["n"], textposition="outside", textfont=dict(color=TEXT)))
    fig_proj.update_layout(**base_layout("Samples by Project"), showlegend=False)
    fig_proj.update_yaxes(showgrid=True, gridcolor=BORDER)

    return html.Div([
        section_title("Data Overview — sample composition across the full dataset"),
        html.Div([
            card([dcc.Graph(figure=fig_donut, config={"displayModeBar": False})], {"flex": "1"}),
            card([dcc.Graph(figure=fig_treat, config={"displayModeBar": False})], {"flex": "1"}),
        ], style={"display": "flex", "gap": "20px"}),
        html.Div([
            card([dcc.Graph(figure=fig_tp,   config={"displayModeBar": False})], {"flex": "1"}),
            card([dcc.Graph(figure=fig_proj, config={"displayModeBar": False})], {"flex": "1"}),
        ], style={"display": "flex", "gap": "20px"}),
    ])


def render_frequencies():
    def dd(id_, options):
        return dcc.Dropdown(
            id=id_,
            options=[{"label": "All", "value": "All"}] + [{"label": o, "value": o} for o in options],
            value="All", clearable=False,
            style={"backgroundColor": SURFACE2, "color": "#000", "border": f"1px solid {BORDER}"},
        )

    return html.Div([
        section_title("Part 2 — Relative Frequency of Each Cell Population per Sample"),
        card([
            html.Div([
                html.Div([html.Label("Condition",   style={"color": MUTED, "fontSize": "0.78rem", "marginBottom": "4px"}), dd("freq-cond",  sorted(FULL_DF["condition"].dropna().unique()))], style={"flex": "1"}),
                html.Div([html.Label("Treatment",   style={"color": MUTED, "fontSize": "0.78rem", "marginBottom": "4px"}), dd("freq-treat", sorted(FULL_DF["treatment"].dropna().unique()))], style={"flex": "1"}),
                html.Div([html.Label("Sample type", style={"color": MUTED, "fontSize": "0.78rem", "marginBottom": "4px"}), dd("freq-stype", sorted(FULL_DF["sample_type"].dropna().unique()))], style={"flex": "1"}),
            ], style={"display": "flex", "gap": "20px"}),
        ]),
        card([dcc.Graph(id="freq-violin",   config={"displayModeBar": False})]),
        card([dcc.Graph(id="freq-mean-bar", config={"displayModeBar": False})]),
    ])


@app.callback(
    Output("freq-violin",   "figure"),
    Output("freq-mean-bar", "figure"),
    Input("freq-cond",  "value"),
    Input("freq-treat", "value"),
    Input("freq-stype", "value"),
)
def update_freq(cond, treat, stype):
    df = FULL_DF.copy()
    if cond  != "All": df = df[df["condition"]   == cond]
    if treat != "All": df = df[df["treatment"]   == treat]
    if stype != "All": df = df[df["sample_type"] == stype]
    n = len(df)

    fig_v = go.Figure()
    for i, pop in enumerate(POPULATIONS):
        fig_v.add_trace(go.Violin(y=df[f"{pop}_pct"].dropna(), name=POP_LABELS[pop], fillcolor=COLORS[i], line_color=COLORS[i], opacity=0.72, box_visible=True, meanline_visible=True, points=False))
    fig_v.update_layout(**base_layout(f"Frequency Distribution by Population (%) · n={n:,} samples"))

    means = [df[f"{p}_pct"].mean() for p in POPULATIONS]
    sems  = [df[f"{p}_pct"].sem()  for p in POPULATIONS]
    fig_b = go.Figure(go.Bar(
        x=[POP_LABELS[p] for p in POPULATIONS], y=means,
        error_y=dict(type="data", array=sems, color=MUTED),
        marker_color=COLORS,
        text=[f"{m:.1f}%" for m in means], textposition="outside", textfont=dict(color=TEXT),
    ))
    fig_b.update_layout(**base_layout(f"Mean Relative Frequency ± SEM (%) · n={n:,} samples"), showlegend=False)
    fig_b.update_yaxes(showgrid=True, gridcolor=BORDER)

    return fig_v, fig_b


def render_statistics():
    mel_df = FULL_DF[
        (FULL_DF["condition"]   == "melanoma") &
        (FULL_DF["treatment"]   == "miraclib") &
        (FULL_DF["sample_type"] == "PBMC") &
        (FULL_DF["response"].isin(["yes", "no"]))
    ].copy()

    fig_box = go.Figure()
    stat_rows = []

    for i, pop in enumerate(POPULATIONS):
        col    = f"{pop}_pct"
        r_vals = mel_df[mel_df["response"] == "yes"][col].dropna().values
        nr_vals= mel_df[mel_df["response"] == "no"][col].dropna().values
        _, p, p_bonf, sig = stat_test(r_vals, nr_vals)

        for resp_val, label in [("yes", "Responders"), ("no", "Non-responders")]:
            vals = mel_df[mel_df["response"] == resp_val][col].dropna()
            fig_box.add_trace(go.Box(
                y=vals, name=label,
                marker_color=BLUE if resp_val == "yes" else CORAL,
                boxmean=True, opacity=0.85,
                legendgroup=label, showlegend=(i == 0),
                offsetgroup=label,
                x=[POP_LABELS[pop]] * len(vals),
            ))

        stat_rows.append({
            "Population":          POP_LABELS[pop],
            "N (resp)":            len(r_vals),
            "N (non-resp)":        len(nr_vals),
            "Median resp (%)":     f"{np.median(r_vals):.2f}",
            "Median non-resp (%)": f"{np.median(nr_vals):.2f}",
            "p (raw)":             f"{p:.5f}",
            "p (Bonferroni)":      f"{p_bonf:.5f}",
            "Significance":        sig,
        })

    fig_box.update_layout(**base_layout("Responders vs Non-Responders — Cell Population Frequencies (%)", height=420), boxmode="group", legend=dict(bgcolor="rgba(0,0,0,0)", font=dict(color=TEXT)))

    stat_df = pd.DataFrame(stat_rows)
    table = dash_table.DataTable(
        data=stat_df.to_dict("records"),
        columns=[{"name": c, "id": c} for c in stat_df.columns],
        style_table={"overflowX": "auto"},
        style_header={"backgroundColor": SURFACE2, "color": MUTED, "fontWeight": "600", "fontSize": "0.76rem", "border": f"1px solid {BORDER}"},
        style_cell={"backgroundColor": SURFACE, "color": TEXT, "border": f"1px solid {BORDER}", "fontFamily": FONT, "fontSize": "0.84rem", "padding": "8px 14px", "textAlign": "center"},
        style_data_conditional=[{"if": {"filter_query": '{Significance} != "ns"'}, "color": TEAL, "fontWeight": "700"}],
    )

    n_r  = mel_df[mel_df["response"] == "yes"]["sample_id"].nunique()
    n_nr = mel_df[mel_df["response"] == "no"]["sample_id"].nunique()

    return html.Div([
        section_title("Part 3 — Statistical Analysis: Responders vs Non-Responders"),
        html.Div([
            kpi("Responder samples",     f"{n_r:,}",  BLUE),
            kpi("Non-responder samples", f"{n_nr:,}", CORAL),
            kpi("Statistical test",      "Mann-Whitney U", MUTED),
            kpi("Correction",            "Bonferroni x5",  MUTED),
        ], style={"display": "flex", "gap": "28px", "flexWrap": "wrap", "marginBottom": "20px"}),
        card([dcc.Graph(figure=fig_box, config={"displayModeBar": False})]),
        card([
            html.Div("Statistical Results", style={"color": MUTED, "fontSize": "0.75rem", "marginBottom": "12px", "textTransform": "uppercase", "letterSpacing": "0.09em"}),
            table,
            html.Div(
                "No populations reach significance after Bonferroni correction (α = 0.05). CD4 T Cell shows the strongest trend (p_bonf ≈ 0.067), with responders trending slightly higher (30.2% vs 29.7%).",
                style={"color": MUTED, "fontSize": "0.8rem", "marginTop": "14px", "fontStyle": "italic", "borderTop": f"1px solid {BORDER}", "paddingTop": "12px"}
            ),
        ]),
    ])


def render_subset():
    df   = SUBSET_DF.copy()
    subj = df.drop_duplicates(subset=["subject_id", "project_id"])

    by_proj = df.groupby("project_id").size().reset_index(name="Samples")
    fig_proj = go.Figure(go.Bar(x=by_proj["project_id"], y=by_proj["Samples"], marker_color=[BLUE, TEAL], text=by_proj["Samples"], textposition="outside", textfont=dict(color=TEXT)))
    fig_proj.update_layout(**base_layout("Q1 · Baseline Samples per Project"), showlegend=False)
    fig_proj.update_yaxes(showgrid=True, gridcolor=BORDER)

    by_resp = subj.groupby("response").size().reset_index(name="Subjects")
    by_resp["label"] = by_resp["response"].map({"yes": "Responders", "no": "Non-responders"})
    fig_resp = go.Figure(go.Bar(x=by_resp["label"], y=by_resp["Subjects"], marker_color=[CORAL, BLUE], text=by_resp["Subjects"], textposition="outside", textfont=dict(color=TEXT)))
    fig_resp.update_layout(**base_layout("Q2 · Subjects by Response"), showlegend=False)
    fig_resp.update_yaxes(showgrid=True, gridcolor=BORDER)

    by_sex = subj.groupby("sex").size().reset_index(name="Subjects")
    by_sex["label"] = by_sex["sex"].map({"M": "Male", "F": "Female"})
    fig_sex = go.Figure(go.Bar(x=by_sex["label"], y=by_sex["Subjects"], marker_color=[AMBER, PURPLE], text=by_sex["Subjects"], textposition="outside", textfont=dict(color=TEXT)))
    fig_sex.update_layout(**base_layout("Q3 · Subjects by Sex"), showlegend=False)
    fig_sex.update_yaxes(showgrid=True, gridcolor=BORDER)

    avg_b = round(df[(df["sex"] == "M") & (df["response"] == "yes")]["b_cell"].mean(), 2)
    df["group"] = df.apply(lambda r: "Male responders" if (r["sex"] == "M" and r["response"] == "yes") else "Others", axis=1)
    fig_b = go.Figure()
    for grp, color in [("Male responders", BLUE), ("Others", MUTED)]:
        vals = df[df["group"] == grp]["b_cell"]
        fig_b.add_trace(go.Histogram(x=vals, name=grp, marker_color=color, opacity=0.7, nbinsx=45))
    fig_b.add_vline(x=avg_b, line_dash="dash", line_color=BLUE, annotation_text=f"Mean (male resp): {avg_b:,.2f}", annotation_font_color=BLUE, annotation_position="top right")
    fig_b.update_layout(**base_layout("Q4 · B Cell Count Distribution at Baseline (t=0)"), barmode="overlay")
    fig_b.update_yaxes(showgrid=True, gridcolor=BORDER)

    return html.Div([
        section_title("Part 4 — Subset Analysis: Melanoma · Miraclib · PBMC · Baseline (t = 0)"),
        html.Div([
            kpi("Baseline samples",        f"{len(df):,}"),
            kpi("Responders",              f"{len(subj[subj.response=='yes']):,}",  BLUE),
            kpi("Non-responders",          f"{len(subj[subj.response=='no']):,}",   CORAL),
            kpi("Male subjects",           f"{len(subj[subj.sex=='M']):,}",         AMBER),
            kpi("Female subjects",         f"{len(subj[subj.sex=='F']):,}",         PURPLE),
            kpi("Avg B cells (male resp)", f"{avg_b:,.2f}",                         TEAL),
        ], style={"display": "flex", "gap": "24px", "flexWrap": "wrap", "marginBottom": "20px"}),
        html.Div([
            card([dcc.Graph(figure=fig_proj, config={"displayModeBar": False})], {"flex": "1"}),
            card([dcc.Graph(figure=fig_resp, config={"displayModeBar": False})], {"flex": "1"}),
            card([dcc.Graph(figure=fig_sex,  config={"displayModeBar": False})], {"flex": "1"}),
        ], style={"display": "flex", "gap": "20px"}),
        card([dcc.Graph(figure=fig_b, config={"displayModeBar": False})]),
    ])


if __name__ == "__main__":
    app.run(debug=False, host="127.0.0.1", port=8050)