import os
import sqlite3

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
from scipy import stats

DB_PATH = "clinical_trial.db"
OUT_DIR = "output"
POPULATIONS = ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]
POP_LABELS = {
    "b_cell": "B Cell",
    "cd8_t_cell": "CD8 T Cell",
    "cd4_t_cell": "CD4 T Cell",
    "nk_cell": "NK Cell",
    "monocyte": "Monocyte",
}
ALPHA = 0.05


def load_data(db_path=DB_PATH):
    conn = sqlite3.connect(db_path)
    df = pd.read_sql_query("""
        SELECT s.sample_id, sub.response,
               cc.b_cell, cc.cd8_t_cell, cc.cd4_t_cell, cc.nk_cell, cc.monocyte
        FROM samples s
        JOIN subjects sub ON sub.subject_id = s.subject_id AND sub.project_id = s.project_id
        JOIN cell_counts cc ON cc.sample_id = s.sample_id
        WHERE sub.condition = 'melanoma'
          AND sub.treatment = 'miraclib'
          AND s.sample_type = 'PBMC'
          AND sub.response IN ('yes', 'no')
    """, conn)
    conn.close()

    df["total_count"] = df[POPULATIONS].sum(axis=1)
    for pop in POPULATIONS:
        df[f"{pop}_pct"] = df[pop] / df["total_count"] * 100

    return df


def run_statistics(df):
    responders = df[df["response"] == "yes"]
    non_responders = df[df["response"] == "no"]
    results = []

    for pop in POPULATIONS:
        col = f"{pop}_pct"
        r_vals = responders[col].dropna().values
        nr_vals = non_responders[col].dropna().values

        _, p_norm_r  = stats.shapiro(r_vals)  if len(r_vals)  >= 3 else (None, None)
        _, p_norm_nr = stats.shapiro(nr_vals) if len(nr_vals) >= 3 else (None, None)

        u_stat, p_val = stats.mannwhitneyu(r_vals, nr_vals, alternative="two-sided")
        p_bonf = min(p_val * len(POPULATIONS), 1.0)

        results.append({
            "population":         pop,
            "n_responders":       len(r_vals),
            "n_non_responders":   len(nr_vals),
            "median_responders":  round(np.median(r_vals), 4),
            "median_non_resp":    round(np.median(nr_vals), 4),
            "mean_responders":    round(np.mean(r_vals), 4),
            "mean_non_resp":      round(np.mean(nr_vals), 4),
            "shapiro_p_resp":     round(p_norm_r, 4) if p_norm_r is not None else None,
            "shapiro_p_non_resp": round(p_norm_nr, 4) if p_norm_nr is not None else None,
            "test_used":          "Mann-Whitney U",
            "U_statistic":        round(u_stat, 4),
            "p_value":            round(p_val, 6),
            "p_bonferroni":       round(p_bonf, 6),
            "significant":        p_bonf < ALPHA,
            "significance":       "***" if p_bonf < 0.001 else ("**" if p_bonf < 0.01 else ("*" if p_bonf < ALPHA else "ns")),
        })

    return pd.DataFrame(results)


def make_boxplot(df, stats_df):
    out_file = os.path.join(OUT_DIR, "part3_boxplot.png")
    COLOR_R  = "#2196F3"
    COLOR_NR = "#F44336"

    fig, axes = plt.subplots(1, 5, figsize=(18, 6))
    fig.suptitle(
        "Melanoma · Miraclib · PBMC\nCell Population Frequencies: Responders vs Non-Responders",
        fontsize=13, fontweight="bold", y=1.01
    )

    for ax, pop in zip(axes, POPULATIONS):
        col = f"{pop}_pct"
        r_vals  = df[df["response"] == "yes"][col].dropna().values
        nr_vals = df[df["response"] == "no"][col].dropna().values

        bp = ax.boxplot(
            [r_vals, nr_vals], patch_artist=True, widths=0.5,
            medianprops=dict(color="black", linewidth=2),
            whiskerprops=dict(linewidth=1.2), capprops=dict(linewidth=1.2),
            flierprops=dict(marker="o", markersize=3, alpha=0.5),
        )
        bp["boxes"][0].set_facecolor(COLOR_R)
        bp["boxes"][0].set_alpha(0.75)
        bp["boxes"][1].set_facecolor(COLOR_NR)
        bp["boxes"][1].set_alpha(0.75)

        for i, vals in enumerate([r_vals, nr_vals], start=1):
            ax.scatter(np.random.normal(i, 0.07, size=len(vals)), vals,
                       alpha=0.35, s=12, color=COLOR_R if i == 1 else COLOR_NR, zorder=3)

        row = stats_df[stats_df["population"] == pop].iloc[0]
        ax.set_title(POP_LABELS[pop], fontsize=11, fontweight="bold")
        ax.set_xticks([1, 2])
        ax.set_xticklabels([f"Resp\n(n={len(r_vals)})", f"Non-resp\n(n={len(nr_vals)})"], fontsize=9)
        ax.set_ylabel("Relative Frequency (%)", fontsize=9)
        ax.annotate(
            f"p={row['p_bonferroni']:.4f} {row['significance']}",
            xy=(0.5, 0.97), xycoords="axes fraction", ha="center", va="top", fontsize=8,
            color="darkgreen" if row["significant"] else "gray"
        )
        ax.grid(axis="y", linestyle="--", alpha=0.4)
        ax.spines[["top", "right"]].set_visible(False)

    legend_patches = [
        mpatches.Patch(color=COLOR_R,  alpha=0.75, label="Responders"),
        mpatches.Patch(color=COLOR_NR, alpha=0.75, label="Non-Responders"),
    ]
    fig.legend(handles=legend_patches, loc="lower center", ncol=2, fontsize=10, bbox_to_anchor=(0.5, -0.04))
    plt.tight_layout()
    plt.savefig(out_file, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Saved: {out_file}")


def print_summary(stats_df):
    print("\nPart 3 Statistical Summary")
    print(f"Test: Mann-Whitney U (two-sided) | Correction: Bonferroni x{len(POPULATIONS)}")
    print(f"Filter: melanoma · miraclib · PBMC · response known\n")
    cols = ["population", "n_responders", "n_non_responders",
            "median_responders", "median_non_resp", "p_value", "p_bonferroni", "significance"]
    print(stats_df[cols].to_string(index=False))

    sig = stats_df[stats_df["significant"]]
    if sig.empty:
        print("\nNo populations reach significance after Bonferroni correction.")
    else:
        print("\nSignificant populations (Bonferroni-corrected p < 0.05):")
        for _, r in sig.iterrows():
            direction = "higher" if r["median_responders"] > r["median_non_resp"] else "lower"
            print(f"  {POP_LABELS[r['population']]}: p_bonf={r['p_bonferroni']:.4f} {r['significance']} (responders {direction}: {r['median_responders']:.2f}% vs {r['median_non_resp']:.2f}%)")


if __name__ == "__main__":
    os.makedirs(OUT_DIR, exist_ok=True)

    df = load_data()
    print(f"Loaded {len(df)} PBMC samples (responders={len(df[df.response=='yes'])}, non-responders={len(df[df.response=='no'])})")

    stats_df = run_statistics(df)
    print_summary(stats_df)

    stats_df.to_csv(os.path.join(OUT_DIR, "part3_stats_summary.csv"), index=False)
    print(f"Saved: {os.path.join(OUT_DIR, 'part3_stats_summary.csv')}")

    make_boxplot(df, stats_df)