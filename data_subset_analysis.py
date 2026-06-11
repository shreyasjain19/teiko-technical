import os
import sqlite3

import pandas as pd

DB_PATH = "clinical_trial.db"
OUT_DIR = "output"


def load_subset(db_path=DB_PATH):
    conn = sqlite3.connect(db_path)
    df = pd.read_sql_query("""
        SELECT s.sample_id, s.project_id, sub.subject_id,
               sub.response, sub.sex, sub.age,
               s.time_from_treatment_start,
               cc.b_cell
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


def run_analysis(df):
    by_project = df.groupby("project_id").size().reset_index(name="sample_count").sort_values("project_id")

    subjects = df.drop_duplicates(subset=["subject_id", "project_id"])
    by_response = subjects.groupby("response").size().reset_index(name="subject_count").sort_values("response")
    by_sex = subjects.groupby("sex").size().reset_index(name="subject_count").sort_values("sex")

    male_responders = df[(df["sex"] == "M") & (df["response"] == "yes")]
    avg_b_cell = round(male_responders["b_cell"].mean(), 2)

    return {
        "by_project": by_project,
        "by_response": by_response,
        "by_sex": by_sex,
        "avg_b_cell_male_responders": avg_b_cell,
        "n_male_responders": len(male_responders),
    }


def print_and_save(df, results):
    os.makedirs(OUT_DIR, exist_ok=True)

    lines = [
        "=" * 60,
        "PART 4: DATA SUBSET ANALYSIS",
        "Filter: melanoma · miraclib · PBMC · time_from_treatment_start = 0",
        "=" * 60,
        f"\nTotal samples in subset: {len(df)}",
        "\nQ1: Samples per project",
        results["by_project"].to_string(index=False),
        "\nQ2: Subjects by response",
        results["by_response"].to_string(index=False),
        "\nQ3: Subjects by sex",
        results["by_sex"].to_string(index=False),
        "\nQ4: Average B cell count — melanoma males, responders, time=0",
        f"  Samples (n): {results['n_male_responders']}",
        f"  Average B cell count: {results['avg_b_cell_male_responders']:.2f}",
        "\n" + "=" * 60,
    ]

    summary = "\n".join(lines)
    print(summary)

    with open(os.path.join(OUT_DIR, "part4_subset_summary.txt"), "w") as fh:
        fh.write(summary)

    results["by_project"].to_csv(os.path.join(OUT_DIR, "part4_samples_by_project.csv"), index=False)
    results["by_response"].to_csv(os.path.join(OUT_DIR, "part4_response_counts.csv"), index=False)
    results["by_sex"].to_csv(os.path.join(OUT_DIR, "part4_sex_counts.csv"), index=False)

    print(f"\nOutputs saved to {OUT_DIR}/")


if __name__ == "__main__":
    df = load_subset()
    results = run_analysis(df)
    print_and_save(df, results)