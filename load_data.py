import csv
import os
import sqlite3

DB_PATH = "clinical_trial.db"
CSV_PATH = "cell-count.csv"

SCHEMA = """
PRAGMA foreign_keys = ON;

CREATE TABLE IF NOT EXISTS projects (
    project_id TEXT PRIMARY KEY
);

CREATE TABLE IF NOT EXISTS subjects (
    subject_id TEXT NOT NULL,
    project_id TEXT NOT NULL REFERENCES projects(project_id),
    condition  TEXT,
    age        INTEGER,
    sex        TEXT CHECK(sex IN ('M', 'F', NULL)),
    treatment  TEXT,
    response   TEXT CHECK(response IN ('yes', 'no', NULL)),
    PRIMARY KEY (subject_id, project_id)
);

CREATE TABLE IF NOT EXISTS samples (
    sample_id                 TEXT PRIMARY KEY,
    subject_id                TEXT NOT NULL,
    project_id                TEXT NOT NULL,
    sample_type               TEXT,
    time_from_treatment_start INTEGER,
    FOREIGN KEY (subject_id, project_id) REFERENCES subjects(subject_id, project_id)
);

CREATE TABLE IF NOT EXISTS cell_counts (
    sample_id  TEXT PRIMARY KEY REFERENCES samples(sample_id),
    b_cell     INTEGER NOT NULL DEFAULT 0,
    cd8_t_cell INTEGER NOT NULL DEFAULT 0,
    cd4_t_cell INTEGER NOT NULL DEFAULT 0,
    nk_cell    INTEGER NOT NULL DEFAULT 0,
    monocyte   INTEGER NOT NULL DEFAULT 0
);
"""


def load(db_path=DB_PATH, csv_path=CSV_PATH):
    if not os.path.exists(csv_path):
        raise FileNotFoundError(f"CSV not found: {csv_path}")

    conn = sqlite3.connect(db_path)
    conn.execute("PRAGMA foreign_keys = ON;")
    cur = conn.cursor()
    cur.executescript(SCHEMA)
    conn.commit()

    with open(csv_path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        rows_loaded = 0

        for row in reader:
            project_id = row["project"].strip()
            subject_id = row["subject"].strip()
            sample_id  = row["sample"].strip()

            cur.execute("INSERT OR IGNORE INTO projects (project_id) VALUES (?)", (project_id,))

            age = int(row["age"].strip()) if row["age"].strip() else None
            cur.execute(
                "INSERT OR IGNORE INTO subjects (subject_id, project_id, condition, age, sex, treatment, response) VALUES (?, ?, ?, ?, ?, ?, ?)",
                (subject_id, project_id, row["condition"].strip() or None, age,
                 row["sex"].strip() or None, row["treatment"].strip() or None,
                 row["response"].strip() or None)
            )

            tfts = int(float(row["time_from_treatment_start"].strip())) if row["time_from_treatment_start"].strip() else None
            cur.execute(
                "INSERT OR IGNORE INTO samples (sample_id, subject_id, project_id, sample_type, time_from_treatment_start) VALUES (?, ?, ?, ?, ?)",
                (sample_id, subject_id, project_id, row["sample_type"].strip() or None, tfts)
            )

            def to_int(val):
                v = val.strip()
                return int(float(v)) if v else 0

            cur.execute(
                "INSERT OR IGNORE INTO cell_counts (sample_id, b_cell, cd8_t_cell, cd4_t_cell, nk_cell, monocyte) VALUES (?, ?, ?, ?, ?, ?)",
                (sample_id, to_int(row["b_cell"]), to_int(row["cd8_t_cell"]),
                 to_int(row["cd4_t_cell"]), to_int(row["nk_cell"]), to_int(row["monocyte"]))
            )

            rows_loaded += 1

    conn.commit()
    conn.close()

    print(f"Database created: {db_path}")
    print(f"Rows loaded: {rows_loaded}")

    conn = sqlite3.connect(db_path)
    cur = conn.cursor()
    for tbl in ("projects", "subjects", "samples", "cell_counts"):
        cur.execute(f"SELECT COUNT(*) FROM {tbl}")
        print(f"  {tbl}: {cur.fetchone()[0]} rows")
    conn.close()


if __name__ == "__main__":
    load()