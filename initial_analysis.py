import csv
import os
import sqlite3

DB_PATH = "clinical_trial.db"
OUT_FILE = "output/part2_frequency_summary.csv"
POPULATIONS = ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]


def compute_frequency_summary(db_path=DB_PATH):
    conn = sqlite3.connect(db_path)
    conn.row_factory = sqlite3.Row
    cur = conn.cursor()

    cur.execute("""
        SELECT s.sample_id, cc.b_cell, cc.cd8_t_cell, cc.cd4_t_cell, cc.nk_cell, cc.monocyte
        FROM samples s
        JOIN cell_counts cc ON cc.sample_id = s.sample_id
        ORDER BY s.sample_id
    """)

    records = []
    for row in cur.fetchall():
        total = sum(row[p] for p in POPULATIONS)
        for pop in POPULATIONS:
            count = row[pop]
            pct = (count / total * 100) if total > 0 else 0.0
            records.append({
                "sample": row["sample_id"],
                "total_count": total,
                "population": pop,
                "count": count,
                "percentage": round(pct, 4),
            })

    conn.close()
    return records


def save_csv(records, out_file=OUT_FILE):
    os.makedirs(os.path.dirname(out_file), exist_ok=True)
    with open(out_file, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=["sample", "total_count", "population", "count", "percentage"])
        writer.writeheader()
        writer.writerows(records)
    print(f"Saved: {out_file} ({len(records)} rows)")


def print_preview(records):
    print("\nPreview (first sample):")
    print(f"{'sample':<14} {'total_count':>11} {'population':<14} {'count':>8} {'percentage':>10}")
    first = records[0]["sample"]
    for r in records:
        if r["sample"] != first:
            break
        print(f"{r['sample']:<14} {r['total_count']:>11,} {r['population']:<14} {r['count']:>8,} {r['percentage']:>9.4f}%")
    print(f"\n{len(records):,} total rows ({len(records)//5:,} samples x 5 populations)")


if __name__ == "__main__":
    records = compute_frequency_summary()
    print_preview(records)
    save_csv(records)