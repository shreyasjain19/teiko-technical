# Immune Cell Population Analysis

A Python data pipeline and interactive dashboard for analyzing immune cell populations across a clinical trial dataset.

## How to run

Make sure `cell-count.csv` is in the repo root, then:

```bash
make setup      # install dependencies
make pipeline   # initialize DB, load data, run all analyses
make dashboard  # start the dashboard at http://127.0.0.1:8050
```

The pipeline will create `clinical_trial.db` and populate the `output/` folder with all CSVs and plots.

## Database schema

The data is split across four tables: `projects`, `subjects`, `samples`, and `cell_counts`.

The main idea is to store things at the right level. Patient demographics (age, sex, condition, treatment, response) don't change between samples for the same person, so they live in `subjects` once rather than being repeated on every row. `samples` holds the things that do vary per sample — the time point and sample type. `cell_counts` is a straightforward wide table with one row per sample and one column per population.

`projects` is its own table even though it's just an ID right now. As the trial grows you'd want to attach protocol info, PIs, and start dates at the project level without touching everything else.

For scalability: this structure handles hundreds of projects and thousands of samples cleanly because each level of the hierarchy is stored once and joined on query. Adding indexes on `condition`, `treatment`, and `time_from_treatment_start` would keep analytical queries fast at scale. The cell counts table uses wide format (one column per population) because the five-population panel is fixed by the assay — if the panel expanded significantly, a long-format child table would be a better fit.

## Code structure

Each script does one thing:

- `load_data.py` — creates the schema and loads `cell-count.csv` into the DB. Safe to re-run (uses `INSERT OR IGNORE`).
- `analysis_part2.py` — computes relative frequency of each cell population per sample and writes the summary CSV.
- `analysis_part3.py` — filters to melanoma/miraclib/PBMC samples, runs Mann-Whitney U tests with Bonferroni correction, and saves the stats table and boxplot.
- `analysis_part4.py` — queries the baseline subset (melanoma, miraclib, PBMC, t=0) and answers the four sub-questions.
- `app.py` — Dash dashboard with four tabs, one per analysis part. Data loads once at startup; the Frequencies tab has live dropdowns to filter by condition, treatment, and sample type.

Keeping the pipeline scripts separate from the dashboard means you can run `make pipeline` headlessly to regenerate outputs without starting a server.

## Dashboard

Run `make dashboard` and open http://127.0.0.1:8050.