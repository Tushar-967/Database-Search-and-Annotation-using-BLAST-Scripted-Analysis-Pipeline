# Database Search and Annotation using BLAST

A small, reproducible bioinformatics pipeline that converts NCBI BLAST CSV exports into a ranked annotation table and a machine-readable run summary.

## What it does

1. Reads the exported BLAST hit table and descriptions table.
2. Normalizes accession identifiers and joins descriptions to hit records.
3. Estimates query coverage from alignment length and the configured query length.
4. Filters and ranks hits using E-value, percent identity, and bit score.
5. Writes an annotation CSV and a JSON summary.
6. Keeps parameters in `config.json`, rather than scattering them through the script.

## Project layout

```text
Database-Search-and-Annotation-using-BLAST/
├── annotate_hits.py
├── config.json
├── query.fasta
├── search_parameters.md
├── requirements.txt
├── data/
│   └── raw/
│       ├── K6YPGPAB016-Alignment-HitTable.csv
│       └── K6YPGPAB016-Alignment-Descriptions.csv
└── results/
    ├── annotation_table.csv
    └── summary.json
```

Raw downloads are kept separate from generated results. Generated results are recreated by the script.

## Requirements

- Python 3.10 or newer
- Internet access is not required to run the annotation step after the BLAST CSV files have been downloaded.

## Setup (Windows PowerShell)

From the project folder:

```powershell
py -3.11 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install -r requirements.txt
```

## Add the input files

Download the two CSV exports from the original NCBI BLAST results and place them at these exact paths:

- `data/raw/K6YPGPAB016-Alignment-HitTable.csv`
- `data/raw/K6YPGPAB016-Alignment-Descriptions.csv`

Place the query sequence in `query.fasta`. The query sequence itself is not recreated from the hit list; use the original FASTA submitted to NCBI.

## Run the complete pipeline

```powershell
python annotate_hits.py
```

The script creates `results/annotation_table.csv` and `results/summary.json`. The same command can be rerun after changing `config.json`.

## Parameters

Edit `config.json` to change input/output paths, query length, number of top hits printed, identity threshold, or maximum E-value. The query length is currently configured as 1,000 bases as a working assumption; replace it with the exact query length from `query.fasta` or the NCBI result page before interpreting coverage.

The exact BLAST database and search filters were not available in the supplied screenshots/context. Record them in `search_parameters.md` from the original NCBI results page instead of guessing.

## Output fields

| Field | Meaning |
|---|---|
| `accession` | Subject accession from the hit table |
| `description` | Matched annotation from the descriptions export, falling back to hit title |
| `percent_identity` | Percent of aligned positions that match |
| `query_coverage_pct_est` | Estimated fraction of query length aligned |
| `alignment_length` | Number of aligned positions |
| `mismatches`, `gap_opens` | Alignment mismatch and gap-open counts |
| `query_start`, `query_end` | Query alignment coordinates |
| `subject_start`, `subject_end` | Subject alignment coordinates |
| `evalue` | Expected chance matches under the BLAST scoring model |
| `bit_score` | Alignment score normalized for comparison |
| `annotation_source` | Whether the description came from the descriptions CSV or hit-table title |

## Interpretation notes

The previous project context recorded 36 reported hits and top hits related to *Synechocystis*, including a top hit displayed with 100% identity and E-value 0. The actual CSV files must be present to reproduce exact output rows. An E-value printed as `0` is a rounded display value, not literal proof of zero probability. Coverage here is estimated using alignment length / query length; if the hit table's alignment coordinates or query length are available, verify the estimate before biological interpretation.

## Reproducibility checklist

- [ ] Commit both original BLAST CSV exports in `data/raw/` if licensing/privacy permits.
- [ ] Commit the original `query.fasta`.
- [ ] Record exact BLAST program, database, organism filter, and search settings in `search_parameters.md`.
- [ ] Run `python annotate_hits.py` from a clean checkout.
- [ ] Confirm `results/annotation_table.csv` and `results/summary.json` are regenerated.
- [ ] Test the GitHub repository in a private/incognito browser window.

## GitHub

The repository should be public for review. If pushing returns a permission error, confirm you are authenticated as an account that has write access to the repository, or push to a repository you own and submit that public URL.
