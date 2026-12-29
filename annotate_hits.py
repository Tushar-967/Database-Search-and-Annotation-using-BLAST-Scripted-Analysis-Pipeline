from __future__ import annotations
import argparse
import json
from pathlib import Path
import re
import sys
import pandas as pd

ROOT = Path(__file__).resolve().parent
DEFAULTS = {
    "hit_table": "data/raw/K6YPGPAB016-Alignment-HitTable.csv",
    "descriptions": "data/raw/K6YPGPAB016-Alignment-Descriptions.csv",
    "output": "results/annotation_table.csv",
    "summary": "results/summary.json",
    "query_length": 1000,
    "top_n": 10,
    "min_identity": 0.0,
    "max_evalue": None
}
# Standard 12-column BLAST tabular layout (outfmt 6).
HIT_COLUMNS = [
    "accession", "percent_identity", "alignment_length", "mismatches",
    "gap_opens", "query_start", "query_end", "subject_start",
    "subject_end", "evalue", "bit_score", "title"
]

def accession_key(value: object) -> str:
    """Normalize accession-like identifiers for joining independent exports."""
    s = str(value or "").strip()
    if not s or s.lower() == "nan":
        return ""
    # Keep the accession/version token when NCBI includes a pipe-delimited ID.
    if "|" in s:
        parts = [p for p in s.split("|") if p]
        candidates = [p for p in parts if re.match(r"^[A-Z]{1,8}_?\d", p, re.I)]
        if candidates:
            s = candidates[0]
    return s.split()[0].rstrip(",")

def read_hits(path: Path) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(f"Missing BLAST hit table: {path}\nPut the downloaded CSV in data/raw/.")
    # NCBI hit-table export may have no header row.
    df = pd.read_csv(path, header=None, dtype=str, keep_default_na=False)
    if df.empty:
        raise ValueError(f"Hit table is empty: {path}")
    if len(df.columns) < 12:
        # Try a headered file as a convenience.
        df2 = pd.read_csv(path, dtype=str, keep_default_na=False)
        if len(df2.columns) >= 12:
            df = df2
        else:
            raise ValueError(f"Expected 12 BLAST tabular columns; found {len(df.columns)}.")
    if len(df.columns) > 12:
        # Preserve common exports with extra trailing fields by using the first 12 standard columns.
        df = df.iloc[:, :12]
    df.columns = HIT_COLUMNS
    for col in ["percent_identity", "alignment_length", "mismatches", "gap_opens",
                "query_start", "query_end", "subject_start", "subject_end",
                "evalue", "bit_score"]:
        df[col] = pd.to_numeric(df[col].astype(str).str.replace(",", "", regex=False), errors="coerce")
    df["accession_key"] = df["accession"].map(accession_key)
    return df

def read_descriptions(path: Path) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(f"Missing BLAST descriptions table: {path}\nPut the downloaded CSV in data/raw/.")
    desc = pd.read_csv(path, dtype=str, keep_default_na=False)
    if desc.empty:
        return pd.DataFrame(columns=["accession_key", "description"])
    # Detect the best available ID and description columns without assuming exact NCBI labels.
    lower = {str(c).strip().lower(): c for c in desc.columns}
    id_col = next((lower[k] for k in lower if any(x in k for x in ("accession", "subject id", "sequence id", "seqid", "id"))), desc.columns[0])
    title_col = next((lower[k] for k in lower if any(x in k for x in ("description", "title", "organism", "scientific name", "sequence")) and lower[k] != id_col), None)
    if title_col is None:
        title_col = desc.columns[1] if len(desc.columns) > 1 else id_col
    out = pd.DataFrame({
        "accession_key": desc[id_col].map(accession_key),
        "description": desc[title_col].astype(str).str.strip()
    })
    out = out[out["accession_key"] != ""].drop_duplicates("accession_key", keep="first")
    return out

def build_annotation(hits: pd.DataFrame, desc: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    out = hits.merge(desc, on="accession_key", how="left")
    out["description"] = out["description"].fillna("").astype(str)
    out["description"] = out["description"].where(out["description"].str.strip() != "", out["title"])
    qlen = int(cfg["query_length"])
    # Alignment-length coverage is an estimate unless the actual query length is supplied.
    out["query_coverage_pct_est"] = (out["alignment_length"] / qlen * 100).clip(upper=100).round(2)
    out["annotation_source"] = out["description"].apply(lambda x: "descriptions_csv" if str(x).strip() else "hit_table_title")
    out = out[out["percent_identity"].fillna(0) >= float(cfg["min_identity"])]
    if cfg.get("max_evalue") is not None:
        out = out[out["evalue"].fillna(float("inf")) <= float(cfg["max_evalue"])]
    out = out.sort_values(["evalue", "percent_identity", "bit_score"], ascending=[True, False, False], na_position="last")
    columns = [
        "accession", "description", "percent_identity", "query_coverage_pct_est",
        "alignment_length", "mismatches", "gap_opens", "query_start", "query_end",
        "subject_start", "subject_end", "evalue", "bit_score", "annotation_source"
    ]
    return out[columns].reset_index(drop=True)

def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config.json", help="JSON config path (default: config.json)")
    args = parser.parse_args()
    config_path = Path(args.config)
    if not config_path.is_absolute():
        config_path = ROOT / config_path
    cfg = DEFAULTS.copy()
    if config_path.exists():
        cfg.update(json.loads(config_path.read_text(encoding="utf-8")))
    def project_path(value: str) -> Path:
        p = Path(value)
        return p if p.is_absolute() else ROOT / p
    try:
        hits = read_hits(project_path(cfg["hit_table"]))
        desc = read_descriptions(project_path(cfg["descriptions"]))
        annotation = build_annotation(hits, desc, cfg)
        output = project_path(cfg["output"])
        output.parent.mkdir(parents=True, exist_ok=True)
        annotation.to_csv(output, index=False)
        summary = {
            "input_hit_rows": int(len(hits)),
            "description_records": int(len(desc)),
            "annotated_rows": int(len(annotation)),
            "rows_with_description_match": int((annotation["annotation_source"] == "descriptions_csv").sum()),
            "query_length_used_for_coverage_estimate": int(cfg["query_length"]),
            "top_hits": annotation.head(int(cfg["top_n"])).to_dict(orient="records"),
            "notes": [
                "Coverage is estimated from alignment length divided by configured query length.",
                "A BLAST E-value of 0 is a rounded display value, not proof of literally zero probability.",
                "Interpret annotations alongside identity, coverage, E-value, and biological context."
            ]
        }
        summary_path = project_path(cfg["summary"])
        summary_path.parent.mkdir(parents=True, exist_ok=True)
        summary_path.write_text(json.dumps(summary, indent=2, default=str), encoding="utf-8")
        print(f"Loaded {len(hits)} hit rows and {len(desc)} description records.")
        print(f"Wrote {len(annotation)} annotations to {output.relative_to(ROOT) if output.is_relative_to(ROOT) else output}")
        print(f"Wrote run summary to {summary_path.relative_to(ROOT) if summary_path.is_relative_to(ROOT) else summary_path}")
        print("\nTop hits:")
        print(annotation.head(int(cfg["top_n"])).to_string(index=False))
        return 0
    except (FileNotFoundError, ValueError, pd.errors.ParserError, json.JSONDecodeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

if __name__ == "__main__":
    raise SystemExit(main())
