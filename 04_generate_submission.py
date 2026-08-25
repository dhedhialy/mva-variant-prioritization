#!/usr/bin/env python3
"""
Step 4: Generate Track 1 submission CSV.
Selects top candidate variants and formats for hackathon submission.
"""
import json, csv, sys, math
from pathlib import Path

OUTPUT_DIR = Path("output")
SUBMISSION_FILE = OUTPUT_DIR / "submission.csv"


def main():
    print("=" * 60)
    print("STEP 4: Generate Submission CSV")
    print("=" * 60)

    scored_file = OUTPUT_DIR / "scored_variants.json"
    if not scored_file.exists():
        print("  Run 03_score_variants.py first")
        sys.exit(1)

    with open(scored_file) as f:
        variants = json.load(f)
    print(f"  Loaded {len(variants)} scored variants")

    # Take top 10 candidates
    top = variants[:10]

    # Build submission rows
    rows = []
    for i, v in enumerate(top):
        epcr = 1.0 / (1.0 + math.exp(-(v["score"] - 80) / 20))
        epcr = max(0.01, min(1.0, epcr))

        # Determine chrom format (GRCh38 — strip 'chr' prefix if present)
        chrom = v["chrom"]
        if chrom.startswith("chr"):
            chrom = chrom[3:]

        # Build notes
        gene = v.get("gene", "unknown")
        cons = ",".join(v.get("consequences", [])[:2])
        notes = f"Gene: {gene}; Consequence: {cons}; Score: {v['score']:.1f}"

        row = {
            "proband_id": "WGS_EX2312012_HGWCNDSX7",
            "chrom_1": chrom,
            "pos_1": v["pos"],
            "ref_1": v["ref"],
            "alt_1": v["alt"],
            "chrom_2": "",
            "pos_2": "",
            "ref_2": "",
            "alt_2": "",
            "epcr": round(epcr, 4),
            "finding_type": "primary" if i < 3 else "secondary",
            "notes": notes,
        }
        rows.append(row)

    # Write CSV
    fieldnames = [
        "proband_id", "chrom_1", "pos_1", "ref_1", "alt_1",
        "chrom_2", "pos_2", "ref_2", "alt_2",
        "epcr", "finding_type", "notes"
    ]
    with open(SUBMISSION_FILE, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    print(f"\n  Submission CSV written to {SUBMISSION_FILE}")
    print(f"  {len(rows)} variant(s) included")

    print(f"\n  Top predictions:")
    for i, row in enumerate(rows):
        print(f"    #{i+1}: {row['chrom_1']}:{row['pos_1']} {row['ref_1']}>{row['alt_1']}  EPCR={row['epcr']}  ({row['finding_type']})")
        print(f"         {row['notes']}")


if __name__ == "__main__":
    main()
