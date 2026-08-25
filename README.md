# MVA Variant Prioritization

**Rare Disease Hackathon 2026 — Track 1: Variant Prediction**

Pipeline for predicting causal variants in Mosaic Variegated Aneuploidy (MVA) using whole-genome sequencing data.

## Approach

Multi-criteria variant prioritization combining:
- **CADD** deleteriousness scoring
- **gnomAD** allele frequency filtering
- **ClinVar** known pathogenicity
- **Consequence severity** (missense, frameshift, splice, etc.)
- **MVA gene relevance** (tiered: causal → centrosome → genome stability)
- **Genotype** (biallelic potential for recessive disease)

## Pipeline

```
python3 run_pipeline.py
```

Or run steps individually:
```bash
python3 01_parse_vcf.py          # Parse VCF → coding variants
python3 02_annotate_variants.py  # CADD/gnomAD/ClinVar annotation
python3 03_score_variants.py     # Score & rank
python3 04_generate_submission.py # Generate CSV
```

## Prerequisites

```bash
pip install requests pandas
huggingface-cli login  # For gated dataset access
```

## Output

- `output/submission.csv` — Ready-to-submit predictions file
- `output/scored_variants.json` — Full scored variant list
- `output/coding_variants.json` — All coding/splice variants from VCF
