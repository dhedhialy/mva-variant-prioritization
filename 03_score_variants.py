#!/usr/bin/env python3
"""
Step 3: Score and rank variants for MVA causality.
Multi-criteria scoring: CADD + gnomAD rarity + ClinVar + consequence + gene relevance + phenotype + inheritance.
"""
import json, sys, math
from pathlib import Path
from collections import defaultdict

OUTPUT_DIR = Path("output")

# ── MVA gene relevance tiers ──────────────────────────────────────────────
# Tier 1: Known MVA causal genes (OMIM confirmed)
TIER1_MVA = {"BUB1B", "CEP57", "TRIP13"}

# Tier 2: Other MVA-associated genes (KGGG/OMIM)
TIER2_MVA = {"CENATAC", "SLF2", "SMC5", "MAD1L1"}

# Tier 3: Centrosome/SAC/kinetochore genes
TIER3_CENTROSOME = {
    "CEP152", "CEP63", "CEP135", "CEP192", "PCNT", "CDK5RAP2",
    "BUB1", "BUB3", "MAD2L1", "MAD2L2",
    "CDC20", "CDC27", "CDH1", "TTK", "MPS1",
    "PLK1", "AURKA", "AURKB", "NEK2",
    "CENPE", "CENPF", "CENPJ", "CENPK",
    "KIF11", "KIF18A", "KIF18B",
    "MIS12", "NUF2", "NDC80", "KNL1",
    "TRIP13",
}

# Tier 4: Broader genome stability genes
TIER4_STABILITY = {
    "SMC1A", "SMC3", "SMC6", "RAD21", "STAG1", "STAG2",
    "SLF1", "BRCA1", "BRCA2", "ATM", "ATR", "CHEK1", "CHEK2",
    "TP53", "RB1", "ASPM", "WDR62", "MCPH1",
}

# HPO terms for MVA phenotype (from clinical report)
# Key phenotypes: microcephaly, growth retardation, developmental delay,
# intrauterine growth restriction, seizures, intellectual disability
PROBAND_HPO = {
    "HP:0000252",  # Microcephaly
    "HP:0001510",  # Growth delay
    "HP:0001249",  # Intellectual disability
    "HP:0001558",  # Decreased fetal movement
    "HP:0007422",  # Premature chromatid separation
    "HP:0002650",  # Skeletal dysplasia
    "HP:0000365",  # Hearing impairment
    "HP:0001250",  # Seizures
    "HP:0000256",  # Microcephaly (also written as HP:0000252)
    "HP:0002375",  # Abnormality of the dentition (small teeth)
    "HP:0001263",  # Global developmental delay
    "HP:0001290",  # Intrauterine growth retardation
}


def gene_tier(gene_name):
    """Return gene relevance tier for MVA."""
    if gene_name in TIER1_MVA:
        return 4
    if gene_name in TIER2_MVA:
        return 3
    if gene_name in TIER3_CENTROSOME:
        return 2
    if gene_name in TIER4_STABILITY:
        return 1
    return 0


def extract_gene(consequences):
    """Extract gene name from snpEff/VEP consequence string."""
    for c in consequences:
        parts = c.split("&")
        if len(parts) > 3:
            return parts[3]
        parts = c.split("|")
        if len(parts) > 3:
            return parts[3]
    return None


def compute_score(variant):
    """
    Compute a composite score for each variant.
    Higher = more likely causal for MVA.
    """
    score = 0.0

    # ── 1. CADD deleteriousness (0-30 points) ──
    cadd = variant.get("cadd_score")
    if cadd is not None:
        if cadd >= 30:
            score += 30
        elif cadd >= 25:
            score += 25
        elif cadd >= 20:
            score += 20
        elif cadd >= 15:
            score += 15
        elif cadd >= 10:
            score += 8
        else:
            score += 2
    else:
        # No CADD data — estimate from consequence
        sev = variant.get("severity", 0)
        score += sev * 8  # HIGH=24, MODERATE=16, LOW=8

    # ── 2. gnomAD rarity (0-25 points) ──
    af = variant.get("gnomad_af")
    if af is not None:
        af_val = float(af) if af else 0
        if af_val == 0:
            score += 25  # Absent from gnomAD — very rare
        elif af_val < 1e-5:
            score += 22
        elif af_val < 1e-4:
            score += 18
        elif af_val < 1e-3:
            score += 12
        elif af_val < 0.01:
            score += 5
        else:
            score -= 30  # Common — almost certainly not causal
    else:
        # No AF data — use as mild positive
        score += 5

    # ── 3. ClinVar (0-40 points) ──
    clinvar = variant.get("clinvar", "")
    if clinvar:
        clinvar_lower = clinvar.lower()
        if "pathogenic" in clinvar_lower and "likely" not in clinvar_lower:
            score += 40
        elif "likely pathogenic" in clinvar_lower:
            score += 30
        elif "uncertain" in clinvar_lower:
            score += 0
        elif "likely benign" in clinvar_lower:
            score -= 20
        elif "benign" in clinvar_lower:
            score -= 40

    # ── 4. Consequence severity (0-20 points) ──
    sev = variant.get("severity", 0)
    if sev == 3:  # HIGH
        score += 20
    elif sev == 2:  # MODERATE
        score += 12
    elif sev == 1:  # LOW
        score += 3
    # Modifier = 0

    # ── 5. Gene relevance to MVA (0-35 points) ──
    gene = extract_gene(variant.get("consequences", []))
    tier = gene_tier(gene) if gene else 0
    if tier == 4:  # Tier 1 MVA causal gene
        score += 35
    elif tier == 3:  # Tier 2 MVA gene
        score += 25
    elif tier == 2:  # Tier 3 centrosome/SAC
        score += 15
    elif tier == 1:  # Tier 4 genome stability
        score += 8
    else:
        score += 0

    # ── 6. Genotype (biallelic potential) (0-15 points) ──
    gt = variant.get("gt", "./.")
    if gt in ("1/1", "2/2", "0/0"):  # Homozygous alt
        score += 15
    elif gt in ("0/1", "1/0", "1/2", "2/1"):  # Heterozygous
        score += 8
    elif gt in ("0/0",):  # Homozygous ref — shouldn't be in VCF but handle
        score -= 20

    # ── 7. Allele depth quality (if available) ──
    # VCF format field — check for high quality
    info = variant.get("info", "")
    if "DP=0" in info or "DP=1" in info:
        score -= 15  # Very low depth — unreliable

    return round(score, 2)


def main():
    print("=" * 60)
    print("STEP 3: Variant Scoring & Ranking")
    print("=" * 60)

    # Load variants (try annotated first, fall back to coding)
    ann_file = OUTPUT_DIR / "annotated_variants.json"
    code_file = OUTPUT_DIR / "coding_variants.json"

    if ann_file.exists():
        with open(ann_file) as f:
            variants = json.load(f)
        print(f"  Loaded {len(variants)} annotated variants")
    elif code_file.exists():
        with open(code_file) as f:
            variants = json.load(f)
        print(f"  Loaded {len(variants)} coding variants (unannotated)")
    else:
        print("  No variants found. Run 01_parse_vcf.py first")
        sys.exit(1)

    # Score all variants
    for v in variants:
        v["score"] = compute_score(v)
        gene = extract_gene(v.get("consequences", []))
        v["gene"] = gene or "unknown"

    # Sort by score descending
    variants.sort(key=lambda x: x["score"], reverse=True)

    # Save scored variants
    with open(OUTPUT_DIR / "scored_variants.json", "w") as f:
        json.dump(variants, f, indent=1)

    # Print top 30
    print(f"\n  Top 30 variants:")
    print(f"  {'Rank':<5} {'Chrom':<8} {'Pos':<12} {'Ref':<6} {'Alt':<6} {'Gene':<12} {'Score':<8} {'GT':<6} {'Consequence'}")
    print(f"  {'─'*5} {'─'*8} {'─'*12} {'─'*6} {'─'*6} {'─'*12} {'─'*8} {'─'*6} {'─'*30}")

    for i, v in enumerate(variants[:30]):
        gene = v.get("gene", "?")
        mva_flag = " ★" if gene_tier(gene) >= 3 else ""
        cons = ",".join(v.get("consequences", [])[:1])
        if len(cons) > 30:
            cons = cons[:27] + "..."
        print(f"  {i+1:<5} {v['chrom']:<8} {v['pos']:<12} {v['ref']:<6} {v['alt']:<6} {gene:<12} {v['score']:<8} {v['gt']:<6} {cons}{mva_flag}")

    # MVA gene summary
    gene_scores = defaultdict(list)
    for v in variants:
        if v["gene"] and v["gene"] != "unknown":
            gene_scores[v["gene"]].append(v["score"])

    print(f"\n  MVA-relevant genes found (top score per gene):")
    mva_genes_found = []
    for gene in sorted(gene_scores.keys(), key=lambda g: max(gene_scores[g]), reverse=True):
        tier = gene_tier(gene)
        if tier >= 2:
            top_score = max(gene_scores[gene])
            mva_genes_found.append((gene, top_score, tier))
            tier_name = {4: "TIER1-MVA", 3: "TIER2-MVA", 2: "TIER3-CENTRO"}.get(tier, "")
            print(f"    {gene:<15} top_score={top_score:<8.1f} {tier_name}")

    print(f"\n  Results saved to {OUTPUT_DIR / 'scored_variants.json'}")


if __name__ == "__main__":
    main()
