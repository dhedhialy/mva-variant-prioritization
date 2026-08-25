#!/usr/bin/env python3
"""
Step 1: Parse VCF and filter to coding + splice variants.
Uses bcftools if available, otherwise pure Python parsing.
"""
import subprocess, gzip, csv, re, sys, json
from pathlib import Path

DATA_DIR = Path("data")
OUTPUT_DIR = Path("output")
OUTPUT_DIR.mkdir(exist_ok=True)

VCF_FILE = DATA_DIR / "WGS_EX2312012_HGWCNDSX7.vcf.gz"

# GENCODE v46 CDS regions - we'll use a simplified approach: extract variants
# overlapping gene intervals from the VCF header/info, or just parse directly

# MVA causal genes (known)
MVA_GENES = {"BUB1B", "CEP57", "TRIP13", "CENATAC", "SLF2", "SMC5", "MAD1L1", "CEP152", "CEP63"}

# Broader mitosis/SAC/centrosome genes for expanded search
MITOSIS_GENES = {
    "BUB1", "BUB1B", "BUB3", "MAD1L1", "MAD2L1", "MAD2L2",
    "CDC20", "CDC27", "CDH1", "MPS1", "TTK",
    "CEP57", "CEP63", "CEP152", "CEP135", "CEP192",
    "PLK1", "AURKA", "AURKB", "NEK2", "KIF11", "KIF18A", "KIF18B",
    "SMC1A", "SMC3", "SMC5", "SMC6", "RAD21", "STAG1", "STAG2",
    "SLF1", "SLF2", "CENATAC", "CENPE", "CENPF", "CENPJ", "CENPK",
    "TRIP13", "MIS12", "NUF2", "NDC80", "KNL1",
    "PCNT", "CDK5RAP2", "ASPM", "MCPH1", "WDR62",
    "TP53", "RB1", "BRCA1", "BRCA2", "ATM", "ATR", "CHEK1", "CHEK2",
}


def parse_vcf_header(vcf_path):
    """Parse VCF header to get sample name and INFO fields."""
    header_lines = []
    sample_name = None
    with gzip.open(vcf_path, "rt") as f:
        for line in f:
            if line.startswith("##"):
                header_lines.append(line.strip())
            elif line.startswith("#CHROM"):
                fields = line.strip().split("\t")
                sample_name = fields[9] if len(fields) > 9 else "PROBAND"
                break
    return header_lines, sample_name


def parse_consequence(info_str):
    """Extract consequence type from VCF INFO (snpEff or VEP format)."""
    consequences = []
    # snpEff format: ANN field
    for part in info_str.split(";"):
        if part.startswith("ANN="):
            ann = part[4:]
            for entry in ann.split(","):
                fields = entry.split("|")
                if len(fields) >= 2:
                    consequences.append(fields[1])
        elif part.startswith("CSQ="):
            # VEP format
            ann = part[4:]
            for entry in ann.split(","):
                fields = entry.split("|")
                if len(fields) >= 2:
                    consequences.append(fields[1])
    return consequences


def consequence_severity(consequence_list):
    """Score consequence severity."""
    HIGH = {"frameshift_variant", "splice_acceptor_variant", "splice_donor_variant",
            "start_lost", "stop_gained", "stop_lost", "inframe_insertion", "inframe_deletion"}
    MODERATE = {"missense_variant", "splice_region_variant", "coding_sequence_variant",
                "missense_replacement"}
    LOW = {"synonymous_variant", "stop_retained_variant", "incomplete_terminal_codon_variant"}
    MODIFIER = {"upstream_gene_variant", "downstream_gene_variant", "intron_variant",
                "intergenic_variant", "5_prime_utr_variant", "3_prime_utr_variant",
                "non_coding_transcript_exon_variant", "mature_mirna_variant"}

    for c in consequence_list:
        c_lower = c.lower().replace(" ", "_")
        if c_lower in HIGH:
            return 3
        if c_lower in MODERATE:
            return 2
        if c_lower in LOW:
            return 1
    return 0


def is_coding_or_splice(consequence_list):
    """Check if variant is in coding or splice region."""
    coding_terms = {
        "missense_variant", "synonymous_variant", "frameshift_variant",
        "splice_acceptor_variant", "splice_donor_variant", "splice_region_variant",
        "start_lost", "stop_gained", "stop_lost", "inframe_insertion", "inframe_deletion",
        "coding_sequence_variant", "missense_replacement", "stop_retained_variant",
        "incomplete_terminal_codon_variant",
    }
    for c in consequence_list:
        if c.lower().replace(" ", "_") in coding_terms:
            return True
    return False


def parse_vcf(vcf_path, max_variants=None):
    """Parse VCF and extract coding/splice variants with annotations."""
    header_lines, sample_name = parse_vcf_header(vcf_path)
    print(f"  Sample: {sample_name}")

    variants = []
    count = 0
    coding_count = 0

    with gzip.open(vcf_path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            count += 1
            fields = line.strip().split("\t")
            if len(fields) < 10:
                continue

            chrom, pos, vid, ref, alt = fields[0], fields[1], fields[2], fields[3], fields[4]
            info = fields[7]
            genotype_field = fields[9]

            # Parse genotype
            gt_parts = genotype_field.split(":")
            gt = gt_parts[0] if gt_parts else "./."

            # Parse INFO for consequences
            consequences = parse_consequence(info)
            severity = consequence_severity(consequences)
            is_coding = is_coding_or_splice(consequences)

            # Extract extra INFO fields
            info_dict = {}
            for item in info.split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    info_dict[k] = v

            # Get allele frequency if available
            af = info_dict.get("AF", info_dict.get("gnomAD_AF", ""))

            variant = {
                "chrom": chrom,
                "pos": int(pos),
                "vid": vid,
                "ref": ref,
                "alt": alt,
                "gt": gt,
                "info": info[:200],  # truncate for memory
                "consequences": consequences,
                "severity": severity,
                "is_coding": is_coding,
                "af": af,
                "sample": sample_name,
            }
            variants.append(variant)

            if is_coding:
                coding_count += 1

            if max_variants and count >= max_variants:
                break

            if count % 100000 == 0:
                print(f"  Parsed {count:,} variants ({coding_count:,} coding)...")

    print(f"  Total: {count:,} variants, {coding_count:,} coding/splice")
    return variants, header_lines


def main():
    print("=" * 60)
    print("STEP 1: VCF Parsing & Coding Variant Extraction")
    print("=" * 60)

    if not VCF_FILE.exists():
        print(f"  VCF not found at {VCF_FILE}")
        print("  Run: python3 download_data.py")
        sys.exit(1)

    variants, headers = parse_vcf(VCF_FILE)

    # Save coding variants
    coding = [v for v in variants if v["is_coding"]]
    print(f"\n  Saving {len(coding)} coding variants...")
    with open(OUTPUT_DIR / "coding_variants.json", "w") as f:
        json.dump(coding, f, indent=1)
    print(f"  Saved to {OUTPUT_DIR / 'coding_variants.json'}")

    # Quick summary by consequence type
    from collections import Counter
    all_consequences = []
    for v in coding:
        all_consequences.extend(v["consequences"])
    print("\n  Top consequence types:")
    for cons, cnt in Counter(all_consequences).most_common(15):
        print(f"    {cons}: {cnt}")

    # Quick summary by gene (extract from INFO)
    print(f"\n  First 20 coding variants (preview):")
    for v in coding[:20]:
        gene = "?"
        for c in v["consequences"]:
            parts = c.split("&")
            if len(parts) > 3:
                gene = parts[3]  # gene name in snpEff ANN
        mva_flag = " *** MVA GENE ***" if gene in MVA_GENES else ""
        print(f"    {v['chrom']}:{v['pos']} {v['ref']}>{v['alt']} GT={v['gt']} {gene} [{','.join(v['consequences'][:2])}]{mva_flag}")

    # Save all variants summary
    all_data = {
        "total_variants": len(variants),
        "coding_variants": len(coding),
        "sample": variants[0]["sample"] if variants else None,
    }
    with open(OUTPUT_DIR / "vcf_summary.json", "w") as f:
        json.dump(all_data, f, indent=2)
    print(f"\n  Summary saved to {OUTPUT_DIR / 'vcf_summary.json'}")


if __name__ == "__main__":
    main()
