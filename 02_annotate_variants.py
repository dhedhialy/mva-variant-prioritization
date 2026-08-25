#!/usr/bin/env python3
"""
Step 2: Annotate coding variants via public APIs.
- CADD scores (CADD API)
- gnomAD allele frequencies
- ClinVar pathogenicity
- AlphaMissense predictions
"""
import json, time, requests, sys
from pathlib import Path

OUTPUT_DIR = Path("output")


def query_cadd(chrom, pos, ref, alt):
    """Query CADD API for variant deleteriousness score."""
    try:
        url = f"https://cadd.gs.washington.edu/api/v1/score/{chrom}-{pos}-{ref}-{alt}"
        r = requests.get(url, timeout=10)
        if r.status_code == 200:
            data = r.json()
            return data.get("score", None)
    except Exception:
        pass
    return None


def query_alphamissense(chrom, pos, ref, alt):
    """Query AlphaMissense via API (or approximated via transcript)."""
    # AlphaMissense doesn't have a simple single-variant API
    # We'll use the published predictions file approach
    # For now, return None and handle in scoring
    return None


def query_gnomad_af(chrom, pos, ref, alt):
    """Query gnomAD for allele frequency via the gnomAD API."""
    try:
        # gnomAD GraphQL API
        url = "https://gnomad.broadinstitute.org/api"
        query = """
        query($chrom: String!, $pos: Int!, $ref: String!, $alt: String!) {
            variant(variantId: $chrom + "-" + $pos + "-" + $ref + "-" + $alt, dataset: "gnomad_r4") {
                exome { allele_frequency }
                genome { allele_frequency }
            }
        }
        """
        r = requests.post(url, json={
            "query": query,
            "variables": {"chrom": chrom, "pos": pos, "ref": ref, "alt": alt}
        }, timeout=10)
        if r.status_code == 200:
            data = r.json()
            v = data.get("data", {}).get("variant", {})
            if v:
                exome_af = v.get("exome", {})
                genome_af = v.get("genome", {})
                if exome_af and exome_af.get("allele_frequency") is not None:
                    return exome_af["allele_frequency"]
                if genome_af and genome_af.get("allele_frequency") is not None:
                    return genome_af["allele_frequency"]
    except Exception:
        pass
    return None


def query_clinvar(chrom, pos, ref, alt):
    """Query ClinVar for variant pathogenicity."""
    try:
        # ClinVar E-utilities
        term = f"{chrom}[chr]+AND+{pos}[chrpos]+AND+{ref}[allele]+AND+{alt}[allele]+AND+homo+sapiens[organism]"
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=clinvar&term={term}&retmode=json"
        r = requests.get(url, timeout=10)
        if r.status_code == 200:
            data = r.json()
            ids = data.get("esearchresult", {}).get("idlist", [])
            if ids:
                # Get summary
                summary_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=clinvar&id={ids[0]}&retmode=json"
                r2 = requests.get(summary_url, timeout=10)
                if r2.status_code == 200:
                    s = r2.json().get("result", {}).get(ids[0], {})
                    clin_sig = s.get("classification", "")
                    return clin_sig
    except Exception:
        pass
    return None


def main():
    print("=" * 60)
    print("STEP 2: Variant Annotation via Public APIs")
    print("=" * 60)

    # Load coding variants
    variant_file = OUTPUT_DIR / "coding_variants.json"
    if not variant_file.exists():
        print("  Run 01_parse_vcf.py first")
        sys.exit(1)

    with open(variant_file) as f:
        variants = json.load(f)
    print(f"  Loaded {len(variants)} coding variants")

    # Annotate each variant (limit to save API calls)
    MAX_ANNOTATE = 500
    annotated = 0
    errors = 0

    for i, v in enumerate(variants[:MAX_ANNOTATE]):
        chrom = v["chrom"]
        if chrom.startswith("chr"):
            chrom = chrom[3:]
        pos = v["pos"]
        ref = v["ref"]
        alt = v["alt"]

        # Query CADD
        cadd = query_cadd(chrom, pos, ref, alt)
        v["cadd_score"] = cadd
        time.sleep(0.2)

        # Query gnomAD
        gnomad_af = query_gnomad_af(chrom, pos, ref, alt)
        v["gnomad_af"] = gnomad_af
        time.sleep(0.2)

        # Query ClinVar (slower, do fewer)
        if i < 100:
            clinvar = query_clinvar(chrom, pos, ref, alt)
            v["clinvar"] = clinvar
            time.sleep(0.5)

        annotated += 1
        if (i + 1) % 50 == 0:
            print(f"  Annotated {annotated}/{min(len(variants), MAX_ANNOTATE)} variants...")
            # Save checkpoint
            with open(OUTPUT_DIR / "annotated_variants.json", "w") as f:
                json.dump(variants[:MAX_ANNOTATE], f, indent=1)

    # Final save
    with open(OUTPUT_DIR / "annotated_variants.json", "w") as f:
        json.dump(variants[:MAX_ANNOTATE], f, indent=1)

    print(f"\n  Annotated {annotated} variants")
    print(f"  Saved to {OUTPUT_DIR / 'annotated_variants.json'}")

    # Summary
    cadd_available = sum(1 for v in variants[:MAX_ANNOTATE] if v.get("cadd_score") is not None)
    gnomad_available = sum(1 for v in variants[:MAX_ANNOTATE] if v.get("gnomad_af") is not None)
    clinvar_available = sum(1 for v in variants[:MAX_ANNOTATE] if v.get("clinvar") is not None)
    print(f"  CADD scores: {cadd_available}/{annotated}")
    print(f"  gnomAD AF: {gnomad_available}/{annotated}")
    print(f"  ClinVar: {clinvar_available}/{min(100, annotated)}")


if __name__ == "__main__":
    main()
