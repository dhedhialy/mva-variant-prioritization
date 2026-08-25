#!/usr/bin/env python3
"""
MVA Hackathon 2026 - Track 1 Pipeline Runner
Runs all steps in sequence: download → parse → annotate → score → submit
"""
import subprocess, sys
from pathlib import Path

STEPS = [
    ("01_parse_vcf.py", "Parse VCF & extract coding variants"),
    ("02_annotate_variants.py", "Annotate via CADD/gnomAD/ClinVar APIs"),
    ("03_score_variants.py", "Score & rank variants"),
    ("04_generate_submission.py", "Generate submission CSV"),
]


def run_step(script, description):
    print(f"\n{'='*60}")
    print(f"Running: {description}")
    print(f"  Script: {script}")
    print(f"{'='*60}\n")
    result = subprocess.run([sys.executable, script], capture_output=False)
    if result.returncode != 0:
        print(f"\n  [ERROR] {script} failed with return code {result.returncode}")
        return False
    return True


def main():
    print("MVA HACKATHON 2026 - TRACK 1 PIPELINE")
    print("=" * 60)

    # Check if data exists
    vcf = Path("data/WGS_EX2312012_HGWCNDSX7.vcf.gz")
    if not vcf.exists():
        print("\nData not found. Attempting download...")
        r = subprocess.run([sys.executable, "download_data.py"])
        if r.returncode != 0:
            print("\nDownload failed. Please run:")
            print("  huggingface-cli login")
            print("  python3 download_data.py")
            sys.exit(1)

    # Run each step
    for script, desc in STEPS:
        if not run_step(script, desc):
            print(f"\nPipeline stopped at {script}")
            sys.exit(1)

    print(f"\n{'='*60}")
    print("PIPELINE COMPLETE")
    print(f"{'='*60}")
    print(f"\nSubmission file: output/submission.csv")
    print(f"\nTo submit:")
    print(f"  1. Go to https://huggingface.co/spaces/SageBio/rare-disease-real-kid-mva-hackathon-2026")
    print(f"  2. Navigate to 'Submit - Track 1'")
    print(f"  3. Upload output/submission.csv")
    print(f"  4. Enter GitHub URL: https://github.com/dhedhialy/mva-variant-prioritization")
    print(f"  5. Upload this README or a methods report")


if __name__ == "__main__":
    main()
