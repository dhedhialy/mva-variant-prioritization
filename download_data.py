#!/usr/bin/env python3
"""
Download MVA hackathon data from HuggingFace.
Requires: huggingface-cli login
"""
import subprocess, sys, os
from pathlib import Path

DATA_DIR = Path("data")
DATA_DIR.mkdir(exist_ok=True)

FILES = [
    "WGS_EX2312012_HGWCNDSX7.vcf.gz",
    "WGS_EX2312012_HGWCNDSX7.vcf.gz.tbi",
    "Challenge_Clinical_Phenotype_1.docx",
]

REPO = "SageBio/mva-hackathon-2026-data"

def main():
    try:
        from huggingface_hub import hf_hub_download
    except ImportError:
        subprocess.check_call([sys.executable, "-m", "pip", "install", "huggingface_hub", "-q"])
        from huggingface_hub import hf_hub_download

    for f in FILES:
        out = DATA_DIR / f
        if out.exists():
            print(f"  [skip] {f} already exists")
            continue
        print(f"  Downloading {f}...")
        hf_hub_download(repo_id=REPO, filename=f, local_dir=str(DATA_DIR))
        print(f"  [done] {f}")

    print("\nAll files downloaded to data/")


if __name__ == "__main__":
    main()
