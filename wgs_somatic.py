#Import libraries and configure parameters
import subprocess
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import pysam

# Configuration
THREADS = 16
REFERENCE = "reference/GRCh38.fa"
DBSNP = "reference/dbsnp.vcf.gz"
KNOWN_INDELS = "reference/known_indels.vcf.gz"
GERMLINE = "reference/germline_resource.vcf.gz"
PON = "reference/panel_of_normals.vcf.gz"

SAMPLES = {
    "Tumor": (
        "data/tumor_R1.fastq.gz",
        "data/tumor_R2.fastq.gz"
    ),
    "Normal": (
        "data/normal_R1.fastq.gz",
        "data/normal_R2.fastq.gz"
    )
}

OUT = Path("results")

for folder in ["qc", "bam", "variants", "annotation", "plots"]:
    (OUT / folder).mkdir(parents=True, exist_ok=True)


def run(command, stdout=None):
    """Execute bioinformatics commands."""
    command = [str(x) for x in command]
    print("\nRunning:", " ".join(command))
    subprocess.run(command, check=True, stdout=stdout)
