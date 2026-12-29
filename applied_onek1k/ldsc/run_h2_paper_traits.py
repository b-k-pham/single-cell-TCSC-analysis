"""Run LDSC heritability for the 14 traits in the paper (Table S8).

Run from inside ldsc/ (see README.md). Writes one log per trait to h2_results/
and all estimates to ldsc_h2_results.csv, which ../output_tables.R reads.
"""
import csv
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LDSC_SCRIPT = "ldsc/ldsc.py"  # clone of https://github.com/CBIIT/ldsc
LD_SCORES = "eur_w_ld_chr/"
OUT_DIR = Path("h2_results")
RESULTS_CSV = "ldsc_h2_results.csv"
N_JOBS = 4  # traits to run at the same time

TRAITS = [
    # immune diseases
    "PASS_CD_deLange2017",
    "PASS_Celiac",
    "PASS_IBD_deLange2017",
    "PASS_Lupus",
    "PASS_OA_Tachmazidou2019",
    "PASS_Rheumatoid_Arthritis",
    "PASS_UC_deLange2017",
    # blood traits
    "UKB_460K.blood_MEAN_CORPUSCULAR_HEMOGLOBIN",
    "UKB_460K.blood_MEAN_SPHERED_CELL_VOL",
    "UKB_460K.blood_MONOCYTE_COUNT",
    "UKB_460K.blood_PLATELET_COUNT",
    "UKB_460K.blood_PLATELET_DISTRIB_WIDTH",
    "UKB_460K.blood_RED_COUNT",
    "UKB_460K.blood_WHITE_COUNT",
]


def find_sumstats(trait):
    for path in (Path(f"../sumstats/{trait}.sumstats.gz"), Path(f"../sumstats/{trait}.sumstats")):
        if path.exists():
            return path
    return None


def estimate(log_text, label):
    match = re.search(label + r":\s*(-?[\d.]+)\s*\(([\d.]+)\)", log_text)
    if match is None:
        raise RuntimeError(f"'{label}' not found in the LDSC log")
    return match.group(1), match.group(2)


def run_trait(trait):
    out = OUT_DIR / trait
    cmd = [sys.executable, LDSC_SCRIPT, "--h2", str(find_sumstats(trait)),
           "--ref-ld-chr", LD_SCORES, "--w-ld-chr", LD_SCORES, "--out", str(out)]
    run = subprocess.run(cmd, capture_output=True, text=True)
    if run.returncode != 0:
        raise RuntimeError(f"LDSC failed for {trait}:\n{run.stderr[-1000:]}")
    log_text = Path(f"{out}.log").read_text()
    h2, h2_se = estimate(log_text, "Total Observed scale h2")
    intercept, intercept_se = estimate(log_text, "Intercept")
    print(f"{trait}: h2 = {h2} ({h2_se})", flush=True)
    return {"file": trait, "h2": h2, "h2_se": h2_se, "intercept": intercept,
            "intercept_se": intercept_se, "Z": round(float(h2) / float(h2_se), 4)}


if __name__ == "__main__":
    missing = [t for t in TRAITS if find_sumstats(t) is None]
    if missing:
        sys.exit("No summary statistics found for: " + ", ".join(missing))
    OUT_DIR.mkdir(exist_ok=True)
    with ThreadPoolExecutor(N_JOBS) as pool:
        results = list(pool.map(run_trait, TRAITS))
    with open(RESULTS_CSV, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(results[0]))
        writer.writeheader()
        writer.writerows(results)
    print(f"Saved {len(results)} traits to {RESULTS_CSV}")
