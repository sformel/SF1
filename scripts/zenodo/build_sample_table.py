#!/usr/bin/env python3
"""One row per sequenced library: sample, treatment, BioSample, SRA run.
Run from the project root: python3 scripts/zenodo/build_sample_table.py"""
import csv
from pathlib import Path

root = Path(__file__).resolve().parents[2]
ncbi = root / "ncbi_submission"
xw = list(csv.DictReader(open(ncbi / "SF1_sample_crosswalk.tsv"), delimiter="\t"))
acc = {r["sample_name"]: r["accession"]
       for r in csv.DictReader(open(ncbi / "biosample_accessions.tsv"), delimiter="\t")}
runs = {r["LibraryName"]: r for r in csv.DictReader(open(ncbi / "SRA_runinfo_PRJNA745438.csv"))}

cols = ["library_ID", "assay", "biosample_sample_name", "biosample_accession",
        "sra_run", "sra_experiment", "mesocosm_id", "experimental_block",
        "soil_treatment", "oil_treatment", "experiment_phase", "collection_date",
        "material", "read1_filename", "read2_filename"]
out = []
for r in xw:
    run = runs[r["library_ID"]]
    assert run["BioSample"] == acc[r["biosample_sample_name"]], r["library_ID"]
    out.append({
        "library_ID": r["library_ID"], "assay": r["assay"],
        "biosample_sample_name": r["biosample_sample_name"],
        "biosample_accession": acc[r["biosample_sample_name"]],
        "sra_run": run["Run"], "sra_experiment": run["Experiment"],
        "mesocosm_id": r["mesocosm_id"], "experimental_block": r["experimental_block"],
        "soil_treatment": r["soil_treatment"], "oil_treatment": r["oil_treatment"],
        "experiment_phase": r["experiment_phase"], "collection_date": r["collection_date"],
        "material": "root tissue" if r["assay"] == "RNA" else "soil",
        "read1_filename": r["read1"], "read2_filename": r["read2"]})
assert len(out) == 52 and len({o["sra_run"] for o in out}) == 52
dest = root / "zenodo_archive" / "SF1_samples.tsv"
with open(dest, "w", newline="") as f:
    w = csv.DictWriter(f, cols, delimiter="\t"); w.writeheader(); w.writerows(out)
print(f"wrote {len(out)} libraries to {dest.relative_to(root)}")
