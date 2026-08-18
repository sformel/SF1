#!/usr/bin/env python3
"""
Build NCBI BioSample + SRA metadata sheets for BioProject PRJNA745438.

  "Measuring the effects of oil on the Spartina alterniflora root transcriptome
   and soil microbiome"  (Formel & Van Bael, Tulane University)

Sources of truth (all read, none assumed):
  methods/SF1_detailed_methods.docx        - design, dates, library prep, sample lists
  methods/chap3_randomized_blocks.csv      - bucket -> block assignment
  non-data_photos/harvest_photos/*.JPG     - EXIF harvest dates
  SF1_16S/, SF1_ITS/, SF1_RNAseq/          - fastq inventory + vendor md5 files

Run:  python3 build_ncbi_metadata.py
"""
import csv, os, re, sys, hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT  = Path(__file__).resolve().parent

BIOPROJECT = "PRJNA745438"

# ----------------------------------------------------------------------------
# Provenance constants (every value traceable to the detailed methods document)
# ----------------------------------------------------------------------------
SOIL_SITE       = "Bay Jimmy, Louisiana, USA"
SOIL_LATLON     = "29.440446 N 89.885863 W"
SOIL_COLLECTED  = "2018-05-02"
SEED_SITE       = "Grand Isle State Park, Louisiana, USA"
SEED_COLLECTED  = "2017-11"
GROWN_AT        = "Tulane University, New Orleans, Louisiana, USA"

# Mesocosm assembly / planting dates (live and autoclaved built one day apart
# so that both treatments accumulated identical growing days).
ASSEMBLY = {"live": "2018-05-04", "autoclaved": "2018-05-05"}
# Harvest dates, confirmed independently by EXIF DateTimeOriginal on the
# per-plant harvest photographs (buckets 1-24 = 09-07, buckets 25-48 = 09-08).
HARVEST  = {"live": "2018-09-07", "autoclaved": "2018-09-08"}
AGE_DAYS = 126   # assembly -> harvest, identical for both soil treatments

# Soil column geometry: ~1800 mL in a 14.1 cm ID jar -> ~11.5 cm deep
# Where sampling actually happened - the growth chamber at Tulane, not the marsh.
# Campus-level coordinates; adequate for BioSample and honest about precision.
EXPT_LATLON  = "29.9404 N 90.1215 W"
EXPT_GEOLOC  = "USA: Louisiana, New Orleans"

# Source-soil collection horizon at Bay Jimmy. All soil was sieved to 6.35 mm and
# homogenized before use, so no sample has internal depth stratification; this
# value describes the horizon the bulk source material came from.
SOIL_DEPTH = "0-0.1 m"

# These samples are NOT field samples. Every soil sample was destructively
# sampled from a jar sitting inside a walk-in growth chamber, so the environment
# terms describe the experimental setting, not the marsh the soil came from.
#   ENVO:01001405 "laboratory environment" - an anthropogenic environment ...
#       in which a system of manufactured products exert control on one or more
#       of its environmental conditions.
#   ENVO:01000621 "microcosm" - a vivarium within which a simple ecosystem is
#       artificially established and used to simulate and predict the behaviour
#       of natural ecosystems under controlled conditions.
# (ENVO:01000620 "mesocosm" is deliberately NOT used: its definition requires the
#  enclosure to be embedded within a natural environment, which these were not.
#  The manuscript's word "mesocosm" is kept in all free-text fields.)
ENV_BROAD = "laboratory environment [ENVO:01001405]"
ENV_LOCAL = "microcosm [ENVO:01000621]"
ENV_MEDIUM = "soil [ENVO:00001998]"

ORG_SOIL  = "soil metagenome"          # txid 410658
ORG_PLANT = "Sporobolus alterniflorus" # txid 29706 (syn. Spartina alterniflora)

# ----------------------------------------------------------------------------
# Experimental design
# ----------------------------------------------------------------------------
# Bucket numbering from the detailed methods:
#   1-12 live/no oil | 13-24 live/+oil | 25-36 autoclaved/no oil | 37-48 autoclaved/+oil
def treatment_of(bucket):
    if   1  <= bucket <= 12: return ("live",       "no")
    elif 13 <= bucket <= 24: return ("live",       "yes")
    elif 25 <= bucket <= 36: return ("autoclaved", "no")
    elif 37 <= bucket <= 48: return ("autoclaved", "yes")
    raise ValueError(f"bucket {bucket} out of range")

SEQUENCED_BUCKETS = [1, 4, 10, 13, 17, 19, 26, 30, 34, 37, 40, 44]

# t=0 baseline soils frozen at mesocosm assembly, 2 reps per treatment cell.
# 16S file code -> (soil, oil, rep);  ITS uses the same code prefixed with "S".
BASELINES = [("LN1", "live", "no", 1), ("LN2", "live", "no", 2),
             ("LY1", "live", "yes", 1), ("LY2", "live", "yes", 2),
             ("SN1", "autoclaved", "no", 1), ("SN2", "autoclaved", "no", 2),
             ("SY1", "autoclaved", "yes", 1), ("SY2", "autoclaved", "yes", 2)]

def load_blocks():
    """methods/chap3_randomized_blocks.csv is wide: one column per block."""
    path = ROOT / "methods" / "chap3_randomized_blocks.csv"
    blocks = {}
    with open(path, encoding="utf-8-sig") as fh:
        rdr = csv.DictReader(fh)
        cols = rdr.fieldnames
        for row in rdr:
            for col in cols:
                v = (row.get(col) or "").strip()
                if v:
                    blocks[int(v)] = int(re.search(r"(\d+)", col).group(1))
    missing = sorted(set(range(1, 49)) - set(blocks))
    dupes   = [b for b in blocks if list(blocks).count(b) > 1]
    assert not missing, f"buckets missing a block: {missing}"
    assert len(blocks) == 48, f"expected 48 buckets, got {len(blocks)}"
    return blocks

BLOCKS = load_blocks()

# ----------------------------------------------------------------------------
# Soil chemistry (LSU AgCenter)
# ----------------------------------------------------------------------------
# Exported from data/soil_chem/SF1_soil_chem_all_data.xls, sheet "data_cleaned":
#   Rscript -e 'write.csv(readxl::read_excel(
#     "../data/soil_chem/SF1_soil_chem_all_data.xls", sheet="data_cleaned"),
#     "soil_chem_data_cleaned.csv", row.names=FALSE)'
# Keyed by the ITS-style sample code, which is what the chemistry sheet uses.
CHEM_ANALYTES = {          # csv column          -> (custom BioSample column, unit)
    "Calcium, ppm":    ("mehlich3_calcium_ppm",    "ppm"),
    "Copper, ppm":     ("mehlich3_copper_ppm",     "ppm"),
    "Magnesium, ppm":  ("mehlich3_magnesium_ppm",  "ppm"),
    "Phosphorus, ppm": ("mehlich3_phosphorus_ppm", "ppm"),
    "Potassium, ppm":  ("mehlich3_potassium_ppm",  "ppm"),
    "Sodium, ppm":     ("mehlich3_sodium_ppm",     "ppm"),
    "Sulfur, ppm":     ("mehlich3_sulfur_ppm",     "ppm"),
    "Zinc, ppm":       ("mehlich3_zinc_ppm",       "ppm"),
}
MEHLICH_METH = ("Mehlich 3 extraction (Mehlich 1984), Louisiana State University "
                "AgCenter Soil Testing and Plant Analysis Lab, Baton Rouge, LA, USA")
PH_METH      = ("1:1 soil:water suspension (McLean 1983), Louisiana State University "
                "AgCenter Soil Testing and Plant Analysis Lab, Baton Rouge, LA, USA")
CN_METH      = ("Dry combustion elemental analysis (McLean 1983), Louisiana State University "
                "AgCenter Soil Testing and Plant Analysis Lab, Baton Rouge, LA, USA")

def load_chem():
    path = OUT / "soil_chem_data_cleaned.csv"
    if not path.exists():
        print(f"  WARNING: {path.name} absent - soil chemistry columns will be blank")
        return {}
    out = {}
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh):
            out[row["sampleID"].strip()] = row
    return out

CHEM = load_chem()

def chem_fields(s):
    """Return the chemistry columns for one soil sample, validating the join."""
    blank = {c: "" for c, _ in CHEM_ANALYTES.values()}
    blank.update({"ph": "", "ph_meth": "", "tot_nitro": "", "tot_nitro_cont_meth": "",
                  "tot_n_meth": "", "tot_org_carb": "", "tot_org_c_meth": "",
                  "heavy_metals": "", "heavy_metals_meth": ""})
    row = CHEM.get(s["code_its"])
    if row is None:
        return blank
    # The chemistry sheet independently records soil/oil/time; verify they agree
    # with the design table before trusting the join.
    exp_soil = "L" if s["soil"] == "live" else "S"
    exp_oil  = "Y" if s["oil"] == "yes" else "N"
    exp_time = "post-exp" if s["phase"] == "harvest" else "pre-exp"
    for label, got, want in (("soil", row["soil"], exp_soil),
                             ("oil", row["oil"], exp_oil),
                             ("time", row["time"], exp_time)):
        if got.strip() != want:
            raise AssertionError(f"chemistry join mismatch for {s['code_its']}: "
                                 f"{label} sheet={got!r} design={want!r}")
    def num(col):
        v = (row.get(col) or "").strip()
        return f"{float(v):g}" if v else ""
    out = {col: (f"{num(csvcol)} {unit}" if num(csvcol) else "")
           for csvcol, (col, unit) in CHEM_ANALYTES.items()}
    out["ph"] = num("pH (1:1 Water)")
    out["ph_meth"] = PH_METH
    out["tot_nitro"] = f"{num('pct_N')} percent"
    out["tot_nitro_cont_meth"] = CN_METH
    out["tot_n_meth"] = CN_METH
    out["tot_org_carb"] = f"{num('pct_C')} percent"
    out["tot_org_c_meth"] = CN_METH
    out["heavy_metals"] = (f"copper:{num('Copper, ppm')} ppm;"
                           f"zinc:{num('Zinc, ppm')} ppm")
    out["heavy_metals_meth"] = MEHLICH_METH
    return out

# ----------------------------------------------------------------------------
# Canonical sample table
# ----------------------------------------------------------------------------
OIL_TEXT = {"yes": "10% (v/v) weathered Deepwater Horizon crude oil",
            "no":  "no oil added"}
SOIL_TEXT = {"live": "field-moist (live) salt marsh soil",
             "autoclaved": "twice-autoclaved (121 C, 60 min x2) salt marsh soil"}

def soil_isolation_source(soil, oil, phase):
    base = (f"Source material: salt marsh soil collected {SOIL_COLLECTED} from the 0-0.1 m "
            f"horizon at {SOIL_SITE} ({SOIL_LATLON}), sieved through 6.35 mm (1/4 inch) "
            f"hardware cloth and homogenized, so "
            f"no sample retains depth stratification; {SOIL_TEXT[soil]}; {OIL_TEXT[oil]}.")
    if phase == "baseline":
        return base + (f" EXPERIMENTAL SAMPLE, NOT A FIELD SAMPLE: subsampled from the "
                       f"homogenized bulk soil at mesocosm assembly (t=0) at {GROWN_AT}, "
                       f"before planting and before any growth-chamber incubation. "
                       f"Frozen at -20 C.")
    return base + (f" EXPERIMENTAL SAMPLE, NOT A FIELD SAMPLE: soil was incubated "
                   f"{AGE_DAYS} days in a planted 1.9 L glass mesocosm inside a Conviron GR48 "
                   f"walk-in growth chamber at {GROWN_AT}; root-zone soil was destructively "
                   f"sampled from the centre of the mesocosm at harvest.")

def growth_protocol():
    return ("Mesocosm: 1.9 L glass jar (14.1 cm ID) with drain holes, inside a 3.8 L HDPE "
            "bucket, holding ~1800 mL soil. 12 surface-sterilized seeds planted per mesocosm, "
            "thinned to the single largest plant after one month. Conviron GR48 walk-in growth "
            "chamber, 4 randomized blocks rotated weekly: 29 C / full light (~175 umol m-2 s-1 "
            "at soil surface) 06:00-20:00 and 27 C / dark 20:00-06:00, ~70% RH. Mesocosms kept "
            "flooded to the soil surface with tap water, fully drained and refilled weekly. "
            "After thinning, 1 g Osmocote Plus 15-9-12 NPK added and the soil surface covered "
            "with 75 mL autoclaved sand to limit sporefall.")

samples = []   # canonical records

for b in SEQUENCED_BUCKETS:
    soil, oil = treatment_of(b)
    rec = dict(bucket=b, block=BLOCKS[b], soil=soil, oil=oil, phase="harvest",
               collection_date=HARVEST[soil], assembly_date=ASSEMBLY[soil],
               code_16s=f"SF1_S{b:02d}", code_its=f"SF1_S{b:02d}", code_rna=f"SF1_{b:02d}")
    rec["soil_sample_name"] = f"SF1_soil_{b:02d}"
    rec["root_sample_name"] = f"SF1_root_{b:02d}"
    samples.append(rec)

for code, soil, oil, rep in BASELINES:
    rec = dict(bucket=None, block="not applicable", soil=soil, oil=oil, phase="baseline",
               collection_date=ASSEMBLY[soil], assembly_date=ASSEMBLY[soil], rep=rep,
               code_16s=f"SF1_{code}", code_its=f"SF1_S{code}", code_rna=None)
    rec["soil_sample_name"] = f"SF1_soil_t0_{code}"
    rec["root_sample_name"] = None
    samples.append(rec)

SOIL_SAMPLES = samples                                     # all 20 have soil
ROOT_SAMPLES = [s for s in samples if s["root_sample_name"]]   # 12 have roots

# ----------------------------------------------------------------------------
# Sheet 1 - BioSample, MIMARKS.survey.soil.6.0 (20 soil samples)
# ----------------------------------------------------------------------------
SOIL_COLS = ["sample_name", "sample_title", "bioproject_accession", "organism",
             "collection_date", "depth", "elev", "env_broad_scale", "env_local_scale",
             "env_medium", "geo_loc_name", "lat_lon",
             "collection_method", "isolation_source", "misc_param", "pool_dna_extracts",
             "samp_collect_device", "samp_mat_process", "samp_size", "samp_vol_we_dna_ext",
             "soil_type", "source_material_id", "store_cond",
             # soil chemistry, LSU AgCenter
             "ph", "ph_meth", "tot_nitro", "tot_nitro_cont_meth", "tot_n_meth",
             "tot_org_carb", "tot_org_c_meth", "heavy_metals", "heavy_metals_meth",
             "mehlich3_calcium_ppm", "mehlich3_copper_ppm", "mehlich3_magnesium_ppm",
             "mehlich3_phosphorus_ppm", "mehlich3_potassium_ppm", "mehlich3_sodium_ppm",
             "mehlich3_sulfur_ppm", "mehlich3_zinc_ppm",
             # custom attributes (NCBI accepts extra columns as free-text attributes)
             "soil_treatment", "oil_treatment", "experiment_phase", "mesocosm_id",
             "experimental_block", "days_incubated",
             "description"]

def soil_row(s):
    phase_label = "t=0 baseline soil" if s["phase"] == "baseline" else "harvest root-zone soil"
    # sample_title need not be unique (only sample_name is enforced), but it is what
    # displays in the BioSample record header and in search results, so make each one
    # identify its specific replicate.
    which = (f"mesocosm {s['bucket']:02d}" if s["phase"] == "harvest"
             else f"replicate {s['rep']}")
    title = (f"Growth-chamber mesocosm soil, {s['soil']} soil, "
             f"{'oiled' if s['oil']=='yes' else 'unoiled'}, {phase_label}, {which}")
    row = {
        "sample_name": s["soil_sample_name"],
        "sample_title": title,
        "bioproject_accession": BIOPROJECT,
        "organism": ORG_SOIL,
        "collection_date": s["collection_date"],
        "depth": SOIL_DEPTH,
        "elev": "3 m",
        "env_broad_scale": ENV_BROAD,
        "env_local_scale": ENV_LOCAL,
        "env_medium": ENV_MEDIUM,
        "geo_loc_name": EXPT_GEOLOC,
        "lat_lon": EXPT_LATLON,
        "collection_method": ("sterile spatula into 50 mL conical tube"
                              if s["phase"] == "harvest" else
                              "subsampled from homogenized bulk soil into 50 mL conical tube"),
        "isolation_source": soil_isolation_source(s["soil"], s["oil"], s["phase"]),
        "misc_param": (f"soil treatment:{s['soil']};oil treatment:{s['oil']};"
                       f"experiment phase:{s['phase']}"),
        "pool_dna_extracts": "No",
        "samp_collect_device": "50 mL conical tube",
        "samp_mat_process": ("Bulk source soil sieved through 6.35 mm (1/4 inch) hardware cloth on a "
                             "wooden frame, and homogenized, before use; "
                             "autoclaved fraction processed at 121 C for 60 min, rested 6 h, mixed "
                             "and autoclaved again. Sampled soil placed on dry ice within 5 min of "
                             "collection and stored at -20 C until extraction. DNA extracted from "
                             "0.25 g soil with the Qiagen DNeasy PowerSoil kit (cat# 12888) per "
                             "manufacturer protocol."),
        "samp_size": "50 mL",
        "samp_vol_we_dna_ext": "0.25 g",
        "soil_type": "salt marsh soil",
        "source_material_id": s["code_16s"],
        "store_cond": "-20 C",
        "soil_treatment": s["soil"],
        "oil_treatment": s["oil"],
        "experiment_phase": s["phase"],
        "mesocosm_id": s["bucket"] if s["bucket"] else "not applicable",
        "experimental_block": s["block"],
        "days_incubated": AGE_DAYS if s["phase"] == "harvest" else 0,
        "description": ("Growth-chamber mesocosm experiment testing the effect of weathered "
                        "Deepwater Horizon oil and soil autoclaving on the salt marsh soil "
                        "microbiome. Full-factorial design, 3 sequenced replicates per cell. "
                        "16S rRNA V4 and fungal ITS1 amplicons were generated from this same "
                        "DNA extract. This is an experimental sample, not a field sample."),
    }
    row.update(chem_fields(s))
    return row

# ----------------------------------------------------------------------------
# Sheet 2 - BioSample, Plant.1.0 (12 root samples)
# ----------------------------------------------------------------------------
PLANT_COLS = ["sample_name", "sample_title", "bioproject_accession", "organism",
              "isolate", "cultivar", "ecotype", "age", "dev_stage",
              "collection_date", "geo_loc_name", "lat_lon", "tissue",
              "biomaterial_provider", "collected_by", "growth_protocol",
              "isolation_source", "population", "sample_type", "temp", "treatment",
              "soil_treatment", "oil_treatment", "mesocosm_id", "experimental_block",
              "description"]

def plant_row(s):
    return {
        "sample_name": s["root_sample_name"],
        "sample_title": (f"Growth-chamber Spartina alterniflora root, {s['soil']} soil, "
                         f"{'oiled' if s['oil']=='yes' else 'unoiled'}, mesocosm {s['bucket']:02d}"),
        "bioproject_accession": BIOPROJECT,
        "organism": ORG_PLANT,
        "isolate": f"SF1_mesocosm_{s['bucket']:02d}",
        "cultivar": "not applicable",
        "ecotype": "not applicable",
        "age": f"{AGE_DAYS} days",
        "dev_stage": "vegetative",
        "collection_date": s["collection_date"],
        "geo_loc_name": EXPT_GEOLOC,
        "lat_lon": EXPT_LATLON,
        "tissue": "root",
        "biomaterial_provider": ("Van Bael Lab, Department of Ecology and Evolutionary Biology, "
                                 "Tulane University, 6823 St. Charles Ave, New Orleans, LA 70118, USA"),
        "collected_by": "Stephen Formel",
        "growth_protocol": growth_protocol(),
        "isolation_source": (f"EXPERIMENTAL SAMPLE, NOT A FIELD SAMPLE. "
                             f"Fine roots (~1 mm diameter, white/turgid) sampled haphazardly from the "
                             f"interior of the root ball of a single plant grown {AGE_DAYS} days in a "
                             f"1.9 L glass mesocosm inside a Conviron GR48 walk-in growth chamber at "
                             f"{GROWN_AT}, containing {SOIL_TEXT[s['soil']]} sourced from {SOIL_SITE}; "
                             f"{OIL_TEXT[s['oil']]}. Rinsed in water and frozen in liquid nitrogen within "
                             f"~6 min of collection, stored at -80 C."),
        "population": (f"Half-sibling family; all seed collected {SEED_COLLECTED} from a single "
                       f"visibly distinct clump of stems at {SEED_SITE}"),
        "sample_type": "plant tissue",
        "temp": "29 C day / 27 C night",
        "treatment": (f"{s['soil']} soil, {'with' if s['oil']=='yes' else 'without'} "
                      f"10% (v/v) weathered Deepwater Horizon crude oil"),
        "soil_treatment": s["soil"],
        "oil_treatment": s["oil"],
        "mesocosm_id": s["bucket"],
        "experimental_block": s["block"],
        "description": ("Root tissue for stranded RNA-seq from a growth-chamber mesocosm experiment "
                        "testing the effect of weathered Deepwater Horizon oil and soil autoclaving "
                        "on the Spartina alterniflora root transcriptome. This is an experimental "
                        "sample, not a field sample. Organism submitted under the "
                        "current NCBI Taxonomy name Sporobolus alterniflorus (txid 29706), synonym "
                        "Spartina alterniflora."),
    }

# ----------------------------------------------------------------------------
# Sheet 3-5 - SRA metadata
# ----------------------------------------------------------------------------
SRA_COLS = ["biosample_accession", "sample_name", "library_ID", "title",
            "library_strategy", "library_source", "library_selection", "library_layout",
            "platform", "instrument_model", "design_description",
            "filetype", "filename", "filename2", "filename3", "filename4",
            "assembly", "fasta_file"]

DESIGN_16S = ("Soil DNA (Qiagen DNeasy PowerSoil) submitted to Novogene Corp (Sacramento, CA, USA). "
              "Libraries prepared with the NEBNext Ultra II FS DNA Library Prep Kit for Illumina "
              "(cat# E7805L) per manufacturer protocol, amplifying the 16S rRNA V4 region with "
              "primers 515F (GTGCCAGCMGCCGCGGTAA) and 806R (GGACTACHVGGGTWTCTAAT). Sequenced on an "
              "Illumina NovaSeq 6000 (NovaSeq 6000 SP 300-cycle reagent kit, #20027465), paired-end 250 bp.")

DESIGN_ITS = ("Soil DNA (Qiagen DNeasy PowerSoil) standardized to 10 ng/uL. Two-step library prep "
              "following Lumibao et al. (2018). PCR 1 amplified the fungal ITS1 region in triplicate at "
              "three annealing temperatures (52/54/56 C) with Phusion Flash HF Master Mix and adapter-tailed "
              "primers ITS1F (CTTGGTCATTTAGAGGAAGTAA) and ITS2 (GCTGCGTTCTTCATCGATGC); triplicates pooled. "
              "PCR 2 added dual indices designed after Kozich et al. (2013). Libraries purified (QIAquick), "
              "quantified on a Qubit 3.0, and pooled at 25 ng each. Sequenced at the Duke Genome Sequencing "
              "and Analysis Core Facility (Durham, NC, USA) on an Illumina MiSeq, v3 kit, paired-end 300 bp.")

DESIGN_RNA = ("Total RNA extracted from 0.2 g frozen root tissue with the Qiagen RNeasy Plant Mini Kit "
              "(cat# 74904); all libraries from RNA with concentration >10 ng/uL and RIN >7 (mean RIN 8.1). "
              "1 ug RNA used for stranded cDNA library construction at Novogene Corp (Tianjin, China) with "
              "the NEB Directional RNA Library Prep Kit (cat# E7420L) per manufacturer protocol: poly(A) "
              "selection with oligo(dT) beads, random fragmentation, first- and second-strand synthesis, "
              "end repair, A-tailing, adapter ligation, size selection and PCR enrichment. Sequenced on an "
              "Illumina HiSeq 4000, paired-end 150 bp.")

ASSAYS = {
    "16S": dict(dirpath=ROOT / "SF1_16S/H202SC19080294/raw_data",
                pattern="{code}_{r}.fq.gz", codekey="code_16s",
                strategy="AMPLICON", source="METAGENOMIC", selection="PCR",
                instrument="Illumina NovaSeq 6000", design=DESIGN_16S,
                namekey="soil_sample_name", suffix="16S",
                title="16S rRNA V4 amplicon sequencing of {sn}",
                md5file="SF1_soil_16S_md5.chk"),
    "ITS": dict(dirpath=ROOT / "SF1_ITS", pattern=None, codekey="code_its",
                strategy="AMPLICON", source="METAGENOMIC", selection="PCR",
                instrument="Illumina MiSeq", design=DESIGN_ITS,
                namekey="soil_sample_name", suffix="ITS",
                title="Fungal ITS1 amplicon sequencing of {sn}",
                md5file="S5_SF1_MD5_Cypress.checksum"),
    "RNA": dict(dirpath=ROOT / "SF1_RNAseq/raw_data",
                pattern="{code}_{r}.fq.gz", codekey="code_rna",
                strategy="RNA-Seq", source="TRANSCRIPTOMIC", selection="cDNA",
                instrument="Illumina HiSeq 4000", design=DESIGN_RNA,
                namekey="root_sample_name", suffix="RNAseq",
                title="Stranded RNA-seq of {sn}",
                md5file="MD5.txt"),
}

def its_files(code):
    """ITS filenames carry an opaque Illumina sample index, so glob for them."""
    hits = sorted(Path(ASSAYS["ITS"]["dirpath"]).glob(f"{code}_S*_L001_R*_001.fastq.gz"))
    r1 = [h for h in hits if "_R1_" in h.name]
    r2 = [h for h in hits if "_R2_" in h.name]
    assert len(r1) == 1 and len(r2) == 1, f"ITS glob for {code}: {[h.name for h in hits]}"
    return r1[0].name, r2[0].name

def sra_rows(assay):
    cfg = ASSAYS[assay]
    pool = ROOT_SAMPLES if assay == "RNA" else SOIL_SAMPLES
    rows = []
    for s in pool:
        code = s[cfg["codekey"]]
        sn   = s[cfg["namekey"]]
        if assay == "ITS":
            f1, f2 = its_files(code)
        else:
            f1 = cfg["pattern"].format(code=code, r=1)
            f2 = cfg["pattern"].format(code=code, r=2)
        rows.append({
            "biosample_accession": "",          # filled by NCBI after BioSample creation
            "sample_name": sn,
            "library_ID": f"{sn}_{cfg['suffix']}",
            "title": cfg["title"].format(sn=sn),
            "library_strategy": cfg["strategy"],
            "library_source": cfg["source"],
            "library_selection": cfg["selection"],
            "library_layout": "paired",
            "platform": "ILLUMINA",
            "instrument_model": cfg["instrument"],
            "design_description": cfg["design"],
            "filetype": "fastq",
            "filename": f1, "filename2": f2, "filename3": "", "filename4": "",
            "assembly": "unspecified", "fasta_file": "",
        })
    return rows

# ----------------------------------------------------------------------------
# Emit + verify
# ----------------------------------------------------------------------------
def write_tsv(path, cols, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="raise")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in cols})
    print(f"  wrote {path.name:52s} {len(rows):3d} rows x {len(cols)} cols")

def load_vendor_md5(assay):
    """Read the vendor-supplied md5 manifest, keyed by bare filename."""
    cfg = ASSAYS[assay]
    p = cfg["dirpath"] / cfg["md5file"]
    if assay == "ITS":
        p = ROOT / "SF1_ITS" / cfg["md5file"]
    if not p.exists():
        return {}
    out = {}
    for line in p.read_text(errors="replace").splitlines():
        parts = line.split()
        if len(parts) >= 2 and re.fullmatch(r"[0-9a-fA-F]{32}", parts[0]):
            out[os.path.basename(parts[-1])] = parts[0].lower()
    return out

def verify(assay, rows, do_md5):
    cfg = ASSAYS[assay]
    vendor = load_vendor_md5(assay)
    problems, checked, nomanifest = [], 0, 0
    total_bytes = 0
    for r in rows:
        for key in ("filename", "filename2"):
            fn = r[key]
            fp = cfg["dirpath"] / fn
            if not fp.exists():
                problems.append(f"MISSING FILE: {fn}")
                continue
            total_bytes += fp.stat().st_size
            if fp.stat().st_size == 0:
                problems.append(f"ZERO BYTES: {fn}")
            if fn not in vendor:
                nomanifest += 1
                continue
            if do_md5:
                h = hashlib.md5()
                with open(fp, "rb") as fh:
                    for chunk in iter(lambda: fh.read(1 << 22), b""):
                        h.update(chunk)
                if h.hexdigest() != vendor[fn]:
                    problems.append(f"MD5 MISMATCH: {fn}")
                checked += 1
    gb = total_bytes / 1024**3
    md5note = f"{checked} md5 verified" if do_md5 else f"{len(vendor)} in vendor manifest (md5 not recomputed)"
    print(f"  {assay:4s} {len(rows)*2:3d} files, {gb:7.2f} GB, {md5note}"
          + (f", {nomanifest} absent from manifest" if nomanifest else ""))
    return problems

def write_upload_helpers(all_rows):
    """Emit an exact file list plus a manual-control upload script.

    An exact list matters: a naive *.fq.gz glob over these directories would also
    pick up the excluded NC_SF1_01 negative controls, 16S test.fq, the filtered/
    subdirectory and assorted PDFs. Only the 104 submitted files are listed.
    """
    paths = []
    for assay in ("16S", "ITS", "RNA"):
        d = ASSAYS[assay]["dirpath"].relative_to(ROOT)
        for r in all_rows[assay]:
            paths += [str(d / r["filename"]), str(d / r["filename2"])]
    assert len(paths) == len(set(paths)) == 104, f"expected 104 unique paths, got {len(paths)}"
    (OUT / "upload_filelist.txt").write_text("\n".join(paths) + "\n")
    print(f"  wrote {'upload_filelist.txt':52s} {len(paths):3d} paths")
    # upload.sh is a maintained static file, not generated - see it for usage.


def main():
    do_md5 = "--md5" in sys.argv
    print(f"\nBioProject {BIOPROJECT} - building NCBI submission metadata\n")

    print("BioSample sheets:")
    write_tsv(OUT / "SF1_BioSample_MIMARKS.survey.soil.6.0.tsv", SOIL_COLS,
              [soil_row(s) for s in SOIL_SAMPLES])
    write_tsv(OUT / "SF1_BioSample_Plant.1.0.tsv", PLANT_COLS,
              [plant_row(s) for s in ROOT_SAMPLES])

    print("\nSRA metadata sheets:")
    all_rows = {}
    for assay in ("16S", "ITS", "RNA"):
        rows = sra_rows(assay)
        all_rows[assay] = rows
        write_tsv(OUT / f"SF1_SRA_metadata_{ASSAYS[assay]['suffix']}.tsv", SRA_COLS, rows)

    # crosswalk: one row per sequenced library, tying everything together
    cw_cols = ["biosample_sample_name", "package", "assay", "library_ID", "mesocosm_id",
               "experimental_block", "soil_treatment", "oil_treatment", "experiment_phase",
               "collection_date", "read1", "read2", "source_dir"]
    cw = []
    for assay in ("16S", "ITS", "RNA"):
        cfg, pool = ASSAYS[assay], (ROOT_SAMPLES if assay == "RNA" else SOIL_SAMPLES)
        for s, r in zip(pool, all_rows[assay]):
            cw.append(dict(biosample_sample_name=r["sample_name"],
                           package="Plant.1.0" if assay == "RNA" else "MIMARKS.survey.soil.6.0",
                           assay=assay, library_ID=r["library_ID"],
                           mesocosm_id=s["bucket"] or "", experimental_block=s["block"],
                           soil_treatment=s["soil"], oil_treatment=s["oil"],
                           experiment_phase=s["phase"], collection_date=s["collection_date"],
                           read1=r["filename"], read2=r["filename2"],
                           source_dir=str(cfg["dirpath"].relative_to(ROOT))))
    print()
    write_tsv(OUT / "SF1_sample_crosswalk.tsv", cw_cols, cw)

    print("\nUpload helpers:")
    write_upload_helpers(all_rows)

    print("\nFile verification:")
    problems = []
    for assay in ("16S", "ITS", "RNA"):
        problems += verify(assay, all_rows[assay], do_md5)

    # sanity checks on the metadata itself
    soil_names = [soil_row(s)["sample_name"] for s in SOIL_SAMPLES]
    root_names = [plant_row(s)["sample_name"] for s in ROOT_SAMPLES]
    if len(set(soil_names)) != len(soil_names): problems.append("duplicate soil sample_name")
    if len(set(root_names)) != len(root_names): problems.append("duplicate root sample_name")
    if set(soil_names) & set(root_names):       problems.append("soil/root sample_name collision")
    cells = {}
    for s in SOIL_SAMPLES:
        if s["phase"] == "harvest":
            cells.setdefault((s["soil"], s["oil"]), []).append(s["bucket"])
    for cell, bl in sorted(cells.items()):
        if len(bl) != 3: problems.append(f"cell {cell} has {len(bl)} reps, expected 3")
        if len({BLOCKS[b] for b in bl}) != 3:
            problems.append(f"cell {cell} reps not in 3 distinct blocks: {bl}")

    print("\nDesign check (harvest samples):")
    for cell, bl in sorted(cells.items()):
        print(f"  {cell[0]:10s} oil={cell[1]:3s}  buckets {bl}  blocks {[BLOCKS[b] for b in bl]}")

    print("\n" + ("PROBLEMS:\n  " + "\n  ".join(problems) if problems
                  else "All checks passed. No missing files, no duplicate names, design balanced."))
    print(f"\nTotals: {len(SOIL_SAMPLES)} soil BioSamples + {len(ROOT_SAMPLES)} root BioSamples "
          f"= {len(SOIL_SAMPLES)+len(ROOT_SAMPLES)} BioSamples; "
          f"{sum(len(v) for v in all_rows.values())} SRA runs.\n")
    return 1 if problems else 0

if __name__ == "__main__":
    sys.exit(main())
