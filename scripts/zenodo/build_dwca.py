"""Build the SF1 soil amplicon Darwin Core Archive for the Zenodo record.

Run from the project root:  python3 scripts/zenodo/build_dwca.py
Writes zenodo_archive/dwca/SF1_soil_amplicons_dwca.zip (standard library only).

Shape: Event core (one event per soil sample, n = 20) with three extensions:
  occurrence.txt              one row per ASV detected (reads > 0) in a sample
  dna_derived_data.txt        sequence, primers and methods for each occurrence
  measurementorfact.txt       treatments and soil chemistry, per event

This archive is NOT for GBIF or OBIS. The samples come from a growth-chamber experiment,
and the taxonomy is recorded exactly as DADA2 assigned it against SILVA 132 (16S) and
UNITE 02.02.2019 (ITS). Names are not matched to any taxonomic register (WoRMS, GBIF
backbone, COL), so there is no scientificNameID. Each occurrence gives:
  verbatimIdentification    the full assigned lineage, as assigned
  kingdom ... genus         the assigned label at each rank when it is a plain
                            Latin name (UNITE's "k__" style prefixes removed);
                            reference-database labels that are not names, such as
                            SILVA "Subgroup_6" or "Clostridiaceae_1", appear only
                            in verbatimIdentification
  scientificName, taxonRank the lowest rank so filled (blank if nothing was assigned
                            at kingdom)
  identificationReferences  the reference database and classifier

Exclusions, both as in the dissertation's methods: the 82 16S ASVs assigned to
chloroplast or mitochondria are left out, and the ITS table is the decontaminated one
already in amplicon_ITS/. sampleSizeValue is the sample's total reads for that marker
after those exclusions, so organismQuantity / sampleSizeValue is a relative abundance.
"""
import csv, json, re, zipfile
from collections import defaultdict
from pathlib import Path
from xml.sax.saxutils import escape

ROOT = Path(__file__).resolve().parents[2]
Z = ROOT / "zenodo_archive"
OUT = Z / "dwca" / "SF1_soil_amplicons_dwca.zip"
DATASET = "SF1-PRJNA745438"
LAB_NOTE = ("EXPERIMENTAL LABORATORY SAMPLE, NOT A FIELD RECORD: microbial DNA from salt marsh "
            "soil manipulated and incubated in a growth chamber at Tulane University, New "
            "Orleans; the soil came from Bay Jimmy, Louisiana. Not a record of where this "
            "organism lives in nature.")

DWC, DNA, MIXS = ("http://rs.tdwg.org/dwc/terms/", "http://rs.gbif.org/terms/",
                  "https://w3id.org/mixs/")

def read_tsv(p, delim="\t"):
    with open(p, newline="") as f:
        return list(csv.DictReader(f, delimiter=delim))

# ---------------------------------------------------------------- samples -> events
bios = {r["sample_name"]: r for r in
        read_tsv(ROOT / "ncbi_submission" / "SF1_BioSample_package-MIMARKS.survey.soil.6.0.tsv")}
chem = {r["biosample_sample_name"]: r for r in
        read_tsv(Z / "tabular" / "data" / "soil_chemistry.csv", ",")}
libs = read_tsv(Z / "SF1_samples.tsv")
sra = {(r["biosample_sample_name"], r["assay"]): r["sra_run"] for r in libs}
assert set(bios) == set(chem), "BioSample sheet and chemistry table name different samples"
SAMPLES = sorted(bios, key=lambda s: ("t0" not in s, s))   # t=0 first, as in the chemistry CSV
assert len(SAMPLES) == 20

def latlon(v):
    lat, ns, lon, ew = v.split()
    return float(lat) * (1 if ns == "N" else -1), float(lon) * (1 if ew == "E" else -1)

for s in SAMPLES:   # columns the two sources share must agree
    b, c = bios[s], chem[s]
    for k in ("soil_treatment", "oil_treatment", "experiment_phase", "collection_date"):
        assert b[k] == c[k], (s, k)

events = []
for s in SAMPLES:
    b, c = bios[s], chem[s]
    lat, lon = latlon(b["lat_lon"])
    t0 = b["experiment_phase"] == "baseline"
    events.append({
        "eventID": s,
        "eventDate": b["collection_date"],
        "samplingProtocol": f"{b['collection_method']}. {b['samp_mat_process']}",
        "sampleSizeValue": "50", "sampleSizeUnit": "millilitre",
        "habitat": "laboratory growth-chamber mesocosm containing salt marsh soil",
        "eventRemarks": (("t=0 baseline soil, sampled at mesocosm assembly after the soil and oil "
                          "treatments were applied and before planting. ") if t0 else
                         "Root-zone soil sampled at harvest after 126 days. ") + LAB_NOTE,
        "dynamicProperties": json.dumps({
            "biosample_accession": c["biosample_accession"],
            "lab_sample_code": c["lab_sample_code"],
            "mesocosm_id": "" if t0 else b["mesocosm_id"],
            "experimental_block": "" if t0 else b["experimental_block"],
            "source_material": b["isolation_source"].split(". EXPERIMENTAL")[0]}),
        "country": "United States", "countryCode": "US", "stateProvince": "Louisiana",
        "locality": "Growth chamber, Tulane University, New Orleans (laboratory, not the "
                    "soil's origin)",
        "decimalLatitude": f"{lat}", "decimalLongitude": f"{lon}",
        "georeferenceRemarks": "BioSample lat_lon of the growth chamber (Tulane University "
                               "campus); datum and uncertainty not recorded",
    })

# ---------------------------------------------------------------- measurements
CHEM = [  # column, measurementType, unit, method
    ("pH_1to1_water", "soil pH", "", "1:1 soil:water (McLean 1983); LSU AgCenter"),
    ("total_C_pct", "total carbon", "% dry mass", "dry combustion, total C including any "
     "carbonate C; LSU AgCenter"),
    ("total_N_pct", "total nitrogen", "% dry mass", "dry combustion; LSU AgCenter"),
] + [(f"{e}_mehlich3_mg_per_kg", f"Mehlich-3 extractable {n}", "mg/kg",
      "Mehlich-3 extraction (Mehlich 1984); LSU AgCenter")
     for e, n in [("Ca", "calcium"), ("Cu", "copper"), ("K", "potassium"), ("Mg", "magnesium"),
                  ("Na", "sodium"), ("P", "phosphorus"), ("S", "sulfur"), ("Zn", "zinc")]]
mof = []
for s in SAMPLES:
    b, c = bios[s], chem[s]
    rows = [("soil treatment", b["soil_treatment"], "", "live: field-moist soil; autoclaved: "
             "121 C for 60 min, rested 6 h, mixed and autoclaved again"),
            ("oil treatment", b["oil_treatment"], "", "yes: 200 mL heavily weathered Deepwater "
             "Horizon oil mixed into about 1800 mL soil per mesocosm"),
            ("experiment phase", b["experiment_phase"], "", "baseline = t=0 at assembly; "
             "harvest = end of experiment"),
            ("days incubated", b["days_incubated"], "days", "days in the growth chamber before "
             "sampling")]
    rows += [(t, c[col], u, m) for col, t, u, m in CHEM if c[col] != ""]
    for i, (t, v, u, m) in enumerate(rows, 1):
        mof.append({"eventID": s, "measurementID": f"{s}_m{i:02d}", "measurementType": t,
                    "measurementValue": v, "measurementUnit": u, "measurementMethod": m})

# ---------------------------------------------------------------- occurrences
RANKS = ["kingdom", "phylum", "class", "order", "family", "genus"]
LATIN = re.compile(r"^[A-Z][a-z]+$")
MARKER = {
    "16S": dict(
        target_gene="16S rRNA", target_subfragment="V4",
        pcr_primer_forward="GTGCCAGCMGCCGCGGTAA", pcr_primer_reverse="GGACTACHVGGGTWTCTAAT",
        pcr_primer_name_forward="515F", pcr_primer_name_reverse="806R", pcr_primer_reference="",
        seq_meth="Illumina NovaSeq 6000, paired-end 250 bp (Novogene)",
        otu_seq_comp_appr="DADA2 assignTaxonomy (naive Bayesian classifier)",
        otu_db="SILVA 132 (silva_nr_v132_train_set; species from silva_species_assignment_v132)",
        ref="DADA2 assignTaxonomy against SILVA release 132 (silva_nr_v132_train_set.fa.gz); "
            "species-level names from silva_species_assignment_v132.fa.gz",
        source="Formel (2021) dissertation ch. 2 pp. 56-57"),
    "ITS": dict(
        target_gene="ITS", target_subfragment="ITS1",
        pcr_primer_forward="CTTGGTCATTTAGAGGAAGTAA", pcr_primer_reverse="GCTGCGTTCTTCATCGATGC",
        pcr_primer_name_forward="ITS1F", pcr_primer_name_reverse="ITS2",
        pcr_primer_reference="Lumibao CY, Formel S, Elango V, Pardue JH, Blum M, Van Bael SA "
            "(2018) Persisting responses of salt marsh fungal communities to the Deepwater "
            "Horizon oil spill. Science of the Total Environment 642:904-913",
        seq_meth="Illumina MiSeq, paired-end 300 bp (Duke University)",
        otu_seq_comp_appr="DADA2 assignTaxonomy (naive Bayesian classifier, tryRC = TRUE)",
        otu_db="UNITE general FASTA release, dynamic, 02.02.2019 (doi:10.15156/BIO/786353)",
        ref="DADA2 assignTaxonomy (tryRC = TRUE) against UNITE general FASTA release, dynamic, "
            "02.02.2019 (sh_general_release_dynamic_s_02.02.2019.fasta; doi:10.15156/BIO/786353)",
        source="Formel (2021) dissertation ch. 2 pp. 57-58; S5_SF1_ITS_seqs_BI/ITS_seqs_BI.R"),
}

def clean(v):   # UNITE labels carry a rank prefix: k__Fungi
    return re.sub(r"^[kpcofgs]__", "", v)

occ, dna = [], []
check = {}
for marker in ("16S", "ITS"):
    M = MARKER[marker]
    d = Z / f"amplicon_{marker}"
    tax = {r["asv_id"]: r for r in read_tsv(d / f"SF1_{marker}_ASV_taxonomy.tsv")}
    with open(d / f"SF1_{marker}_ASV_counts.tsv", newline="") as f:
        rd = csv.reader(f, delimiter="\t")
        cols = next(rd)[1:]
        counts = {r[0]: [int(float(x)) for x in r[1:]] for r in rd}
    assert set(cols) == set(SAMPLES) and set(counts) == set(tax)
    drop = {a for a, t in tax.items() if t.get("chloroplast_or_mitochondria") == "TRUE"}
    keep = [a for a in counts if a not in drop]
    totals = defaultdict(int)
    for a in keep:
        for s, n in zip(cols, counts[a]):
            totals[s] += n
    check[marker] = dict(asvs_in=len(counts), excluded=len(drop),
                         reads_out=sum(totals.values()))
    for a in keep:
        t = tax[a]
        ranks = [clean(t[r.capitalize()]) for r in RANKS]
        latin = [v if LATIN.match(v) else "" for v in ranks]
        sp = clean(t["Species"])
        name, rank = "", ""
        for r, v in zip(RANKS, latin):
            if v:
                name, rank = v, r
        epithet = ""
        if sp and latin[5] and re.match(r"^[a-z][a-z-]+$", sp):
            name, rank, epithet = f"{latin[5]} {sp}", "species", sp
        verbatim = ";".join(f"{r}:{t[r.capitalize()]}" for r in RANKS + ["species"]
                            if t[r.capitalize()])
        for s, n in zip(cols, counts[a]):
            if n <= 0:
                continue
            oid = f"{DATASET}:{s}:{a}"
            occ.append({
                "eventID": s, "occurrenceID": oid, "basisOfRecord": "MaterialSample",
                "occurrenceStatus": "present", "organismQuantity": str(n),
                "organismQuantityType": "DNA sequence reads",
                "sampleSizeValue": str(totals[s]), "sampleSizeUnit": "DNA sequence reads",
                "materialSampleID": chem[s]["biosample_accession"],
                "associatedSequences": f"https://www.ncbi.nlm.nih.gov/sra/{sra[(s, marker)]}",
                "taxonID": a, "scientificName": name, "taxonRank": rank,
                **dict(zip(RANKS, latin)), "specificEpithet": epithet,
                "verbatimIdentification": verbatim or "not assigned",
                "identificationReferences": M["ref"],
                "identificationRemarks": "Taxonomy as assigned by the reference database; not "
                    "matched to any taxonomic register (WoRMS, GBIF, COL)."
                    + ("" if name else " Not assigned at kingdom level."),
                "occurrenceRemarks": f"{marker} ASV {a} (analysis_id {t['analysis_id']}). "
                                     + LAB_NOTE,
            })
            dna.append({
                "eventID": s, "occurrenceID": oid, "DNA_sequence": t["sequence"],
                "samp_name": s, "env_broad_scale": bios[s]["env_broad_scale"],
                "env_local_scale": bios[s]["env_local_scale"],
                "env_medium": bios[s]["env_medium"],
                "nucl_acid_ext": "Qiagen DNeasy PowerSoil kit (cat# 12888), 0.25 g soil",
                "lib_layout": "paired",
                **{k: M[k] for k in ("target_gene", "target_subfragment", "pcr_primer_forward",
                                     "pcr_primer_reverse", "pcr_primer_name_forward",
                                     "pcr_primer_name_reverse", "pcr_primer_reference",
                                     "seq_meth", "otu_seq_comp_appr", "otu_db")},
                "otu_class_appr": "DADA2 amplicon sequence variants",
            })

# ---------------------------------------------------------------- files and meta.xml
TERMS = {
    "event": [(k, DWC + k) for k in ("eventID", "eventDate", "samplingProtocol",
              "sampleSizeValue", "sampleSizeUnit", "habitat", "eventRemarks", "dynamicProperties",
              "country", "countryCode", "stateProvince", "locality", "decimalLatitude",
              "decimalLongitude", "georeferenceRemarks")],
    "occurrence": [(k, DWC + k) for k in ("eventID", "occurrenceID", "basisOfRecord",
              "occurrenceStatus", "organismQuantity", "organismQuantityType", "sampleSizeValue",
              "sampleSizeUnit", "materialSampleID", "associatedSequences", "taxonID",
              "scientificName", "taxonRank", *RANKS, "specificEpithet", "verbatimIdentification",
              "identificationReferences", "identificationRemarks", "occurrenceRemarks")],
    "dna_derived_data": [("eventID", DWC + "eventID"), ("occurrenceID", DWC + "occurrenceID"),
              ("DNA_sequence", DNA + "dna_sequence"), ("samp_name", MIXS + "0001107"),
              ("env_broad_scale", MIXS + "0000012"), ("env_local_scale", MIXS + "0000013"),
              ("env_medium", MIXS + "0000014"), ("nucl_acid_ext", MIXS + "0000037"),
              ("lib_layout", MIXS + "0000041"), ("target_gene", MIXS + "0000044"),
              ("target_subfragment", MIXS + "0000045"),
              ("pcr_primer_forward", DNA + "pcr_primer_forward"),
              ("pcr_primer_reverse", DNA + "pcr_primer_reverse"),
              ("pcr_primer_name_forward", DNA + "pcr_primer_name_forward"),
              ("pcr_primer_name_reverse", DNA + "pcr_primer_name_reverse"),
              ("pcr_primer_reference", DNA + "pcr_primer_reference"),
              ("seq_meth", MIXS + "0000050"), ("otu_class_appr", MIXS + "0000085"),
              ("otu_seq_comp_appr", MIXS + "0000086"), ("otu_db", MIXS + "0000087")],
    "measurementorfact": [(k, DWC + k) for k in ("eventID", "measurementID", "measurementType",
              "measurementValue", "measurementUnit", "measurementMethod")],
}
ROWTYPE = {"event": DWC + "Event", "occurrence": DWC + "Occurrence",
           "dna_derived_data": "http://rs.gbif.org/terms/1.0/DNADerivedData",
           "measurementorfact": DWC + "MeasurementOrFact"}
DATA = {"event": events, "occurrence": occ, "dna_derived_data": dna, "measurementorfact": mof}

def tsv(name):
    keys = [k for k, _ in TERMS[name]]
    lines = ["\t".join(keys)]
    for r in DATA[name]:
        vals = [r.get(k, "") for k in keys]
        assert not any(("\t" in v or "\n" in v) for v in vals), (name, r.get("occurrenceID"))
        lines.append("\t".join(vals))
    return "\n".join(lines) + "\n"

def meta_xml():
    def block(name, tag):
        fields = "\n".join(f'    <field index="{i}" term="{u}"/>'
                           for i, (_, u) in enumerate(TERMS[name]) if i > 0 or tag != "core")
        idx = '    <id index="0"/>' if tag == "core" else '    <coreid index="0"/>'
        return (f'  <{tag} encoding="UTF-8" fieldsTerminatedBy="\\t" linesTerminatedBy="\\n" '
                f'fieldsEnclosedBy="" ignoreHeaderLines="1" rowType="{ROWTYPE[name]}">\n'
                f'    <files><location>{name}.txt</location></files>\n{idx}\n{fields}\n  </{tag}>')
    # the core's eventID is both id and term; list it as a field too
    core = block("event", "core").replace('<id index="0"/>',
                                          f'<id index="0"/>\n    <field index="0" term="{DWC}eventID"/>')
    exts = "\n".join(block(n, "extension") for n in ("occurrence", "dna_derived_data",
                                                       "measurementorfact"))
    return ('<?xml version="1.0" encoding="UTF-8"?>\n<archive xmlns="http://rs.tdwg.org/dwc/text/" '
            'metadata="eml.xml">\n' + core + "\n" + exts + "\n</archive>\n")

# ---------------------------------------------------------------- eml.xml
TITLE = ("Soil bacterial (16S rRNA V4) and fungal (ITS1) amplicon sequence variants from a "
         "growth-chamber experiment testing weathered Deepwater Horizon oil and soil autoclaving "
         "on Spartina alterniflora mesocosms")
ABSTRACT = [
    "EXPERIMENTAL LABORATORY DATA, NOT A FIELD SURVEY. This dataset is not published to GBIF "
    "or OBIS.",
    "Soil bacterial and archaeal (16S rRNA V4, primers 515F/806R) and fungal (ITS1, primers "
    "ITS1F/ITS2) amplicon sequence variants (ASVs) from a growth-chamber mesocosm experiment at "
    "Tulane University, New Orleans, Louisiana, USA. Salt marsh soil collected in May 2018 at "
    "Bay Jimmy, Louisiana, was sieved, homogenized and split; half was autoclaved twice. Soil "
    "was placed in 1.9 L glass mesocosms with or without approximately 10% by volume weathered "
    "Deepwater Horizon oil (full 2 x 2 factorial: live vs. autoclaved soil x oil vs. no oil), "
    "planted with Spartina alterniflora seed, and grown for 126 days in a Conviron GR48 walk-in "
    "growth chamber. Soil was sampled at mesocosm assembly (t=0; 2 replicates per treatment) "
    "and from the root zone at harvest (3 replicates per treatment), for 20 samples.",
    "ASVs were inferred with DADA2. Taxonomy is given exactly as DADA2 assigned it against "
    "SILVA 132 (16S) and UNITE (general release, dynamic, 02.02.2019; ITS); names were not "
    "matched to any taxonomic register, and each occurrence records its full assigned lineage "
    "and reference database. Coordinates are those of the growth chamber where the samples were "
    "taken, not of the marsh the soil came from. Occurrences describe microbial DNA detected in "
    "experimentally manipulated laboratory soil and must not be used as records of where these "
    "organisms live in nature.",
    "Raw reads: NCBI BioProject PRJNA745438. Full methods: Formel (2021), doctoral "
    "dissertation, Tulane University, Chapter 2, included in the same Zenodo record.",
]
METHODS = (
    "Salt marsh soil was collected on 2018-05-02 from the 0-0.1 m horizon at Bay Jimmy, "
    "Louisiana, USA (29.440446, -89.885863), sieved through 6.35 mm hardware cloth and "
    "homogenized. Half was autoclaved at 121 C for 60 min, rested 6 h, mixed and autoclaved "
    "again. Mesocosms (1.9 L glass jars with drain holes, inside 3.8 L buckets) were assembled "
    "in a biosafety cabinet with about 1800 mL soil; oil-treated mesocosms received 200 mL "
    "heavily weathered Deepwater Horizon oil mixed into the soil. Twelve surface-sterilized "
    "S. alterniflora seeds were planted per mesocosm and grown in a Conviron GR48 walk-in growth "
    "chamber (29 C day / 27 C night, about 70% humidity); plants were thinned to one per "
    "mesocosm after one month. Two 50 mL tubes of each treatment soil were frozen at -20 C at "
    "assembly (t=0). After 126 days, 50 mL of root-zone soil was collected per mesocosm, put on "
    "dry ice, and stored at -20 C. DNA was extracted from 0.25 g soil with the Qiagen DNeasy "
    "PowerSoil kit. 16S rRNA V4 libraries (515F/806R) were prepared and sequenced (NovaSeq "
    "6000, PE250) by Novogene; ITS1 libraries (ITS1F/ITS2) were prepared by a 2-step protocol "
    "(Lumibao et al. 2018) and sequenced on an Illumina MiSeq (PE300) at the Duke University "
    "Sequencing and Genomic Technologies facility.",
    "Reads were processed with DADA2 into ASVs. Taxonomy was assigned with the DADA2 naive "
    "Bayesian classifier (assignTaxonomy) against SILVA 132 for 16S, with species-level names "
    "from the SILVA 132 species assignment file, and against UNITE (general FASTA release, "
    "dynamic, 02.02.2019) for ITS. The assignments are published as given, without matching to "
    "a taxonomic register: rank fields hold the assigned label when it is a Latin name, with "
    "UNITE rank prefixes removed, and verbatimIdentification holds the full assigned lineage, "
    "including reference-database labels that are not names.",
    "16S ASVs assigned to chloroplast or mitochondria (82 ASVs) are excluded, as in the "
    "analysis. ITS contaminants (10 ASVs) were identified with decontam (combined method) using "
    "negative controls and removed, as were ITS ASVs with no reads in these 20 samples (the ITS "
    "run was shared with another experiment). Only ASVs with at least one read in a sample are "
    "published for that sample; sampleSizeValue is the sample's total reads for the marker "
    "after these exclusions.",
)

ORCID = {"Formel": "0000-0001-7418-1244", "Van Bael": "0000-0001-7317-3533"}
EMAIL = {"Formel": "steve@thedatapatch.com"}

def person(given, sur, org):   # EML order: name, organization, email, userId
    email = (f"<electronicMailAddress>{EMAIL[sur]}</electronicMailAddress>"
             if sur in EMAIL else "")
    return (f"<individualName><givenName>{escape(given)}</givenName><surName>{escape(sur)}"
            f"</surName></individualName><organizationName>{escape(org)}</organizationName>"
            f"{email}<userId directory=\"https://orcid.org/\">https://orcid.org/{ORCID[sur]}</userId>")

def eml():
    org = "Tulane University, Department of Ecology and Evolutionary Biology"
    creators = "".join(f"<creator>{person(g, s, org)}</creator>" for g, s in
                       [("Stephen K.", "Formel"), ("Sunshine", "Van Bael")])
    paras = "".join(f"<para>{escape(p)}</para>" for p in ABSTRACT)
    steps = "".join(f"<methodStep><description><para>{escape(p)}</para></description></methodStep>"
                    for p in METHODS)
    kw = "".join(f"<keyword>{escape(k)}</keyword>" for k in [
        "Occurrence", "Metabarcoding", "eDNA", "16S rRNA", "ITS", "soil microbiome",
        "salt marsh", "Spartina alterniflora", "Deepwater Horizon", "oil spill", "mesocosm",
        "growth chamber", "laboratory experiment"])
    taxa = "".join(f"<taxonomicClassification><taxonRankName>kingdom</taxonRankName>"
                   f"<taxonRankValue>{k}</taxonRankValue></taxonomicClassification>"
                   for k in ("Bacteria", "Archaea", "Fungi"))
    lat, lon = latlon(bios[SAMPLES[0]]["lat_lon"])
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<eml:eml xmlns:eml="https://eml.ecoinformatics.org/eml-2.2.0" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" xsi:schemaLocation="https://eml.ecoinformatics.org/eml-2.2.0 https://eml.ecoinformatics.org/eml-2.2.0/eml.xsd" packageId="{DATASET}/v1" system="http://gbif.org" scope="system" xml:lang="en">
<dataset>
<title xml:lang="en">{escape(TITLE)}</title>
{creators}
<metadataProvider>{person("Stephen K.", "Formel", org)}</metadataProvider>
<language>eng</language>
<abstract>{paras}</abstract>
<keywordSet>{kw}</keywordSet>
<intellectualRights><para>This work is licensed under a <ulink url="https://creativecommons.org/licenses/by/4.0/legalcode"><citetitle>Creative Commons Attribution (CC-BY 4.0) License</citetitle></ulink>.</para></intellectualRights>
<coverage>
<geographicCoverage><geographicDescription>{escape("Laboratory: Conviron GR48 walk-in growth chamber, Tulane University, New Orleans, Louisiana, USA (campus-level precision). The soil originated from a salt marsh at Bay Jimmy, Louisiana, USA (29.440446, -89.885863), but every sample was taken in the laboratory from experimentally manipulated soil.")}</geographicDescription>
<boundingCoordinates><westBoundingCoordinate>{lon}</westBoundingCoordinate><eastBoundingCoordinate>{lon}</eastBoundingCoordinate><northBoundingCoordinate>{lat}</northBoundingCoordinate><southBoundingCoordinate>{lat}</southBoundingCoordinate></boundingCoordinates></geographicCoverage>
<temporalCoverage><rangeOfDates><beginDate><calendarDate>2018-05-04</calendarDate></beginDate><endDate><calendarDate>2018-09-08</calendarDate></endDate></rangeOfDates></temporalCoverage>
<taxonomicCoverage><generalTaxonomicCoverage>Soil bacteria and archaea (16S rRNA V4) and fungi (ITS1), as assigned against SILVA 132 and UNITE 02.02.2019</generalTaxonomicCoverage>{taxa}</taxonomicCoverage>
</coverage>
<contact>{person("Stephen K.", "Formel", org)}</contact>
<methods>{steps}<sampling><studyExtent><description><para>20 soil samples from a 2 x 2 factorial growth-chamber experiment (live vs. autoclaved soil x weathered oil vs. no oil): 12 root-zone soils at harvest (3 per treatment) and 8 t=0 soils (2 per treatment).</para></description></studyExtent><samplingDescription><para>Laboratory mesocosm experiment; see the methods steps and Formel (2021) Chapter 2.</para></samplingDescription></sampling></methods>
</dataset>
<additionalMetadata><metadata><gbif><bibliography><citation>Formel SK (2021) The influence of salt marsh microbial communities on the foundational species, Spartina alterniflora, in an oiled environment. Doctoral dissertation, Tulane University.</citation></bibliography></gbif></metadata></additionalMetadata>
</eml:eml>
"""

# ---------------------------------------------------------------- checks and write
ids = [r["occurrenceID"] for r in occ]
assert len(ids) == len(set(ids)) == len(dna)
assert {r["eventID"] for r in occ} <= {e["eventID"] for e in events}
for marker in ("16S", "ITS"):
    reads = sum(int(r["organismQuantity"]) for r in occ if r["taxonID"].startswith(marker))
    assert reads == check[marker]["reads_out"], marker
    check[marker]["occurrences"] = sum(1 for r in occ if r["taxonID"].startswith(marker))
    check[marker]["no_kingdom"] = sum(1 for r in occ if r["taxonID"].startswith(marker)
                                      and not r["scientificName"])

OUT.parent.mkdir(parents=True, exist_ok=True)
with zipfile.ZipFile(OUT, "w", zipfile.ZIP_DEFLATED) as z:
    z.writestr("meta.xml", meta_xml())
    z.writestr("eml.xml", eml())
    for name in DATA:
        z.writestr(f"{name}.txt", tsv(name))
print(f"wrote {OUT.relative_to(ROOT)}: {len(events)} events, {len(occ)} occurrences, "
      f"{len(mof)} measurements")
for m, c in check.items():
    print(f"  {m}: {c}")
