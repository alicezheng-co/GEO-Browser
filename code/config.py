"""Config for the GEO/SRA accession-finder capsule.

Searches NCBI GEO for datasets matching your criteria, links each to its
SRA runs and published paper, and outputs the accession numbers to paste
into the download-automation capsule.

EVERY search parameter is OPTIONAL — leave it blank to ignore it. In Code
Ocean these map to app-panel parameters (passed as env vars), so Aqua can
ask only the questions that matter for a given search.
"""

import os


def _p(name, default=""):
    """Read an optional parameter from the environment."""
    return (os.environ.get(name) or default).strip()


# --- Optional search parameters ----------------------------------------
# Biological
GENE = _p("GENE")                 # e.g. TP53, EGFR
CELL_TYPE = _p("CELL_TYPE")       # e.g. T cell, HeLa, macrophage
ORGANISM = _p("ORGANISM")         # e.g. Homo sapiens, Mus musculus
TISSUE = _p("TISSUE")             # e.g. lung, brain, PBMC
DISEASE = _p("DISEASE")           # e.g. NSCLC, Alzheimer disease

# Experimental
ASSAY_TYPE = _p("ASSAY_TYPE")     # free text, e.g. RNA-seq, ATAC-seq, ChIP-seq
SINGLE_CELL = _p("SINGLE_CELL")   # "single", "bulk", or "" (any)
PLATFORM = _p("PLATFORM")         # e.g. Illumina, 10x, Affymetrix
PERTURBATION = _p("PERTURBATION")  # e.g. knockout, CRISPR, drug treatment

# Free-text catch-all (added verbatim to the query)
KEYWORDS = _p("KEYWORDS")

# --- Numeric / range filters -------------------------------------------
MIN_SAMPLES = int(_p("MIN_SAMPLES", "0") or 0)   # drop studies with fewer GSMs
DATE_MIN = _p("DATE_MIN")         # YYYY or YYYY/MM/DD (submission date)
DATE_MAX = _p("DATE_MAX")

# Max GEO Series to return (also caps SRA/PubMed link calls).
MAX_RECORDS = int(_p("MAX_RECORDS", "100") or 100)

# Whether to link out to SRA for raw-read accessions (SRP/SRX/SRR...).
LINK_SRA = _p("LINK_SRA", "true").lower() not in ("false", "0", "no")

# Map common assay names to GEO "DataSet Type" filter values for precision.
# Anything not here still works as a free-text term.
ASSAY_FILTER_MAP = {
    "rna-seq": "expression profiling by high throughput sequencing",
    "rnaseq": "expression profiling by high throughput sequencing",
    "scrna-seq": "expression profiling by high throughput sequencing",
    "microarray": "expression profiling by array",
    "chip-seq": "genome binding/occupancy profiling by high throughput sequencing",
    "atac-seq": "genome binding/occupancy profiling by high throughput sequencing",
    "methylation": "methylation profiling by high throughput sequencing",
}

# --- NCBI Entrez identity (all optional — no credentials needed) --------
# GEO/SRA are public; nothing here is required to get results. NCBI just
# *asks* callers to include an email so they can reach you if your queries
# cause load. Neither of these needs to be an app-panel parameter — leave
# them unset and the capsule runs fine.
ENTREZ_EMAIL = os.environ.get("ENTREZ_EMAIL", "geo-sra-finder@example.com")
ENTREZ_API_KEY = os.environ.get("ENTREZ_API_KEY")  # optional; raises rate limit

# --- Paths (Code Ocean layout) -----------------------------------------
# /scratch: intermediate cache files (writable temp space, not persisted)
# /results: final user-visible outputs
SCRATCH_DIR = os.environ.get("CO_SCRATCH_DIR", "/scratch")
RESULTS_DIR = os.environ.get("CO_RESULTS_DIR", "/results")

GEO_RAW = os.path.join(SCRATCH_DIR, "geo_series.json")   # cached search results
LINKED_RAW = os.path.join(SCRATCH_DIR, "linked.json")    # cached SRA/PubMed links

STUDIES_CSV = os.path.join(RESULTS_DIR, "studies.csv")
ACCESSIONS_CSV = os.path.join(RESULTS_DIR, "accessions_by_study.csv")
ACCESSIONS_TXT = os.path.join(RESULTS_DIR, "all_accessions.txt")
