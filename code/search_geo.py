"""Step 1: search NCBI GEO for datasets matching the optional parameters.

We query the GEO DataSets database (Entrez db="gds"), restricted to Series
(GSE) records, so every hit is a real, downloadable dataset. Results are
cached to data/geo_series.json for reproducible, offline re-runs.
"""

import json
import os
import time

from Bio import Entrez

import config


def _configure():
    Entrez.email = config.ENTREZ_EMAIL
    if config.ENTREZ_API_KEY:
        Entrez.api_key = config.ENTREZ_API_KEY


def build_query():
    """Assemble a GEO Entrez query string from the optional parameters."""
    terms = ["gse[ETYP]"]  # only GEO Series

    if config.ORGANISM:
        terms.append(f'"{config.ORGANISM}"[Organism]')

    # Assay type -> precise GEO DataSet Type filter when we know it.
    if config.ASSAY_TYPE:
        key = config.ASSAY_TYPE.lower().replace(" ", "")
        mapped = config.ASSAY_FILTER_MAP.get(config.ASSAY_TYPE.lower()) \
            or config.ASSAY_FILTER_MAP.get(key)
        if mapped:
            terms.append(f'"{mapped}"[DataSet Type]')
        else:
            terms.append(f'"{config.ASSAY_TYPE}"[All Fields]')

    # Single-cell narrowing (bulk is handled as a post-filter).
    if config.SINGLE_CELL.lower() == "single":
        terms.append('("single cell"[All Fields] OR "single-cell"[All Fields] '
                     'OR "scRNA"[All Fields] OR "single nucleus"[All Fields])')

    # Free-text narrowing terms.
    for value in (config.GENE, config.CELL_TYPE, config.TISSUE,
                  config.DISEASE, config.PLATFORM, config.PERTURBATION,
                  config.KEYWORDS):
        if value:
            terms.append(f'"{value}"[All Fields]')

    return " AND ".join(terms)


def search(query):
    kwargs = dict(db="gds", term=query, retmax=config.MAX_RECORDS,
                  sort="relevance")
    if config.DATE_MIN or config.DATE_MAX:
        kwargs.update(datetype="PDAT",
                      mindate=config.DATE_MIN or "1900",
                      maxdate=config.DATE_MAX or "3000")
    handle = Entrez.esearch(**kwargs)
    res = Entrez.read(handle)
    handle.close()
    return res["IdList"]


def summarize(uids):
    """esummary for GEO UIDs -> list of normalized series dicts."""
    if not uids:
        return []
    records = []
    batch = 200
    for start in range(0, len(uids), batch):
        chunk = uids[start:start + batch]
        handle = Entrez.esummary(db="gds", id=",".join(chunk))
        records.extend(Entrez.read(handle))
        handle.close()
        time.sleep(0.34)
    return [normalize(r) for r in records]


def normalize(r):
    samples = r.get("Samples", []) or []
    gsms = [s.get("Accession") for s in samples if s.get("Accession")]
    pmids = [str(p) for p in (r.get("PubMedIds", []) or [])]
    return {
        "uid": str(r.get("Id", "")),
        "accession": r.get("Accession", ""),          # GSE.....
        "title": r.get("title", ""),
        "summary": r.get("summary", ""),
        "organism": r.get("taxon", ""),
        "gds_type": r.get("gdsType", ""),              # assay description
        "platform": r.get("GPL", ""),                  # platform id(s)
        "n_samples": int(r.get("n_samples", 0) or 0),
        "pdat": r.get("PDAT", ""),
        "pmids": pmids,
        "gsms": gsms,
    }


def post_filter(series):
    out = []
    for s in series:
        if config.MIN_SAMPLES and s["n_samples"] < config.MIN_SAMPLES:
            continue
        if config.SINGLE_CELL.lower() == "bulk":
            blob = (s["title"] + " " + s["summary"] + " " + s["gds_type"]).lower()
            if any(k in blob for k in
                   ("single cell", "single-cell", "scrna", "single nucleus", "snrna")):
                continue
        out.append(s)
    return out


def main():
    os.makedirs(config.SCRATCH_DIR, exist_ok=True)
    if os.path.exists(config.GEO_RAW):
        print(f"[search_geo] cache hit: {config.GEO_RAW} (delete to refresh)")
        return
    _configure()
    query = build_query()
    print(f"[search_geo] query: {query}")
    uids = search(query)
    print(f"[search_geo] {len(uids)} GEO Series found; fetching summaries...")
    series = post_filter(summarize(uids))
    with open(config.GEO_RAW, "w") as f:
        json.dump(series, f, indent=2)
    print(f"[search_geo] kept {len(series)} series -> {config.GEO_RAW}")


if __name__ == "__main__":
    main()
