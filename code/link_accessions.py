"""Step 2: link each GEO Series to its SRA runs and its published paper,
then emit the accession lists.

For every GSE we:
  - elink GEO -> SRA and efetch the SRA RunInfo CSV, which gives the full
    accession set: Study (SRP), Experiment (SRX), Sample (SRS), Run (SRR),
    plus BioProject (PRJNA) and BioSample (SAMN).
  - resolve the linked PubMed IDs to a paper (title, journal, year).

Cached to data/linked.json. Outputs:
  - results/studies.csv             one row per study (paper + dataset)
  - results/accessions_by_study.csv accessions grouped by GSE
  - results/all_accessions.txt      flat, deduped, copy-paste list
"""

import csv
import io
import json
import os
import time
from collections import defaultdict

from Bio import Entrez

import config

SC_MARKERS = ("single cell", "single-cell", "scrna", "single nucleus", "snrna")


def _configure():
    Entrez.email = config.ENTREZ_EMAIL
    if config.ENTREZ_API_KEY:
        Entrez.api_key = config.ENTREZ_API_KEY


def sra_for_series(uid):
    """Return dict of accession sets for one GEO UID via SRA RunInfo."""
    acc = {k: set() for k in ("SRP", "SRX", "SRS", "SRR", "PRJNA", "SAMN")}
    strategies = set()
    try:
        links = Entrez.read(Entrez.elink(dbfrom="gds", db="sra", id=uid))
    except Exception:
        return acc, strategies
    sra_ids = []
    for ls in links:
        for db in ls.get("LinkSetDb", []):
            sra_ids += [l["Id"] for l in db.get("Link", [])]
    if not sra_ids:
        return acc, strategies
    try:
        handle = Entrez.efetch(db="sra", id=",".join(sra_ids),
                               rettype="runinfo", retmode="text")
        text = handle.read()
        handle.close()
        if isinstance(text, bytes):
            text = text.decode("utf-8", "replace")
    except Exception:
        return acc, strategies

    for row in csv.DictReader(io.StringIO(text)):
        if row.get("Run"):
            acc["SRR"].add(row["Run"])
        if row.get("Experiment"):
            acc["SRX"].add(row["Experiment"])
        if row.get("Sample"):
            acc["SRS"].add(row["Sample"])
        if row.get("SRAStudy"):
            acc["SRP"].add(row["SRAStudy"])
        if row.get("BioProject"):
            acc["PRJNA"].add(row["BioProject"])
        if row.get("BioSample"):
            acc["SAMN"].add(row["BioSample"])
        if row.get("LibraryStrategy"):
            strategies.add(row["LibraryStrategy"])
    time.sleep(0.34)
    return acc, strategies


def fetch_papers(all_pmids):
    """Return {pmid: {title, journal, year}} for a set of PubMed IDs."""
    papers = {}
    pmids = sorted(all_pmids)
    for start in range(0, len(pmids), 200):
        chunk = pmids[start:start + 200]
        try:
            recs = Entrez.read(Entrez.esummary(db="pubmed", id=",".join(chunk)))
        except Exception:
            continue
        for r in recs:
            pmid = str(r.get("Id", ""))
            pub = r.get("PubDate", "")
            papers[pmid] = {
                "title": r.get("Title", ""),
                "journal": r.get("Source", ""),
                "year": pub[:4] if pub else "",
            }
        time.sleep(0.34)
    return papers


def build_links(series):
    linked = []
    all_pmids = set()
    for i, s in enumerate(series, 1):
        entry = dict(s)
        if config.LINK_SRA:
            acc, strategies = sra_for_series(s["uid"])
            entry["sra"] = {k: sorted(v) for k, v in acc.items()}
            entry["library_strategy"] = sorted(strategies)
        else:
            entry["sra"] = {k: [] for k in
                            ("SRP", "SRX", "SRS", "SRR", "PRJNA", "SAMN")}
            entry["library_strategy"] = []
        all_pmids.update(s["pmids"])
        linked.append(entry)
        if i % 10 == 0:
            print(f"[link] {i}/{len(series)} series linked")
    papers = fetch_papers(all_pmids)
    for e in linked:
        e["paper"] = next((papers[p] for p in e["pmids"] if p in papers), None)
    return linked


def is_single_cell(e):
    blob = (e["title"] + " " + e["summary"] + " " + e["gds_type"]).lower()
    return any(m in blob for m in SC_MARKERS)


def write_outputs(linked):
    os.makedirs(config.RESULTS_DIR, exist_ok=True)

    # studies.csv
    rows = []
    for e in linked:
        paper = e.get("paper") or {}
        rows.append({
            "GSE": e["accession"],
            "title": e["title"],
            "organism": e["organism"],
            "assay": e["gds_type"] or "; ".join(e["library_strategy"]),
            "single_cell": is_single_cell(e),
            "n_samples": e["n_samples"],
            "submitted": e["pdat"],
            "PMID": e["pmids"][0] if e["pmids"] else "",
            "paper_title": paper.get("title", ""),
            "journal": paper.get("journal", ""),
            "year": paper.get("year", ""),
            "SRP": "; ".join(e["sra"]["SRP"]),
            "n_runs": len(e["sra"]["SRR"]),
        })
    _csv(config.STUDIES_CSV, rows)
    print(f"[link] {len(rows)} studies -> {config.STUDIES_CSV}")

    # accessions_by_study.csv
    acc_rows = []
    for e in linked:
        acc_rows.append({
            "GSE": e["accession"],
            "GSM": "; ".join(e["gsms"]),
            "GPL": e["platform"],
            "SRP": "; ".join(e["sra"]["SRP"]),
            "SRX": "; ".join(e["sra"]["SRX"]),
            "SRR": "; ".join(e["sra"]["SRR"]),
            "PRJNA": "; ".join(e["sra"]["PRJNA"]),
            "SAMN": "; ".join(e["sra"]["SAMN"]),
        })
    _csv(config.ACCESSIONS_CSV, acc_rows)
    print(f"[link] accession table -> {config.ACCESSIONS_CSV}")

    # all_accessions.txt — grouped, deduped, copy-paste ready
    groups = defaultdict(set)
    for e in linked:
        if e["accession"]:
            groups["GSE"].add(e["accession"])
        groups["GSM"].update(e["gsms"])
        if e["platform"]:
            groups["GPL"].update(e["platform"].split(";"))
        for k in ("SRP", "SRX", "SRS", "SRR", "PRJNA", "SAMN"):
            groups[k].update(e["sra"][k])
    order = ["GSE", "GSM", "GPL", "SRP", "SRX", "SRS", "SRR", "PRJNA", "SAMN"]
    with open(config.ACCESSIONS_TXT, "w") as f:
        for k in order:
            vals = sorted(v.strip() for v in groups[k] if v.strip())
            if vals:
                f.write(f"# {k} ({len(vals)})\n")
                f.write("\n".join(vals) + "\n\n")
    print(f"[link] copy-paste list -> {config.ACCESSIONS_TXT}")


def _csv(path, rows):
    if not rows:
        open(path, "w").close()
        return
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def main():
    _configure()
    with open(config.GEO_RAW) as f:
        series = json.load(f)
    if os.path.exists(config.LINKED_RAW):
        print(f"[link] cache hit: {config.LINKED_RAW} (delete to refresh)")
        with open(config.LINKED_RAW) as f:
            linked = json.load(f)
    else:
        linked = build_links(series)
        os.makedirs(config.SCRATCH_DIR, exist_ok=True)
        with open(config.LINKED_RAW, "w") as f:
            json.dump(linked, f, indent=2)
    write_outputs(linked)


if __name__ == "__main__":
    main()
