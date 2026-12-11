"""Download the GWAS Catalog associations named in PLAN.md (run only after the user approved the download).
Writes gwas/raw_<accession>.json.gz (API pages, for provenance) and gwas/associations.tsv (compact)."""
import gzip, json, time, urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "gwas"; OUT.mkdir(exist_ok=True)
API = "https://www.ebi.ac.uk/gwas/rest/api/v2"
UA = {"User-Agent": "scatac-aggregation-benchmark/1.0 (python urllib)"}
BLOOD = [f"GCST9000{i}" for i in range(2379, 2408)]   # PMID 32888494, 29 studies
HEIGHT = ["GCST90245843"]                             # negative control


def get(url):
    for k in range(8):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=300) as r:
                return json.load(r)
        except Exception as e:  # noqa: BLE001
            print("retry", k, url, e, flush=True); time.sleep(5 * (k + 1))
    raise RuntimeError(url)


def study(acc):
    fn = OUT / f"raw_{acc}.json.gz"
    if fn.exists():  # resume: a study is written only after all its pages arrived
        with gzip.open(fn, "rt") as f:
            j = json.load(f)
        s, pages = j["study"], j["pages"]
    else:
        s = get(f"{API}/studies/{acc}")
        pages, page = [], 0
        while True:
            d = get(f"{API}/associations?accession_id={acc}&size=200&page={page}")
            pages.append(d); n = d["page"]["totalPages"]; page += 1
            if page >= n: break
        with gzip.open(fn, "wt") as f:
            json.dump({"study": s, "pages": pages}, f)
    rows = []
    for d in pages:
        for a in d.get("_embedded", {}).get("associations", []):
            rows.append([acc, s["disease_trait"], str(s.get("pubmed_id")), repr(a.get("p_value")),
                         ";".join(a.get("locations") or []), ";".join(a.get("mapped_genes") or []),
                         str(bool(a.get("multi_snp_haplotype"))), str(bool(a.get("snp_interaction"))),
                         ";".join(x.get("rs_id", "") for x in (a.get("snp_allele") or []))])
    assert len(rows) == pages[0]["page"]["totalElements"], (acc, len(rows))
    print(acc, s["disease_trait"], len(rows), flush=True)
    return rows


if __name__ == "__main__":
    hdr = ["accession", "trait", "pubmed_id", "p_value", "locations", "mapped_genes", "multi_snp", "interaction", "rsids"]
    allrows = []
    for acc in BLOOD + HEIGHT:
        allrows += study(acc); time.sleep(1)
    with open(OUT / "associations.tsv", "w") as f:
        f.write("\t".join(hdr) + "\n")
        for r in allrows: f.write("\t".join(r) + "\n")
    print("total", len(allrows))
