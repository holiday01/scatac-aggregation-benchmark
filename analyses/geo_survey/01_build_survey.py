"""
01: Gene-by-cell count matrices for the GEO survey (plan: PLAN.md, registered 2026-11-30).

Tier A (deposited fragments + authors' labels): snapatac2 import_fragments restricted to the
  labelled barcodes, then make_gene_matrix(gene body + 2 kb upstream), the manuscript's
  proximal model. Per-cell coverage = n_fragment at import.
Tier B (deposited peak counts + authors' labels): peak counts summed over the same gene
  windows (gene body + 2 kb upstream, strand-aware; a peak counts for a gene when it overlaps
  the window). Per-cell coverage = total deposited counts of the cell (plan); the authors'
  per-cell fragment count, where deposited, is kept as `coverage_fragments` for a sensitivity
  read-out.

The genome build is not assumed: for every input the share of fragments (Tier A) or peaks
(Tier B) within 1 kb of a protein-coding TSS is computed under GRCh38 and GRCh37 coordinates
of the same GENCODE release (v38 / v38lift37) and the higher one is used; mouse uses GRCm38
(vM25). Both shares are logged and stored in .uns.

Run:  python 01_build_survey.py A1 A2 B1 B2 B3          (any subset)
Out:  $SCRNA_ATAC_BASE/data/processed/geo_survey/<matrix>.h5ad (default base /mnt/10t/scrna_atac)
      obs: label, coverage, sample[, coverage_fragments]; X: float32 counts; uns: tier, build, tss_share
"""
import gzip, os, sys, time, warnings, subprocess
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp, scipy.io as sio
import snapatac2 as snap

warnings.filterwarnings("ignore")
BASE = Path(os.environ.get("SCRNA_ATAC_BASE", "/mnt/10t/scrna_atac"))
RAW = BASE / "data" / "raw" / "geo_survey"
OUT = BASE / "data" / "processed" / "geo_survey"; OUT.mkdir(parents=True, exist_ok=True)
TMP = OUT / "_tmp"; TMP.mkdir(exist_ok=True)
GTF = {"GRCh38": Path("/mnt/10t/holiday/hnsc_analysis/gencode.v38.annotation.gtf"),
       "GRCh37": RAW / "annotation" / "gencode.v38lift37.annotation.gtf.gz",
       "GRCm38": RAW / "annotation" / "gencode.vM25.annotation.gtf.gz"}
CHROM_SIZES = {"GRCh38": snap.genome.hg38, "GRCh37": snap.genome.hg19, "GRCm38": snap.genome.mm10}
UPSTREAM = 2000
N_JOBS = 6


def log(m): print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def opener(p):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)


_GENES = {}


def genes(build):
    """gene records of the GTF: chrom, start, end, strand, name, type (first record per name)."""
    if build not in _GENES:
        rows = []
        with opener(GTF[build]) as f:
            for line in f:
                if line[0] == "#": continue
                p = line.split("\t", 9)
                if p[2] != "gene": continue
                a = p[8]
                name = a.split('gene_name "')[1].split('"')[0]
                gtype = a.split('gene_type "')[1].split('"')[0]
                rows.append((p[0], int(p[3]) - 1, int(p[4]), p[6], name, gtype))
        g = pd.DataFrame(rows, columns=["chrom", "start", "end", "strand", "gene", "type"])
        _GENES[build] = g.drop_duplicates("gene").reset_index(drop=True)
    return _GENES[build]


def tss_share(build, chrom, pos, win=1000):
    """share of positions within `win` bp of a protein-coding TSS."""
    g = genes(build); g = g[g.type == "protein_coding"]
    tss = np.where(g.strand == "+", g.start, g.end)
    hit = np.zeros(len(pos), bool)
    for c, idx in pd.Series(np.arange(len(pos))).groupby(np.asarray(chrom)).groups.items():
        t = np.sort(tss[(g.chrom == c).values])
        if len(t) == 0: continue
        p = np.asarray(pos)[idx]
        j = np.clip(np.searchsorted(t, p), 1, len(t) - 1)
        d = np.minimum(np.abs(p - t[j - 1]), np.abs(p - t[j]))
        hit[idx] = d <= win
    return float(hit.mean())


def pick_build(chrom, pos, species):
    if species == "mouse":
        s = tss_share("GRCm38", chrom, pos); return "GRCm38", {"GRCm38": s}
    shares = {b: tss_share(b, chrom, pos) for b in ("GRCh38", "GRCh37")}
    b = max(shares, key=shares.get)
    assert shares[b] > 1.5 * min(shares.values()), f"genome build not separable: {shares}"
    return b, shares


def fragments_head(path, n=2_000_000):
    """midpoints of the first n fragments (any column layout with chrom, start, end first)."""
    chrom, pos = [], []
    with opener(path) as f:
        for line in f:
            if line[0] == "#": continue
            p = line.split("\t", 3)
            chrom.append(p[0]); pos.append((int(p[1]) + int(p[2])) // 2)
            if len(chrom) >= n: break
    return chrom, np.array(pos)


def gene_matrix_from_fragments(frag, barcodes, build, tag):
    """proximal model of the manuscript; returns (AnnData counts, n_fragment Series)."""
    fh5, gh5 = TMP / f"{tag}_frag.h5ad", TMP / f"{tag}_gm.h5ad"
    for p in (fh5, gh5):
        if p.exists(): p.unlink()
    data = snap.pp.import_fragments(frag, chrom_sizes=CHROM_SIZES[build], file=str(fh5), whitelist=list(barcodes),
                                    min_num_fragments=0, sorted_by_barcode=False, n_jobs=N_JOBS)
    obs = list(data.obs_names)
    nfrag = pd.Series(np.asarray(data.obs["n_fragment"][:]), index=obs)
    gm = snap.pp.make_gene_matrix(data, gene_anno=GTF[build], upstream=UPSTREAM, downstream=0,
                                  include_gene_body=True, file=str(gh5))
    A = ad.AnnData(X=sp.csr_matrix(gm.X[:]).astype(np.float32), obs=pd.DataFrame(index=list(gm.obs_names)),
                   var=pd.DataFrame(index=list(gm.var_names)))
    gm.close(); data.close(); fh5.unlink(); gh5.unlink()
    A.var_names_make_unique()
    log(f"  {tag}: imported {len(obs)}/{len(barcodes)} labelled barcodes, n_fragment median {nfrag.median():.0f}")
    return A, nfrag


def peaks_to_genes(peak_chrom, peak_start, peak_end, build):
    """genes x peaks 0/1 matrix: peak overlaps gene body + 2 kb upstream."""
    g = genes(build)
    ws = np.where(g.strand == "+", g.start - UPSTREAM, g.start).clip(0)
    we = np.where(g.strand == "+", g.end, g.end + UPSTREAM)
    pc, ps, pe = np.asarray(peak_chrom), np.asarray(peak_start), np.asarray(peak_end)
    maxlen = int((pe - ps).max())
    gi, pi = [], []
    for c in np.unique(pc):
        pidx = np.where(pc == c)[0]
        order = pidx[np.argsort(ps[pidx])]
        s_sorted = ps[order]
        for k in np.where(g.chrom.values == c)[0]:
            lo = np.searchsorted(s_sorted, ws[k] - maxlen, "left")
            hi = np.searchsorted(s_sorted, we[k], "left")
            cand = order[lo:hi]
            cand = cand[pe[cand] > ws[k]]
            gi.extend([k] * len(cand)); pi.extend(cand)
    M = sp.csr_matrix((np.ones(len(gi), np.float32), (gi, pi)), shape=(len(g), len(pc)))
    keep = np.asarray(M.sum(1)).ravel() > 0
    return M[keep], g.gene.values[keep]


def tier_b(X_cells_by_peaks, peak_chrom, peak_start, peak_end, species, tag):
    mids = (np.asarray(peak_start) + np.asarray(peak_end)) // 2
    build, shares = pick_build(peak_chrom, mids, species)
    log(f"  {tag}: {len(mids)} peaks, build {build} (TSS share {shares})")
    M, gnames = peaks_to_genes(peak_chrom, peak_start, peak_end, build)
    X = sp.csr_matrix(X_cells_by_peaks)
    G = (X @ M.T.tocsc()).tocsr().astype(np.float32)
    cov = np.asarray(X.sum(1)).ravel()
    A = ad.AnnData(X=G, var=pd.DataFrame(index=pd.Index(gnames).astype(str)))
    A.uns.update(tier="B", build=build, tss_share=shares)
    return A, cov


def save(A, name):
    A.obs["label"] = A.obs["label"].astype(str)
    A.obs["sample"] = A.obs["sample"].astype(str)
    A.write_h5ad(OUT / f"{name}.h5ad", compression="gzip")
    n_by = A.obs.label.value_counts()
    log(f"  saved {name}: {A.n_obs} cells x {A.n_vars} genes, {len(n_by)} labels "
        f"({(n_by >= 100).sum()} with >= 100 cells), tier {A.uns['tier']}, build {A.uns['build']}")


# ---------------------------------------------------------------- Tier A
def build_A1():
    """GSE129785 Satpathy 2019, hematopoiesis labels; one fragment file per labelled group."""
    lab = pd.read_csv(RAW / "GSE129785" / "GSE129785_scATAC-Hematopoiesis-All.cell_barcodes.txt.gz", sep="\t")
    parts = []
    files = sorted((RAW / "GSE129785").glob("GSM*_fragments.tsv.gz"))
    chrom, pos = fragments_head(files[0])
    build, shares = pick_build(chrom, pos, "human")
    log(f"A1: build {build} (TSS share {shares}); {len(files)} fragment files")
    for f in files:
        group = f.name.split("_", 1)[1].replace("_fragments.tsv.gz", "")
        m = lab[lab.Group == group]
        assert len(m), f"no labels for {group}"
        A, nfrag = gene_matrix_from_fragments(f, m.Barcodes.values, build, f"A1_{group}")
        mm = m.set_index("Barcodes")
        A.obs["label"] = mm.Clusters.reindex(A.obs_names).values
        A.obs["coverage"] = nfrag.reindex(A.obs_names).values
        A.obs["sample"] = group
        A.obs_names = [f"{group}#{b}" for b in A.obs_names]
        parts.append(A)
    A = ad.concat(parts, join="inner", merge="same")
    A.uns.update(tier="A", build=build, tss_share=shares)
    save(A, "A1_GSE129785_hematopoiesis")


def build_A2():
    """GSE140203 Ma 2020, SHARE-seq mouse skin (late anagen)."""
    lab = pd.read_csv(RAW / "GSE140203" / "GSM4156597_skin_celltype.txt.gz", sep="\t")
    f = RAW / "GSE140203" / "GSM4156597_skin.late.anagen.atac.fragments.bed.gz"
    chrom, pos = fragments_head(f)
    build, shares = pick_build(chrom, pos, "mouse")
    log(f"A2: build {build} (TSS share {shares})")
    # the fragment file writes the same barcodes with commas (R1.52,R2.48,R3.53,P1.05), the label
    # file with dots (R1.52.R2.48.R3.53.P1.05): convert the whitelist, then map back to the labels
    import re
    to_frag = {b: re.sub(r"\.(R\d|P\d)", r",\1", b) for b in lab["atac.bc"]}
    assert len(set(to_frag.values())) == len(to_frag)
    A, nfrag = gene_matrix_from_fragments(f, list(to_frag.values()), build, "A2_skin")
    back = {v: k for k, v in to_frag.items()}
    A.obs_names = [back[b] for b in A.obs_names]; nfrag.index = [back[b] for b in nfrag.index]
    m = lab.set_index("atac.bc")
    A.obs["label"] = m.celltype.reindex(A.obs_names).values
    A.obs["coverage"] = nfrag.reindex(A.obs_names).values
    A.obs["sample"] = "skin_late_anagen"
    A.uns.update(tier="A", build=build, tss_share=shares)
    save(A, "A2_GSE140203_mouse_skin")


# ---------------------------------------------------------------- Tier B
def dense_tsv_peaks_by_cells(path, n_cells, chunk=4000):
    """headerless dense peaks x cells TSV (GSE162170) -> sparse cells x peaks, streamed."""
    blocks, n_rows = [], 0
    for df in pd.read_csv(path, sep="\t", header=None, dtype=np.int32, chunksize=chunk, engine="c"):
        assert df.shape[1] == n_cells, (df.shape, n_cells)
        blocks.append(sp.csr_matrix(df.values)); n_rows += len(df)
        if len(blocks) % 25 == 0: log(f"    {n_rows} peaks read")
    return sp.vstack(blocks).T.tocsr(), n_rows


def build_B1():
    """GSE162170 Trevino 2021, human fetal cortex: 10x scATAC (ATAC-derived clusters) and
    10x multiome ATAC (RNA-derived clusters, the authors' "Multiome RNA" assignment)."""
    d = RAW / "GSE162170"
    # scATAC
    meta = pd.read_csv(d / "GSE162170_atac_cell_metadata.txt.gz", sep="\t")
    pk = pd.read_csv(d / "GSE162170_atac_consensus_peaks.bed.gz", sep="\t", header=None, usecols=[0, 1, 2])
    X, n = dense_tsv_peaks_by_cells(d / "GSE162170_atac_counts.tsv.gz", len(meta))
    assert n == len(pk), (n, len(pk))
    A, cov = tier_b(X, pk[0].values, pk[1].values, pk[2].values, "human", "B1 scATAC")
    A.obs_names = meta["Cell.ID"].astype(str).values
    A.obs["label"] = meta["Iterative.LSI.Clusters"].values
    A.obs["coverage"] = cov
    A.obs["coverage_fragments"] = meta[".CR.cellQC.passed_filters"].values
    A.obs["sample"] = meta["Sample.ID"].values
    save(A, "B1a_GSE162170_fetal_cortex_scATAC")
    # multiome ATAC, labels from the RNA modality
    meta = pd.read_csv(d / "GSE162170_multiome_cell_metadata.txt.gz", sep="\t")
    names = pd.read_csv(d / "GSE162170_multiome_cluster_names.txt.gz", sep="\t")
    rn = names[names.Assay == "Multiome RNA"].set_index("Cluster.ID")["Cluster.Name"]
    pk = pd.read_csv(d / "GSE162170_multiome_atac_consensus_peaks.txt.gz", sep="\t", usecols=["seqnames", "start", "end"])
    X, n = dense_tsv_peaks_by_cells(d / "GSE162170_multiome_atac_counts.tsv.gz", len(meta))
    assert n == len(pk), (n, len(pk))
    A, cov = tier_b(X, pk.seqnames.values, pk.start.values - 1, pk.end.values, "human", "B1 multiome")
    A.obs_names = meta["Cell.ID"].astype(str).values
    cl = meta["seurat_clusters"].astype(str)
    A.obs["label"] = (cl + " " + cl.map(rn).fillna("")).str.strip().values
    A.obs["coverage"] = cov
    A.obs["sample"] = meta["Sample.ID"].values
    save(A, "B1b_GSE162170_fetal_cortex_multiome")


def parse_peaks(names):
    s = pd.Series(names).str.extract(r"^(.+?)[:_-](\d+)[-_](\d+)$")
    assert s.notna().all().all(), names[:3]
    return s[0].values, s[1].astype(int).values, s[2].astype(int).values


def build_B2():
    """GSE165837 Hocker 2021, human adult heart snATAC (merged matrix, authors' clusters)."""
    d = RAW / "GSE165837"
    with gzip.open(d / "GSE165837_CARE_ATAC_merged_matrix.mtx.gz", "rb") as f:
        M = sio.mmread(f)
    feats = pd.read_csv(d / "GSE165837_CARE_ATAC_merged_features.txt.gz", header=None)[0].values
    bcs = pd.read_csv(d / "GSE165837_CARE_ATAC_merged_barcodes.txt.gz", header=None)[0].astype(str).values
    assert M.shape == (len(feats), len(bcs)), (M.shape, len(feats), len(bcs))
    lab = pd.read_csv(d / "GSE165837_CARE_ATAC_merged_umap_cluster_labels.tsv.gz", sep="\t").set_index("Sample+Barcode")
    keep = np.isin(bcs, lab.index)
    X = sp.csr_matrix(M).T.tocsr()[keep]
    bcs = bcs[keep]
    c, s, e = parse_peaks(feats)
    A, cov = tier_b(X, c, s, e, "human", "B2 heart")
    A.obs_names = bcs
    A.obs["label"] = lab.Cluster.reindex(bcs).values
    A.obs["coverage"] = cov
    A.obs["coverage_fragments"] = lab.Num_fragments.reindex(bcs).values
    A.obs["sample"] = pd.Series(bcs).str.split("+").str[0].values
    save(A, "B2_GSE165837_adult_heart")


def build_B3():
    """GSE149683 Domcke 2020, sci-ATAC-seq3 fetal tissues (objects < 1 GB), authors' cell types.
    The deposited objects hold integer gene-level ATAC counts (34 051 GENCODE genes, assay "RNA"),
    not peak counts, so they are used as deposited without a peak-to-gene step (found on reading
    the files, before any result; logged in PLAN.md)."""
    d = RAW / "GSE149683"; ex = RAW / "exported"
    meta = pd.read_csv(d / "GSE149683_Metadata_of_high_quality_cells_after_doublet_filtering.txt.gz", sep="\t",
                       usecols=["cell", "tissue", "donor_id", "total_deduplicated", "cell_type"]).set_index("cell")
    for t in ("GSM4508940_spleen", "GSM4508929_cerebellum", "GSM4508941_stomach", "GSM4508938_pancreas"):
        with open(ex / f"{t}.counts.mtx", "rb") as f:
            M = sio.mmread(f)
        feats = (ex / f"{t}.features.txt").read_text().split()
        cells = np.array((ex / f"{t}.cells.txt").read_text().split())
        assert M.shape == (len(feats), len(cells)), (M.shape, len(feats), len(cells))
        keep = np.isin(cells, meta.index)
        X = sp.csr_matrix(M).T.tocsr()[keep].astype(np.float32); cells = cells[keep]
        tissue = t.split("_", 1)[1]
        A = ad.AnnData(X=X, var=pd.DataFrame(index=pd.Index(feats).astype(str)))
        A.var_names_make_unique()
        A.uns.update(tier="B", build="deposited gene counts", tss_share={})
        cov = np.asarray(X.sum(1)).ravel()
        m = meta.reindex(cells)
        A.obs_names = cells
        A.obs["label"] = m.cell_type.values
        A.obs["coverage"] = cov
        A.obs["coverage_fragments"] = m.total_deduplicated.values
        A.obs["sample"] = m.donor_id.astype(str).values
        log(f"  B3 {tissue}: {keep.sum()}/{len(keep)} cells in the post-doublet metadata")
        save(A, f"B3_GSE149683_fetal_{tissue}")


if __name__ == "__main__":
    for key in sys.argv[1:]:
        log(f"== {key}")
        globals()[f"build_{key}"]()
