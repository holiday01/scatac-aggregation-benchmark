# Export the counts of a deposited Seurat object (GSE149683, Domcke et al. 2020) to Matrix Market
# so that 01_build_survey.py can read them without R.
# Run:  Rscript 03_export_seurat.R <in.seurat.RDS.gz> <out_prefix>
# Out:  <out_prefix>.counts.mtx (features x cells), .features.txt, .cells.txt, .meta.csv
args <- commandArgs(TRUE)
suppressMessages({ library(SeuratObject); library(Matrix) })
tmp <- tempfile(fileext = ".rds")
system2("bash", c("-c", shQuote(sprintf("zcat %s > %s", args[1], tmp))))
obj <- tryCatch(readRDS(tmp), error = function(e) readRDS(gzfile(args[1])))
unlink(tmp)
assay <- DefaultAssay(obj)
a <- obj@assays[[assay]]
cat(sprintf("object class %s, assay class %s, version %s\n", class(obj)[1], class(a)[1],
            tryCatch(as.character(obj@version), error = function(e) "?")))
# deposited objects predate Seurat v5: read the counts slot directly (GetAssayData(slot=) is defunct)
X <- if ("counts" %in% methods::slotNames(a)) methods::slot(a, "counts") else LayerData(obj, assay = assay, layer = "counts")
X <- as(X, "CsparseMatrix")
cat(sprintf("assay %s: %d features x %d cells, %d non-zero\n", assay, nrow(X), ncol(X), length(X@x)))
writeMM(X, paste0(args[2], ".counts.mtx"))
writeLines(rownames(X), paste0(args[2], ".features.txt"))
writeLines(colnames(X), paste0(args[2], ".cells.txt"))
write.csv(obj@meta.data, paste0(args[2], ".meta.csv"))
