# R2-5 follow-up: dose contrasts WITHIN each lineage (limma, same preprocessing as the main model)
library(limma)
f <- "D:/openclaw-autoclaw/workspace/.openclaw/tmp/pfos_verify/data/GSE287960_testis_normExpr_DESeq2.tsv.gz"
dat <- read.delim(gzfile(f), check.names = FALSE)
smp <- colnames(dat)[3:20]
lin <- ifelse(substr(smp, 1, 3) == "TBR", "BPA", "Control")
dose <- substr(smp, 5, 5)
mat <- as.matrix(dat[, 3:20]); rownames(mat) <- dat$ENSEMBL_GeneID
y <- log2(mat + 1)

out <- list()
for (lg in c("Control", "BPA")) {
  idx <- which(lin == lg)
  yy <- y[, idx]; dd <- factor(dose[idx], levels = c("A", "B", "C"))
  fit <- eBayes(lmFit(yy, model.matrix(~ dd)), trend = TRUE)
  for (co in c("ddB", "ddC")) {
    r <- topTable(fit, coef = co, number = Inf, sort.by = "P")
    r$ENSEMBL <- rownames(r)
    cat(sprintf("%-8s %s vs A: nominal<0.05 = %d (%.1f%%) | q<0.05 = %d | min q = %.3g\n",
                lg, substr(co, 3, 3), sum(r$P.Value < 0.05), 100 * mean(r$P.Value < 0.05),
                sum(r$adj.P.Val < 0.05), min(r$adj.P.Val)))
    out[[paste(lg, co, sep = "_")]] <- r
  }
}
saveRDS(out, "C:/Users/Administrator/Desktop/PFOS_revision_2026-12/medaka_lineage_limma.rds")
write.csv(do.call(rbind, lapply(names(out), function(n) data.frame(set = n, out[[n]]))),
          "C:/Users/Administrator/Desktop/PFOS_revision_2026-12/medaka_lineage_stratified_limma.csv", row.names = FALSE)
