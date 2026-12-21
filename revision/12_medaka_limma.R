# medaka reanalysis with the full design (lineage + dose) -- limma on log2 DESeq2-normalised values
# NOTE: GEO GSE287960 provides only DESeq2-normalised values (no raw counts).
library(limma)

OUT <- "C:/Users/Administrator/Desktop/PFOS_revision_2026-12/"
f <- "D:/openclaw-autoclaw/workspace/.openclaw/tmp/pfos_verify/data/GSE287960_testis_normExpr_DESeq2.tsv.gz"
dat <- read.delim(gzfile(f), check.names = FALSE)
smp <- colnames(dat)[3:20]
cat("samples:", length(smp), "\n"); print(smp)

lin <- factor(ifelse(substr(smp, 1, 3) == "TBR", "BPA", "Control"), levels = c("Control", "BPA"))
dose <- factor(substr(smp, 5, 5), levels = c("A", "B", "C"))   # A=0, B=0.002, C=0.02 mg/L
print(table(lin, dose))

mat <- as.matrix(dat[, 3:20]); rownames(mat) <- dat$ENSEMBL_GeneID
keep <- rowMeans(mat) >= 10
cat("genes: total", nrow(mat), "| mean normalised count >= 10:", sum(keep), "\n")
y <- log2(mat + 1)

design <- model.matrix(~ lin + dose)
cat("\ncolnames design:", colnames(design), "\n")
fit <- lmFit(y, design)
fit <- eBayes(fit, trend = TRUE)

doseCoef <- grep("^dose", colnames(design))
resDose <- topTable(fit, coef = doseCoef, number = Inf, sort.by = "F", adjust.method = "BH")
resDose$ENSEMBL <- rownames(resDose); resDose$gene_name <- dat$gene_name[match(resDose$ENSEMBL, dat$ENSEMBL_GeneID)]
cat("\n== dose F-test (any dose effect) across", nrow(resDose), "genes ==\n")
print(table(resDose$adj.P.Val < 0.05))
cat("top 10:\n"); print(head(resDose[, c("gene_name", "F", "P.Value", "adj.P.Val")], 10))

cm <- makeContrasts(doseCvsA = doseC, doseBvsA = doseB,
                    exposedVs0 = (doseB + doseC) / 2, levels = design)
fit2 <- contrasts.fit(lmFit(y, design), cm)
fit2 <- eBayes(fit2, trend = TRUE)
tabs <- list(); for (cn in colnames(cm)) {
  r <- topTable(fit2, coef = cn, number = Inf, sort.by = "P", adjust.method = "BH")
  r$ENSEMBL <- rownames(r); r$gene_name <- dat$gene_name[match(r$ENSEMBL, dat$ENSEMBL_GENEID)]
  cat("\n==", cn, ": adj.P<0.05 =", sum(r$adj.P.Val < 0.05), "| P<0.05 =", sum(r$P.Value < 0.05), "==\n")
  print(head(r[, c("gene_name", "logFC", "P.Value", "adj.P.Val")], 8))
  write.csv(r, paste0(OUT, "medaka_limma_", cn, ".csv"), row.names = FALSE)
  tabs[[cn]] <- r
}

# interaction model (lineage x dose)
design2 <- model.matrix(~ lin * dose)
fit3 <- eBayes(lmFit(y, design2), trend = TRUE)
intCoef <- grep(":", colnames(design2))
r3 <- topTable(fit3, coef = intCoef, number = Inf, sort.by = "F", adjust.method = "BH")
cat("\n== interaction (lineage x dose): adj.P<0.05 =", sum(r3$adj.P.Val < 0.05), "==\n")

# genes of interest
gi <- c("rec8b", "gapdhs", "cox6b2", "DNAH10", "map3k5", "osbp2", "ace", "cxxc1b", "park7", "dnah1")
rows <- list()
for (g in gi) {
  i <- which(dat$gene_name == g)
  if (length(i) == 0) { rows[[length(rows)+1]] <- data.frame(gene=g, ENSEMBL=NA, doseF=NA, doseF_adjP=NA, dB_lfc=NA, dB_adjP=NA, dC_lfc=NA, dC_adjP=NA, exp_lfc=NA, exp_adjP=NA); next }
  e <- dat$ENSEMBL_GeneID[i[1]]
  rows[[length(rows)+1]] <- data.frame(gene=g, ENSEMBL=e,
    doseF=resDose[e,"F"], doseF_adjP=resDose[e,"adj.P.Val"],
    dB_lfc=tabs$doseBvsA[e,"logFC"], dB_adjP=tabs$doseBvsA[e,"adj.P.Val"],
    dC_lfc=tabs$doseCvsA[e,"logFC"], dC_adjP=tabs$doseCvsA[e,"adj.P.Val"],
    exp_lfc=tabs$exposedVs0[e,"logFC"], exp_adjP=tabs$exposedVs0[e,"adj.P.Val"])
}
gt <- do.call(rbind, rows)
write.csv(gt, paste0(OUT, "medaka_goi_limma.csv"), row.names = FALSE)
cat("\n== genes of interest ==\n"); print(gt, row.names=FALSE)
