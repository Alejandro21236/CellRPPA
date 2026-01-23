############################################################
# GO / KEGG enrichment + “wheel” plots for DDR & Apoptosis
# Purely based on protein->gene symbols (no expression)
# Windows-friendly. Uses clusterProfiler + enrichplot.
############################################################

# ---- 0) Install (run once) ----
# install.packages(c("ggplot2", "dplyr", "tibble", "stringr"))
# if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
# BiocManager::install(c("clusterProfiler", "enrichplot", "org.Hs.eg.db", "DOSE"))
# Optional (nicer circular networks):
# install.packages("ggraph")
# install.packages("igraph")

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(org.Hs.eg.db)
  library(ggplot2)
  library(dplyr)
  library(tibble)
  library(stringr)
})

# ---- 1) Gene lists (mapped from RPPA targets) ----
genesets <- list(
  DDR = c("ATM", "CHEK2", "H2AX", "TP53BP1", "TP53"),
  Apoptosis = c("BCL2", "BAX", "CASP7", "CASP3", "XIAP")
)

# ---- 2) Output dir ----
out_dir <- "GO_KEGG_DDR_Apoptosis"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 3) Helper: enrich + plots ----
run_enrichments <- function(gs_name, gene_symbols, out_dir,
                            p_cut = 0.10, q_cut = 0.20,
                            top_n = 10) {

  message("\n==============================")
  message("Gene set: ", gs_name)
  message("Genes: ", paste(gene_symbols, collapse = ", "))

  # Convert SYMBOL -> ENTREZID (required by KEGG; GO can do SYMBOL too, but keep consistent)
  eg <- bitr(gene_symbols,
             fromType = "SYMBOL",
             toType = "ENTREZID",
             OrgDb = org.Hs.eg.db)

  if (is.null(eg) || nrow(eg) == 0) stop("No genes mapped to ENTREZID for ", gs_name)

  # Keep unique Entrez IDs
  eg <- eg %>% distinct(ENTREZID, .keep_all = TRUE)

  # Save mapping
  write.csv(eg, file.path(out_dir, paste0(gs_name, "_symbol_to_entrez.csv")), row.names = FALSE)

  entrez <- eg$ENTREZID

  # -------- GO (BP) --------
  ego_bp <- enrichGO(
    gene          = entrez,
    OrgDb         = org.Hs.eg.db,
    keyType       = "ENTREZID",
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = p_cut,
    qvalueCutoff  = q_cut,
    readable      = TRUE
  )

  # -------- GO (MF) --------
  ego_mf <- enrichGO(
    gene          = entrez,
    OrgDb         = org.Hs.eg.db,
    keyType       = "ENTREZID",
    ont           = "MF",
    pAdjustMethod = "BH",
    pvalueCutoff  = p_cut,
    qvalueCutoff  = q_cut,
    readable      = TRUE
  )

  # -------- GO (CC) --------
  ego_cc <- enrichGO(
    gene          = entrez,
    OrgDb         = org.Hs.eg.db,
    keyType       = "ENTREZID",
    ont           = "CC",
    pAdjustMethod = "BH",
    pvalueCutoff  = p_cut,
    qvalueCutoff  = q_cut,
    readable      = TRUE
  )

  # -------- KEGG --------
  ekegg <- enrichKEGG(
    gene          = entrez,
    organism      = "hsa",
    pAdjustMethod = "BH",
    pvalueCutoff  = p_cut
  )

  # Convert KEGG Entrez IDs back to symbols for readability
  if (!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
    ekegg <- setReadable(ekegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  }

  # Save tables (even if empty)
  write.csv(as.data.frame(ego_bp), file.path(out_dir, paste0(gs_name, "_GO_BP.csv")), row.names = FALSE)
  write.csv(as.data.frame(ego_mf), file.path(out_dir, paste0(gs_name, "_GO_MF.csv")), row.names = FALSE)
  write.csv(as.data.frame(ego_cc), file.path(out_dir, paste0(gs_name, "_GO_CC.csv")), row.names = FALSE)
  write.csv(as.data.frame(ekegg),  file.path(out_dir, paste0(gs_name, "_KEGG.csv")), row.names = FALSE)

  # Convenience function to safely plot only if results exist
  save_plot <- function(p, filename, w=8, h=6) {
    ggsave(filename, plot = p, width = w, height = h, dpi = 300)
  }

  # -------- Dotplots (small + readable) --------
  if (!is.null(ego_bp) && nrow(as.data.frame(ego_bp)) > 0) {
    p <- dotplot(ego_bp, showCategory = top_n) +
      ggtitle(paste0(gs_name, " — GO BP")) +
      theme(plot.title = element_text(face="bold"))
    save_plot(p, file.path(out_dir, paste0(gs_name, "_GO_BP_dotplot.png")))
  }

  if (!is.null(ego_mf) && nrow(as.data.frame(ego_mf)) > 0) {
    p <- dotplot(ego_mf, showCategory = top_n) +
      ggtitle(paste0(gs_name, " — GO MF")) +
      theme(plot.title = element_text(face="bold"))
    save_plot(p, file.path(out_dir, paste0(gs_name, "_GO_MF_dotplot.png")))
  }

  if (!is.null(ego_cc) && nrow(as.data.frame(ego_cc)) > 0) {
    p <- dotplot(ego_cc, showCategory = top_n) +
      ggtitle(paste0(gs_name, " — GO CC")) +
      theme(plot.title = element_text(face="bold"))
    save_plot(p, file.path(out_dir, paste0(gs_name, "_GO_CC_dotplot.png")))
  }

  if (!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
    p <- dotplot(ekegg, showCategory = top_n) +
      ggtitle(paste0(gs_name, " — KEGG")) +
      theme(plot.title = element_text(face="bold"))
    save_plot(p, file.path(out_dir, paste0(gs_name, "_KEGG_dotplot.png")))
  }

  # -------- “Wheel graphs” / circular networks --------
  # Option A: official enrichplot cnetplot (good + fast)
  # Note: with only 5 genes, set showCategory small and relax cutoffs above.
  if (!is.null(ego_bp) && nrow(as.data.frame(ego_bp)) > 0) {
    # pick top terms
    p <- cnetplot(
      ego_bp,
      showCategory = min(top_n, nrow(as.data.frame(ego_bp))),
      circular = TRUE,
      colorEdge = TRUE
    ) + ggtitle(paste0(gs_name, " — GO BP (cnet, circular)"))
    save_plot(p, file.path(out_dir, paste0(gs_name, "_GO_BP_cnet_circular.png")), w=9, h=9)
  }

  if (!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
    p <- cnetplot(
      ekegg,
      showCategory = min(top_n, nrow(as.data.frame(ekegg))),
      circular = TRUE,
      colorEdge = TRUE
    ) + ggtitle(paste0(gs_name, " — KEGG (cnet, circular)"))
    save_plot(p, file.path(out_dir, paste0(gs_name, "_KEGG_cnet_circular.png")), w=9, h=9)
  }

  # Option B: “gene wheel only” (purely proteins/genes, no enrichment)
  # A simple circular layout of the 5 genes for a clean panel.
  gene_df <- data.frame(gene = gene_symbols)
  gene_df$angle <- seq(0, 2*pi, length.out = nrow(gene_df) + 1)[- (nrow(gene_df) + 1)]
  gene_df$x <- cos(gene_df$angle)
  gene_df$y <- sin(gene_df$angle)

  p_gene_wheel <- ggplot(gene_df, aes(x, y)) +
    geom_point(size = 4) +
    geom_text(aes(label = gene), nudge_y = 0.12, size = 4) +
    coord_equal() +
    theme_void() +
    ggtitle(paste0(gs_name, " — Gene wheel (inputs only)")) +
    theme(plot.title = element_text(face="bold", hjust = 0.5))
  save_plot(p_gene_wheel, file.path(out_dir, paste0(gs_name, "_gene_wheel.png")), w=7, h=7)

  invisible(list(GO_BP = ego_bp, GO_MF = ego_mf, GO_CC = ego_cc, KEGG = ekegg))
}

# ---- 4) Run for DDR and Apoptosis ----
res <- lapply(names(genesets), function(nm) {
  run_enrichments(nm, genesets[[nm]], out_dir = out_dir,
                  p_cut = 0.10, q_cut = 0.20, top_n = 10)
})
names(res) <- names(genesets)

message("\n[Done] Outputs written to: ", normalizePath(out_dir))
