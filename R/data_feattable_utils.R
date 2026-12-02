#' Get Significant Genes from Analysis
#'
#' This function retrieves significant genes from the DE analysis based on the specified parameters.
#'
#' @param dataName A character string specifying the name of the dataset.
#' @param res.nm A character string specifying the name of the output result table
#' @param p.lvl The significance threshold for p-values.
#' @param fc.lvl The fold change threshold.
#' @param inx The index for comparison (e.g., in case of multiple comparisons).
#'
#' @return A list of information including the filename, significant gene details, and counts.
#'
#' @author Guangyan Zhou \email{guangyan.zhou@mail.mcgill.ca}
#' @details Additional details about the function, if needed.
#'
#' @examples
#' \dontrun{
#' GetSigGenes(dataName = "MyData", res.nm = "result_A", p.lvl = 0.05,
#'             fc.lvl = 1, inx = 1)
#' }
#'
#' @export
#' @license MIT License
#'
GetSigGenes <-function(dataName="", res.nm="nm", p.lvl=0.05, fc.lvl=1, inx=1, FDR = "true"){
  paramSet <- readSet(paramSet, "paramSet");
  msgSet <- readSet(msgSet, "msgSet");
  analSet <- readSet(analSet, "analSet");
  dataSet <- readDataset(dataName);

  # de.method can be absent when a workflow reaches result extraction without
  # SetupDesignMatrix (dose-response jumps normalization -> Williams trend DE).
  # The == comparisons below would then fail with "argument is of length zero".
  # Mirrors the same default applied in PerformDEAnal.
  if (is.null(dataSet$de.method) || length(dataSet$de.method) == 0L || !nzchar(dataSet$de.method)) {
    dataSet$de.method <- "limma"
  }

  paramSet$use.fdr <- as.logical(FDR);
  total <- nrow(dataSet$comp.res);
  resTable <- dataSet$comp.res;
  filename <- dataSet$filename;
  if(is.null(dataSet$fc.lvl)){
      dataSet$fc.lvl <- 0;
  }
  filename <- paste(filename, "_", res.nm, "_fc_" , dataSet$fc.lvl, ".csv", sep="");
  current.msg <- "";
  
  if (is.null(resTable)) {
    # nothing was compared: the function went on and stopped further down on the missing table with "argument is of length zero"
    stop("No differential expression result: run the differential analysis first.");
  }
  if (nrow(resTable) == 0){
    msgSet$current.msg <- paste(msgSet$current.msg, "No significant genes were identified using the given design and cutoff."); 
  }
  # now rank by logFC, note, the logFC for each comparisons 
  # are returned in resTable before the AveExpr columns 
  # for two-class, only one column, multiple columns can be involved
  # for > comparisons - in this case, use the largest logFC among all comparisons
  # further filter by logFC
  # Guard: comp.res.list may be NULL for dose-response / multi-group ANOVA
  # designs that store a single result in comp.res rather than a pairwise list.
  # When the design is "default" (multi-group ANOVA) AND
  # .perform_limma_edger produced an omnibus F-test result, route
  # GetSigGenes through that result so the displayed # of Significant
  # Genes reflects the overall F-test instead of an arbitrary pairwise
  # contrast (comp.res.list[[inx=1]] used to win even for true ANOVA
  # designs). Pairwise results remain available in comp.res.list for
  # drill-down. For "custom" / "reference" / "nested" / "time" the
  # per-contrast list is still the right view, so they're unchanged.
  # Multi-group "default" designs surface the overall test (limma F-test, edgeR/
  # DESeq2 LRT) as comp.res; route significance through it for all methods.
  use.omnibus <- identical(dataSet$comp.type, "default") &&
                 !is.null(dataSet$comp.res.omnibus)
  has.list <- !is.null(dataSet$comp.res.list) && length(dataSet$comp.res.list) >= inx;
  # active.comp.nm is the pointer the plotting functions
  # read to decide which pairwise contrast a directional view (volcano, heatmap, ridgeline)
  # draws and titles. ProteoAnalystR's twin function (GetSigfeatures) already sets it in both
  # the omnibus and non-omnibus branches below; this file never did, so every one of those
  # readers fell back to comp.res.list[[1]] — the FIRST pairwise contrast in raw factor-level
  # order — regardless of which pair `inx` here
  # actually resolved for the user's requested comparison. The DE fit itself was already
  # correct (comp.res.list holds every pairwise contrast, correctly computed); only the
  # "this is the one to show" pointer was missing. Live: requesting "T2D vs ND" on a 3-level
  # factor correctly resolved inx to that pair, but every downstream figure/table showed
  # "T3D-T2D" (array index 1) instead, because this pointer was never written.
  if (dataSet$de.method=="deseq2"){
    if (use.omnibus) {
      if (has.list) dataSet$active.comp.nm <- names(dataSet$comp.res.list)[inx];
      dataSet$comp.res <- dataSet$comp.res.omnibus; resTable <- dataSet$comp.res;
    } else if (has.list) {
      dataSet$comp.res <- dataSet$comp.res.list[[inx]]; resTable <- dataSet$comp.res;
      dataSet$active.comp.nm <- names(dataSet$comp.res.list)[inx];
    }
    hit.inx <- which(colnames(resTable) == "baseMean");
   } else if (dataSet$de.method=="limma" || dataSet$de.method=="wtt" ){
    hit.inx <- match("AveExpr", colnames(resTable));
    if (use.omnibus) {
      if (has.list) dataSet$active.comp.nm <- names(dataSet$comp.res.list)[inx];
      dataSet$comp.res <- dataSet$comp.res.omnibus
      resTable <- dataSet$comp.res
      hit.inx <- match("AveExpr", colnames(resTable))
    } else if (has.list) {
      dataSet$comp.res <- dataSet$comp.res.list[[inx]]; resTable <- dataSet$comp.res;
      dataSet$active.comp.nm <- names(dataSet$comp.res.list)[inx];
    }

    if (is.na(hit.inx) && dataSet$de.method == "wtt") {
      ave.expr <- rowMeans(
        dataSet$data.norm[rownames(resTable), , drop = FALSE],
        na.rm = TRUE)
      resTable$AveExpr <- ave.expr
      hit.inx <- match("AveExpr", colnames(resTable))
      dataSet$comp.res <- resTable
      if (has.list) dataSet$comp.res.list[[inx]] <- resTable
    }
  } else {
    if (use.omnibus) {
      if (has.list) dataSet$active.comp.nm <- names(dataSet$comp.res.list)[inx];
      dataSet$comp.res <- dataSet$comp.res.omnibus; resTable <- dataSet$comp.res;
    } else if (has.list) {
      dataSet$comp.res <- dataSet$comp.res.list[[inx]]; resTable <- dataSet$comp.res;
      dataSet$active.comp.nm <- names(dataSet$comp.res.list)[inx];
    }
    hit.inx <- which(colnames(resTable) == "logCPM");
  }

  if(length(hit.inx) == 0){
    hit.inx <- 1;
  }

  resTable <- resTable[!is.na(resTable[,1]),]
  orig.resTable <- resTable;
  # select based on p-value
  if(FDR == "true"){
      hit.inx.p <- resTable$adj.P.Val <= p.lvl; 
  } else {
      hit.inx.p <- resTable$P.Value <= p.lvl; 
  } 
  
  resTable<-resTable[hit.inx.p,];
  
  if (is.na(hit.inx) || hit.inx < 2) {
    maxFC.inx <- 1
  } else {
    maxFC.inx <- hit.inx - 1
  }

  if (ncol(resTable) == 0) {
    logfc.mat <- matrix(0, nrow = nrow(resTable), ncol = 1,
                        dimnames = list(rownames(resTable), "logFC"))
  } else {
    cols_to_take <- seq_len(min(maxFC.inx, ncol(resTable)))
    logfc.mat <- resTable[, cols_to_take, drop = FALSE];
  }
  if(paramSet$oneDataAnalType == "dose" || use.omnibus){
    # Dose-response AND multi-group ANOVA omnibus both have multiple
    # logFC columns. The biologically-meaningful effect-size filter is
    # "at least ONE pairwise contrast has |logFC| >= fc.lvl" — apply max
    # across columns. fc.lvl=0 still passes everything (max(abs(.)) >= 0).
    pos.mat <- abs(logfc.mat);
    fc.vec <- apply(pos.mat, 1, max);
    hit.inx.fc <- fc.vec >= fc.lvl;
    resTable <- resTable[hit.inx.fc,];
  } else if (dataSet$de.method=="deseq2" || dataSet$de.method=="edger" || dataSet$de.method=="limma" || dataSet$de.method=="wtt"){
    pos.mat <- abs(logfc.mat);
    fc.vec <- pos.mat[,1];
    hit.inx.fc <- fc.vec >= fc.lvl;
    resTable <- resTable[hit.inx.fc,];
  }else {
    pos.mat <- abs(logfc.mat[,inx]);
    fc.vec <- pos.mat;
    hit.inx.fc <- fc.vec >= fc.lvl;
    resTable <- resTable[hit.inx.fc,];
  }
  
  if (nrow(resTable) == 0){
    msgSet$current.msg <- paste(msgSet$current.msg, "No significant genes were identified using the given design and cutoff.");
  }
  
  ### Note, rowname of resTable must be entrez ID
  # calculate differently if dose-response
  de.Num <- nrow(resTable);

  non.de.Num <- nrow(dataSet$data.norm) - de.Num;
  
  # may need to update data, class and meta.info
  data <- dataSet$data.norm;
  cls <- dataSet$cls; 
  meta.info <- dataSet$meta.info;
  grp.nms <- levels(cls);
  
  hit.inx <- cls %in% grp.nms;
  if (sum(hit.inx) < length(hit.inx)){
    msgSet$current.msg <- paste(msgSet$current.msg, "Only groups selected for comparisons: ", paste(grp.nms, collapse=", "), "are included.");
    cls <- factor(cls[hit.inx]);
    cls.lvls <- levels(cls);
    data <- data[,hit.inx];
    meta.info <- dataSet$meta.info[hit.inx,];
  }
  ov_qs_save(data, file="data.stat.qs");
if (has.list) {
  if ("logFC" %in% colnames(dataSet$comp.res)) {
    o <- with(dataSet$comp.res, order(P.Value, -abs(logFC), na.last = TRUE))
  } else {
    o <- order(dataSet$comp.res$P.Value, na.last = TRUE)
  }
  dataSet$comp.res <- dataSet$comp.res[o, , drop = FALSE]
  dataSet$comp.res <- dataSet$comp.res[
                        !(rownames(dataSet$comp.res) %in% rownames(resTable)), ]
  dataSet$comp.res <- rbind(resTable, dataSet$comp.res)
}
  
  
  dataSet$sig.mat <- resTable;
  
  if (isTRUE(dataSet$annotated)){ # annotated to entrez
    anot.id <- rownames(dataSet$comp.res);
    gene.anot <- doEntrezIDAnot(anot.id, paramSet$data.org, paramSet$data.idType)
    fast.write(cbind(EntrezID=anot.id, signif (dataSet$comp.res,5), Symbols = gene.anot$symbol,  Name=gene.anot$name), row.names=F, file=filename);
  } else if (file.exists("annotation.qs")){ # annotation information available
    anot.id <- ov_qs_read("annotation.qs");
    feature.vec <- rownames(dataSet$comp.res);
    entrez.vec <- anot.id[feature.vec];
    gene.anot <- doEntrezIDAnot(entrez.vec, paramSet$data.org, paramSet$data.idType);
    fast.write(cbind(signif (dataSet$comp.res,5), EntrezID=entrez.vec, Symbols = gene.anot$symbol,  Name=gene.anot$name), row.names=F, file=filename);
    rownames(gene.anot) <- feature.vec;
  } else {
    gene.anot <- NULL;
    fast.write(signif(resTable,5), file=filename);
  }
  if(is.null(gene.anot)){
    analSet$comp.genes.symbols <- .keyByRow(rownames(dataSet$comp.res), rownames(dataSet$comp.res)); # use the id provided
  }else{
    analSet$comp.genes.symbols <- .keyByRow(gene.anot$symbol, rownames(dataSet$comp.res));
  }
  dataSet$cls.stat <- cls;
  dataSet$meta.stat <- meta.info;
  
  # now do protein mapping for network only applicable for annotated
  
  gene <- rownames(resTable);
  
  logFC <- unname(logfc.mat[rownames(resTable), 1]);   # by name: logfc.mat still holds the rows the fold-change cut removed
  geneList <- paste(gene, logFC, collapse="\n");
  # paramSet$selectedFactorInx is a PERSISTED global (last written by whichever caller
  # resolved a "comparison of interest" index, e.g. PerformDeMethodWinner) — it points into
  # comp.res.list, not into logfc.mat, which only ever has as many columns as maxFC.inx
  # allows (always 1 for an omnibus/multi-group result, see the use.omnibus branch above).
  # Indexing logfc.mat with the raw global crashed ("undefined columns selected") the first
  # time a picked comparison actually resolved to anything other than column 1 — this was
  # always latent, just never exercised before every caller of this "second GetSigGenes
  # call" path happened to leave selectedFactorInx at its default of 1.
  updown.inx <- min(max(1, paramSet$selectedFactorInx), ncol(logfc.mat));
  up <- nrow(resTable[which(logfc.mat[,updown.inx]> fc.lvl),])
  down <- nrow(resTable[which(logfc.mat[,updown.inx]< -fc.lvl),])
  saveSet(msgSet, "msgSet");
  
  data.norm <- dataSet$data.norm
  colnames(data.norm) <- NULL
  lst <- list(colnames(dataSet$data.norm),data.norm, dataSet$meta.info, dataSet$comp.res, rownames(data.norm), org=paramSet$data.org)
  # OPTIMIZED: Use jsonlite::write_json instead of rjson + sink/cat
  jsonlite::write_json(lst, "ExpressAnalyst_matrix.json", auto_unbox = TRUE, pretty = FALSE);

        if (dataSet$de.method %in% c("deseq2", "edger", "limma", "wtt")) {

  significant_gene_table <- list()    # holds one data-frame per comparison

  # Preserve the upstream resTable across the per-contrast loop below.
  # The loop reassigns `resTable` on every iteration (line ~224), so by
  # the time we exit it `resTable` is the LAST iteration's data — a
  # single-contrast topTable. Downstream code (line ~381+ "ensure the sig
  # block (resTable) itself is ordered" and line ~397
  # `dataSet$comp.res <- rbind(resTable, other)`) then sees that stale
  # single-contrast table, NOT the omnibus-filtered resTable set by my
  # use.omnibus override in the limma branch above. Consequence:
  # dataSet$comp.res after line 397 carries single-contrast columns
  # (logFC, t, P.Value, adj.P.Val, B) even when comp.type=="default",
  # ExportFeatureTableArrow writes those into the Arrow file, and the
  # ResultView table + Volcano.Anal display per-contrast results
  # instead of the omnibus F-test. Save before / restore after.
  resTable_before_loop <- resTable

  for (inx in seq_along(dataSet$comp.res.list)) {

    resTable <- dataSet$comp.res.list[[inx]]

    resTable <- resTable[!is.na(resTable[, 1]), ]

    deg.pass <- if (FDR == "true")  resTable$adj.P.Val <= p.lvl
                else                resTable$P.Value   <= p.lvl

    lfc.pass <- abs(resTable[ , "logFC"]) >= fc.lvl

    all_pass <- deg.pass & lfc.pass
    if (!any(all_pass)) {                            # nothing passed
      significant_gene_table[[inx]] <- data.frame() # keep list length constant
      next
    }

    sig <- resTable[all_pass, ]
    sig$GeneID      <- rownames(sig)                # preserve raw ID
    sig$Comparison  <- names(dataSet$comp.res.list)[[inx]]

    res.anot <- doEntrezIDAnot(sig$GeneID,
                               paramSet$data.org,
                               paramSet$data.idType)
    sig$Symbol <- res.anot$symbol
    sig$Name   <- res.anot$name

    significant_gene_table[[inx]] <- sig
  }

  final_table <- do.call(rbind, significant_gene_table)  # may have duplicates

  output_file <- paste0(dataName, "_logFC_",format(as.numeric(fc.lvl), digits = 2, nsmall = 0, trim = TRUE, scientific = FALSE),
                        "_Significant_Genes.csv")

  if (nrow(final_table) > 0) {
    write.csv(final_table[ , setdiff(names(final_table), "GeneID")],
              file = output_file, row.names = FALSE)

    all_significant_genes <- unique(final_table$GeneID)  # de-duplicate here
    de.Num.total          <- length(all_significant_genes)

    #message("Significant genes table exported to: ", output_file)
  } else {
    de.Num.total <- 0
    #message("No significant genes identified to export.")
  }

  ## ---------- bookkeeping -----------------------------------------------
  if (de.Num.total == 0) {
    msgSet$current.msg <- paste(
      msgSet$current.msg,
      "No significant genes were identified using the given design and cutoff."
    )
  }
  analSet$sig.gene.count.total <- de.Num.total


    ## 2) Build & write the binary 0/1 incidence table (one row per gene)
    comp_list  <- dataSet$comp.res.list
    comp_names <- names(comp_list)
    use_fdr    <- (FDR == "true") || isTRUE(FDR)

    # collect DE gene sets per comparison
    pass_sets <- vector("list", length(comp_list))
    names(pass_sets) <- comp_names
    for (i in seq_along(comp_list)) {
      rt <- comp_list[[i]]
      if (is.null(rt) || nrow(rt) == 0) { pass_sets[[i]] <- character(0); next }

      pcol <- if (use_fdr && "adj.P.Val" %in% names(rt)) "adj.P.Val" else "P.Value"
      lfc_col <- if ("logFC" %in% names(rt)) "logFC"
                 else if ("log2FoldChange" %in% names(rt)) "log2FoldChange"
                 else NULL

      deg_pass <- is.finite(rt[[pcol]]) & (rt[[pcol]] <= p.lvl)
      lfc_pass <- if (!is.null(lfc_col)) is.finite(rt[[lfc_col]]) & (abs(rt[[lfc_col]]) >= fc.lvl) else TRUE

      pass_sets[[i]] <- rownames(rt)[deg_pass & lfc_pass]
    }

    genes <- sort(unique(unlist(pass_sets)))

    # derive a second filename from your existing output_file
    out_bin_file <- sub("_Significant_Genes\\.csv$", "_DE_binary_matrix.csv", output_file)
    if (identical(out_bin_file, output_file)) {
      out_bin_file <- paste0(tools::file_path_sans_ext(output_file), "_DE_binary_matrix.csv")
    }

    if (length(genes) > 0) {
      de_mat <- matrix(0L, nrow = length(genes), ncol = length(comp_names),
                       dimnames = list(genes, comp_names))
      for (i in seq_along(pass_sets)) {
        if (length(pass_sets[[i]]) > 0) de_mat[pass_sets[[i]], i] <- 1L
      }

      # optional annotation; if it fails, keep Symbol/Name as NA
      annot <- tryCatch(
        doEntrezIDAnot(genes, paramSet$data.org, paramSet$data.idType),
        error = function(e) data.frame(symbol = rep(NA_character_, length(genes)),
                                       name   = rep(NA_character_, length(genes)))
      )

      de_df <- data.frame(
        GeneID = genes,
        Symbol = annot$symbol,
        Name   = annot$name,
        as.data.frame(de_mat, check.names = FALSE),
        check.names = FALSE
      )
      de_df$DE_Count <- rowSums(de_mat)
      de_df$Comparisons <- apply(de_mat, 1, function(z) {
        hits <- which(z == 1L)
        if (length(hits) == 0) "" else paste(comp_names[hits], collapse = ";")
      })

      write.csv(de_df, file = out_bin_file, row.names = FALSE)
      #message("Binary DE matrix written to: ", out_bin_file)
    } else {
      # write an empty shell (optional)
      write.csv(data.frame(GeneID = character(0)), file = out_bin_file, row.names = FALSE)
      #message("No genes passed any comparison; wrote empty binary matrix to: ", out_bin_file)
    }

  # Restore resTable so downstream code (rbind into dataSet$comp.res,
  # ExportFeatureTableArrow, Volcano.Anal) sees the upstream
  # omnibus-filtered set rather than the per-contrast loop's last
  # iteration. See note where resTable_before_loop is saved above.
  resTable <- resTable_before_loop

  # UpSet plot: pairwise sig-gene intersections for multi-group limma runs.
  # Requires comp.res.list (≥2 contrasts) — dose-response / two-group skip.
  if (dataSet$de.method == "limma" &&
      !is.null(dataSet$comp.res.list) && length(dataSet$comp.res.list) >= 2) {
    PlotPairwiseUpsetPNG(dataName = dataName, imgName = "upset_pairwise_0",
                         p.lvl = p.lvl, fc.lvl = fc.lvl, FDR = FDR)
  }
}
dataSet$comp.res.list <- lapply(dataSet$comp.res.list, function(tbl) {
  if (is.null(tbl) || nrow(tbl) == 0) return(tbl)

  pcol <- if ( "P.Value" %in% names(tbl)) "P.Value"
          else if ("padj" %in% names(tbl)) "padj"
          else "P.Value"
  pvec <- suppressWarnings(as.numeric(tbl[[pcol]]))

  # tie-break by |logFC|
  if ("logFC" %in% names(tbl)) {
    lfc <- abs(suppressWarnings(as.numeric(tbl$logFC)))
  } else if ("log2FoldChange" %in% names(tbl)) {
    lfc <- abs(suppressWarnings(as.numeric(tbl$log2FoldChange)))
  } else {
    lfc <- rep(0, nrow(tbl))
  }

  sig_idx <- (pvec <= p.lvl) & (lfc >= fc.lvl)

  sig  <- tbl[sig_idx,  , drop = FALSE]
  rest <- tbl[!sig_idx, , drop = FALSE]

  if (nrow(sig)  > 0) sig  <- sig [order(pvec[sig_idx],  -lfc[sig_idx],  na.last = NA),  , drop = FALSE]
  if (nrow(rest) > 0) rest <- rest[order(pvec[!sig_idx],            na.last = TRUE), , drop = FALSE]

  rbind(sig, rest)
})

## Rebuild the combined table with “sig first” and sorted by p
# p column for the combined table
pcol <- if (paramSet$use.fdr && "adj.P.Val" %in% names(resTable)) "adj.P.Val"
        else if ("padj" %in% names(resTable)) "padj"
        else "P.Value"

# ensure the sig block (resTable) itself is ordered
resTable <- resTable[order(as.numeric(resTable[[pcol]]),
                           -abs(suppressWarnings(as.numeric(resTable[[if ("logFC" %in% names(resTable)) "logFC" else 1]]))),
                           na.last = NA),
                     , drop = FALSE]

# the remainder (“other”), ordered too
other <- dataSet$comp.res[!(rownames(dataSet$comp.res) %in% rownames(resTable)), , drop = FALSE]
if (nrow(other) > 0 && pcol %in% names(other)) {
  # pick tie-break column for 'other'
  tie_col <- if ("logFC" %in% names(other)) "logFC" else 1
  other <- other[order(as.numeric(other[[pcol]]),
                       -abs(suppressWarnings(as.numeric(other[[tie_col]]))),
                       na.last = TRUE),
                 , drop = FALSE]
}

dataSet$comp.res <- rbind(resTable, other)

  output_file <- paste0(dataName, "_logFC_",format(as.numeric(fc.lvl), digits = 2, nsmall = 0, trim = TRUE, scientific = FALSE),
                        "_Significant_Genes.csv")
    ## keep exported table self-contained with identifiers and annotation
    export_tbl <- dataSet$comp.res
    gene_ids   <- rownames(export_tbl)
    gene_id_col <- gene_ids
    symbol_col <- rep(NA_character_, length(gene_ids))
    name_col   <- rep(NA_character_, length(gene_ids))

    if (isTRUE(dataSet$annotated)) {
      anot <- tryCatch(
        doEntrezIDAnot(gene_id_col, paramSet$data.org, paramSet$data.idType),
        error = function(e) data.frame(symbol = symbol_col, name = name_col)
      )
      symbol_col <- anot$symbol
      name_col   <- anot$name
    } else if (file.exists("annotation.qs")) {
      anot.id     <- ov_qs_read("annotation.qs")
      mapped_ids  <- anot.id[gene_ids]
      gene_id_col <- mapped_ids
      anot <- tryCatch(
        doEntrezIDAnot(mapped_ids, paramSet$data.org, paramSet$data.idType),
        error = function(e) data.frame(symbol = symbol_col, name = name_col)
      )
      symbol_col <- anot$symbol
      name_col   <- anot$name
    }

    export_tbl <- data.frame(
      GeneID = gene_id_col,
      Symbol = symbol_col,
      Name   = name_col,
      export_tbl,
      check.names = FALSE
    )

    write.csv(export_tbl,
              file = output_file, row.names = FALSE)

  # the labels of the final comp.res rows, keyed by their ids (.keyByRow): read by id, they follow any later re-sort
  analSet$comp.genes.symbols <- .keyByRow(symbol_col, gene_ids);
  analSet$sig.gene.count <- de.Num;
  saveSet(analSet, "analSet");

  dataSet$pval <- p.lvl;
  dataSet$fc.val <- fc.lvl;
  dataSet$comp.res.filename <- filename;

  # === ARROW EXPORT for Java JSF DataTable (zero-copy access) ===
  # Generate links for genes
  gene_ids <- rownames(dataSet$comp.res)
  if (paramSet$data.org == "generic") {
    if (paramSet$data.idType == "ko") {
      gene_links <- paste0("<a href='https://www.genome.jp/dbget-bin/www_bget?", gene_ids, "' target='_blank'>KEGG</a>")
    } else if (paramSet$data.idType == "s2f") {
      gene_links <- paste0("<a href='https://www.seq2fun.ca/EcoOmicsDB/#/query?ortho=", gene_ids, "' target='_blank'>EODB</a>")
    } else {
      gene_links <- rep("#", length(gene_ids))
    }
  } else if (paramSet$data.org == "custom") {
    gene_links <- rep("#", length(gene_ids))
  } else {
    gene_links <- paste0("<a href='http://www.ncbi.nlm.nih.gov/gene?term=", gene_ids, "' target='_blank'>NCBI</a>")
  }

  # Export to Arrow for Java direct access (replaces Rserve calls)
  ExportFeatureTableArrow(
    comp_res = dataSet$comp.res,
    symbols = .rowLabels(analSet$comp.genes.symbols, rownames(dataSet$comp.res)),
    links = gene_links,
    sig_count = de.Num,
    filename = "express_de_res"
  )

  res <- RegisterData(dataSet);
  saveSet(paramSet, "paramSet");
  return(c(output_file, de.Num, geneList, total, up, down, non.de.Num));
}

ExportAllComparisonsZip <- function(dataName = "", p.lvl = 0.05, fc.lvl = 1, FDR = "true") {
  paramSet <- readSet(paramSet, "paramSet")
  dataSet <- readDataset(dataName)

  comp_list <- dataSet$comp.res.list
  if (is.null(comp_list) || length(comp_list) == 0) {
    msg <- "No comparison results available for export."
    #message(msg)
    return("")
  }

  comp_names <- names(comp_list)
  if (is.null(comp_names)) {
    comp_names <- paste0("Comparison_", seq_along(comp_list))
  }

  use_fdr <- (FDR == "true") || isTRUE(FDR)
  fmt_fc <- format(as.numeric(fc.lvl), digits = 2, nsmall = 0, trim = TRUE, scientific = FALSE)
  zip_name <- paste0(dataName, "_logFC_", fmt_fc, "_All_Comparisons.zip")

  safe_name <- function(x) gsub("[^A-Za-z0-9._-]+", "_", x)

  out_files <- character(0)
  for (i in seq_along(comp_list)) {
    resTable <- comp_list[[i]]
    if (is.null(resTable) || nrow(resTable) == 0) {
      next
    }
    resTable <- resTable[!is.na(resTable[, 1]), , drop = FALSE]

    if (use_fdr) {
      pcol <- if ("adj.P.Val" %in% names(resTable)) "adj.P.Val"
              else if ("padj" %in% names(resTable)) "padj"
              else "P.Value"
    } else {
      pcol <- if ("P.Value" %in% names(resTable)) "P.Value"
              else if ("padj" %in% names(resTable)) "padj"
              else "P.Value"
    }

    lfc_col <- if ("logFC" %in% names(resTable)) "logFC"
               else if ("log2FoldChange" %in% names(resTable)) "log2FoldChange"
               else NULL

    sig <- resTable

    gene_ids <- rownames(sig)
    gene_id_col <- gene_ids
    symbol_col <- rep(NA_character_, length(gene_ids))
    name_col <- rep(NA_character_, length(gene_ids))

    if (isTRUE(dataSet$annotated)) {
      anot <- tryCatch(
        doEntrezIDAnot(gene_id_col, paramSet$data.org, paramSet$data.idType),
        error = function(e) data.frame(symbol = symbol_col, name = name_col)
      )
      symbol_col <- anot$symbol
      name_col <- anot$name
    } else if (file.exists("annotation.qs")) {
      anot.id <- ov_qs_read("annotation.qs")
      mapped_ids <- anot.id[gene_ids]
      gene_id_col <- mapped_ids
      anot <- tryCatch(
        doEntrezIDAnot(mapped_ids, paramSet$data.org, paramSet$data.idType),
        error = function(e) data.frame(symbol = symbol_col, name = name_col)
      )
      symbol_col <- anot$symbol
      name_col <- anot$name
    }

    export_tbl <- data.frame(
      GeneID = gene_id_col,
      Symbol = symbol_col,
      Name = name_col,
      sig,
      check.names = FALSE
    )

    comp_name <- safe_name(comp_names[[i]])
    out_name <- paste0(dataName, "_", comp_name, "_logFC_", fmt_fc, "_Significant_Genes.csv")
    write.csv(export_tbl, file = out_name, row.names = FALSE)
    out_files <- c(out_files, out_name)
  }

  if (length(out_files) == 0) {
    msg <- "No significant genes identified for any comparison."
    #message(msg)
    return("")
  }

  if (file.exists(zip_name)) {
    file.remove(zip_name)
  }
  utils::zip(zipfile = zip_name, files = out_files)
  #message("All-comparisons zip exported to: ", zip_name)
  return(zip_name)
}
