##################################################
## R script for ExpressAnalyst
## Description: functions for DE analysis
##
## Authors: 
## Jeff Xia, jeff.xia@mcgill.ca
## Guangyan Zhou, guangyan.zhou@mail.mcgill.ca
###################################################

#' Select Metadata Factors for DE Analysis
#'
#' This function is used to select metadata factors for a Differential Expression (DE) analysis.
#'
#' @param dataName A character string specifying the name of the dataset.
#' @param meta0 The primary metadata factor
#' @param meta1 The secondary metadata factor
#' @param block1 The blocking factor for
#'
#' @author Guangyan Zhou, \email{guangyan.zhou@mail.mcgill.ca}
#' @details Additional details about the function, if needed.
#'
#' @export
#'
SetSelectedMetaInfo <- function(dataName="", meta0, meta1, block1){
  dataSet <- readDataset(dataName);
  #save.image("selected.RData");
  #print(head(dataSet$meta.info));
  # Initialize default values to ensure dataSet is always in valid state
  dataSet$fst.cls <- factor(character(0))
  dataSet$sec.cls <- "NA"
  dataSet$analysisVar <- "NA"
  dataSet$secondVar <- "NA"
  dataSet$cls <- factor(character(0))
  dataSet$block <- NULL
  dataSet$rmidx <- NULL

  if(meta0 == "NA"){
    return(RegisterData(dataSet, 0));
  }else{
    # Check if metadata exists
    if(is.null(dataSet$meta.info) || !(meta0 %in% colnames(dataSet$meta.info))){
      AddErrMsg(paste("Metadata column", meta0, "not found!"));
      # Save dataSet with safe defaults before returning error
      RegisterData(dataSet, 0);
      return(0);
    }

    rmidx <- which(dataSet$meta.info[, meta0]=="NA")
    if(meta1 != "NA"){
        rmidx <- c(rmidx,which(dataSet$meta.info[, meta1]=="NA"))
    }
    if(length(rmidx)>0){
       meta<- dataSet$meta.info[-rmidx,]
     #print(meta);
       for(col in 1:ncol(meta)){
        meta[,col]<- droplevels(meta[,col])
       }
       dataSet$rmidx <- rmidx
    }else{
        meta<- dataSet$meta.info
    }
    cls <- meta[, meta0];

    # Validate that we have at least 2 levels for analysis
    primary_levels <- levels(cls)[levels(cls)!="NA"]
    if(length(primary_levels) < 2){
      AddErrMsg(paste("Metadata column", meta0, "must have at least 2 groups for analysis! Found:", length(primary_levels)));
      # Save dataSet with safe defaults before returning error
      RegisterData(dataSet, 0);
      return(0);
    }

    dataSet$fst.cls <- cls; # for PCA plotting
    block <- NULL;
    dataSet$sec.cls <- "NA";
    if(meta1 != "NA"){
      if(block1){
        block <- meta[, meta1];
      }else{ # two factor
        cls <- interaction(meta[, c(meta0, meta1)], sep = "_", lex.order = TRUE);
        cls <- droplevels(cls); # drop empty factor combinations (no samples)
        # Expose the COMBINED levels (e.g. female_WT, female_cKO, ...) to the UI so
        # subgroup contrasts like "female_cKO vs. female_WT" can be selected directly.
        # These names match the design columns built by SetupDesignMatrix (~ 0 + cls),
        # so the "custom"/"nested" contrast paths in prepareContrast apply unchanged.
        unique_levels <- levels(cls)[levels(cls)!="NA"];
      }
      dataSet$sec.cls <- meta[, meta1]; # for pca coloring
    }
    dataSet$analysisVar <- meta0
    dataSet$secondVar <- meta1
    dataSet$cls <- cls; # record main cls;
    dataSet$block <- block;
    # The comparison menus must match the factor actually used by the DE model.
    # With a non-blocking secondary factor, cls contains the primary_secondary
    # interaction levels; with a blocking factor (or no secondary factor), it
    # contains only the primary levels. Returning primary_levels unconditionally
    # left every downstream comparison menu unchanged when meta1 was selected.
    comparison_levels <- levels(cls)[levels(cls)!="NA"]
    return(RegisterData(dataSet, comparison_levels));
  }
}

# ── AI multi-factor covariate design setup ──────────────────────────────────
# Like SetSelectedMetaInfo, but stores an additive covariate SET
# (dataSet$adj.frame) instead of a single blocking factor. Computes rmidx over
# the primary factor + ALL covariates (drops any sample with "NA" in a modeled
# column), sets dataSet$cls / fst.cls to the FILTERED primary factor, and stores
# the FILTERED covariate columns (factor for discrete, numeric for continuous) in
# dataSet$adj.frame. The DE design builders (.ov_group_design + .run.deseq) then
# append these additively => ~ primary + cov1 + cov2 + ... across limma, edgeR
# and DESeq2. block is cleared (covariates live in the design, not a
# duplicateCorrelation block). Everything is GATED on adj.frame; when it is NULL
# the engine behaves exactly as the single-factor path.
SetCovariateVars <- function(dataName = "", primaryVar = "", adjVarsCsv = "") {
  dataSet <- readDataset(dataName);
  dataSet$adj.frame <- NULL; dataSet$adj.vars <- NULL;
  dataSet$block <- NULL; dataSet$sec.cls <- "NA"; dataSet$secondVar <- "NA";
  dataSet$rmidx <- NULL;
  if (primaryVar == "NA" || is.null(dataSet$meta.info) ||
      !(primaryVar %in% colnames(dataSet$meta.info))) {
    AddErrMsg(paste("Primary factor", primaryVar, "not found!"));
    return(RegisterData(dataSet, 0));
  }
  adj <- trimws(unlist(strsplit(adjVarsCsv, ",")));
  adj <- adj[nzchar(adj) & adj != "NA"];
  adj <- intersect(adj, colnames(dataSet$meta.info));
  adj <- setdiff(adj, primaryVar);
  vars.all <- c(primaryVar, adj);
  rmidx <- which(apply(dataSet$meta.info[, vars.all, drop = FALSE], 1,
                       function(x) any(x == "NA")));
  if (length(rmidx) > 0) {
    meta <- dataSet$meta.info[-rmidx, , drop = FALSE]; dataSet$rmidx <- rmidx;
  } else {
    meta <- dataSet$meta.info;
  }
  cls <- droplevels(factor(meta[, primaryVar]));
  uniq <- levels(cls)[levels(cls) != "NA"];
  if (length(uniq) < 2) {
    AddErrMsg(paste("Primary factor", primaryVar,
                    "must have at least 2 groups! Found:", length(uniq)));
    return(RegisterData(dataSet, 0));
  }
  dataSet$cls <- cls; dataSet$fst.cls <- cls;
  dataSet$analysisVar <- primaryVar; dataSet$secondVar <- "NA";
  if (length(adj) > 0) {
    af <- meta[, adj, drop = FALSE];
    for (v in adj) {
      is.cont <- !is.null(dataSet$cont.inx) && v %in% names(dataSet$cont.inx) &&
                 isTRUE(dataSet$cont.inx[[v]]);
      af[[v]] <- if (is.cont) as.numeric(as.character(af[[v]]))
                 else droplevels(factor(af[[v]]));
    }
    dataSet$adj.frame <- af; dataSet$adj.vars <- adj;
  }
  return(RegisterData(dataSet, uniq));
}

# Build a no-intercept group design, optionally augmented with additive covariate
# columns: ~ 0 + group (+ cov1 + cov2 + ...). The group columns are renamed to the
# factor levels so existing makeContrasts(levels = design) contrasts still apply
# unchanged — covariate columns are nuisance and receive 0 coefficients in those
# group contrasts. cov.frame NULL / 0-col => plain ~ 0 + group.
.ov_group_design <- function(grp, cov.frame = NULL) {
  grp <- factor(grp);
  if (!is.null(cov.frame) && ncol(cov.frame) > 0) {
    df  <- data.frame(.grp = grp, cov.frame, check.names = FALSE);
    rhs <- paste(c("0", ".grp", colnames(cov.frame)), collapse = " + ");
    design <- model.matrix(stats::as.formula(paste("~", rhs)), data = df);
    gc <- match(paste0(".grp", levels(grp)), colnames(design));
    ok <- !is.na(gc);
    colnames(design)[gc[ok]] <- levels(grp)[ok];
  } else {
    design <- model.matrix(~ 0 + grp);
    colnames(design) <- levels(grp);
  }
  design
}

#' Perform Differential Analysis
#'
#' This function performs differential analysis based on different types of comparisons.
#'
#' @param dataName A character string specifying the name of the dataset.
#' @param anal.type The type of analysis to perform. Options: "default", "custom", "time", "reference", "nested".
#' @param par1 Parameter 1, depending on the analysis type.
#' @param par2 Parameter 2, depending on the analysis type.
#' @param nested.opt Option for nested analysis. Options: "intonly" (default), "all".
#' @param robustTrend Logical. If TRUE, use robust trend test.
#'
#' @return Results of the differential analysis.
#' @details default: all pair-wise comparison (A-B) + (B-C) + (A-C), custom: only compare two groups (A-C), time: compare consecutive groups (B-A) + (C-B), reference: all others against common reference (A-C) + (B-C), nested: (A-B)+(C-D) 
#' @author Guangyan Zhou, \email{guangyan.zhou@mail.mcgill.ca}
#' @export
#' @license MIT
#'
PerformDEAnal<-function (dataName="", anal.type = "default", par1 = NULL, par2 = NULL, nested.opt = "intonly", robustTrend=F){

  dataSet <- readDataset(dataName);
  paramSet <- readSet(paramSet, "paramSet");
  # Guard: dataSet$de.method is normally set by SetupDesignMatrix(deMethod).
  # When a caller skips that step (e.g. a workflow that jumps straight from
  # normalization to DE), de.method is NULL and the next == comparison
  # errors with "argument is of length zero". Default to "limma" (the most
  # general DE method for normalized expression data) and warn so the
  # upstream gap is visible in logs.
  if (is.null(dataSet$de.method) || length(dataSet$de.method) == 0L || !nzchar(dataSet$de.method)) {
    warning("PerformDEAnal: dataSet$de.method not set (SetupDesignMatrix was likely skipped); defaulting to 'limma'.")
    dataSet$de.method <- "limma"
  }
  if (dataSet$de.method == "deseq2") {
    dataSet <- prepareContrast(dataSet, anal.type, par1, par2, nested.opt);
    dataSet <- .run.deseq(dataSet, anal.type, par1, par2, nested.opt);
  }else if (dataSet$de.method == "limma"){
    dataSet <- prepareContrast(dataSet, anal.type, par1, par2, nested.opt);
    dataSet <- .perform_limma_edger(dataSet, robustTrend);
  }else if (dataSet$de.method == "edger"){
    dataSet <- prepareEdgeRContrast(dataSet, anal.type, par1, par2, nested.opt);
    dataSet <- .perform_limma_edger(dataSet, robustTrend);
  }else{ #dataSet$de.method == "wtt"
    dataSet <- prepareContrast(dataSet, anal.type, par1, par2, nested.opt);
    dataSet <- .perform_williams_trend(dataSet, robustTrend);
  }
  return(RegisterData(dataSet));
}

.run.deseq <- function(dataSet, anal.type, par1, par2, nested.opt) {

  # Read annotated data in parent (not available in child)
  data.anot <- ov_qs_read("data.anot.qs")

  bridge_in <- ov_bridge_file("in")
  bridge_out <- sub("_in.qs2", "_out.qs2", bridge_in)
  ov_qs_save(list(
    data.anot = data.anot,
    rmidx = dataSet$rmidx,
    fst.cls = dataSet$fst.cls,
    analysisVar = dataSet$analysisVar,
    block = dataSet$block,
    adj_frame = dataSet$adj.frame,
    anal.type = anal.type,
    par1 = par1,
    lfc = as.numeric(getOption("ExpressAnalystR.lfc.threshold", 0))
  ), bridge_in, preset = "fast")
  on.exit(unlink(c(bridge_in, bridge_out)), add = TRUE)

  run_func_via_microservice(
    func = function(wd, bridge_in, bridge_out, workers = 1) {
      setwd(wd)
      require(DESeq2)
      input <- ov_qs_read(bridge_in)

      rmidx <- input$rmidx
      fst.cls <- input$fst.cls
      analysisVar <- input$analysisVar
      block <- input$block
      adj_frame <- input$adj_frame
      anal.type <- input$anal.type
      par1 <- input$par1
      data.anot <- input$data.anot
      lfc <- if (is.null(input$lfc) || is.na(input$lfc)) 0 else input$lfc

      # Helper: prefix numeric-looking group labels
      formatLevel <- function(x) {
        if (grepl("^[0-9]", x)) paste0(analysisVar, "_", x) else x
      }

      # Helper: parse contrast string "A vs. B"
      parse_contrast_groups <- function(cstr) {
        comps <- strsplit(cstr, " vs\\.?\\s*")[[1]]
        if (length(comps) != 2) stop(paste("Invalid contrast format:", cstr))
        return(comps)
      }

      if (length(rmidx) > 0) {
        data.anot <- data.anot[, -rmidx]
      }

      # Format class labels
      if (any(grepl("(^[0-9]+).*", fst.cls))) {
        fst.cls <- paste0(analysisVar, "_", fst.cls)
      }
      fst.cls <- as.character(fst.cls)

      all_conditions <- unique(fst.cls)
      contrast_list <- list()

      # ---- Single-factor designs ----
      colData <- data.frame(condition = factor(fst.cls, levels = all_conditions))

      if (!is.null(adj_frame) && ncol(adj_frame) > 0) {
        # Additive covariate adjustment: ~ cov1 + cov2 + ... + condition. adj_frame
        # rows are already rmidx-filtered (SetCovariateVars) and in sample order, so
        # they align positionally with condition / data.anot[, -rmidx].
        colData <- cbind(colData, adj_frame)
        design <- stats::as.formula(
          paste("~", paste(c(colnames(adj_frame), "condition"), collapse = " + ")))
      } else if (!is.null(block)) {
        colData$block <- factor(block)
        design <- ~ block + condition
      } else {
        design <- ~ condition
      }

      if (anal.type == "default") {
        n_conditions <- length(all_conditions)
        for (i in 1:(n_conditions - 1))
          for (j in (i + 1):n_conditions) {
            contrast_name <- paste0(all_conditions[i], " vs ", all_conditions[j])
            contrast_list[[contrast_name]] <-
              c("condition", all_conditions[i], all_conditions[j])
          }

      } else if (anal.type == "reference") {
        ref <- formatLevel(par1)
        if (!(ref %in% all_conditions))
          stop("Reference level not found: ", ref)

        for (cond in setdiff(all_conditions, ref)) {
          contrast_name <- paste0(ref, " vs ", cond)
          contrast_list[[contrast_name]] <- c("condition", ref, cond)
        }

      } else if (anal.type == "custom") {
        comps <- parse_contrast_groups(par1)
        comps <- vapply(comps, formatLevel, "")
        if (!all(comps %in% all_conditions))
          stop("Invalid custom contrast: ", par1)

        contrast_name <- paste0(comps[1], " vs ", comps[2])
        contrast_list[[contrast_name]] <- c("condition", comps[1], comps[2])
      }

      # ---- Run DESeq2 ----
      count_mat <- data.anot
      if (any(!is.finite(count_mat))) {
        count_mat[!is.finite(count_mat)] <- 0
      }
      dds <- DESeqDataSetFromMatrix(countData = round(count_mat),
                                    colData   = colData,
                                    design    = design)
      set.seed(123)
      # Gene-wise fits are split across forked workers when ea.deseq.workers > 1
      # (set by DeJobBean on dev); results are identical to the serial fit.
      par_args <- list()
      n_workers <- as.integer(workers)
      if (n_workers > 1 && .Platform$OS.type == "unix" &&
          requireNamespace("BiocParallel", quietly = TRUE)) {
        par_args <- list(parallel = TRUE,
                         BPPARAM = BiocParallel::MulticoreParam(n_workers))
      }
      dds <- do.call(DESeq, c(list(dds, betaPrior = FALSE), par_args))
      ov_qs_save(dds, "deseq.res.obj.rds")

      # ---- Extract contrast results ----
      results_list <- list()
      if (length(contrast_list) > 0) {
        for (contrast_name in names(contrast_list)) {
          # A fold-change threshold is TESTED (H0: |log2FC| <= lfc), not filtered after the test, so the FDR holds for it
          # (Love et al. 2014). lfc = 0 is the usual test.
          res <- results(dds,
                         contrast            = contrast_list[[contrast_name]],
                         lfcThreshold        = lfc,
                         independentFiltering = FALSE,
                         cooksCutoff          = Inf)

          topFeatures <- data.frame(res@listData)
          rownames(topFeatures) <- rownames(res)
          colnames(topFeatures) <- sub("padj", "adj.P.Val",  colnames(topFeatures))
          colnames(topFeatures) <- sub("pvalue", "P.Value",  colnames(topFeatures))
          colnames(topFeatures) <- sub("log2FoldChange","logFC",colnames(topFeatures))
          topFeatures <- topFeatures[c("logFC","baseMean","lfcSE",
                                       "stat","P.Value","adj.P.Val")]
          topFeatures <- topFeatures[order(topFeatures$P.Value), ]

          results_list[[contrast_name]] <- topFeatures
        }
      } else {
        # Inline .get.interaction.results() — not available in child
        interaction_name <- grep("factorA.*factorB.*", resultsNames(dds), value = TRUE)
        if (length(interaction_name) == 0) {
          stop("No interaction term found in model.")
        }
        res <- results(dds, name = interaction_name[1], independentFiltering = FALSE, cooksCutoff = Inf)
        topFeatures <- data.frame(res@listData)
        rownames(topFeatures) <- rownames(res)
        colnames(topFeatures) <- sub("padj", "adj.P.Val", colnames(topFeatures))
        colnames(topFeatures) <- sub("pvalue", "P.Value", colnames(topFeatures))
        colnames(topFeatures) <- sub("log2FoldChange", "logFC", colnames(topFeatures))
        topFeatures <- topFeatures[c("logFC", "baseMean", "lfcSE", "stat", "P.Value", "adj.P.Val")]
        topFeatures <- topFeatures[order(topFeatures$P.Value), ]
        results_list[[1]] <- topFeatures
      }

      # Multi-group overall test: likelihood-ratio test of the full vs the
      # intercept-only (or block-only) reduced model — "does any group differ".
      omni.res <- NULL
      if (length(contrast_list) > 1) {
        reduced.fml <- if ("block" %in% colnames(colData)) ~ block else ~ 1
        # Full DESeq() rather than nbinomLRT(): it redoes outlier replacement for
        # the LRT fit (n >= 7 per group), which nbinomLRT() alone would skip.
        dds.lrt <- tryCatch(do.call(DESeq, c(list(dds, test = "LRT", reduced = reduced.fml), par_args)),
                            error = function(e) NULL)
        if (!is.null(dds.lrt)) {
          ro <- results(dds.lrt, independentFiltering = FALSE, cooksCutoff = Inf)
          omni.res <- data.frame(ro@listData); rownames(omni.res) <- rownames(ro)
          colnames(omni.res) <- sub("padj", "adj.P.Val", colnames(omni.res))
          colnames(omni.res) <- sub("pvalue", "P.Value", colnames(omni.res))
          colnames(omni.res) <- sub("log2FoldChange", "logFC", colnames(omni.res))
          keep <- intersect(c("logFC","baseMean","lfcSE","stat","P.Value","adj.P.Val"), colnames(omni.res))
          omni.res <- omni.res[keep]
          omni.res <- omni.res[order(omni.res$P.Value), ]
        }
      }

      ov_qs_save(list(contrasts = results_list, omnibus = omni.res), bridge_out, preset = "fast")
    },
    args = list(wd = getwd(), bridge_in = bridge_in, bridge_out = bridge_out,
                workers = getOption("ea.deseq.workers", 1)),
    timeout_sec = getOption("ea.deseq.timeout", 300)  # raised by DeJobBean on dev
  )

  bundle <- if (file.exists(bridge_out)) ov_qs_read(bridge_out) else NULL
  results_list <- bundle$contrasts
  deseq.omni   <- bundle$omnibus

  # Process result (what .save.deseq.res did)
  dataSet$comp.res.list <- results_list
  dataSet$comp.res.omnibus <- NULL
  if (!is.null(deseq.omni) && length(results_list) > 1) {
    dataSet$comp.res.omnibus <- deseq.omni
    if (identical(anal.type, "default")) {
      dataSet$comp.res <- deseq.omni
      dataSet$filename <- "sig_genes_multigroup_ANOVA_deseq2"
    } else {
      dataSet$comp.res <- results_list[[1]]
    }
  } else {
    dataSet$comp.res <- results_list[[1]]
  }
  ov_qs_save(results_list, file = "dat.comp.res.qs")
  return(dataSet)
}


prepareContrast <-function(dataSet, anal.type = "reference", par1 = NULL, par2 = NULL, nested.opt = "intonly"){
  
  msgSet <- readSet(msgSet, "msgSet");
  cat(anal.type, par1, par2, nested.opt, "\n")
  set.seed(1337);
  myargs <- list();
  cls <- dataSet$cls;
  dataSet$comp.type <- anal.type;
  grp.nms <- levels(cls);
  analysisVar <- dataSet$analysisVar
  print(paste("analysisVar:", analysisVar));
  # Check if analysisVar exists in cont.inx and is TRUE, otherwise FALSE
  is_continuous <- FALSE
  if(!is.null(analysisVar) && analysisVar != "NA" && !is.null(dataSet$cont.inx)){
    if(analysisVar %in% names(dataSet$cont.inx)){
      is_continuous <- dataSet$cont.inx[analysisVar]
    }
  }

  if(is_continuous |  any(grepl("(^[0-9]+).*", grp.nms))){
    if(grepl( "vs",par1)){
      par1 <- strsplit(par1, " vs. ")[[1]]
      par1 <- paste0(analysisVar,"_",par1[1]," vs. ",analysisVar,"_",par1[2])
    }else{
      par1<- paste0(analysisVar,"_",par1)
    }
    if(par2 != "NA"){
      if(grepl( "vs",par2)){
        par2 <- strsplit(par2, " vs. ")[[1]]
        par2 <- paste0(analysisVar,"_",par2[1]," vs. ",analysisVar,"_",par2[2])
      }else{
        par2<- paste0(analysisVar,"_",par2)
      }
    }

    if(any(grepl("(^[0-9]+).*",  colnames(dataSet$design)))){
      colnames(dataSet$design) = as.character(sapply( colnames(dataSet$design),function(x) paste0(analysisVar,"_",x)))
    }
    grp.nms <- paste0(analysisVar,"_",grp.nms)
    
  }

  dataSet$par1 <- par1;
  
  if (anal.type == "default") {
    inx <- 0
    for (m in 1:(length(grp.nms) - 1)) {
      for (n in (m + 1):length(grp.nms)) {
        inx <- inx + 1
        myargs[[inx]] <- paste(grp.nms[m], "-", grp.nms[n], sep = "");
      }
    }
    filename <- "sig_genes_pairwise";
  } else if (anal.type == "time") {
    for (i in 2:length(grp.nms)) {
      myargs[[i - 1]] <- paste(grp.nms[i], "-", grp.nms[i-1], sep = "")
    }
    filename <- "sig_genes_time_series";
  } else if (anal.type == "custom") {
    grp.nms <- strsplit(par1, " vs. ")[[1]]
    myargs[[1]] <- paste(grp.nms, collapse = "-")
    dataSet$grp.nms <- grp.nms;
    filename <- paste("sig_genes_", paste(grp.nms, collapse = "_vs_"), sep = "")
    dataSet$contrast <- paste(grp.nms, collapse = "_vs_");
  } else if (anal.type == "reference") {
    ref <- par1;
    cntr.cls <- grp.nms[grp.nms != ref]
    myargs <- as.list(paste(cntr.cls, "-", ref, sep = ""));
    dataSet$ref <- ref; 
    filename <- paste("sig_genes_reference_", ref, sep = "");
  } else if (anal.type == "nested") {
    grp.nms1 <- strsplit(par1, " vs. ")[[1]]
    grp.nms2 <- strsplit(par2, " vs. ")[[1]]
    if (all(grp.nms1 == grp.nms2)) {
      msgSet$current.msg <-"The two nested groups are the same. Please choose two different groups."
      saveSet(msgSet, "msgSet");      
      return(0)
    }
    grp.nms <- unique(c(grp.nms1, grp.nms2))
    if (nested.opt == "intonly") {
      dataSet$nested.int.opt <- "True";
      myargs[[1]] <- paste("(", paste(grp.nms1, collapse = "-"), ")-(", paste(grp.nms2, collapse = "-"), ")", sep = "")
    } else {
      dataSet$nested.int.opt <- "False";
      myargs[[1]] <- paste(grp.nms1, collapse = "-")
      myargs[[2]] <- paste(grp.nms2, collapse = "-")
      myargs[[3]] <- paste("(", paste(grp.nms1, collapse = "-"), ")-(", paste(grp.nms2, collapse = "-"), ")", sep = "")
    }
    dataSet$contrast <- paste(paste(paste(grp.nms1, collapse = "_vs_"), "_", paste(grp.nms2, collapse = "_vs_"), sep = ""), sep = "")
    filename <- paste("sig_genes_nested_", paste(paste(grp.nms1, collapse = "_vs_"), "_", paste(grp.nms2, collapse = "_vs_"), sep = ""), sep = "")
  } else {
    print(paste("Not supported: ", anal.type))
  }
    
  dataSet$filename <- paste0(gsub("[^[:alnum:]_.-]+", "_", filename), "_", dataSet$de.method);   # a group may be called "5 mg/kg"
  require(limma);
  design <- dataSet$design;
  myargs[["levels"]] <- design;
  dataSet$contrast.type <- anal.type;
  contrast.matrix <- do.call(ContrastsForGroups, myargs);
  dataSet$contrast.matrix <- contrast.matrix;
  RegisterData(dataSet);
  return(dataSet);
}

.perform_limma_edger <- function(dataSet, robustTrend = FALSE) {
  require(limma)

  if (is.null(dataSet$design) || is.null(dataSet$contrast.matrix)) {
    AddErrMsg("design and/or contrast.matrix missing in dataSet. Run prepareEdgeRContrast() first.");
    return(0);
  }

  design           <- dataSet$design
  contrast.matrix  <- dataSet$contrast.matrix
  contrast.names   <- colnames(contrast.matrix)

  paramSet <- readSet(paramSet, "paramSet")
  msgSet   <- readSet(msgSet,   "msgSet")

  data.norm <- if (length(dataSet$rmidx) > 0) {
    dataSet$data.norm[, -dataSet$rmidx, drop = FALSE]
  } else {
    dataSet$data.norm
  }

  if (dataSet$de.method == "limma") {
    # limma-trend here fits lmFit(data.norm) directly (no voom), so a count matrix must arrive on a log
    # scale. When an upstream normalization step failed or used a non-log method, data.norm is still raw
    # counts and limma reports LINEAR fold-differences mislabelled as logFC (e.g. 21748 instead of ~4).
    # log2-CPM never exceeds ~22, so a max > 30 on count data means it is not logged: apply log2-CPM here
    # so logFC is a genuine log2 fold-change. Guarded to the limma branch — edgeR needs raw counts.
    if (identical(dataSet$type, "count") && length(data.norm) &&
        suppressWarnings(max(data.norm, na.rm = TRUE)) > 30) {
      if (requireNamespace("edgeR", quietly = TRUE)) {
        data.norm <- edgeR::cpm(data.norm, log = TRUE, prior.count = 1)
      } else {
        data.norm <- log2(data.norm + 1)
      }
      message("[DE] count matrix reached limma on a linear scale; applied log2-CPM so logFC is log2 fold-change.")
    }
    # limma-voom on the raw counts when the caller asks for it (option ExpressAnalystR.limma.voom): the counts of the features that reached
    # data.norm, TMM-scaled, with voom's precision weights. eBayes then takes no trend (the weights carry the mean-variance relationship)
    # and is robust when robustTrend is set. Off by default, so the existing limma-trend path is unchanged.
    use.voom <- isTRUE(getOption("ExpressAnalystR.limma.voom", FALSE)) && identical(dataSet$type, "count")
    if (use.voom) {
      cnt <- .get.annotated.data()
      if (length(dataSet$rmidx) > 0) cnt <- cnt[, -dataSet$rmidx, drop = FALSE]
      cnt <- cnt[intersect(rownames(data.norm), rownames(cnt)), colnames(data.norm), drop = FALSE]
      y <- edgeR::calcNormFactors(edgeR::DGEList(counts = round(as.matrix(cnt))))
      data.norm <- limma::voom(y, design, plot = FALSE)
      message("[DE] limma-voom on ", nrow(cnt), " features x ", ncol(cnt), " samples (TMM-scaled counts)")
    }
    if (is.null(dataSet$block)) {
      fit <- lmFit(data.norm, design)
    } else {
      corfit <- duplicateCorrelation(data.norm, design, block = dataSet$block)
      fit <- lmFit(data.norm, design, block = dataSet$block, correlation = corfit$consensus)
    }

    if (!is.fullrank(design)) {
      msgSet$current.msg <- "This metadata combination is not full rank! Please use other combination.";
      saveSet(msgSet, "msgSet");
      return(0)
    }

    df.residual <- fit$df.residual
    if (all(df.residual == 0)) {
      msgSet$current.msg <- "All residuals equal 0. There is not enough replicates in each group (no residual degrees of freedom)!";
      saveSet(msgSet, "msgSet");
      return(0);
    }
    fit2 <- contrasts.fit(fit, contrast.matrix);
    fit2 <- eBayes(fit2, trend = robustTrend && !use.voom, robust = robustTrend);
    # A fold-change threshold (option ExpressAnalystR.lfc.threshold, log2) is TESTED with treat (H0: |log2FC| <= lfc), so the FDR
    # holds for it, rather than filtered after the test (McCarthy & Smyth 2009). The omnibus F-test below keeps the eBayes fit.
    lfc <- as.numeric(getOption("ExpressAnalystR.lfc.threshold", 0))
    fit.c <- if (isTRUE(lfc > 0)) treat(fit2, lfc = lfc, trend = robustTrend && !use.voom, robust = robustTrend) else fit2

    result.list <- list()
    for (nm in colnames(contrast.matrix)) {
      tbl <- if (isTRUE(lfc > 0)) topTable(fit.c, coef = nm, number = Inf, adjust.method = "fdr", sort.by = "P")
             else topTable(fit.c, coef = nm, number = Inf, adjust.method = "fdr")
      if (!is.null(tbl$ID)) { rownames(tbl) <- tbl$ID; tbl$ID <- NULL; }
      colnames(tbl)[colnames(tbl) == "FDR"] <- "adj.P.Val"
      result.list[[nm]] <- tbl
    }

    dataSet$comp.res.list <- result.list

    # Omnibus F-test: when the design has >1 contrast (multi-group
    # ANOVA, dose-response, time-series), compute topTable(coef=NULL)
    # to get the overall F-statistic + per-contrast logFCs in one
    # table. This is what "Multi-group (ANOVA)" actually means
    # statistically; the per-pairwise results in comp.res.list stay
    # available for drill-down. For single-contrast designs (custom
    # two-group), there's only one column in the contrast matrix —
    # the F-test reduces to the same t-test, so we keep the first
    # pairwise result as comp.res for backward compatibility.
    dataSet$comp.res.omnibus <- NULL
    if (ncol(contrast.matrix) > 1) {
      omnibus <- tryCatch(
        topTable(fit2, coef = NULL, number = Inf, sort.by = "F",
                 adjust.method = "fdr"),
        error = function(e) {
          message("[limma omnibus] topTable(coef=NULL) failed: ",
                  conditionMessage(e))
          NULL
        }
      )
      if (!is.null(omnibus)) {
        if (!is.null(omnibus$ID)) { rownames(omnibus) <- omnibus$ID; omnibus$ID <- NULL; }
        colnames(omnibus)[colnames(omnibus) == "FDR"] <- "adj.P.Val"
        dataSet$comp.res.omnibus <- omnibus
        # Surface the omnibus as the canonical comp.res for multi-group
        # designs so the ResultView "# of Significant Genes" count
        # reflects the F-test, not an arbitrary pairwise contrast.
        # GetSigGenes branches on dataSet$comp.type and uses the omnibus
        # when comp.type == "default"; for "custom"/"reference"/"nested"
        # it keeps using comp.res.list[[inx]].
        if (identical(dataSet$comp.type, "default")) {
          dataSet$comp.res <- omnibus
          # Rename the exported-CSV filename so the download is
          # self-explanatory ("sig_genes_pairwise_limma.csv" was the
          # legacy name from prepareContrast — misleading now that
          # the table is the overall F-test, not a pairwise contrast).
          dataSet$filename <- "sig_genes_multigroup_ANOVA_limma"
        } else {
          dataSet$comp.res <- result.list[[1]]
        }
      } else {
        dataSet$comp.res <- result.list[[1]]
      }
    } else {
      dataSet$comp.res <- result.list[[1]]
    }

  } else if (dataSet$de.method == "edger") {

    set.seed(1)
    cnt.mat <- .get.annotated.data()
    if (length(dataSet$rmidx) > 0)
      cnt.mat <- cnt.mat[, -dataSet$rmidx, drop = FALSE]

    # dataSet$cls is ALREADY rmidx-filtered (SetSelectedMetaInfo / SetCovariateVars
    # store the filtered factor), so it aligns with cnt.mat[, -rmidx] directly. The
    # previous dataSet$cls[-rmidx] double-filtered when rmidx was non-empty.
    cls <- factor(dataSet$cls)
    block <- dataSet$block

    bridge_in <- ov_bridge_file("in")
    bridge_out <- sub("_in.qs2", "_out.qs2", bridge_in)
    ov_qs_save(list(cnt_mat = cnt.mat, design = design,
                   contrast_matrix = contrast.matrix, cls = cls, block = block),
              bridge_in, preset = "fast")
    on.exit(unlink(c(bridge_in, bridge_out)), add = TRUE)

    run_func_via_microservice(
      func = function(wd, bridge_in, bridge_out) {
        setwd(wd)
        require(edgeR); require(limma)
        set.seed(1)
        input <- ov_qs_read(bridge_in)
        cnt.mat <- input$cnt_mat
        design <- input$design
        contrast_matrix <- input$contrast_matrix
        cls <- input$cls
        block <- input$block

        grp.fac <- factor(cls)
        # Use the design built by prepareEdgeRContrast (~ 0 + group [+ covariates]),
        # which is column-aligned with contrast_matrix. The old block branch rebuilt
        # an intercept design (~ grp.fac + blk.fac) that did NOT match contrast_matrix
        # — a latent contrast/design mismatch. Covariates now enter additively via
        # the prepareEdgeRContrast design, so there is no per-child rebuild.
        if (is.null(attr(design, "assign"))) {
          design <- model.matrix(~ 0 + grp.fac)
        }

        y <- edgeR::DGEList(counts = cnt.mat, group = grp.fac)
        y <- edgeR::calcNormFactors(y)
        y <- edgeR::estimateGLMCommonDisp(y, design, verbose = FALSE)
        y <- edgeR::estimateGLMTrendedDisp(y, design)
        y <- edgeR::estimateGLMTagwiseDisp(y, design)
        fit <- edgeR::glmFit(y, design)

        contrast_names <- colnames(contrast_matrix)
        result.list <- vector("list", length(contrast_names))
        names(result.list) <- contrast_names
        for (nm in contrast_names) {
          lrt <- edgeR::glmLRT(fit, contrast = contrast_matrix[, nm])
          tbl <- edgeR::topTags(lrt, n = Inf)$table
          colnames(tbl)[colnames(tbl) == "FDR"]    <- "adj.P.Val"
          colnames(tbl)[colnames(tbl) == "PValue"] <- "P.Value"
          result.list[[nm]] <- tbl
        }
        # Multi-group overall test: joint LRT over all pairwise contrasts (full-
        # rank subset) — "any group differs".
        omni <- NULL
        if (ncol(contrast_matrix) > 1) {
          qrc <- qr(contrast_matrix); ind <- qrc$pivot[seq_len(qrc$rank)]
          lrt.o <- edgeR::glmLRT(fit, contrast = contrast_matrix[, ind, drop = FALSE])
          omni  <- edgeR::topTags(lrt.o, n = Inf)$table
          colnames(omni)[colnames(omni) == "FDR"]    <- "adj.P.Val"
          colnames(omni)[colnames(omni) == "PValue"] <- "P.Value"
        }
        ov_qs_save(list(contrasts = result.list, omnibus = omni), bridge_out, preset = "fast")
      },
      args = list(wd = getwd(), bridge_in = bridge_in, bridge_out = bridge_out),
      timeout_sec = 300
    )

    response <- if (file.exists(bridge_out)) ov_qs_read(bridge_out) else NULL
    if (is.null(response)) { msgSet$current.msg <- "edgeR analysis failed in child process"; saveSet(msgSet, "msgSet"); return(0) }
    result.list <- response$contrasts
    edger.omni  <- response$omnibus

    dataSet$comp.res.list <- result.list
    dataSet$comp.res.omnibus <- NULL
    if (!is.null(edger.omni) && length(result.list) > 1) {
      dataSet$comp.res.omnibus <- edger.omni
      if (identical(dataSet$comp.type, "default")) {
        dataSet$comp.res <- edger.omni
        dataSet$filename <- "sig_genes_multigroup_ANOVA_edger"
      } else {
        dataSet$comp.res <- result.list[[1]]
      }
    } else {
      dataSet$comp.res <- result.list[[1]]
    }
  }

  return(dataSet);
}
.perform_williams_trend <- function(dataSet,
                                    robustTrend = FALSE,
                                    verbose     = TRUE)
{

  expr <- if (length(dataSet$rmidx) > 0)
    dataSet$data.norm[, -dataSet$rmidx, drop = FALSE] else
      dataSet$data.norm

  # dataSet$cls is stored ALREADY without the rmidx samples (SetSelectedMetaInfo / SetCovariateVars /
  # SanityCheckMeta), so it pairs with expr as it is; removing rmidx again shifted every later
  # sample onto its neighbour's dose and left the last sample out.
  cls_vals <- dataSet$cls

  unique_cls <- unique(cls_vals)
  dose_order <- suppressWarnings(as.numeric(as.character(unique_cls)))

  if (all(!is.na(dose_order))) {
    ord_levels <- unique_cls[order(dose_order)]
  } else {
    ord_levels <- sort(unique_cls)
  }

  grp <- factor(cls_vals, levels = ord_levels, ordered = TRUE)
  grp <- droplevels(grp)

  if (nlevels(grp) < 3L) {
    AddErrMsg("Williams trend test requires at least 3 ordered doses.");
    return(0);
  }

  grp_levels <- levels(grp)
  grp_index  <- lapply(grp_levels, function(lv) which(grp == lv))
  n_per_grp  <- vapply(grp_index, length, integer(1))

  total_n  <- sum(n_per_grp)
  df_resid <- total_n - length(grp_levels)
  if (df_resid <= 0) {
    AddErrMsg("Williams trend test requires replication (df <= 0).");
    return(0);
  }

  gene_ids   <- rownames(expr)
  gene_count <- nrow(expr)

  group_means <- matrix(NA_real_, nrow = gene_count,
                        ncol = length(grp_levels),
                        dimnames = list(gene_ids, grp_levels))
  SSE <- numeric(gene_count)

  for (i in seq_along(grp_levels)) {
    idx <- grp_index[[i]]
    mat <- expr[, idx, drop = FALSE]
    gm  <- rowMeans(mat)
    group_means[, i] <- gm

    if (length(idx) > 1L) {
      centered <- sweep(mat, 1, gm, "-", check.margin = FALSE)
      SSE <- SSE + rowSums(centered^2)
    }
  }

  MSE <- SSE / df_resid

  control_mean <- group_means[, 1, drop = TRUE]
  dose_means   <- group_means[, -1, drop = FALSE]
  pair_logFC   <- sweep(dose_means, 1, control_mean, "-")
  colnames(pair_logFC) <- paste0("Dose_", grp_levels[1],
                                 ".Dose_", grp_levels[-1])

  ave_expr <- rowMeans(expr)

  combo_idx <- lapply(seq_len(length(grp_levels) - 1L),
                      function(k) seq(from = length(grp_levels) - k + 1L,
                                      to   = length(grp_levels)))
  combo_n  <- vapply(combo_idx, function(idx) sum(n_per_grp[idx]), numeric(1))

  diff_mat <- matrix(NA_real_, nrow = gene_count,
                     ncol = length(combo_idx))
  for (j in seq_along(combo_idx)) {
    idx      <- combo_idx[[j]]
    weights  <- n_per_grp[idx] / sum(n_per_grp[idx])
    submeans <- group_means[, idx, drop = FALSE]
    weighted <- sweep(submeans, 2, weights, `*`)
    diff_mat[, j] <- rowSums(weighted) - control_mean
  }

  sqrt_terms <- sqrt(1 / n_per_grp[1] + 1 / combo_n)
  denom_mat  <- outer(sqrt(MSE), sqrt_terms, `*`)
  t_mat      <- diff_mat / denom_mat

  zero_mask <- denom_mat == 0
  if (any(zero_mask, na.rm = TRUE)) {
    t_mat[zero_mask & diff_mat > 0]  <- Inf
    t_mat[zero_mask & diff_mat < 0]  <- -Inf
    t_mat[zero_mask & diff_mat == 0] <- 0
  }

  t_pos <- apply(t_mat, 1, max, na.rm = TRUE)
  t_neg <- apply(t_mat, 1, min, na.rm = TRUE)
  t_pos[is.infinite(t_pos) & t_pos < 0] <- NA_real_
  t_neg[is.infinite(t_neg) & t_neg > 0] <- NA_real_

  both_na <- is.na(t_pos) & is.na(t_neg)
  abs_pos <- abs(t_pos); abs_pos[is.na(abs_pos)] <- -Inf
  abs_neg <- abs(t_neg); abs_neg[is.na(abs_neg)] <- -Inf
  use_pos <- abs_pos >= abs_neg
  t_stat  <- ifelse(use_pos, t_pos, t_neg)
  t_stat[both_na] <- NA_real_

  P.Value   <- 2 * pt(-abs(t_stat), df = df_resid)
  adj.P.Val <- p.adjust(P.Value, "fdr")

  topFeatures <- data.frame(
    pair_logFC,
    AveExpr   = ave_expr,
    t         = t_stat,
    P.Value   = P.Value,
    adj.P.Val = adj.P.Val,
    check.names = FALSE)

  ord <- order(topFeatures$adj.P.Val, na.last = TRUE)
  topFeatures <- topFeatures[ord, , drop = FALSE]

  dataSet$comp.res <- topFeatures
  dataSet$comp.res.list <- make_comp_res_list(
    topFeatures,
    stat.cols = c("AveExpr", "t", "P.Value", "adj.P.Val"))
  dataSet$de.method <- "wtt"

  if (verbose) {
    cat("Williams trend test (BMDExpress-style):",
        nrow(topFeatures), "features processed;",
        "df =", df_resid, "\n")
  }

  return(dataSet)
}



SetupDesignMatrix<-function(dataName="", deMethod){
  dataSet <- readDataset(dataName);
  paramSet <- readSet(paramSet, "paramSet");
  cls <- dataSet$cls;
  # ~ 0 + cls, plus additive covariate columns when an AI multi-factor run set
  # dataSet$adj.frame (covariate-adjusted limma); identical to before otherwise.
  design <- .ov_group_design(cls, dataSet$adj.frame)
  dataSet$design <- design;
  dataSet$de.method <- deMethod;
  dataSet$pval <- 0.05;
  dataSet$fc.val <- 1;

  saveSet(paramSet, "paramSet");
  return(RegisterData(dataSet));
}


# perform limma on given two groups selected 
# used by integarative analysis

#'Perform differential analysis using Limma method (meta-analysis)
#'@description Detect number of DE genes in individual data set for quality checking purposes 
#'@param dataName File name of data set.
#'@param grps Selected two groups for comparison
#'@param p.lvl P-value threshold
#'@param fc.lvl Fold-change threshold
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'
PerformLimmaDE<-function(dataName="", grps, p.lvl, fc.lvl=NULL){
  #save.image("limma.RDAta");
  dataSet <- readDataset(dataName);
  dataSet$pval <- p.lvl;
    dataSet$fc.lvl <- 0;

  if(length(levels(dataSet$cls))>2){ 
    grp.nms <- strsplit(grps, " vs. ")[[1]];
    sel.inx <- as.character(dataSet$cls) %in% grp.nms;
  }else{
    sel.inx <- rep(T, ncol(dataSet$data.norm));
  }
  
  group <- factor(dataSet$cls[sel.inx]); # note regenerate factor to drop levels 
  data <- dataSet$data.norm[, sel.inx];
  
  res.limma <- PerformLimma(data, group);
  res.all <- GetLimmaResTable(res.limma$fit.obj);
  
  if(!is.null(fc.lvl)){
    hit.inx <- abs(res.all$logFC)>= fc.lvl & res.all$adj.P.Val <= p.lvl
    dataSet$fc.lvl <- fc.lvl;

  }else{
    hit.inx <- res.all$adj.P.Val <= p.lvl
    dataSet$fc.lvl <- 0;

  }
  if(sum(hit.inx) == 0){
    return (c(1, 0, nrow(res.all)));
  }
  # note, hit.inx can contain NA, not T/F
  hit.inx <- which(hit.inx);
  res <- res.all[hit.inx, , drop=F];
  
  # rm .txt suffix for new names
  shortNm <- substring(dataName, 0, nchar(dataName)-4);
  fast.write(signif(res[,-1],5), file=paste("SigGenes_", shortNm, ".csv",sep=""));
  
  sig.count <- nrow(res);
  de.genes <- rownames(res);
  non.sig.count <- nrow(data)-sig.count;
  rm(res.all);
  
  gc();
  
  # record the sig gene vec
  output <- c(1, sig.count, non.sig.count);
  return(RegisterData(dataSet, output));
}

# perfor differential analysis for array/RNA seq data
# for two groups only (used for meta-analysis)
# With a study, the study is a term of the model (group + study), for data merged from several studies.
PerformLimma<-function(data, group, study = NULL){
  #print(identical(colnames(data), group))
  #print(colnames(data))
  #print(group)

  #print("limma");
  require(limma);
  if(is.null(study) || nlevels(factor(study)) < 2){
    design <- model.matrix(~-1 + group);
  }else{
    study <- factor(study);
    levels(study) <- paste0("s", seq_len(nlevels(study)));   # a study is named as its file is (E-GEOD-1.txt): not a name makeContrasts reads
    design <- model.matrix(~-1 + group + study);
  }
  fit <- lmFit(data, design);
  
  grps.cmp <- paste("group", levels(group)[2], " - ", "group", levels(group)[1], sep="");
  myargs <- list(grps.cmp, levels = design);
  contrast.matrix <- do.call(ContrastsForGroups, myargs);
  fit <- contrasts.fit(fit, contrast.matrix);
  fit <- eBayes(fit);
  gc();
  return (list(fit.obj=fit));
}

# get result table from eBayes fit object
GetLimmaResTable<-function(fit.obj){
  require(limma);
  resTable <- topTable(fit.obj, number=Inf, adjust.method="BH");
  if(!is.null(resTable$ID)){ # for older version
    rownames(resTable) <- resTable$ID;
    resTable$ID <- NULL;
  }
  return (resTable);
}

MultiCovariateRegression <- function(fileName,
                                     analysis.var, # metadata variable name
                                     ref = NULL, # reference class from analysis.var metadata (only if categorical)
                                     contrast = "anova",  # comparison class from analysis.var (only if categorical)
                                     blocking.factor = NULL, 
                                     robustTrend = F, 
                                     internal=F,
                                     useBatchCorrected=TRUE){ # whether returns 0/1 or dataset object

  dataSet <- readDataset(fileName);
  if(!exists('adj.vec')){ ## covariate to adjust for
    adj.vec <- "NA";
  }else{
    if(length(adj.vec) > 0){

    }else{
      adj.vec <- "NA"
    }
  }
  interim <- .multiCovariateRegression(dataSet, analysis.var, ref, contrast, blocking.factor, adj.vec, robustTrend, F, useBatchCorrected)
  if(is.list(interim)){
    res <- 1;
  }else{
    res <- interim;
  }
  return(res);
}

.multiCovariateRegression <- function(dataSet,
                                     analysis.var, # metadata variable name
                                     ref = NULL, # reference class from analysis.var metadata (only if categorical)
                                     contrast = "anova",  # comparison class from analysis.var (only if categorical)
                                     # fixed.effects = NULL,  
                                     blocking.factor = NULL, 
                                     adj.factors="NA",# metadata variables to adjust for
                                     robustTrend = F, 
                                     internal=F, # whether returns 0/1 or dataset object, T for metaanal covariate
                                     useBatchCorrected=TRUE){
  # load libraries
  library(limma);
  library(dplyr);
  
  # need a line for read dataSet
  msgSet <- readSet(msgSet, "msgSet");
  dataSet$rmidx <- NULL;

  # for embedded inside tools (ExpressAnalyst etc)
  if(internal){
    # a study is tested on its own values, not on the table ComBat corrected: the groups in ComBat's model pull every study's
    # group difference toward the common one, so the studies' p-values would depend on each other
    inmex.meta <- ov_qs_read(if(file.exists("inmex.meta.orig.qs")) "inmex.meta.orig.qs" else "inmex_meta.qs");
    feature_table <- inmex.meta$data[, colnames(inmex.meta$data) %in% colnames(dataSet$data.norm)];
  }else{
    feature_table <- dataSet$data.norm;
  }
  covariates <- dataSet$meta.info;

  matched_indices <- match(colnames(feature_table), rownames(covariates));
  covariates <- covariates[matched_indices, ,drop=F ];
  dataSet$meta.info <- covariates;
  #fixed.effects <- adj.vec
  # process covariates
  var.types <- lapply(covariates, class) %>% unlist();
  covariates[,c(var.types == "character")] <- lapply(covariates[,c(var.types == "character")], factor);

  # aggregate vars
  all.vars <- c(analysis.var);
  vars <- c(analysis.var);

  if(all(adj.factors != "NA")){
    vars = c(vars, adj.factors);
  }
  
  if(!is.null(blocking.factor) && !is.na(blocking.factor) && blocking.factor!="NA" && blocking.factor!="" ){
    all.vars = c(all.vars, blocking.factor);
  }

  all.vars<- unique(all.vars);
    
  covariates <- covariates[,unique(c(vars, all.vars)),drop=F];
  rmidx <-which(apply(covariates, 1, function(x) "NA" %in% x))
  
  if(length(rmidx)>0){
    covariates <- covariates[-rmidx,,drop=F];
    dataSet$rmidx <- rmidx;
  }
  feature_table <- feature_table[,colnames(feature_table) %in% rownames(covariates)];
  
  if(!identical(colnames(feature_table), rownames(covariates))){
    msgSet$current.msg <- "Error - order of samples got mixed up between tables";
    saveSet(msgSet, "msgSet");
    return(0)
  }



  # get analysis type - safely check if analysis.var exists in disc.inx
  analysis.type <- NA
  if(!is.null(dataSet$disc.inx) && analysis.var %in% names(dataSet$disc.inx)){
    analysis.type <- ifelse(dataSet$disc.inx[analysis.var], "disc", "cont")
  }

  if(is.na(analysis.type) || length(analysis.type) == 0){
    msgSet$current.msg <- paste("Analysis variable", analysis.var, "not found in metadata index!");
    saveSet(msgSet, "msgSet");
    return(0)
  }
  
  if(analysis.type == "disc"){
    # build design and contrast matrix
    #  covariates[, analysis.var] <- covariates[, analysis.var] %>% make.names() %>% factor();
    #str(covariates)
    grp.nms <- levels(covariates[, analysis.var]);
    
    if(any(grepl("(^[0-9]+).*", grp.nms))){
      grp.nms <- paste0(analysis.var,"_",grp.nms);
      if(!(is.null(ref))& ref!="NA"){
        ref <- paste0(analysis.var,"_", ref)
      }
      if(contrast!="anova"){
        contrast <- paste0(analysis.var,"_", contrast)
      }     
    }
    
    for(col in 1:ncol(covariates)){
      col_name <- colnames(covariates)[col]
      # Check if column exists in cont.inx before accessing
      if(!is.null(dataSet$cont.inx) && col_name %in% names(dataSet$cont.inx) && dataSet$cont.inx[col_name]){
        covariates[,col] <- as.numeric(as.character(covariates[,col]))
      }
    }
    
    design <- model.matrix(formula(paste0("~ 0", paste0(" + ", vars, collapse = ""))), data = covariates);
    colnames(design)[1:length(grp.nms)] <- grp.nms;
    myargs <- list();
    if(contrast == "anova"){ 
      contrasts <- grp.nms[grp.nms != ref];
      myargs <- as.list(paste(contrasts, "-", ref, sep = "")); 
    } else {
      myargs <- as.list(paste(contrast, "-", ref, sep = ""));
    }
    myargs[["levels"]] <- design;
    contrast.matrix <- do.call(ContrastsForGroups, myargs);
    
    # handle blocking factor
    if (is.null(blocking.factor) | is.na(blocking.factor) | blocking.factor=="NA" | blocking.factor == "") {
      fit <- lmFit(feature_table, design);
    } else {
      block.vec <- covariates[,blocking.factor];
      corfit <- duplicateCorrelation(feature_table, design, block = block.vec);
      fit <- lmFit(feature_table, design, block = block.vec, correlation = corfit$consensus);
    }

    # get results
    fit <- contrasts.fit(fit, contrast.matrix);
    fit <- eBayes(fit, trend=robustTrend, robust=robustTrend);
    rest <- topTable(fit, number = Inf);
    # limma >= 3.x topTable prepends an "ID" column when rownames(fit) is
    # non-null (i.e. always — feature_table carries gene IDs as rownames).
    # Downstream `make_comp_res_list` and `GetSigGenes` assume the first
    # column is the logFC, so strip the ID column the same way
    # `GetLimmaResTable` already does. Without this, comp.res.list gets a
    # character "ID" column that crashes abs(logfc.mat) in GetSigGenes
    # with "non-numeric-alike variable(s) in data frame: ID".
    if (!is.null(rest$ID)) { rownames(rest) <- rest$ID; rest$ID <- NULL; }

    if(contrast != "anova"){
      colnames(rest)[1] <- myargs[[1]];
      grp.nms<-c(ref,contrast)
      
    }
    #for meta-anal
    if(internal){
        ### get results with no adjustment
        design <- model.matrix(formula(paste0("~ 0", paste0(" + ", analysis.var, collapse = ""))), data = covariates);
        colnames(design)[1:length(grp.nms)] <- grp.nms;
        myargs[["levels"]] <- design;
        contrast.matrix <- do.call(ContrastsForGroups, myargs);
        fit <- lmFit(feature_table, design)
        fit <- contrasts.fit(fit, contrast.matrix);
        fit <- eBayes(fit, trend=robustTrend, robust=robustTrend);
        res.noadj <- topTable(fit, number = Inf);
        if (!is.null(res.noadj$ID)) { rownames(res.noadj) <- res.noadj$ID; res.noadj$ID <- NULL; }
        dataSet$res.noadj <- res.noadj;
    }

    dataSet$contrast.matrix <- contrast.matrix;
    dataSet$par1 <-  myargs[[1]];
    dataSet$grp.nms <- ifelse(any(grepl("(^[0-9]+).*", grp.nms)), paste0(analysis.var,"_",grp.nms),grp.nms);
  } else {

    # build design matrix
    # Safely get cont.inx values for vars, defaulting to FALSE if not found
    types <- logical(length(vars))
    names(types) <- vars
    if(!is.null(dataSet$cont.inx)){
      for(i in seq_along(vars)){
        if(vars[i] %in% names(dataSet$cont.inx)){
          types[i] <- dataSet$cont.inx[vars[i]]
        }
      }
    }

    contIdx <- as.numeric(which(types))
    if(length(contIdx) > 0){
      covariates[,contIdx] <- unlist(lapply(covariates[,contIdx], function(x) as.numeric(as.character((x)))));
    }

    if (all(types)) {
      design <- model.matrix(formula(paste0("~", paste0(" + ", vars, collapse = ""))), data = covariates);
    } else {
      design <- model.matrix(formula(paste0("~ 0", paste0(" + ", vars, collapse = ""))), data = covariates);
    }
    
    # handle blocking factor
    if (is.null(blocking.factor) | is.na(blocking.factor) | blocking.factor=="NA") {
      fit <- lmFit(feature_table, design);
    } else {
      block.vec <- covariates[, blocking.factor];
      corfit <- duplicateCorrelation(feature_table, design, block = block.vec);
      fit <- lmFit(feature_table, design, block = block.vec, correlation = corfit$consensus);
    }
    
    # get results
    fit <- eBayes(fit, trend=robustTrend, robust=robustTrend);
    rest <- topTable(fit, number = Inf, coef = analysis.var);
    # See note above: strip the ID column that newer limma topTable
    # injects when fit has rownames. Otherwise it ends up as col 1,
    # gets renamed by the line below, and the real logFC ends up at col 2.
    if (!is.null(rest$ID)) { rownames(rest) <- rest$ID; rest$ID <- NULL; }
    colnames(rest)[1] <- dataSet$par1 <- analysis.var;
    
    ### get results with no adjustment
    if(internal){
    design <- model.matrix(formula(paste0("~", analysis.var)), data = covariates);
    fit <- eBayes(lmFit(feature_table, design), trend=robustTrend, robust=robustTrend);
    res.noadj <- topTable(fit, number = Inf);
    if (!is.null(res.noadj$ID)) { rownames(res.noadj) <- res.noadj$ID; res.noadj$ID <- NULL; }
    dataSet$res.noadj <- res.noadj;
    }
  }

  dataSet$design <- design;
  dataSet$contrast.type <- analysis.type;
  dataSet$comp.res <- rest;
  dataSet$comp.res.list <- make_comp_res_list(rest)
  dataSet$de.method <- "limma"
  dataSet$comp.type <- "default"
  dataSet$fit.obj <- fit;

  dataSet$pval <- 0.05;
  dataSet$fc.val <- 1;
  dataSet$analysis.var <- analysis.var;
  dataSet$de.adj <- adj.factors;

  if(all(adj.factors != "NA")){
    dataSet$de.adj <- "NA"
  }else{
    dataSet$de.adj <- adj.factors;
  }

  RegisterData(dataSet);
  return(dataSet);
}
make_comp_res_list <- function(resTab,
                               stat.cols = c("AveExpr", "F", "t",
                                             "P.Value", "adj.P.Val",
                                             "B", "FDR"))
{
  ## detect logFC columns automatically -------------------------------
  lfc.cand <- setdiff(colnames(resTab), stat.cols)

  ## strip common suffix/prefix for the test
  strip_logfc <- function(x)
      sub("\\.logFC$","",
      sub("^logFC\\.","", x, ignore.case = TRUE), ignore.case = TRUE)

  uniq.core <- unique(strip_logfc(lfc.cand))

  if (length(uniq.core) == 0L) {
      AddErrMsg("Could not detect any log-fold-change columns automatically. Pass lfc.cols explicitly.");
      return(0);
  }

  ## build list --------------------------------------------------------
  out <- lapply(uniq.core, function(core) {

            ## match any of the naming patterns for this contrast
            pat <- paste0("^(", core,
                          "|logFC\\.", core,
                          "|", core, "\\.logFC)$")
            this.lfc <- grep(pat, colnames(resTab), value = TRUE)

            if (length(this.lfc) == 0L)
                stop("Unexpected: no column matched for contrast ", core)

            df <- resTab[ , c(this.lfc[1], stat.cols[stat.cols %in% colnames(resTab)]),
                          drop = FALSE]
            colnames(df)[1] <- "logFC"
            df
         })
  names(out) <- uniq.core
  out
}

parse_contrast_groups <- function(contrast_str) {
  comps <- strsplit(contrast_str, " vs\\.?\\s*")[[1]]
  if (length(comps) != 2) stop(paste("Invalid contrast format:", contrast_str))
  return(comps)
}

.get.interaction.results <- function(dds.path = "deseq.res.obj.rds") {
  dds <- ov_qs_read(dds.path)
  cat("Available result names:\n")
  
  # Automatically detect the interaction term
  interaction_name <- grep("factorA.*factorB.*", resultsNames(dds), value = TRUE)
  if (length(interaction_name) == 0) {
    AddErrMsg("No interaction term found in model.");
    return(0);
  }

  cat("Extracting interaction term:", interaction_name, "\n")
  res <- results(dds, name = interaction_name[1], independentFiltering = FALSE, cooksCutoff = Inf)

  # Format results
  topFeatures <- data.frame(res@listData)
  rownames(topFeatures) <- rownames(res)
  colnames(topFeatures) <- sub("padj", "adj.P.Val", colnames(topFeatures))
  colnames(topFeatures) <- sub("pvalue", "P.Value", colnames(topFeatures))
  colnames(topFeatures) <- sub("log2FoldChange", "logFC", colnames(topFeatures))
  topFeatures <- topFeatures[c("logFC", "baseMean", "lfcSE", "stat", "P.Value", "adj.P.Val")]
  topFeatures <- topFeatures[order(topFeatures$P.Value), ]

  return(topFeatures)
}

prepareEdgeRContrast <- function(dataSet,
                                 anal.type  = "reference",
                                 par1       = NULL,
                                 par2       = NULL,
                                 nested.opt = "intonly") {
  msgSet <- readSet(msgSet, "msgSet")
  set.seed(1337)
  require(limma)

  cls_raw      <- factor(dataSet$cls)
  raw_levels   <- levels(cls_raw)
  syn_levels   <- make.names(raw_levels)

  cls_syn      <- factor(cls_raw, levels = raw_levels, labels = syn_levels)

  dataSet$cls_raw   <- cls_raw
  dataSet$cls       <- cls_syn               # <- modeling uses sanitized
  dataSet$grp.nms   <- syn_levels
  dataSet$grp.nms_raw <- raw_levels
  dataSet$comp.type <- anal.type
  dataSet$par1      <- par1

  # ~ 0 + group [+ additive covariates]. Group columns keep the syn_level names so
  # the makeContrasts(levels = design) call below applies unchanged; covariate
  # columns (when dataSet$adj.frame is set) are nuisance terms with 0 weight in the
  # group contrasts. This is also the FIX for the old block path, which rebuilt an
  # intercept design (~ grp.fac + blk.fac) in the child that did NOT match this
  # contrast matrix's columns.
  design <- .ov_group_design(cls_syn, dataSet$adj.frame)

  # helper: map a UI label (raw or syn) into sanitized
  to_syn <- function(x) {
    if (is.null(x)) return(NULL)
    x <- trimws(as.character(x))
    if (!nzchar(x)) return(NULL)
    if (x %in% raw_levels) return(make.names(x))
    x
  }

  # parse "A vs. B" (accept raw or syn on either side)
  parse_vs <- function(x) {
    if (is.null(x)) return(c(NA_character_, NA_character_))
    parts <- strsplit(x, "\\s*vs\\.?\\s*", perl = TRUE)[[1]]
    if (length(parts) != 2) return(c(NA_character_, NA_character_))
    c(to_syn(parts[1]), to_syn(parts[2]))
  }

  ## build contrasts using sanitized tokens
  if (anal.type == "reference") {
    ref_syn <- to_syn(par1)
    if (is.null(ref_syn) || !(ref_syn %in% syn_levels)) {
      AddErrMsg(paste0("`par1` must specify a valid reference level. You gave '",
           if (is.null(par1)) "NULL" else par1,
           "'. Valid (raw): ", paste(raw_levels, collapse = ", ")));
      return(0);
    }
    others <- setdiff(syn_levels, ref_syn)
    conts  <- setNames(lapply(others, \(g) paste0(g, " - ", ref_syn)),
                       paste0(others, "_vs_", ref_syn))

  } else if (anal.type == "default") {
    combs <- combn(syn_levels, 2, simplify = FALSE)
    conts <- setNames(lapply(combs, \(x) paste0(x[1], " - ", x[2])),
                      sapply(combs, \(x) paste0(x[1], "_vs_", x[2])))

  } else if (anal.type == "time") {
    tm <- syn_levels
    conts <- setNames(lapply(seq_len(length(tm) - 1L),
                             \(i) paste0(tm[i + 1L], " - ", tm[i])),
                      paste0(tm[-1], "_vs_", tm[-length(tm)]))

  } else if (anal.type == "custom") {
    grp <- parse_vs(par1)
    if (anyNA(grp) || !all(grp %in% syn_levels)) {
      AddErrMsg(paste0("`par1` must be 'A vs. B'. Valid (raw): ",
           paste(raw_levels, collapse = ", ")));
      return(0);
    }
    conts <- setNames(list(paste0(grp[1], " - ", grp[2])),
                      paste0(grp[1], "_vs_", grp[2]))

  } else if (anal.type == "nested") {
    g1 <- parse_vs(par1); g2 <- parse_vs(par2)
    if (anyNA(g1) || anyNA(g2) || !all(c(g1, g2) %in% syn_levels)) {
      AddErrMsg(paste0("`par1` and `par2` must be 'A vs. B'. Valid (raw): ",
           paste(raw_levels, collapse = ", ")));
      return(0);
    }
    if (identical(nested.opt, "intonly")) {
      expr  <- paste0("(", g1[1], " - ", g1[2], ") - (", g2[1], " - ", g2[2], ")")
      nm    <- paste0(g1[1], "_vs_", g1[2], "_minus_", g2[1], "_vs_", g2[2])
      conts <- setNames(list(expr), nm)
    } else {
      expr1 <- paste0(g1[1], " - ", g1[2])
      expr2 <- paste0(g2[1], " - ", g2[2])
      expr3 <- paste0("(", g1[1], " - ", g1[2], ") - (", g2[1], " - ", g2[2], ")")
      conts <- c(setNames(list(expr1), paste0(g1[1], "_vs_", g1[2])),
                 setNames(list(expr2), paste0(g2[1], "_vs_", g2[2])),
                 setNames(list(expr3), paste0("int_", g1[1], g1[2], "_vs_", g2[1], g2[2])))
    }

  } else {
    AddErrMsg(paste0("Unsupported `anal.type`: ", anal.type));
    return(0);
  }

  contrast.matrix <- do.call(ContrastsForGroups, c(conts, list(levels = design)))

  dataSet$design          <- design
  dataSet$contrast.matrix <- contrast.matrix
  dataSet$contrast.names  <- colnames(contrast.matrix)
  dataSet$contrast.type   <- anal.type
  dataSet$filename        <- paste0("edgeR_", anal.type, "_", dataSet$de.method)

  RegisterData(dataSet)
  dataSet
}

#' Contrast matrix for groups of any name
#'
#' The same matrix as limma's makeContrasts. makeContrasts reads a comparison as an R formula, so it stops at a group
#' called "Wild type", "High-fat" or "5 mg/kg". Here the group names are looked up as they are written.
#' @param ... Comparisons such as "A-B" or "(A-B)-(C-D)"; a named one gives its column that name
#' @param contrasts The comparisons as one character vector
#' @param levels The design matrix, a factor, or the names of its columns
ContrastsForGroups <- function(..., contrasts = NULL, levels) {
  lev <- if (is.factor(levels)) base::levels(levels) else if (is.null(dim(levels))) as.character(levels) else colnames(levels)
  lev[lev == "(Intercept)"] <- "Intercept"
  n <- length(lev)
  con <- c(unlist(list(...)), contrasts)
  nms <- if (is.null(names(con))) rep("", length(con)) else names(con)
  nms[!nzchar(nms)] <- con[!nzchar(nms)]
  one <- function(x) {
    # a comparison of two groups, by far the most common
    hit <- which(outer(lev, lev, paste, sep = "-") == x | outer(lev, lev, paste, sep = " - ") == x, arr.ind = TRUE)
    if (nrow(hit) == 1L) { v <- numeric(n); v[hit[1, 1]] <- v[hit[1, 1]] + 1; v[hit[1, 2]] <- v[hit[1, 2]] - 1; return(v) }
    # otherwise an expression: each group name, the longest that fits, is replaced by a plain one
    out <- ""; i <- 1L; len <- nchar(x); by.len <- order(-nchar(lev)); w <- nchar(lev)
    while (i <= len) {
      k <- 0L
      if (i == 1L || grepl("[-+*/( ]", substr(x, i - 1L, i - 1L))) for (j in by.len) {
        if (w[j] > 0L && substr(x, i, i + w[j] - 1L) == lev[j] && (i + w[j] > len || grepl("[-+*/) ]", substr(x, i + w[j], i + w[j])))) { k <- j; break }
      }
      if (k > 0L) { out <- paste0(out, ".L", k); i <- i + w[k] } else { out <- paste0(out, substr(x, i, i)); i <- i + 1L }
    }
    env <- stats::setNames(lapply(seq_len(n), function(k) as.numeric(seq_len(n) == k)), paste0(".L", seq_len(n)))
    v <- tryCatch(eval(parse(text = out), env, baseenv()), error = function(e) NULL)
    if (!is.numeric(v) || length(v) != n)
      stop("The comparison \"", x, "\" does not fit the groups of the data: ", paste(lev, collapse = ", "), call. = FALSE)
    v
  }
  matrix(unlist(lapply(con, one)), nrow = n, dimnames = list(Levels = lev, Contrasts = unname(nms)))
}
