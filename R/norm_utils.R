##################################################
## R script for ExpressAnalyst
## Description: functions for quality check boxplot
## Authors: 
## Jeff Xia, jeff.xia@mcgill.ca
## Guangyan Zhou, guangyan.zhou@mail.mcgill.ca
###################################################


#'Perform data normalization
#'@description Filtering and Normalizing gene expression data
#'@param norm.opt Normalization method to be used
#'@param var.thresh Variance threshold
#'@param abundance Relative abundance threshold
#'@param count.thresh Count threshold for RNA-seq data and abundance threshold for microarray data
#'@param filterUnmapped, boolean, whether to filter unmapped genes or not
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'
ov_bridge_dir <- function() {
  bridge_dir <- file.path(getwd(), ".ov_tmp")
  if (!dir.exists(bridge_dir)) {
    dir.create(bridge_dir, recursive = TRUE, showWarnings = FALSE)
  }
  bridge_dir
}

ov_bridge_file <- function(suffix) {
  file.path(
    ov_bridge_dir(),
    paste0("bridge_", paste0(sample(letters, 6, replace = TRUE), collapse = ""), "_", suffix, ".qs2")
  )
}

# The mean at which the running median of the gene standard deviations peaks (the numbers meanSdPlot draws, .meanSdStats), or NA when the line is highest at its left
# end (no low-expression hook), peaks beyond its middle, or rises by less than its own wobble.
.trendCutoff <- function(x) {
  st <- .meanSdStats(as.matrix(x), ranks = FALSE)
  if (is.null(st)) return(NA_real_)
  q <- as.numeric(st$quantile); sdv <- as.numeric(st$sd); ok <- is.finite(q) & is.finite(sdv); q <- q[ok]; sdv <- sdv[ok]
  if (length(sdv) < 8L) return(NA_real_)
  i <- which.max(sdv)
  if (i <= 2L || i > length(sdv) / 2) return(NA_real_)
  if (sdv[i] - min(sdv[seq_len(i)]) < 0.05 * sdv[i]) return(NA_real_)
  q[i]
}
# Filters a table of read counts by that cutoff, BEFORE normalization: the genes whose mean log2 counts-per-million is below the peak of the trend are removed (the
# upward hook at the low end of the mean-sd plot: genes too weakly expressed to measure well), once more if a slight hook remains, and no further. Nothing is removed
# from a table that is not read counts, that has no hook, or that would lose more than half of its genes. Returns list(data, cutoff, before, after, steps, note).
.trendCutFilter <- function(data) {
  m <- suppressWarnings(as.matrix(data)); mode(m) <- "numeric"; fin <- m[is.finite(m)]
  n0 <- nrow(m); none <- list(data = data, cutoff = NA_real_, before = n0, after = n0, steps = 0L, note = "none")
  if (!length(fin) || any(fin < 0) || max(fin) < 50 || n0 < 200L || ncol(m) < 3L) { none$note <- "not counts"; return(none) }
  lib <- colSums(m, na.rm = TRUE); lib[lib <= 0] <- 1
  lc <- log2(t(t(m) / lib) * 1e6 + 1)                      # the view the trend is read on; the run's own normalization follows on the genes kept
  keep <- rep(TRUE, n0); cut <- NA_real_; steps <- 0L
  for (k in 1:2) {
    c1 <- .trendCutoff(lc[keep, , drop = FALSE])
    if (!is.finite(c1) || (is.finite(cut) && c1 <= cut)) break
    k2 <- keep & rowMeans(lc, na.rm = TRUE) >= c1
    if (sum(k2) < 0.5 * n0) { if (k == 1L) { none$cutoff <- c1; none$note <- "half"; return(none) }; break }
    keep <- k2; cut <- c1; steps <- k
  }
  if (steps == 0L) return(none)
  list(data = data[keep, , drop = FALSE], cutoff = cut, before = n0, after = sum(keep), steps = steps, note = "cut")
}

PerformNormalization <- function(dataName, norm.opt, var.thresh, count.thresh, filterUnmapped,
                                 islog = "false", countOpt = "sum") {
  #save.image("norm.RData");
  paramSet <- readSet(paramSet, "paramSet");
  msgSet   <- readSet(msgSet, "msgSet");
  dataSet  <- readDataset(dataName);
  msg <- ""

  ds <- ov_qs_read("data.raw.qs");
  msgSet$current.msg <- c(msgSet$current.msg, paste0("Diagnostic before filtering: samples=", ncol(ds), 
                                                    " features=", nrow(ds),
                                                    " zeros=", sum(ds==0),
                                                    " min=", min(ds, na.rm=T),
                                                    " max=", max(ds, na.rm=T)))
  saveSet(msgSet,"msgSet")

  # reload the original annotated counts before filtering so each normalization run starts from raw data
  if (file.exists("orig.data.anot.qs")) {
    raw.annot <- ov_qs_read("orig.data.anot.qs")
  } else if (file.exists("data.raw.qs")) {
    raw.annot <- ov_qs_read("data.raw.qs")
  } else {
    raw.annot <- dataSet$data.norm
  }
  ov_qs_save(raw.annot, file = "data.anot.qs")
  data <- PerformFiltering(dataSet, var.thresh, count.thresh, filterUnmapped, countOpt)
  # The low-expression cut read from the mean-sd trend (off unless the option is set): part of the filtering, so the normalization below is computed on the genes that remain.
  suppressWarnings(try(rm("trend.cut", envir = globalenv()), silent = TRUE))
  if (isTRUE(getOption("ExpressAnalystR.trend.cut", FALSE)) && identical(as.character(dataSet$type)[1], "count")) {
    tc <- tryCatch(.trendCutFilter(data), error = function(e) NULL)
    if (!is.null(tc)) { data <- tc$data; tc$data <- NULL; assign("trend.cut", tc, envir = globalenv()) }
  }
  .save.annotated.data(data)
  msg <- paste(filt.msg, msg)

  data <- sanitizeSmallNumbers(data)
  diag.filtered <- paste0("Diagnostic after filtering: rows=", nrow(data),
                          " cols=", ncol(data),
                          " zeros=", sum(data == 0, na.rm=T))
  msgSet$current.msg <- c(msgSet$current.msg, diag.filtered)
  saveSet(msgSet, "msgSet")

  pre.logged <- FALSE; up.log <- FALSE   # for data.state: this run logged the values itself / the values came already on a log scale
  if (dataSet$type == "prot") {
    diag.prot <- paste0("Diagnostic before normalization (prot): norm.opt=", norm.opt,
                        " rows=", nrow(data), " cols=", ncol(data))
    msgSet$current.msg <- c(msgSet$current.msg, diag.prot)
    saveSet(msgSet, "msgSet")
    if (islog == "true" || norm.opt == "Rlr" || norm.opt == "Loess") {
      data <- NormalizeData(data, "log", "NA", "NA")
      pre.logged <- TRUE
      msg  <- paste(norm.msg, msg)
    }
  }

  # ── Normalization is chosen by what the DATA IS, not by what was requested ──────
  #   count data            -> TMM        (library-size factors; integers, non-negative)
  #   raw continuous values -> VSN        (variance-stabilizing; intensities, non-negative)
  #   already log scale     -> median     (per-sample centring only; may be signed)
  # A requested count method applied to already-log data is not merely suboptimal: MORlog
  # aborts on negatives and CPM/voom is meaningless on log ratios, which is how two of the
  # three shipped meta studies failed outright. The override only fires when the request
  # disagrees with the data, and it is always reported to the user.
  # Stale-flag guard: this global must exist ONLY when THIS run switched. One global env
  # is kept per user across runs, so leaving it set reports a replacement that did not
  # happen for the next dataset.
  suppressWarnings(try(rm(".OmicsVerse.norm.autoswitch", envir = globalenv()), silent = TRUE))

  if (norm.opt %in% c("logcount", "RLE", "TMM", "MORlog", "vsn")) {
    m.chk <- suppressWarnings(as.matrix(data)); mode(m.chk) <- "numeric"
    fin      <- m.chk[is.finite(m.chk)]
    has.neg  <- any(fin < 0)
    non.int  <- length(fin) > 0 && mean(abs(fin - round(fin)) > 1e-8) > 0.5
    small    <- length(fin) > 0 && max(abs(fin)) < 50
    is.log   <- has.neg || (non.int && small)
    up.log   <- is.log

    # Override ONLY when the requested method is INVALID for this data, never merely
    # because another method might suit it better. Rewriting a valid request would change
    # the numbers a caller gets from the same input and the same UI selection, and would
    # collapse the normalization sweeps (which deliberately run logcount/TMM/RLE/MORlog
    # over the SAME matrix) into one method reported four times.
    want <- if (is.log) "median" else norm.opt

    if (!identical(want, norm.opt)) {
      why <- paste0("already on a log scale (",
                    if (has.neg) "contains negative values" else "small non-integer values", ")")
      picked <- "per-sample median centring"
      msg <- paste(msg, paste0("Input is ", why, "; '", norm.opt, "' was replaced by ",
                               picked, "."), collapse = " ")
      # Publish the decision so it reaches the USER, not just the R log. The workflow
      # layer attaches this to the Normalization manifest block.
      assign(".OmicsVerse.norm.autoswitch",
             paste0("Normalization was chosen from the data rather than the request: this ",
                    "dataset is ", why, ", so ", picked, " was applied instead of '",
                    norm.opt, "'.",
                    if (is.log) paste0(" Samples are put on a common scale and nothing else ",
                                       "is transformed, so fold-changes stay on the original ",
                                       "log scale.") else ""),
             envir = globalenv())
      norm.opt <- want
    }
  }

  # Array intensities on a LINEAR scale (MAS5 values, a series matrix as GEO serves it) reached the differential test unlogged when no log
  # transformation was asked ("none", "quantile"): limma fitted the intensities and called their differences log fold changes (the estrogen
  # example unlogged: "logFC" 3,214 for a 2.8-fold change, and 220 significant probes where its log2 values give 390). They are log2-transformed
  # first, by GEO2R's rule for "not yet logged" (99th percentile above 100, or a range above 50 with a positive lower quartile), and it is said.
  if (identical(dataSet$type, "array") && norm.opt %in% c("none", "quantile")) {
    m.chk <- suppressWarnings(as.matrix(data)); mode(m.chk) <- "numeric"
    qx <- stats::quantile(m.chk, c(0, 0.25, 0.5, 0.75, 0.99, 1), na.rm = TRUE, names = FALSE)
    if (all(is.finite(qx)) && (qx[5] > 100 || (qx[6] - qx[1] > 50 && qx[2] > 0))) {
      data <- NormalizeData(data, "log", "NA", "NA")
      if (length(data) == 1) return(0)
      pre.logged <- TRUE
      msg <- paste(msg, "Input intensities are on a linear scale; they were log2-transformed.", collapse = " ")
      assign(".OmicsVerse.norm.autoswitch",
             paste0("The intensities are on a linear scale (99th percentile ", format(signif(qx[5], 3), big.mark = ","),
                    "), so they were log2-transformed before ",
                    if (identical(norm.opt, "quantile")) "quantile normalization" else "the analysis",
                    ": a differential test of array data reads log2 intensities, and its fold changes are log2 fold changes."),
             envir = globalenv())
    }
  }

  # "median" is applied here (no downstream branch handles it): centre each sample on its
  # own median. This is a SAMPLE-wise shift, not per-feature Z-scaling — Z-scaling would
  # standardize each FEATURE across samples, after which a "logFC" is in SD units, which
  # would corrupt cross-study effect-size pooling and mislabel the fold-change axis.
  if (identical(norm.opt, "median")) {
    m.num <- suppressWarnings(as.matrix(data)); mode(m.num) <- "numeric"
    anchor <- apply(m.num, 2, stats::median, na.rm = TRUE)
    col.min <- suppressWarnings(apply(m.num, 2, min, na.rm = TRUE))
    # Left-censored / floor-imputed data can put the median ON the sample minimum, where it
    # carries no information; anchor on the upper quartile there instead.
    if (any(is.finite(anchor) & is.finite(col.min) & (anchor <= col.min + 1e-8)))
      anchor <- apply(m.num, 2, stats::quantile, probs = 0.75, na.rm = TRUE)
    anchor[!is.finite(anchor)] <- 0
    data <- sweep(m.num, 2, anchor - stats::median(anchor, na.rm = TRUE), "-")
    islog <- "true"
    msg <- paste(msg, "Per-sample median centring.", collapse = " ")
  }

  # Publish the method that will ACTUALLY be applied. A sweep that offers several
  # candidates over the same matrix needs this to tell a real comparison from one where
  # two candidates resolved to the same thing.
  assign(".OmicsVerse.norm.effective", norm.opt, envir = globalenv())

  paramSet$norm.opt   <- norm.opt
  paramSet$var.perc   <- var.thresh
  paramSet$abun.perc  <- count.thresh

  if (identical(norm.opt, "MORlog")) {

    m <- as.matrix(data)
    if (any(m < 0, na.rm = TRUE)) {
      AddErrMsg("MORlog expects non-negative count data.")
      return(0)
    }
    if (!is.integer(m)) m <- round(m)

    bridge_in <- ov_bridge_file("in")
    bridge_out <- sub("_in.qs2", "_out.qs2", bridge_in)
    ov_qs_save(list(m = m), bridge_in, preset = "fast")
    on.exit(unlink(c(bridge_in, bridge_out)), add = TRUE)

    run_func_via_microservice(
      func = function(wd, bridge_in, bridge_out) {
        setwd(wd)
        require(DESeq2)
        input <- ov_qs_read(bridge_in)
        cd <- S4Vectors::DataFrame(row.names = colnames(input$m))
        dds <- DESeq2::DESeqDataSetFromMatrix(countData = input$m, colData = cd, design = ~ 1)
        # fall back to the "poscounts" estimator when the default median-of-ratios
        # method can't compute geometric means (every gene has at least one zero)
        dds <- tryCatch(
          DESeq2::estimateSizeFactors(dds),
          error = function(e) DESeq2::estimateSizeFactors(dds, type = "poscounts")
        )
        norm_counts <- DESeq2::counts(dds, normalized = TRUE)
        result <- log2(norm_counts + 1)
        ov_qs_save(result, bridge_out, preset = "fast")
      },
      args = list(wd = getwd(), bridge_in = bridge_in, bridge_out = bridge_out),
      timeout_sec = 300
    )

    response <- if (file.exists(bridge_out)) ov_qs_read(bridge_out) else NULL
    if (is.null(response)) { AddErrMsg("MORlog normalization failed in child process"); return(0) }
    data <- response

    msg <- paste("[MORlog] Applied DESeq2 median-of-ratios size-factor normalization and log2(x+1).", msg)
  } else if (identical(norm.opt, "median")) {
    # Applied above: the per-sample shift of log values. NormalizeData's "median" divides each sample by its median,
    # which, on the centred values, divided every value by one common number and shrank every log fold change by it.
  } else {
    # ---- existing generic normalization ----
    data <- NormalizeData(data, norm.opt, "NA", "NA")
    msg  <- paste(norm.msg, msg)
  }

  if (paramSet$oneDataAnalType == "dose" && min(data) < 0) {
    add.val <- abs(min(data)) + 0.05 * abs(min(data))
    data <- data + add.val
  }

  dataSet$data.norm <- data
  # What this run did to the scale of the values, kept beside the table so a later step reads it and does not guess it from the numbers. Only what this function itself decided or was told.
  logged <- pre.logged || norm.opt %in% c("log", "vsn", "logcount", "RLE", "TMM", "MORlog", "clr", "LogNorm", "upperquartile")
  in.scale <- if (identical(as.character(dataSet$type)[1], "count")) { if (up.log) "log" else "counts" }
              else if (pre.logged || norm.opt %in% c("log", "vsn", "LogNorm")) "intensity"
              else if (identical(dataSet$type, "array") && norm.opt %in% c("none", "quantile")) "log"   # the linear-scale test above found a log scale
              else "other"
  dataSet$data.state <- list(input.scale = in.scale,
                             scale = if (logged || identical(in.scale, "log")) "log" else if (identical(norm.opt, "CrNorm")) "other" else in.scale,
                             transform = if (logged) "log2" else "none", normalization = norm.opt, batch.removed = FALSE, as.is = FALSE)
  fast.write(sanitizeSmallNumbers(data), file = "data_normalized.csv")
  ov_qs_save(data, file = "data.stat.qs")

  msgSet$current.msg <- msg
  saveSet(msgSet,   "msgSet")
  saveSet(paramSet, "paramSet")
  return(RegisterData(dataSet))
}


PerformFiltering <- function(dataSet, var.thresh, count.thresh, filterUnmapped, countOpt){
  msg <- "";
  if(filterUnmapped == "false"){
    # need to update those with annotations
    data1 <- ov_qs_read("data.raw.qs");
    colnames(data1) <- colnames(dataSet$data.norm)
    anot.id <- ov_qs_read("annotation.qs");
    hit.inx <- !is.na(anot.id);
    rownames(data1)[hit.inx] <- anot.id[hit.inx];
    res <- RemoveDuplicates(data1, .dup.merge.opt(dataSet$type, dataSet$dup.opt), quiet=T, paramSet, msgSet);
    data1 <- res[[1]];
    msgSet <- res[[2]];
    raw.data.anot <- data1;
    msg <- "Only features with annotations are kept for further analysis.";
  }else{
    if(dataSet$type=="prot"){
     raw.data.anot <- ov_qs_read("data.missed.qs");
    }else{
     raw.data.anot <- ov_qs_read("orig.data.anot.qs");
    }
   colnames(raw.data.anot) <- colnames(dataSet$data.norm)
  }
  
  data <- raw.data.anot;
  data<- data[,which(colnames(data)%in% rownames(dataSet$meta.info))]
  # PERFORMANCE FIX (Issue #1): Use vectorized row operations instead of apply()
  # rowSums/rowMeans are 60-100x faster than apply(data, 1, sum/mean)
  # Critical for normalization - affects 100% of users
  if (countOpt == "cpm") {
    lib.sizes <- colSums(data, na.rm = TRUE)
    cpm <- t(t(data) / lib.sizes) * 1e6
    signal <- rowMeans(cpm, na.rm = TRUE)
  } else if (countOpt == "sum") {
    signal <- rowSums(data, na.rm = TRUE)
  } else if (countOpt == "median") {
    signal <- apply(data, 1, median, na.rm = TRUE)
  } else {
    signal <- rowMeans(data, na.rm = TRUE)
  }
  # Abundance filter. For count data a feature is kept when it reaches the CPM cutoff in at
  # least as many samples as the SMALLEST group holds, rather than on its mean across all
  # samples. A mean is blind to group structure: a feature silent in one group and expressed
  # in the other has a modest mean and is dropped, though it is exactly what a group
  # comparison looks for. Requiring the smallest group's worth of samples keeps that feature
  # while still discarding one that is high in a single sample only.
  #
  # edgeR::filterByExpr expresses the same idea but derives its cutoff as
  # min.count/median(lib.size)*1e6, which assumes sequencing depth in the tens of millions.
  # On a library of ~74k reads that becomes ~135 CPM and discards over 90% of features, so
  # the cutoff is taken from count.thresh instead and does not move with depth.
  cpm.keep <- NULL
  n.min <- NA_integer_
  n.before <- nrow(data)
  # dataSet$type can be NULL or empty. `NULL %in% x` is logical(0) and `if (logical(0))` is an
  # error ("argument is of length zero"), which would abort normalization rather than pick a
  # branch, so the test is reduced to a single TRUE/FALSE first. An unknown type takes the
  # count path, whose own fallback restores the previous behaviour if the rule keeps nothing.
  .dtype <- tryCatch(as.character(dataSet$type)[1], error = function(e) NA_character_)
  if (length(.dtype) != 1L) .dtype <- NA_character_
  if (!isTRUE(.dtype %in% c("array", "prot"))) {
    grp <- dataSet$cls
    if (is.null(grp) || length(grp) != ncol(data)) {
      grp <- tryCatch(dataSet$meta.info[colnames(data), 1], error = function(e) NULL)
    }
    n.min <- if (!is.null(grp) && length(grp) == ncol(data)) {
      gt <- table(droplevels(factor(grp[!is.na(grp)])))
      if (length(gt) > 1) max(2L, min(as.integer(gt))) else 2L
    } else 2L
    n.min <- min(n.min, ncol(data))
    lib.sizes2 <- colSums(data, na.rm = TRUE)
    lib.sizes2[!is.finite(lib.sizes2) | lib.sizes2 <= 0] <- NA
    cpm.mat <- t(t(data) / lib.sizes2) * 1e6
    cpm.keep <- rowSums(cpm.mat >= count.thresh, na.rm = TRUE) >= n.min
    if (sum(cpm.keep, na.rm = TRUE) < 2) cpm.keep <- NULL
    # how many features other cutoffs would keep, by the same rule: what a change of the cutoff would do, said before it is tried
    kept.at <- vapply(c(1, 2, 5, 10, 20, 50, 100), function(t) sum(rowSums(cpm.mat >= t, na.rm = TRUE) >= n.min), numeric(1))
    names(kept.at) <- c(1, 2, 5, 10, 20, 50, 100)
  }

  if (!is.null(cpm.keep)) {
    rm.inx <- !cpm.keep
    msg <- paste(msg, "Filtered ", sum(rm.inx), " features below", count.thresh,
                 "CPM in at least the smallest group.", collapse = " ")
  } else {
    # a cutoff of 0 is no abundance filter: on a centred or z-scored table about half of the features have a negative mean (or sum), and "< 0" removed them all
    rm.inx <- if (count.thresh > 0) signal < count.thresh else is.na(signal)   # a feature with no signal at all is still removed, as before
    msg <- paste(msg, "Filtered ", sum(rm.inx, na.rm = TRUE), " features with low abundance using", countOpt, "method.", collapse = " ")
  }
  rm.inx[is.na(rm.inx)] <- TRUE

  data <- data[!rm.inx,];
  # the abundance filter's numbers, beside filt.msg: features before it, after it, and the samples a feature had to reach the cutoff in
  # (NA when the cutoff was not applied per sample)
  filt.counts <<- list(before = n.before, after.abundance = nrow(data), thresh = count.thresh,
                       min.samples = if (is.null(cpm.keep)) NA_integer_ else as.integer(n.min),
                       kept.at = if (is.null(cpm.keep)) NULL else kept.at)

  # CONSTANT features come out ALWAYS, whatever the variance percentile is set to.
  # A feature with the same value in every sample has zero variance: scaling divides by it,
  # correlation is undefined on it, and a linear fit has nothing to estimate, so it breaks
  # steps far downstream of here. Dropping it used to be a side effect of the percentile cut
  # (good.inx <- IQR > 0, inside the var.thresh > 0 branch), which meant switching the cut off
  # silently switched constant removal off with it -- the one filter that is not a matter of
  # taste. Tested on distinct non-NA values rather than on IQR, since a feature can have a
  # zero IQR while still varying in the tails.
  const.inx <- apply(data, 1, function(x) { u <- unique(x[!is.na(x)]); length(u) <= 1L })
  const.inx[is.na(const.inx)] <- TRUE
  if(any(const.inx)){
    data <- data[!const.inx, , drop = FALSE];
    msg <- paste(msg, "Removed", sum(const.inx), "constant features.", collapse = " ")
  }

  if(var.thresh > 0){
  filter.val <- apply(data, 1, IQR, na.rm=T);
  nm <- "Interquartile Range";
  filter.val <- -filter.val
  rk <- rank(filter.val, ties.method = "first");
  good.inx <- -filter.val > 0;
  kp.pct <- (100 - var.thresh)/100;
  remain <- rk < nrow(data)*kp.pct;
    initial_gene_count <- nrow(data)
  data <- data[remain&good.inx,];
 # Calculate number of genes filtered by IQR
    filtered_by_iqr <- initial_gene_count - nrow(data)

    # Update message with correct number of filtered genes
    filt.msg <<- paste(msg, "Filtered", filtered_by_iqr, "low variance genes based on IQR.")
  }else{
  filt.msg <<- paste(msg, paste("Filtered 0 low variance genes based on IQR"), collapse=" ");
  }
  
  return(data);
}

NormalizeDataMetaMode <-function (nm, opt, colNorm="NA", scaleNorm="NA"){
  if(nm == "NA"){
    paramSet <- readSet(paramSet, "paramSet");
    mdata.all <- paramSet$mdata.all;
    sel.nms <- names(mdata.all);
    for(i in 1:length(sel.nms)){
      dataName <- sel.nms[i];
      dataSet = readDataset(dataName);
      data.filtered <- readDataQs("data.filtered.qs", paramSet$anal.type, dataName);
      data <- NormalizeData(data.filtered,opt, colNorm, scaleNorm);
      if(length(data) == 1){
        return(0);
      }
    dataSet$data.norm <- data;
    dataSet$norm.opt <- opt;
    fast.write(sanitizeSmallNumbers(dataSet$data.norm), file = "data_normalized.csv")
    RegisterData(dataSet);
    }
    return(1)
  }else{
    dataSet <- readDataset(nm);
    data.filtered <- readDataQs("data.filtered.qs", paramSet$anal.type, nm);
    data <- NormalizeData(data.filtered,opt, colNorm, scaleNorm);
    if(length(data) == 1){
      return(0);
    }
    dataSet$data.norm <- data;
    dataSet$norm.opt <- opt;
    ov_qs_save(data, file="data.stat.qs");
    return(RegisterData(dataSet));
    
  }
}

NormalizeData <-function (data, norm.opt, colNorm="NA", scaleNorm="NA"){
  msg <- ""
  row.nms <- rownames(data);
  col.nms <- colnames(data);
  msgSet <- readSet(msgSet, "msgSet");
  
  data <- sanitizeSmallNumbers(data)

  # column(sample)-wise normalization
  if(colNorm=="SumNorm"){
    data<-t(apply(data, 2, SumNorm));
    rownm<-"Normalization to constant sum";
  }else if(colNorm=="MedianNorm"){
    data<-t(apply(data, 2, MedianNorm));
    rownm<-"Normalization to sample median";
  }else{
    # nothing to do
    rownm<-"N/A";
  }
  # norm.opt
  if(norm.opt=="log"){
    positiveVals <- data[data > 0]
    if(length(positiveVals) == 0){
      AddErrMsg("All values are non-positive; log normalization cannot proceed.")
      return(0)
    }
    min.pos <- max(min(positiveVals, na.rm=T)/10, 1e-6)
    numberOfNeg = sum(data<0, na.rm = TRUE) + 1; 
    totalNumber = length(data)
    if((numberOfNeg/totalNumber)>0.2){
      msg <- paste(msg, "Can't perform log2 normalization, over 20% of data are negative. Try a different method or maybe the data already normalized?", collapse=" ");
      msgSet$norm.msg <- msgSet$current.msg <- msg;
      saveSet(msgSet, "msgSet");
      return(0);
    }
    data[data<=0] <- min.pos;
    data <- log2(data);
    msg <- paste(msg, "Log2 transformation.", collapse=" ");
  }else if(norm.opt=="vsn"){
    require(limma);
    data <- normalizeVSN(data);
    msg <- paste(msg, "VSN normalization.", collapse=" ");
  }else if(norm.opt=="quantile"){
    require('preprocessCore');
    data <- normalize.quantiles(as.matrix(data), copy=TRUE);
    msg <- paste(msg, "Quantile normalization.", collapse=" ");
  }else if(norm.opt %in% c("logcount", "RLE", "TMM")){
    cnf_method <- c(logcount = "none", RLE = "RLE", TMM = "TMM")[norm.opt]
    bridge_in_nf <- ov_bridge_file("in")
    bridge_out_nf <- sub("_in.qs2", "_out.qs2", bridge_in_nf)
    ov_qs_save(list(data = data, method = cnf_method), bridge_in_nf, preset = "fast")
    on.exit(unlink(c(bridge_in_nf, bridge_out_nf)), add = TRUE)

    run_func_via_microservice(
      func = function(wd, bridge_in, bridge_out) {
        setwd(wd)
        require(edgeR)
        input <- ov_qs_read(bridge_in)
        result <- edgeR::calcNormFactors(input$data, method = input$method)
        ov_qs_save(result, bridge_out, preset = "fast")
      },
      args = list(wd = getwd(), bridge_in = bridge_in_nf, bridge_out = bridge_out_nf),
      timeout_sec = 120
    )

    response <- if (file.exists(bridge_out_nf)) ov_qs_read(bridge_out_nf) else NULL
    if (is.null(response)) { AddErrMsg("edgeR normalization failed in child process"); return(0) }
    nf <- response
    y <- limma::voom(data, plot = FALSE, lib.size = colSums(data) * nf)
    data <- y$E
    norm_msgs <- c(logcount = "Limma based on log2-counts per million transformation.",
                   RLE = "Performed RLE Normalization", TMM = "Performed TMM Normalization")
    msg <- c(msg, norm_msgs[norm.opt]);
  }else if(norm.opt=="clr"){
    data <- apply(data, 2, clr_transform);
    msg <- "Performed centered-log-ratio normalization.";
  }else if(norm.opt=='LogNorm'){
    min.val <- min(abs(data[data!=0]))/10;
    data<-apply(data, 2, LogNorm, min.val);
  }else if(norm.opt=='CrNorm'){
    norm.data <- abs(data)^(1/3);
    norm.data[data<0] <- - norm.data[data<0];
    data <- norm.data;
  }else if(norm.opt=='Rlr'){
    norm.data <- RLRNorm(data)
    msg <- paste(msg, "Performed Linear Regression Normalization.", collapse=" ");
  }else if(norm.opt=='Loess'){
    norm.data <- LoessNorm(data)
    msg <- paste(msg, "Performed Local Regression Normalization.", collapse=" ");
  }else if(norm.opt=='EigenMS'){
     msg <- paste(msg, "Performed EigenMS Normalization.", collapse=" ");
  }else if(norm.opt=='median'){
    data<- apply(data, 2, MedianNorm);
    msg <- paste(msg, "Normalization to sample median.", collapse=" ");
  }
  
  
  # scaling
  if(scaleNorm=='MeanCenter'){
    data<-apply(data, 1, MeanCenter);
    scalenm<-"Mean Centering";
  }else if(scaleNorm=='AutoNorm'){
    data<-apply(data, 1, AutoNorm);
    scalenm<-"Autoscaling";
  }else if(scaleNorm=='ParetoNorm'){
    data<-apply(data, 1, ParetoNorm);
    scalenm<-"Pareto Scaling";
  }else if(scaleNorm=='RangeNorm'){
    data<-apply(data, 1, RangeNorm);
    scalenm<-"Range Scaling";
  }else if(scaleNorm=="colsum"){
    data <- sweep(data, 2, colSums(data), FUN="/")
    data <- data*10000000;
    msg <- c(msg, paste("Performed total sum normalization."));
  }else if(scaleNorm=="upperquartile" || norm.opt == "upperquartile"){
    bridge_in_uq <- ov_bridge_file("in")
    bridge_out_uq <- sub("_in.qs2", "_out.qs2", bridge_in_uq)
    ov_qs_save(list(data = data), bridge_in_uq, preset = "fast")
    on.exit(unlink(c(bridge_in_uq, bridge_out_uq)), add = TRUE)

    run_func_via_microservice(
      func = function(wd, bridge_in, bridge_out) {
        setwd(wd)
        require(edgeR)
        input <- ov_qs_read(bridge_in)
        result <- edgeR::calcNormFactors(input$data, method = "upperquartile")
        ov_qs_save(result, bridge_out, preset = "fast")
      },
      args = list(wd = getwd(), bridge_in = bridge_in_uq, bridge_out = bridge_out_uq),
      timeout_sec = 120
    )

    response <- if (file.exists(bridge_out_uq)) ov_qs_read(bridge_out_uq) else NULL
    if (is.null(response)) { AddErrMsg("Upper quartile normalization failed in child process"); return(0) }
    nf <- response
    y <- limma::voom(data, plot = FALSE, lib.size = colSums(data) * nf)
    data <- y$E
    msg <- c(msg, paste("Performed upper quartile normalization"));
  }else if(scaleNorm=="CSS"){
    suppressMessages(require(metagenomeSeq))
    #biom and mothur data also has to be in class(matrix only not in phyloseq:otu_table)
    data1 <- as(data,"matrix");
    dataMR <- newMRexperiment(data1);
    data <- cumNorm(dataMR,p=cumNormStat(dataMR));
    data <- MRcounts(data,norm = T);
    msg <- c(msg, paste("Performed cumulative sum scaling normalization"));
  }else{
    scalenm<-"N/A";
  }
  
  if(scaleNorm %in% c('MeanCenter', 'AutoNorm', 'ParetoNorm', 'RangeNorm')){
    data <- t(data)
  }
  
  norm.msg <<- msg;

  rownames(data) <- row.nms;
  colnames(data) <- col.nms;

  msgSet$current.msg <- msg;
  saveSet(msgSet, "msgSet");
  return(data)
}


########
#
#Normalization internal methods
#
########

# based on phyloseq post: https://github.com/joey711/shiny-phyloseq/blob/master/panels/paneldoc/Transform.md
clr_transform <- function(x, base=2){
  x <- log((x / gm_mean(x)), base)
  x[!is.finite(x) | is.na(x)] <- 0.0
  return(x)
}


# generalize log, tolerant to 0 and negative values
LogNorm<-function(x, min.val){
  log10((x + sqrt(x^2 + min.val^2))/2)
}


SumNorm<-function(x){
  1000*x/sum(x, na.rm=T);
}

# normalize by median
MedianNorm<-function(x){
  x/median(x, na.rm=T);
}


# normalize to zero mean and unit variance
AutoNorm<-function(x){
  (x - mean(x))/sd(x, na.rm=T);
}

# normalize to zero mean but variance/SE
ParetoNorm<-function(x){
  (x - mean(x))/sqrt(sd(x, na.rm=T));
}

# normalize to zero mean but variance/SE
MeanCenter<-function(x){
  x - mean(x);
}

# normalize to zero mean but variance/SE
RangeNorm<-function(x){
  if(max(x) == min(x)){
    x;
  }else{
    (x - mean(x))/(max(x)-min(x));
  }
}
########### adapted from NormalyzerDE (https://github.com/ComputationalProteomics/NormalyzerDE)

RLRNorm <- function(data) {
  
  sampleLog2Median <- apply(data, 1, median,na.rm=T)
  
  calculateRLMForCol <- function(colIndex, sampleLog2Median, data) {
    
    lrFit <- MASS::rlm(as.matrix(data[, colIndex])~sampleLog2Median, na.action=stats::na.exclude)
    coeffs <- lrFit$coefficients
    coefIntercept <- coeffs[1]
    coefSlope <- coeffs[2]
    globalFittedRLRCol <- (data[, colIndex] - coefIntercept) / coefSlope
    globalFittedRLRCol
  }
  
  globalFittedRLR <- vapply(
    seq_len(ncol(data)),
    calculateRLMForCol,
    rep(0, nrow(data)),
    sampleLog2Median=sampleLog2Median,
    data=data
  )
  
  colnames(globalFittedRLR) <- colnames(data)
  
  return(globalFittedRLR)
}

LoessNorm <- function(x, weights = NULL, span=0.7, iterations = 3){
  x <- as.matrix(x)
  n <- ncol(x)
    for (k in 1:iterations) {
      a <- rowMeans(x,na.rm=TRUE)
      for (i in 1:n){
        m <- x[,i] - a
        f <- limma::loessFit(m, a, weights=weights, span=span)$fitted
        x[,i] <- x[,i] - f
      }
    }
  
  return(x)
}


# Prepare MORlog: save expression matrix into dat.in.qs
.prepare.morlog <- function(expr) {
  di <- list(expr = expr)
  ov_qs_save(di, "dat.in.qs")
  return(1L)
}


# Apply MORlog back to the active dataSet
.apply.morlog <- function(dataName) {
  dataSet <- readDataset(dataName)
  di <- ov_qs_read("dat.in.qs")

  dataSet$expr <- di$expr
  dataSet$norm <- di$norm

  dataSet$data.norm <- dataSet$norm
  fast.write(dataSet$data.norm, file = "data_normalized.csv")
  ov_qs_save(dataSet$data.norm, file = "data.stat.qs")

  msgSet <- readSet(msgSet, "msgSet")
  msgSet$current.msg <- "[MORlog] Applied DESeq2 size-factor normalization and log2(x+1)."
  saveSet(msgSet, "msgSet")

  return(RegisterData(dataSet))
}


# Microservice entrypoint: expects dat.in.qs in working dir,
# runs DESeq2 size factor normalization + log2(x+1)
morlog_micro_run <- function(expr_field = "expr", norm_field = "norm") {
  requireNamespace("DESeq2", quietly = TRUE)

  # This runs in an isolated Rserve session that only sources norm_utils.R, so
  # the package helpers .expressanalyst_qread/qsave (defined in 00_qs_compat.R)
  # may be undefined here. Use a local reader/writer that prefers those helpers
  # when present and otherwise falls back to qs2/qs directly (the microservice
  # loads qs2 before calling this).
  .rd <- if (exists(".expressanalyst_qread", mode = "function")) {
    get(".expressanalyst_qread")
  } else if (requireNamespace("qs2", quietly = TRUE)) {
    function(f) qs2::qs_read(f)
  } else {
    function(f) ov_qs_read(f)
  }
  .sv <- if (exists(".expressanalyst_qsave", mode = "function")) {
    get(".expressanalyst_qsave")
  } else if (requireNamespace("qs2", quietly = TRUE)) {
    function(o, f) qs2::qs_save(o, file = f)
  } else {
    stop("The qs2 package is needed to save the data (install.packages(\"qs2\")).", call. = FALSE)
  }

  di <- .rd("dat.in.qs")
  m  <- as.matrix(di[[expr_field]])

  # basic checks
  if (any(m < 0, na.rm = TRUE)) stop("MORlog expects non-negative counts")
  if (any(!is.finite(m))) m[!is.finite(m)] <- 0
  if (!is.integer(m)) m <- round(m)

  # minimal DESeq2 object
  cd  <- S4Vectors::DataFrame(row.names = colnames(m))
  dds <- DESeq2::DESeqDataSetFromMatrix(countData = m, colData = cd, design = ~ 1)

  # Median-of-ratios size factors. The default "ratio" estimator needs at least
  # one gene with no zero counts across ALL samples to compute the reference
  # geometric mean; with sparse RNA-seq data every gene often has a zero, which
  # makes it stop with "every gene contains at least one zero". Fall back to the
  # "poscounts" estimator (geometric mean over positive counts only) so MORlog
  # still works on such data instead of failing in the microservice.
  dds <- tryCatch(
    DESeq2::estimateSizeFactors(dds),
    error = function(e) DESeq2::estimateSizeFactors(dds, type = "poscounts")
  )

  norm_counts <- DESeq2::counts(dds, normalized = TRUE)
  di[[norm_field]] <- log2(norm_counts + 1)

  .sv(di, "dat.in.qs")
  return(1L)
}

# How the sample groups sit in the batches: whether the comparison can be kept while a batch is removed.
# How a batch sits against the sample groups (a batch that holds one group only; Cramer's V; the samples that share
# a batch with another group), made on the samples that are not QCs. Returns
#   kind      "none" (no groups to keep), "ok", "partial" (a batch holds one group only) or "confounded" (cannot be told apart)
#   sentence  what was found, in one plain sentence ("" when ok or none)
#   mod       the model ComBat is given, so the groups are not removed as batch
.batch.group.reading <- function(group, batch){
  group <- as.character(group); batch <- as.character(batch);
  none <- list(kind = "none", sentence = "", mod = matrix(1, nrow = length(group), ncol = 1, dimnames = list(NULL, "(Intercept)")));
  if (length(group) != length(batch) || length(group) < 4) return(none);
  use <- !is.na(group) & !is.na(batch) & !grepl("QC", group);
  g <- group[use]; b <- batch[use];
  # a class with about as many levels as samples is a sample label, not a comparison
  if (length(unique(g)) < 2 || length(unique(g)) > length(g) / 2 || length(unique(b)) < 2) return(none);
  mod <- stats::model.matrix(~ factor(ifelse(is.na(group), "missing", group)));
  tb <- table(b, g);
  R <- nrow(tb); C <- ncol(tb); n <- sum(tb);
  expected <- outer(rowSums(tb), colSums(tb)) / n;
  v <- sqrt(max(0, sum((tb - expected)^2 / expected) / (n * (min(R, C) - 1))));
  batch.one.group <- rowSums(tb > 0) == 1;          # a batch that holds one group only
  group.one.batch <- colSums(tb > 0) == 1;          # a group that sits in one batch only
  shared <- sapply(seq_len(C), function(k) sum(tb[rowSums(tb > 0) > 1, k]));   # samples of a group that share a batch with another group
  say <- function(what, kind) list(kind = kind, mod = mod, sentence = what);
  if (all(batch.one.group) || all(group.one.batch) || v >= 0.9)
    return(say(paste0("The batches and the sample groups are tied together (Cramer's V ", sprintf("%.2f", v), "): ",
                      if (all(batch.one.group)) "every batch holds one group only" else "every group sits in one batch only",
                      ", so a correction cannot tell the batch from the groups and would remove the comparison with it."), "confounded"));
  if (min(shared) < 2)
    return(say(paste0("Only ", min(shared), " sample of group ", colnames(tb)[which.min(shared)],
                      " shares a batch with another group, so the batch cannot be told from the groups."), "confounded"));
  if (any(batch.one.group & rowSums(tb) >= 2))
    return(say(paste0("Batch ", paste(rownames(tb)[batch.one.group & rowSums(tb) >= 2], collapse = ", "),
                      " holds one group only, so the correction leans on the batches that hold both."), "partial"));
  if (v >= 0.5)
    return(say(paste0("The sample groups are unevenly spread over the batches (Cramer's V ", sprintf("%.2f", v),
                      "), so the correction leans on the samples that share a batch with another group."), "partial"));
  say("", "ok");
}

#' Perform batch correction using ComBat
#' @description Apply batch correction to normalized data for single dataset
#' @param dataName Name of the dataset
#' @param batchVar Name of the metadata column representing batch variable
#' @author Guangyan Zhou \email{guangyan.zhou@mail.mcgill.ca}
#' McGill University, Canada
#' License: MIT
#' @export
ValidateBatchVariable <- function(dataName, batchVar) {
  # Read dataset
  qsfile <- gsub("\\.csv$|\\.txt$", ".qs", dataName);
  dataSet <- ov_qs_read(qsfile);

  # Read msgSet for storing messages
  msgSet <- readSet(msgSet, "msgSet");

  # Get metadata
  meta.info <- dataSet$meta.info;

  # Check if batch variable exists
  if (!batchVar %in% colnames(meta.info)) {
    msgSet$current.msg <- paste("Batch correction not performed. Batch variable '", batchVar, "' not found in metadata.", sep = "");
    saveSet(msgSet, "msgSet");
    return(0);
  }

  # Get batch vector
  batch <- meta.info[[batchVar]];

  # Check for NA values
  if (any(is.na(batch))) {
    msgSet$current.msg <- "Batch correction not performed. Batch variable contains NA values. Please select a metadata column without missing values.";
    saveSet(msgSet, "msgSet");
    return(0);
  }

  # Check number of unique batches
  unique.batches <- unique(batch);
  n.batches <- length(unique.batches);

  if (n.batches < 2) {
    msgSet$current.msg <- "Batch correction not performed. Batch variable must have at least 2 different levels for batch correction.";
    saveSet(msgSet, "msgSet");
    return(0);
  }

  # Check for complete overlap with primary metadata (dose/condition)
  # Try to identify primary variable(s) from analysis.var or meta.types
  primary.vars <- c();

  # First try analysis.var if set
  if (!is.null(dataSet$analysis.var) && dataSet$analysis.var %in% colnames(meta.info)) {
    primary.vars <- c(dataSet$analysis.var);
  }

  # Also check for continuous variables (doses) in meta.types
  if (!is.null(dataSet$meta.types)) {
    cont.vars <- names(dataSet$meta.types)[dataSet$meta.types == "cont"];
    cont.vars <- cont.vars[cont.vars %in% colnames(meta.info)];
    primary.vars <- unique(c(primary.vars, cont.vars));
  }

  # If no primary variables found, check all non-batch columns
  if (length(primary.vars) == 0) {
    primary.vars <- setdiff(colnames(meta.info), batchVar);
  }

  # Check each potential primary variable
  for (primary.var in primary.vars) {
    if (primary.var == batchVar) next; # Skip if same as batch

    primary <- meta.info[[primary.var]];
    if (is.null(primary) || all(is.na(primary))) next;

    # Create a contingency table to check overlap
    overlap.table <- table(batch, primary);

    # Check if batches completely confound with primary variable
    # (each batch has only one level of primary variable)
    batches.with.single.level <- apply(overlap.table, 1, function(x) sum(x > 0) == 1);

    if (all(batches.with.single.level)) {
      msgSet$current.msg <- paste("Batch correction not performed. Batch variable completely overlaps with the primary variable '", primary.var,
                            "'. Each batch contains only one level of the primary condition. ",
                            "Batch correction cannot distinguish between batch effects and biological effects. ",
                            "Please select a different batch variable.", sep = "");
      saveSet(msgSet, "msgSet");
      return(0);
    }

    # Check if primary variable levels completely confound with batches
    # (each primary level appears in only one batch) - NO BRIDGE CONDITIONS
    primary.with.single.batch <- apply(overlap.table, 2, function(x) sum(x > 0) == 1);

    if (all(primary.with.single.batch)) {
      msgSet$current.msg <- paste("Batch correction not performed. Primary variable '", primary.var,
                            "' completely overlaps with batch variable. Each condition/dose level appears in only ONE batch. ",
                            "There are NO replicated conditions across batches to serve as a reference/bridge. ",
                            "Batch correction cannot empirically distinguish batch effects from biological effects. ",
                            "You need at least one condition (e.g., control or a specific dose) replicated across multiple batches.", sep = "");
      saveSet(msgSet, "msgSet");
      return(2); # Changed to WARNING
    }

    # Check for partial confounding (some overlap but not complete)
    if (any(batches.with.single.level) || any(primary.with.single.batch)) {
      pct.confounded.batches <- round(100 * sum(batches.with.single.level) / length(batches.with.single.level));
      pct.confounded.primary <- round(100 * sum(primary.with.single.batch) / length(primary.with.single.batch));

      msgSet$current.msg <- paste("Warning: Partial confounding detected between batch and primary variable '", primary.var, "'. ",
                            pct.confounded.batches, "% of batches contain only one condition level, and ",
                            pct.confounded.primary, "% of conditions appear in only one batch. ",
                            "Batch correction may not fully separate batch effects from biological effects.", sep = "");
      saveSet(msgSet, "msgSet");
      return(2); # Warning code
    }

    # Check: Ensure there are bridge/reference conditions across batches
    # Count how many batches each primary level appears in
    primary.batch.counts <- apply(overlap.table, 2, function(x) sum(x > 0));
    n.bridge.conditions <- sum(primary.batch.counts >= 2);

    # Recommend having more bridge conditions for better estimation
    if (n.bridge.conditions < 2) {
      if (n.bridge.conditions == 0) {
        msgSet$current.msg <- paste("Batch correction not performed. No bridge conditions detected for '", primary.var,
                              "'. Each level appears in only ONE batch. ",
                              "Batch correction requires at least one condition (e.g., control or a reference dose) ",
                              "to be replicated across multiple batches so batch effects can be empirically estimated. ",
                              "Without bridge samples, batch effects cannot be distinguished from biological effects.", sep = "");
        saveSet(msgSet, "msgSet");
        return(2); # Changed to WARNING (was 0)
      }

      bridge.names <- names(primary.batch.counts)[primary.batch.counts >= 2];
      msgSet$current.msg <- paste("Only 1 bridge condition detected for '", primary.var,
                            "' ('", paste(bridge.names, collapse = "', '"), "' appears in multiple batches). ",
                            "Batch correction will proceed but may be less reliable. ",
                            "Consider having at least 2 conditions (e.g., control + one dose) replicated across batches ",
                            "for more robust batch effect estimation.", sep = "");
      saveSet(msgSet, "msgSet");
      return(2); # Warning code
    }
  }

  # Check samples per batch
  batch.counts <- table(batch);
  min.samples <- min(batch.counts);

  if (min.samples < 2) {
    msgSet$current.msg <- paste("Warning: Some batches have fewer than 2 samples. Batch '",
                          names(batch.counts)[which.min(batch.counts)],
                          "' has only ", min.samples, " sample(s). ComBat may fail or produce unreliable results.", sep = "");
    saveSet(msgSet, "msgSet");
    return(2); # Warning code
  }

  if (min.samples < 3) {
    msgSet$current.msg <- paste("Warning: Some batches have fewer than 3 samples. Batch correction may be less reliable. ",
                          "Consider having at least 3 samples per batch for optimal results.", sep = "");
    saveSet(msgSet, "msgSet");
    return(2); # Warning code
  }

  # All checks passed
  msgSet$current.msg <- paste("Batch variable validation passed: ", n.batches, " batches detected with ",
                        min.samples, "-", max(batch.counts), " samples per batch.", sep = "");
  saveSet(msgSet, "msgSet");
  return(1);
}

#' Perform batch correction on one dataset
#' @description ComBat with the sample groups in its model, so a difference between the groups is not removed as batch.
#' The corrected table is for plots and export; to test differences between the groups, use the table before the correction
#' with the batch in the model. When every batch holds one group only (or every group sits in one batch) the correction
#' is refused: it could not tell the batch from the groups.
#' @param dataName Name of the dataset
#' @param batchVar Name of the metadata column representing the batch
#' @param groupVar Name of the metadata column of the groups to keep; by default the analysis variable of the dataset, when it has one
#' @export
PerformExpressBatchCorrection <- function(dataName, batchVar, groupVar = NULL) {
  qsfile <- gsub("\\.csv$|\\.txt$", ".qs", dataName)
  dataSet <- ov_qs_read(qsfile)

  data <- as.matrix(dataSet$data.norm)
  storage.mode(data) <- "double"
  meta.info <- dataSet$meta.info

  if (!batchVar %in% colnames(meta.info)) {
    stop(paste("Batch variable", batchVar, "not found in metadata"))
  }
  if (!is.null(rownames(meta.info)) && all(colnames(data) %in% rownames(meta.info))) {
    meta.info <- meta.info[colnames(data), , drop = FALSE]
  }

  batch <- meta.info[[batchVar]]
  if (length(batch) != ncol(data)) stop("Batch vector length does not match number of samples")
  if (any(is.na(batch))) stop("Batch variable has NA values for some samples")
  if (length(unique(batch)) < 2) stop("Batch variable must have at least 2 different levels")

  if (is.null(groupVar) && !is.null(dataSet$analysis.var) && dataSet$analysis.var %in% colnames(meta.info)) groupVar <- dataSet$analysis.var
  if (identical(groupVar, batchVar)) groupVar <- NULL
  group <- if (!is.null(groupVar) && groupVar %in% colnames(meta.info)) as.character(meta.info[[groupVar]]) else rep(NA_character_, length(batch))
  reading <- .batch.group.reading(group, batch)
  if (reading$kind == "confounded") stop(paste(reading$sentence, "No correction was made."))
  protected <- if (reading$kind %in% c("ok", "partial")) groupVar else NULL

  bridge_in <- ov_bridge_file("in")
  bridge_out <- sub("_in.qs2", "_out.qs2", bridge_in)
  ov_qs_save(list(data = data, batch = batch, mod = reading$mod), bridge_in, preset = "fast")
  on.exit(unlink(c(bridge_in, bridge_out)), add = TRUE)

  run_func_via_microservice(
    func = function(wd, bridge_in, bridge_out) {
      setwd(wd)
      require(sva)
      input <- ov_qs_read(bridge_in)
      data <- input$data
      batch <- input$batch
      data.corrected <- ComBat(dat = data, batch = batch, mod = input$mod,
                               par.prior = TRUE, prior.plots = FALSE)
      result <- list(
        data.norm = data.corrected,
        numBatches = length(unique(batch)),
        maxAbsDelta = max(abs(data.corrected - data), na.rm = TRUE)
      )
      ov_qs_save(result, bridge_out, preset = "fast")
    },
    args = list(wd = getwd(), bridge_in = bridge_in, bridge_out = bridge_out),
    timeout_sec = 300
  )

  result <- if (file.exists(bridge_out)) ov_qs_read(bridge_out) else NULL

  dataSet$data.norm <- result$data.norm
  .finalize.express.batch.result(dataName, dataSet, batchVar,
                                 result$numBatches, result$maxAbsDelta, protected, reading$sentence)
  return(1)
}

.finalize.express.batch.result <- function(dataName, dataSet, batchVar, numBatches, maxAbsDelta, protected = NULL, reading = "") {
  print("BATCH CORRECTION FINALIZE: Starting")

  if (!is.null(maxAbsDelta)) {
    print(paste("BATCH CORRECTION FINALIZE: max abs delta =", maxAbsDelta))
  }

  # Save the updated dataset back to file
  qsfile <- gsub("\\.csv$|\\.txt$", ".qs", dataName)
  ov_qs_save(dataSet, qsfile)
  # Update the data.anot.qs with batch-corrected data
  ov_qs_save(dataSet$data.norm, file = "data.anot.qs")
  # Update the proc data as well
  ov_qs_save(dataSet$data.norm, file = "data.proc.qs")

  # Update the active dataSet in the R session
  activeDataSet <- readDataset(dataName)
  activeDataSet$data.norm <- dataSet$data.norm
  if (is.list(activeDataSet$data.state)) activeDataSet$data.state$batch.removed <- TRUE   # the record of the processed table says the batch was taken out
  RegisterData(activeDataSet)

  # Update message
  msgSet <- readSet(msgSet, "msgSet")
  msgSet$current.msg <- paste0("Batch correction applied using variable: ", batchVar,
                               ". Adjusted for ", numBatches, " batches",
                               if (!is.null(protected)) paste0(", with the groups of ", protected, " kept in the model") else ", with no groups to keep",
                               ". ", reading, if (nzchar(reading)) " " else "",
                               "The corrected table is for plots and export. To test differences between groups, use the table before the correction with the batch in the model.")
  saveSet(msgSet, "msgSet")
  print(paste("BATCH CORRECTION FINALIZE:", msgSet$current.msg))
  print(paste("BATCH CORRECTION FINALIZE: Done (", numBatches, " batches )"))
  return(1)
}

# Do the uploaded values look log-scaled already? Asked on the data check page, before normalization.
# Returns c(1 or 0, minimum, maximum). Raw intensities reach far above 50; whole numbers only are counts.
CheckDataLogScale <- function(dataName=""){
  fl <- if(file.exists("orig.data.anot.qs")) "orig.data.anot.qs" else "data.raw.qs";
  v <- suppressWarnings(as.numeric(as.matrix(ov_qs_read(fl))));
  v <- v[is.finite(v)];
  if(length(v) == 0){
    return(c(0, 0, 0));
  }
  logged <- min(v) > -50 && max(v) < 50 && any(v != round(v));
  return(c(as.numeric(logged), min(v), max(v)));
}
