##################################################
## R script for ExpressAnalyst
## Description: Data/resource management functions
## Author: Jeff Xia, jeff.xia@mcgill.ca
###################################################

#'Updating meta-data info (meta-analysis)
#'@description Assign class labels to samples (meta-analysis)
#'@param dataName File name of data set.
#'@param clsLbl vector of class labels to be assigned to samples
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'
UpdateSampleInfo<-function(dataName, clsLbl){
    msgSet <- readSet(msgSet, "msgSet");
    dataSet <- readDataset(dataName);
    print("updating sample info .... ");

    if(!exists("class.vec")){
        print("Could not find class label list!");
        return(0);
    }

    if(!exists("smpl.vec")){
        print("Could not find sample name list!");
        return(0);
    }

    if(length(class.vec) < 2){
        msgSet$current.msg <- "Add least two groups required!";
        saveSet(msgSet, "msgSet");
        return(0);
    }

    if(sum(class.vec != 'NA') < 2){
        msgSet$current.msg <- "Cannot be less than 2 groups";
        saveSet(msgSet, "msgSet");
        return(0);
    }

    dataSet <- readDataset(dataName);
    
    org.lvl.len <- length(levels(dataSet$meta.info[[clsLbl]]));
    if(org.lvl.len < length(class.vec)){
        msgSet$current.msg <- "You can not add new groups";
        saveSet(msgSet, "msgSet");
        return(0);
    }else if(org.lvl.len > length(class.vec)){
        msgSet$current.msg <- "To exclude a group, replace it with NA.";
        saveSet(msgSet, "msgSet");
        return(0);
    }

    # first update the meta info
    cls <- dataSet$meta.info[[clsLbl]];
    levels(cls) <- SafeGroupNames(class.vec);

    data <- dataSet$data.orig;
    meta.info <- dataSet$meta.info;
 
    if(any(levels(cls) == 'NA')){
        rt.inx <- cls != 'NA';
        data <- data[,rt.inx];

        # also update the whole meta-info
        meta.info <- meta.info[rt.inx,,drop=FALSE];
        cls <- cls[rt.inx];
    }

    # need to re-construct the class, so that the level order  
    # are always alphabetic
    meta.info[[clsLbl]] <- factor(as.character(cls));

    # note, sample names could be removed (together with cls) as the whole row
    hit.inx <- colnames(data)%in%smpl.vec;
    dataSet$data.orig <- data[,hit.inx];

    # make sure the factor levels also dropped
    for(i in 1:length(meta.info)){
        meta.info[[i]] <- factor(meta.info[[i]][hit.inx]);
    }

    dataSet$meta.info <- meta.info;
    dataSet$cls <-  dataSet$meta.info[[clsLbl]];
    RegisterData(dataSet);
    gc();
    return(RegisterData(dataSet));
}


# note, here also update data type array/count
# normalize to zero mean and unit variance
AutoNorm<-function(x){
	(x - mean(x))/sd(x, na.rm=T);
}

######################################
## methods for merged expression data
#######################################

GlobalCutOff <- list(
    logFC = 0,
    BHth = 0.05
)

.safe_qsave <- function(obj, path){
    if(file.exists(path)){
        file.remove(path);
    }
    ov_qs_save(obj, path);
}

# read meta-dataset previously processed

#'Read merged gene expression table
#'@description Perform normalization on individual dataset in meta-analysis
#'@param dataName File name of data set.
#'@param norm.opt Normalization option (log, vsn, quantile, logCount, NA)
#'@param auto.opt integer (0,1), Perform auto scaling
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'
ReadMergedExpressTable <- function(dataName){
    paramSet <- readSet(paramSet, "paramSet");
    msgSet <- readSet(msgSet, "msgSet");
    msgSet$current.msg <- "";
    paramSet$meta.upload <- TRUE;
    dataSet <- .readTabData(dataName);
    if(is.null(dataSet)){
        return(0);
    }
    common.matrix <- dataSet$data;
    meta.nms <- tolower(names(dataSet$meta.info));

    cls.inx <- grep("condition", meta.nms);
    if(length(cls.inx) == 0){
        msgSet$current.msg <- "No condition label found (#CLASS.condition)";
        saveSet(msgSet, "msgSet");
        return(0);
    }else{
        cls.inx <- cls.inx[1];
        cls.lbl <- dataSet$meta.info[[cls.inx]];
    }

    data.inx <- grep("dataset", meta.nms);
    if(length(data.inx) == 0){
        msgSet$current.msg <- "No dataset label found (#CLASS.dataset)";
        saveSet(msgSet, "msgSet");
        return(0);
    }else{
        data.inx <- data.inx[1];
        data.lbl <- dataSet$meta.info[[data.inx]];
        data.nms <- unique(as.character(data.lbl));
        
        # now create the mdata.all object
        mdata.all <- vector(mode="list", length=length(data.nms));
        names(mdata.all) <- data.nms;
        mdata.all <- lapply(mdata.all, function(x){x=1});
        paramSet$mdata.all <- mdata.all;
    }

    if(length(grep("entrez.hsa", meta.nms)) > 0){
        paramSet$data.org <- "hsa"
        paramSet$data.idType <- "entrez";
        shared.nms <- rownames(common.matrix);
        symbols <- doEntrez2SymbolMapping(shared.nms, paramSet$data.org, paramSet$data.idType);
        names(symbols) <- shared.nms;
    }else if(length(grep("entrez.mmu", meta.nms)) > 0){
        paramSet$data.org <- "mmu"
        paramSet$data.idType <- "entrez";
        shared.nms <- rownames(common.matrix);
        symbols <- doEntrez2SymbolMapping(shared.nms, paramSet$data.org, paramSet$data.idType);
        names(symbols) <- shared.nms;
    }else{
        symbols <- NULL;
        inmex.org <<- "NA"
        paramSet$data.idType <- 'NA';
    }
    paramSet$data.org <- unlist(strsplit( meta.nms[2], "[.]"))[3]
    inmex.meta.orig <- list(data=common.matrix,
                       id.type = id.type,
                       gene.symbls = symbols,
                       cls.lbl=factor(cls.lbl),
                       data.lbl=data.lbl);
    ov_qs_save(inmex.meta.orig, "inmex.meta.orig.qs");
    saveSet(paramSet, "paramSet");
    if(length(levels(as.factor(data.lbl))) == 1){
        return(2);
    }else{
        return(1);
    }
}


# for gene-level meta-analysis
# function to set up results combining individual data analysis
# as well as to prepare for GO analysis
# no return, as set global 
SetupMetaStats <- function(BHth=0.05, paramSet, analSet){
  meta.mat <- analSet$meta.mat.all;
  paramSet$BHth <- BHth;

  #all common genes
  inmex.meta <- ov_qs_read("inmex_meta.qs");
  gene.ids <- rownames(inmex.meta$data);
  # meta.sig genes: the ones the method's own test passed (analSet$meta.mat). meta.mat.all keeps more rows than these for display: every gene
  # direct merging tested, and for p-value combination, effect-size combination and vote counting every gene a study found significant too (the
  # union). Its rows are not the meta set: counted as it, the overlap with the studies held genes the test did not pass.
  metade.genes <- rownames(meta.mat);
  if(!is.null(analSet$meta.mat)){
    metade.genes <- metade.genes[metade.genes %in% rownames(analSet$meta.mat)];
  }
  
  # setup individual sig genes & stats
  # that overlap with meta.sig
  inmex.de <- list();
  
  pval.mat <- fc.mat <- matrix(nrow=nrow(meta.mat), ncol=length(paramSet$mdata.all));
  
  for(i in 1:length(analSet$inmex.ind)){
    de.res <- analSet$inmex.ind[[i]];
    
    hit.inx <- de.res[,2] <= BHth;
    hit.inx <- which(hit.inx); # need to get around NA
    inmex.de[[i]] <- rownames(de.res)[hit.inx];
    
    # only choose the genes that are also in the table of the meta-analysis from in
    # individual analysis for display
    de.res <- de.res[rownames(meta.mat), , drop=FALSE];
    
    fc.mat[,i] <- de.res[,1];
    pval.mat[,i] <- de.res[,2];
    if(i == 1){
        rownames(fc.mat) <- rownames(de.res);
        rownames(pval.mat) <- rownames(de.res);
    }
  }

  dataNms <- names(analSet$inmex.ind);
  newNms <- substring(dataNms,0, nchar(dataNms)-4);
  colnames(fc.mat) <- paste0(newNms, "_FC");
  colnames(pval.mat) <- paste0(newNms, "_Pval");
  
  names(inmex.de) <- names(analSet$inmex.ind);
  
  # calculate gain/loss
  deindst <- unique(unlist(inmex.de));
  gains=metade.genes[which(!(metade.genes %in% deindst))];
  losses=deindst[which(!(deindst %in% metade.genes))];
  all.de <- cbind(gene.ids %in% metade.genes, gene.ids %in% deindst);
  colnames(all.de) <- c("Meta-DE", "Individual-DE");
  if(inmex.meta$id.type == "entrez"){ 
    names(metade.genes) <- inmex.meta$gene.symbls[metade.genes];
    names(gains) <- inmex.meta$gene.symbls[gains];
    names(losses) <- inmex.meta$gene.symbls[losses];
  }
  
  # de genes from individual 
  de.len <- sapply(inmex.de, length);
  stat <- c(length(metade.genes), de.len);
  names(stat) <- c("Meta", substr(names(inmex.de), 0, nchar(names(inmex.de))-4));
  meta.stat <- list(
    stat = stat,
    de = metade.genes,
    idd = gains,
    loss = losses
  );
 
  fc.mat <- fc.mat[match(rownames(meta.mat), rownames(fc.mat)), , drop=FALSE]
  pval.mat <- pval.mat[match(rownames(meta.mat), rownames(pval.mat)), , drop=FALSE]

  analSet$fc.mat <- fc.mat;
  analSet$pval.mat <- pval.mat;
  analSet$inmex.de <- inmex.de;
  analSet$meta.stat <- meta.stat;

  if(colnames(analSet$meta.mat.all)[1] != "AverageFc" && paramSet$inmex.method != "merge"){
    # Unweighted average logFC: Fisher's p-value combination does not weight by
    # sample size, so the logFC average should also treat all studies equally.
    avgFC <- rowMeans(fc.mat, na.rm = TRUE)

    # Convert to a data frame for easier handling and naming
    weightedAvgFC_df <- as.data.frame(avgFC)
    colnames(weightedAvgFC_df) <- "AverageFc"
    rownames(weightedAvgFC_df) <- rownames(fc.mat)
    weightedAvgFC_df <- weightedAvgFC_df[match(rownames(analSet$meta.mat.all), rownames(weightedAvgFC_df)), ,drop=F]
    analSet$avg.fc.mat <- weightedAvgFC_df;
    analSet$meta.avgFC <- as.vector(analSet$avg.fc.mat[,1]);
    names(analSet$meta.avgFC) <- rownames(analSet$meta.mat.all);
    analSet$meta.mat.all <- cbind(weightedAvgFC_df, analSet$meta.mat.all);
  }

  # direction agreement across studies for a p-value combination, before the combined columns
  agree <- if("CombinedTstat" %in% colnames(meta.mat)) .metaDirectionAgreement(fc.mat, meta.mat[, "CombinedTstat"], rownames(meta.mat)) else NULL;
  dat.mat <- do.call(cbind, Filter(Negate(is.null), list(fc.mat, pval.mat, agree, meta.mat))); # R 4.5: cbind() of a data frame with a NULL fails
  dat.mat <- signif(dat.mat, 5);
  # the table: direct merging tests every gene once, so its table is the genes that pass; the other methods keep every gene a study found
  # significant beside them (the union), and their last column, Meta_sig, says which of the genes pass the method's own test
  is.merge <- identical(paramSet$inmex.method, "merge");
  in.set <- rownames(meta.mat) %in% metade.genes;
  keep <- if(is.merge) in.set else rep(TRUE, nrow(meta.mat));
  tbl.ids <- rownames(meta.mat)[keep];
  dat.mat <- dat.mat[keep, , drop=FALSE];
  # save the result
  if(inmex.meta$id.type == "entrez"){ # row name gene symbols
    tbl.nms <- inmex.meta$gene.symbls[tbl.ids];
    res <- cbind(EntrezID=tbl.ids, Name=tbl.nms,dat.mat);
  }else{
    res <- cbind(ID=tbl.ids, dat.mat);
  }
  if(!is.merge){
    res <- cbind(res, Meta_sig=as.character(in.set));
  }
  analSet$meta.res.table <- res;
  fast.write(res, file=paste("meta_sig_genes_", paramSet$inmex.method, ".csv", sep=""), row.names=F);
  
  return(list(paramSet, analSet))
}

#compute Cochran’s Q to help FEM/REM
# plot Q-Q plot for estimation

#'Compute Cochran's Q test
#'@description Plot Q-Q plot for estimating statistical heterogeneity. Cochran’s Q test is calculated as the weighted sum of squared differences between individual study effects and the pooled effect across studies. When the estimated Q values have approximately a chi-squared distribution, it suggests FEM assumption is appropriate. If it deviates significantly from a chi-squared distribution, REM should usually be used.
#'@param imgNm Image name to output
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'

PlotCochranQ <- function(imgNm){
    paramSet <- readSet(paramSet, "paramSet");
    if(!paramSet$performedDE){
        analSet <- PerformMetaDeAnal(paramSet);
        paramSet <- readSet(paramSet, "paramSet");
        saveSet(analSet, "analSet");
    }
    mdata.all <- paramSet$mdata.all;
    inmex.meta <- ov_qs_read("inmex_meta.qs");
    sel.inx <- mdata.all==1;
    sel.nms <- names(mdata.all)[sel.inx]   # the studies in the meta-analysis only: a study left out is not read
    nbstudies <- sum(sel.inx);
    ES<-array(dim=c(nrow(inmex.meta$data),4,nbstudies));
    cls.lvls <- levels(as.factor(inmex.meta$cls.lbl));

    for (i in 1:nbstudies){
        data.nm <- sel.nms[i];
        dataSet <- readDataset(data.nm);

        fit.obj.nm <- paste(data.nm, "fit.obj", sep=".");
        fit2i <- ov_qs_read(fit.obj.nm);
        #fit2i <- dataSet$fit.obj;

        n1i=length(which(dataSet$cls==cls.lvls[1]));
        n2i=length(which(dataSet$cls==cls.lvls[2]));
        ES[,,i]=effectsize(fit2i$t,((n1i*n2i)/(n1i+n2i)),(fit2i$df.prior+fit2i$df.residual));
    }

    Qvals <- f.Q.NA(ES[,3,],ES[,4,]);

    Cairo(file=imgNm, unit="in", dpi=96, width=5.6, height=5.6, type="png", bg="white");
    # histgram
    # hist(Qvals, breaks = 50, col = "red");
    # QQ plot
    chisqq <- qchisq(seq(0, 0.9999, 0.001), df = nbstudies-1)
    tmp <- quantile(Qvals, seq(0, 0.9999, 0.001))
    qqplot(chisqq, tmp, ylab = "Quantiles of Sample", pch = "*", 
    xlab = "Quantiles of Chi > square", main = "QQ Plot")
    lines(chisqq, chisqq, lty = "dotted", col = "red")

    dev.off(); 

    Qmean <- round(mean(Qvals),5);
    return (Qmean);
}

#' Perform Batch Correction
#'
#' This function performs batch correction using the ComBat method.
#'
#' @return A list of datasets after batch correction.
#'
#' @author Guangyan Zhou\email{guangyan.zhou@mail.mcgill.ca}
#' @details Additional details about the function, if needed.
#'
#' @examples
#' \dontrun{
#' PerformBatchCorrection()
#' }
#'
#' @export
#' @license MIT License
#'
ApplyMetaAutoScale <- function(apply = "true") {
  inmex.meta <- ov_qs_read("inmex_meta.qs")
  if (apply == "true") {
    inmex.meta$data <- t(scale(t(inmex.meta$data), center = TRUE, scale = TRUE))
    inmex.meta$data[is.nan(inmex.meta$data)] <- 0
  }
  ov_qs_save(inmex.meta, "inmex_meta.qs")
  return(1)
}

PerformBatchCorrection <- function(){
    inmex.meta <- ov_qs_read("inmex_meta.qs")

    # ComBat is given the sample groups, so a difference between the groups is not removed as batch; when every study holds
    # one group only (or every group sits in one study) it cannot tell the study from the groups and is not run.
    reading <- .batch.group.reading(inmex.meta$cls.lbl, inmex.meta$data.lbl)
    msgSet <- readSet(msgSet, "msgSet")
    if(reading$kind == "confounded"){
        msgSet$current.msg <- paste("ComBat was not applied.", reading$sentence)
        saveSet(msgSet, "msgSet")
        return(invisible(0))
    }

    bridge_in <- ov_bridge_file("in")
    bridge_out <- sub("_in.qs2", "_out.qs2", bridge_in)
    ov_qs_save(list(
      data = inmex.meta$data,
      data.lbl = inmex.meta$data.lbl,
      mod = reading$mod
    ), bridge_in, preset = "fast")
    on.exit(unlink(c(bridge_in, bridge_out)), add = TRUE)

    run_func_via_microservice(
      func = function(wd, bridge_in, bridge_out) {
        setwd(wd)
        require(sva)
        input <- ov_qs_read(bridge_in)
        result <- ComBat(dat = input$data, batch = input$data.lbl, mod = input$mod,
                         par.prior = TRUE, prior.plots = FALSE)
        ov_qs_save(result, bridge_out, preset = "fast")
      },
      args = list(wd = getwd(), bridge_in = bridge_in, bridge_out = bridge_out),
      timeout_sec = 300
    )

    corrected_data <- if (file.exists(bridge_out)) ov_qs_read(bridge_out) else NULL

    inmex.meta$data <- corrected_data
    ov_qs_save(inmex.meta, "inmex_meta.qs")
    .finalizeBatchCorrection();
    msgSet$current.msg <- paste0("ComBat was applied with the sample groups kept in the model. ", reading$sentence,
        if(nzchar(reading$sentence)) " " else "",
        "The corrected table is for plots and export; each study is tested on its own values.")
    saveSet(msgSet, "msgSet")
    return(dataSets);
}

#' Restore raw metadata (undo ComBat)
#' @description Reloads the original metadata that was stored before batch correction.
#' @return 1 if success, 0 otherwise.
#' @export
#' @license MIT License
RestoreMetaData <- function(){
    if(!file.exists("inmex.meta.orig.qs")){
        return(0);
    }
    inmex.meta.orig <- ov_qs_read("inmex.meta.orig.qs");
    .safe_qsave(inmex.meta.orig, "inmex_meta.qs");
    #message("[MetaQC] RestoreMetaData: restoring datasets from original matrix");
    .update.datasets.from.meta(inmex.meta.orig, batch.removed = FALSE);
    paramSet <- readSet(paramSet, "paramSet");
    paramSet$performedBatch <- FALSE;
    saveSet(paramSet, "paramSet");
    #CheckMetaDataIntegrity();
    return(1);
}

.update.datasets.from.meta <- function(meta.obj, batch.removed = NULL){
    if(is.null(meta.obj) || is.null(meta.obj$data) || is.null(meta.obj$data.lbl)){
        return(0);
    }

    sel.nms <- unique(meta.obj$data.lbl);
    for(dataName in sel.nms){
        idx <- which(meta.obj$data.lbl == dataName);
        if(length(idx) == 0){
            next;
        }

        dataSet <- readDataset(dataName);
        if(is.null(dataSet)){
            next;
        }

        adj <- meta.obj$data[, idx, drop=FALSE];
        old.cols <- colnames(dataSet$data.norm);

        if(length(old.cols) == 0){
            # keep original column names from adjusted matrix
        } else if(all(old.cols %in% colnames(adj))){
            adj <- adj[, old.cols, drop=FALSE];
        } else if(ncol(adj) == length(old.cols)){
            colnames(adj) <- old.cols;
        } else {
            mtch <- match(old.cols, colnames(adj));
            if(all(!is.na(mtch))){
                adj <- adj[, mtch, drop=FALSE];
                colnames(adj) <- old.cols;
            } else {
                warning(paste("Sample name mismatch when updating dataset:", dataName));
                limit <- min(length(old.cols), ncol(adj));
                adj <- adj[, seq_len(limit), drop=FALSE];
                colnames(adj) <- old.cols[seq_len(limit)];
            }
        }

        dataSet$data.norm <- adj;
        if(!is.null(dataSet$data)){
            dataSet$data <- adj;
        }
        if(!is.null(batch.removed) && is.list(dataSet$data.state)) dataSet$data.state$batch.removed <- batch.removed;   # the record of the processed table says whether the batch was taken out
        #message(paste("[MetaQC] Updated dataset", dataName, "with", ncol(adj), "samples"));
        RegisterData(dataSet);
    }
    return(1);
}

.finalizeBatchCorrection <- function(){
    if(!exists("dataSets")){
        dataSets <<- list();
    }
    inmex.meta <- ov_qs_read("inmex_meta.qs");
    #message("[MetaQC] FinalizeBatchCorrection: updating datasets from merged matrix");
    .update.datasets.from.meta(inmex.meta, batch.removed = TRUE);
    paramSet <- readSet(paramSet, "paramSet");
    paramSet$performedBatch <- TRUE;
    saveSet(paramSet, "paramSet");
    return(dataSets);
}
