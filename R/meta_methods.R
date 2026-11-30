##################################################
## R scripts for ExpressAnalyst 
## Description: Meta Analysis Methods
## Author: Jeff Xia, jeff.xia@mcgill.ca
###################################################

# for multiple class, only select two
# also record all grp lbls
SetGroupContrast <- function(dataName, grps){
  dataSet <- readDataset(dataName);
  
  if(length(levels(dataSet$cls))>2){ 
    print("Updating group contrasts .....");
    grp.nms <- strsplit(grps, " vs. ")[[1]];
    sel.inx <- as.character(dataSet$cls) %in% grp.nms;
    
    # regenerate factor to drop levels, force the levels order
                                                                                                                                                                                        group <- factor(dataSet$cls[sel.inx], levels=grp.nms);  
    data <- dataSet$data.norm[, sel.inx];
    dataSet$cls <- group;
    dataSet$data.norm <- data;
    RegisterData(dataSet);  
  }
}

#'Check if data are ready for meta-analysis
#'@description This function determines if all annotated data are ready for meta-analysis
#'@author Jeff Xia\email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export

CheckMetaDataIntegrity <- function(){
  #save.image("integ.RData");
  paramSet <- readSet(paramSet, "paramSet");
  mdata.all <- paramSet$mdata.all;
  paramSet$performedDE <- FALSE;
  msgSet <- readSet(msgSet, "msgSet");
  for(i in 1:length(mdata.all)){
    mdata.all[i] <- 1;
  }
  
  sel.nms <- names(mdata.all);
  clss <- list();
  if(paramSet$meta.upload){
    # update meta data only for select/deselect datasets
    inmex.meta.orig <- ov_qs_read("inmex.meta.orig.qs");
    hit.inx <- inmex.meta.orig$data.lbl %in% sel.nms;
    data <- inmex.meta.orig$data[, hit.inx];
    id.type <- inmex.meta.orig$id.type;
    cls.lbl <- factor(inmex.meta.orig$cls.lbl[hit.inx]);
    data.lbl <- factor(inmex.meta.orig$data.lbl[hit.inx]);
    common.matrix <- data;

  }else{
    # first check that all class labels are consistent
    dataSet <- readDataset(sel.nms[1]);
    lvls <- levels(dataSet$cls);
    id.type <- dataSet$id.type;
    clss[[1]] <- dataSet$cls;
    nms <- rownames(dataSet$data.norm);
    shared.nms <- nms;
    for(i in 2:length(sel.nms)){
      dataSet <- readDataset(sel.nms[i]);
      clss[[i]] <- dataSet$cls;
      # check if class label is consistent
      if(!all(levels(dataSet$cls) == lvls)){
        msgSet$current.msg <- paste(sel.nms[i], "has different group labels",
                              paste(levels(dataSet$cls), collapse=":"),
                              "from", sel.nms[1], paste(lvls, collapse=":"));
        saveSet(msgSet, "msgSet");
        return(0);
      }

      # check and record if there is common genes
      shared.nms <- intersect(shared.nms, rownames(dataSet$data.norm));
      if(length(shared.nms) < 10){
        msgSet$current.msg <- paste(sel.nms[i], "has less than 10 common genes/probes from previous data sets");
        saveSet(msgSet, "msgSet");
        return(0);
      }

      # check gene id type
      if(dataSet$id.type != id.type){
        msgSet$current.msg <- paste(sel.nms[i], "has different gene/probe ID from", sel.nms[1]);
        return(0);
      }
    }

    print("Passed exp condition check!");
    # PERFORMANCE FIX (Issue #2): Pre-allocate lists to avoid O(n²) matrix/vector growing
    # Collecting all data in lists first, then combining once with do.call()
    # 30-50x faster for meta-analysis with 50+ datasets

    # Pre-allocate lists to collect data from all datasets
    ndat_list <- vector("list", length(sel.nms));
    nms_list <- vector("list", length(sel.nms));
    smps_list <- vector("list", length(sel.nms));
    data_lbl_list <- vector("list", length(sel.nms));
    cls_lbl_list <- vector("list", length(sel.nms));

    # Collect data from all datasets
    for(i in 1:length(sel.nms)){
      dataName <- sel.nms[i];
      dataSet <- readDataset(dataName);
      ndat_list[[i]] <- dataSet$data.norm[as.character(shared.nms), ];
      nms_list[[i]] <- rownames(dataSet$data.norm);
      smps_list[[i]] <- colnames(dataSet$data.norm);
      data_lbl_list[[i]] <- rep(dataName, ncol(ndat_list[[i]]));
      cls_lbl_list[[i]] <- dataSet$cls;
    }

    # Combine all at once (much faster than repeated cbind/c operations)
    common.matrix <- do.call(cbind, ndat_list);
    nms.vec <- unlist(nms_list);
    smps.vec <- unlist(smps_list);
    data.lbl <- unlist(data_lbl_list);
    cls.lbl <- do.call(c, cls_lbl_list);
    cls.lbl <- factor(cls.lbl);
    levels(cls.lbl) <- lvls;
    
    smps.nms <- colnames(common.matrix)
    if(length(unique(smps.nms)) != length(smps.nms)){
      data.nb <- length(unique(data.lbl));
      # OPTIMIZED: Vectorized instead of loop
      data.vec <- paste0("d", seq_len(data.nb));
      levels(data.lbl) <- data.vec;
      colnames(common.matrix) <- make.unique(paste(data.vec, smps.nms, sep="_"));
      
      dataSet <- readDataset(sel.nms[1]);
      colnames(dataSet$data.norm) <- paste("d1", colnames(dataSet$data.norm), sep="_");
      RegisterData(dataSet);
      
      for(i in 2:length(sel.nms)){
        dataSet <- readDataset(sel.nms[i]);
        colnames(dataSet$data.norm) <- paste0("d",i,"_",colnames(dataSet$data.norm));
        # check if class label is consistent
        RegisterData(dataSet);
      }
      smps.vec <- smps.nms;
      msgSet$current.msg <- paste("Duplicated sample names detected, samples have been renamed to make them unique.");
    }
    
    # note: index by entrez, gene symbol DO have duplicates
    rownames(common.matrix) <- shared.nms;
    
    # resort data, first on data.lbl, then on class lbl
    ord.inx <- order(data.lbl, cls.lbl);
    common.matrix <- data.matrix(common.matrix[,ord.inx]);
    cls.lbl <- cls.lbl[ord.inx];
    data.lbl <- data.lbl[ord.inx];
    smps.vec <- smps.vec[ord.inx];
    nms.vec <- unique(nms.vec)

  }

SanityAttachMeta(sel.nms, paramSet, msgSet);

  paramSet$nms.vec <- nms.vec;
  paramSet$smps.vec <- smps.vec;

  if(ncol(common.matrix) > 1000){  # max sample number allow 1000
    msgSet$current.msg <- paste("Total combined sample #:", ncol(common.matrix), "(exceed the limit: 1000!)");
    saveSet(msgSet, "msgSet");
    return(0);
  }
  
  # save the meta-dataset
  res <- data.frame(colnames(common.matrix), cls.lbl, data.lbl, t(common.matrix));
  colnames(res) <- c('#NAME', '#CLASS.condition', paste('#CLASS.dataset',id.type, paramSet$data.org, sep="."), rownames(common.matrix));
  write.table(t(res), sep="\t", file="ExpressAnalyst_merged_data.txt", col.names=F, quote=FALSE);
  
  # need to set up the data for plotting (boxplot, heatmpa) so 
  # we need to scale row for each dataset in order to elimiate the maganitude difference 
  plot.matrix <- matrix(NA, nrow=nrow(common.matrix), ncol=ncol(common.matrix));
  rownames(plot.matrix) <- rownames(common.matrix);
  colnames(plot.matrix) <- colnames(common.matrix);
  for(i in 1:length(sel.nms)){
    data.inx <- data.lbl == sel.nms[i];
    plot.matrix[,data.inx] <- t(scale(t(common.matrix[,data.inx])));
  }
  
  # if entrez, get symbols for display
  shared.nms <- rownames(common.matrix);
  if(id.type == "entrez"){ 
    symbols <- doEntrez2SymbolMapping(shared.nms, paramSet$data.org, id.type);
  }else{ # display itself
    symbols <- shared.nms;
  }
  paramSet$data.idType <- id.type;
  names(symbols) <- shared.nms;
  
  common.matrix[!is.finite(common.matrix)] <- NA;
  common.matrix <- na.omit(common.matrix);
  inmex.meta <- list(data=common.matrix,
                     plot.data=plot.matrix,
                     id.type = id.type,
                     gene.symbls = symbols,
                     cls.lbl=factor(cls.lbl),
                     data.lbl=data.lbl);

  inmex.meta.orig <- list(data=common.matrix,
                         id.type = id.type,
                         gene.symbls = symbols,
                         cls.lbl=factor(cls.lbl),
                         data.lbl=data.lbl);
  if(!file.exists("inmex.meta.orig.qs")){
    ov_qs_save(inmex.meta.orig, "inmex.meta.orig.qs");
  }
  #message("[MetaQC] Saved merged meta (raw snapshot)");
  if(!file.exists("inmex_meta.qs")){
  ov_qs_save(inmex.meta, "inmex_meta.qs");
  }
  #message("[MetaQC] Saved merged meta (current)");
  paramSet$smps.vec <- colnames(common.matrix);
  # setup common stats gene number, smpl number, grp info
  msgSet$current.msg <- paste("Sample #:", ncol(inmex.meta$data),
                        "Common ID #:", nrow(inmex.meta$data), 
                        "Condition:", paste(levels(inmex.meta$cls.lbl), collapse=" vs. "));

  SanityAttachMeta(sel.nms, paramSet, msgSet); #param and msgSet saving done here

  return(1);
}

PerformMetaDeAnal <- function(paramSet){ 
  msgSet <- readSet(msgSet, "msgSet");
  nms.vec <- paramSet$nms.vec;
  mdata.all <- paramSet$mdata.all;

  inmex.meta <- ov_qs_read("inmex_meta.qs");   
  data.lbl <- inmex.meta$data.lbl
  allmat <- matrix("NA", nrow=length(nms.vec), ncol=length(data.lbl))
  rownames(allmat) <- nms.vec
  colnames(allmat) <- colnames(inmex.meta$data)
  
  include.inx <- mdata.all==1;
  if(sum(include.inx) == 0){
    msgSet$current.msg <-"No dataset is selected for analysis!";
    saveSet(msgSet, "msgSet");
    print(msgSet$current.msg);
    return(0);
  }
  analSet <- .performEachDEAnal(paramSet$meta.upload);
  paramSet$performedDE <- TRUE;
  saveSet(paramSet, "paramSet");
  saveSet(analSet, "analSet");
  return(analSet);
}

.performEachDEAnal <- function(is.meta=F){
  inmex.ind <- list();
  inmex.meta <- ov_qs_read("inmex_meta.qs");
  paramSet <- readSet(paramSet, "paramSet");
  analSet <- readSet(analSet, "analSet");
  
  mdata.all <- paramSet$mdata.all;
  sel.nms <- names(mdata.all)[mdata.all==1];
  if(is.meta){
    for(i in 1:length(sel.nms)){
      dataSet= list()
      dataName <- sel.nms[i];
      sel.inx <- inmex.meta$data.lbl == dataName;
      group <- factor(inmex.meta$cls.lbl[sel.inx]); # note regenerate factor to drop levels 
      data <- inmex.meta$data[, sel.inx];
      
      # update data set
      dataSet$type <- "array";
      dataSet$name <- dataName;
      group <- factor(inmex.meta$cls.lbl[sel.inx]); # note regenerate factor to drop levels 
      dataSet$cls <- group;

      # Compute the per-dataset limma fit if it was not precomputed upstream.
      # The meta merge reads dataSet$fit.obj; example / quick-load meta flows skip
      # the per-dataset DE step, so fit.obj is absent and GetLimmaResTable() below
      # errors with "fit must be an MArrayLM object". Derive it here from the merged
      # per-study subset (data + group), matching the pooled PerformLimma call.
      if (is.null(dataSet$fit.obj) || !methods::is(dataSet$fit.obj, "MArrayLM")) {
        dataSet$fit.obj <- PerformLimma(data, factor(as.character(group)))$fit.obj;
      }

      # save the limma fit object for meta-analysis (such as "dataSet1.fit.obj")
      ov_qs_save(dataSet$fit.obj, file=paste(dataName, "fit.obj", sep="."));

      res.all <- GetLimmaResTable(dataSet$fit.obj);
      ov_qs_save(res.all, "meta.resTable.qs");
      res.mat <- cbind(logFC=res.all$logFC, Pval = res.all$adj.P.Val);
      
      rownames(res.mat) <- rownames(res.all);
      res.mat <- res.mat[match(rownames(data),rownames(res.mat)),]

      inmex.ind[[dataName]] <- res.mat;
      
      #register sig one
      sig.inx <- res.mat[,2]<=paramSet$BHth;
      #sig.inx <- res.mat[,2]<=dataSet$pval;
      #dataSet$sig.mat <- res.mat[sig.inx,];
      RegisterData(dataSet);
      
      # clean up
      rm(dataSet, res.all);
      gc();
    }
  }else{
    for(i in 1:length(sel.nms)){
      dataName <- sel.nms[i];
      sel.inx <- inmex.meta$data.lbl == dataName;
      group <- factor(inmex.meta$cls.lbl[sel.inx]); # note regenerate factor to drop levels 
      data <- inmex.meta$data[, sel.inx];
      
      dataSet <- readDataset(dataName);

      grp.lvl <- levels(dataSet$cls);
      
      # update data set
      dataSet$type <- "array";
      group <- factor(inmex.meta$cls.lbl[sel.inx], levels=grp.lvl, ordered=T); # note regenerate factor to drop levels 
      dataSet$cls <- group;
      
      #if(exists('dataSet$comp.res')){
      #  res.all <- dataSet$comp.res
      #}else{
      # save dataSet object for meta-analysis
      # Compute the per-dataset limma fit if it was not precomputed upstream
      # (example / quick-load meta flows skip per-dataset DE) — otherwise
      # GetLimmaResTable() errors with "fit must be an MArrayLM object".
      if (is.null(dataSet$fit.obj) || !methods::is(dataSet$fit.obj, "MArrayLM")) {
        dataSet$fit.obj <- PerformLimma(data, factor(as.character(group)))$fit.obj;
      }
      ov_qs_save(dataSet$fit.obj, file=paste(dataName, "fit.obj", sep="."));
      res.all <- GetLimmaResTable(dataSet$fit.obj);
      #}
      ov_qs_save(res.all, "meta.resTable.qs");
      
      res.mat <- cbind(logFC=res.all$logFC, Pval = res.all$adj.P.Val);
      
      rownames(res.mat) <- rownames(res.all);
      #get the features that are shared across datasets
      res.mat <- res.mat[match(rownames(data),rownames(res.mat)),]

      inmex.ind[[dataName]] <- res.mat;
      
      #sig.inx <- res.mat[,2]<=paramSet$BHth;
      sig.inx <- res.mat[,2]<=dataSet$pval;
      # dataSet$sig.mat <- res.mat[sig.inx,];
      
      RegisterData(dataSet);
      # clean up
      rm(dataSet, res.all);
      gc();
    }
  }
  analSet$inmex.ind <- inmex.ind;
 
  return(analSet);
}


#'Perform combine effect size meta-analysis method
#'@param method Method used, either "rem" or "fem"
#'@param BHth P-value threshold
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'
PerformMetaEffectSize<- function(method="rem", BHth=0.05){
  paramSet <- readSet(paramSet, "paramSet");
  analSet <- readSet(analSet, "analSet");
  paramSet$meta.method <- "effectsize";

  paramSet$effectsize.bhth <- BHth;
  paramSet$effectsize.fc <- 0;
  paramSet$effectsize.sigTotal <- 0;

  mdata.all <- paramSet$mdata.all;

  if(!paramSet$performedDE){
    analSet <- PerformMetaDeAnal(paramSet);
    paramSet <- readSet(paramSet, "paramSet");
  }

  inmex.meta <- ov_qs_read("inmex_meta.qs");
  paramSet$inmex.method <- "effectsize";
  analSet$meta.mat <- meta.stat <<- NULL;
  
  sel.nms <- names(mdata.all)[mdata.all==1];
  nbstudies <- length(sel.nms);
  listgd<-vector("list", (nbstudies+3));
  ES<-array(dim=c(nrow(inmex.meta$data),4,nbstudies));
  cls.lvls <- levels(as.factor(inmex.meta$cls.lbl));
  
  for (i in 1:nbstudies){
    data.nm <- sel.nms[i];
    dataSet <- readDataset(data.nm);
    
    fit.obj.nm <- paste(data.nm, "fit.obj", sep=".");
    fit2i <- ov_qs_read(fit.obj.nm);
    
    pvals <- p.adjust(fit2i$p.value,method="BH");
    listgd[[i]]=which(pvals<=BHth);
    
    n1i=length(which(dataSet$cls==cls.lvls[1]));
    n2i=length(which(dataSet$cls==cls.lvls[2]));
    ES[,,i]=effectsize(fit2i$t,((n1i*n2i)/(n1i+n2i)),(fit2i$df.prior+fit2i$df.residual));
  }
  
  #only unbiased; for biased effect sizes, add ES[,1,],ES[,2,]
  listgd[[(nbstudies+1)]]=unique(unlist(listgd[1:nbstudies]))
  restempdirect=combineES(ES[,3,],ES[,4,],BHth, method);
  
  pooled.ef <- restempdirect[[3]];
  wt.mat<- restempdirect[[4]]; # one column for each study
  
  listgd[[(nbstudies+2)]]=restempdirect$DEindices
  listgd[[(nbstudies+3)]]=restempdirect$TestStatistic
  names(listgd)=c(paste("study",1:nbstudies,sep=""),"AllIndStudies","Meta","TestStatistic")  
  
  es.mat <- matrix(0, nrow=nrow(inmex.meta$data), ncol=2);
  es.mat[,1] <- pooled.ef;
  es.mat[,2] <- p.adjust(2*(1-pnorm(abs(listgd[[(nbstudies+3)]]))), method="BH");
  
  #remove infinite
  vec <- es.mat[,2];
  vec[is.infinite(vec)] <- max(vec[!is.infinite(vec)]);
  es.mat[,2] <- vec;

  vec <- es.mat[,1];
  vec[is.infinite(vec)] <- max(vec[!is.infinite(vec)]);
  es.mat[,1] <- vec;

  colnames(es.mat) <- c("CombinedES","Pval");
  rownames(es.mat) <- rownames(inmex.meta$data);
  #allMeta.mat <<- es.mat;
  ov_qs_save(es.mat, "allMeta.mat.qs");
  
  # now keep only genes with at least on sig (in one study or meta analysis)
  inx <- union(listgd[[(nbstudies+1)]], listgd[[(nbstudies+2)]]);
  es.mat <- es.mat[inx, , drop = FALSE];
  
  #sort
  ord.inx <- order(abs(es.mat[, "Pval"]), decreasing = F);
  es.mat<-signif(es.mat[ord.inx, , drop = FALSE],5);
  
  sig.inx <- which(es.mat[,"Pval"]<=BHth);
  analSet$meta.mat <- es.mat[sig.inx, , drop = FALSE];
  analSet$meta.mat.all <- es.mat;
  analSet$effectsize.mat <- es.mat;
  print(head(analSet$effectsize.mat));
  res <- SetupMetaStats(BHth, paramSet, analSet);

  saveSet(res[[1]], "paramSet");
  saveSet(res[[2]], "analSet");

  return(saveSet(res[[2]], "analSet", length(sig.inx)));
}

#'Perform combine p-value meta-analysis
#'@param method Method used, either "stouffer" or "fisher"
#'@param BHth P-value threshold
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'
PerformPvalCombination <- function(method="stouffer", BHth=0.05){
  paramSet <- readSet(paramSet, "paramSet");
  paramSet$meta.method <- "metap";

  paramSet$metap.bhth <- BHth;

  mdata.all <- paramSet$mdata.all;
  analSet <- readSet(analSet, "analSet");

  if(!paramSet$performedDE){
    analSet <- PerformMetaDeAnal(paramSet);
    paramSet <- readSet(paramSet, "paramSet");
  }

  inmex.meta <- ov_qs_read("inmex_meta.qs");
  paramSet$inmex.method <- "metap";
  meta.mat <<- meta.stat <<- NULL;
  sel.nms <- names(mdata.all)[mdata.all==1];
  
  classes <- list();
  nbstudies <- length(sel.nms);
  listgd=vector("list", (nbstudies+3));
  
  for (i in 1:nbstudies){
    data.nm <- sel.nms[i];
    dataSet <- readDataset(data.nm);
    classes[[i]] <- dataSet$cls; 
    
    fit.obj.nm <- paste(data.nm, "fit.obj", sep=".");
    fit2i <- ov_qs_read(fit.obj.nm);
    
    pvals <- p.adjust(fit2i$p.value,method="BH");
    listgd[[i]]=which(pvals<=BHth);
    
    #recalculate moderated one sided p
    p1sidedLimma=pt(fit2i$t,df=(fit2i$df.prior+fit2i$df.residual))
    assign(paste("p1sidedLimma",i,sep=""), p1sidedLimma)
  }
  
  names(classes) <- sel.nms;
  tempvec=paste("p1sidedLimma",1:nbstudies,sep="");
  
  lsinglep=lapply(tempvec,FUN=function(x) get(x,inherits=TRUE));
  nrep=unlist(lapply(classes,FUN=function(x)length(x)));
  listgd[[(nbstudies+1)]]=unique(unlist(listgd[1:nbstudies]));
  
  restempdirect=combinePvals(lsinglep,nrep,BHth,method);
  
  listgd[[(nbstudies+2)]]=restempdirect$DEindices
  listgd[[(nbstudies+3)]]=restempdirect$CombinedP
  names(listgd)=c(paste("study",1:nbstudies,sep=""),"AllIndStudies","Meta","CombinedP"); 
  #remove infinite
  vec <- restempdirect$CombinedP;
  vec[vec == 0] <- min(vec[vec != 0])/2;
  restempdirect$CombinedP <- vec;
  
  vec <- restempdirect$CombinedStat;
  vec[is.infinite(vec)] <- max(vec[!is.infinite(vec)])*2;
  restempdirect$CombinedStat <- vec;
  
  pc.mat <- cbind(CombinedTstat=restempdirect$CombinedStat, CombinedPval=restempdirect$CombinedP);
  rownames(pc.mat) <- rownames(inmex.meta$data);
  ov_qs_save(pc.mat, "allMeta.mat.qs");
  
  # now keep only genes with at least on sig (in one study or meta analysis)
  inx <- union(listgd[[(nbstudies+1)]], listgd[[(nbstudies+2)]]);
  pc.mat <- pc.mat[inx, , drop = FALSE];
  
  #sort
  ord.inx <- order(pc.mat[, "CombinedPval"], decreasing = F);
  pc.mat<-signif(pc.mat[ord.inx, , drop = FALSE],5);
  
  sig.inx <- which(pc.mat[, "CombinedPval"]<=BHth);
  analSet$meta.mat <- pc.mat[sig.inx, , drop = FALSE];
  analSet$meta.mat.all <- pc.mat;
  analSet$metap.mat <- pc.mat;

  res <- SetupMetaStats(BHth, paramSet, analSet);


  saveSet(res[[1]], "paramSet");
  saveSet(res[[2]], "analSet");

  return(saveSet(res[[2]], "analSet", length(sig.inx)));
}

#'Perform vote counting meta-analysis method
#'@param method Method used, either "rem" or "fem"
#'@param BHth P-value threshold for the significance level
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'
PerformVoteCounting <- function(BHth = 0.05, minVote){
  paramSet <- readSet(paramSet, "paramSet");
  paramSet$meta.method <- "votecount";
  paramSet$votecount.bhth <- BHth;
  paramSet$minVote <- minVote;
  mdata.all <- paramSet$mdata.all;
  analSet <- readSet(analSet, "analSet");

  if(!paramSet$performedDE){
    analSet <- PerformMetaDeAnal(paramSet);
    paramSet <- readSet(paramSet, "paramSet");
  }
  inmex.meta <- ov_qs_read("inmex_meta.qs");
  paramSet$inmex.method <- "votecount";
  DE.vec <<- NULL; # store entrez id from meta-analysis for GO
  meta.mat <<- meta.stat <<- NULL;
  sel.nms <- names(mdata.all)[mdata.all==1];
  # first create a matrix to stall the result
  # row for each feature and col for each dataset uploaded
  vc.mat <- matrix(0, nrow=nrow(inmex.meta$data), ncol=length(sel.nms)+1);
  shared.ids <- rownames(inmex.meta$data);
  for(i in 1:length(analSet$inmex.ind)){
    res.mat <- analSet$inmex.ind[[i]];
    res.mat <- res.mat[shared.ids, ];
    
    #note in meta-analysis should consider directions
    # use logFC for this purpose 
    # consider upregulated
    hit.up.inx <- res.mat[,1]> 0 & res.mat[,2] <= BHth;
    up.vote <- as.numeric(hit.up.inx);
    
    # consider downregulated
    hit.dn.inx <- res.mat[,1] < 0 & res.mat[,2] <= BHth;
    dn.vote <- -as.numeric(hit.dn.inx);
    
    vc.mat[,i] <- up.vote + dn.vote;
  }
  
  # total score (votes for each direction)
  vc.mat[,length(sel.nms)+1] <- apply(vc.mat, 1, sum);
  colnames(vc.mat) <- c(paste("Vote", substring(sel.nms,0, nchar(sel.nms)-4)), "VoteCounts");
  rownames(vc.mat) <- rownames(inmex.meta$data);
  
  # compute at least one vote (no direction)
  vote.any <- apply(abs(vc.mat), 1, sum)
  vote.any.inx <- vote.any > 0;
  
  # return results with at least one vote
  vc.mat <- vc.mat[vote.any.inx, , drop = FALSE];
  
  #sort
  ord.inx <- order(abs(vc.mat[, "VoteCounts"]), decreasing = T);
  vc.mat <- vc.mat[ord.inx, "VoteCounts", drop=F];
  ov_qs_save(vc.mat, "allMeta.mat.qs");

  sig.inx <- unname(abs(vc.mat[,"VoteCounts"]) >= minVote); 
  df <- data.frame(vc.mat[sig.inx, , drop = FALSE]);
  colnames(df) <- c("VoteCounts");
  analSet$meta.mat <- df;
  analSet$meta.mat.all <- vc.mat;
  saveSet(paramSet, "paramSet");
  analSet$votecount.mat <- vc.mat;

  res <- SetupMetaStats(BHth, paramSet, analSet);

  saveSet(res[[1]], "paramSet");
  saveSet(res[[2]], "analSet");
  return(saveSet(res[[2]], "analSet", length(sig.inx)));
}


#'Perform direct merging meta-analysis
#'@description Directly merge all datasets and analyze as single data
#'@param method Method used, either "rem" or "fem"
#'@param BHth P-value threshold for the significance level
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'
PerformMetaMerge<-function(BHth=0.05){
  paramSet <- readSet(paramSet, "paramSet");
  analSet <- readSet(analSet, "analSet");
  paramSet$meta.method <- "merge";

  paramSet$merge.bhth <- BHth;
  if(!paramSet$performedDE){
    analSet <- PerformMetaDeAnal(paramSet);
    paramSet <- readSet(paramSet, "paramSet");
  }
  paramSet$inmex.method <- "merge";
  meta.mat <<- meta.stat <<- NULL;
  inmex.meta <- ov_qs_read("inmex_meta.qs");
  # prepare for meta-stats
  # calculate sig genes for individual analysis
  shared.names <- rownames(inmex.meta$data);

  # The merged table is tested as it was measured, with the study as a term of the model (group + study): the table ComBat
  # corrected (and auto-scaled) is for plots and export, and testing it as if it were measured leaves the study out of the model.
  test.data <- inmex.meta$data;
  if(file.exists("inmex.meta.orig.qs")){
    orig <- ov_qs_read("inmex.meta.orig.qs");
    if(all(rownames(test.data) %in% rownames(orig$data)) && all(colnames(test.data) %in% colnames(orig$data)))
      test.data <- orig$data[rownames(test.data), colnames(test.data), drop=FALSE];
  }
  group <- as.factor(inmex.meta$cls.lbl);
  reading <- .batch.group.reading(group, inmex.meta$data.lbl);
  msgSet <- readSet(msgSet, "msgSet");
  if(reading$kind == "confounded"){
    msgSet$current.msg <- paste("Direct merging was not run, because the study cannot be adjusted for.", reading$sentence);
    saveSet(msgSet, "msgSet");
    return(0);
  }
  res.limma <- PerformLimma(test.data, group, inmex.meta$data.lbl);
  res.all <- GetLimmaResTable(res.limma$fit.obj);
  
  ord.inx <- order(res.all$adj.P.Val, decreasing=F);
  dm.mat <- as.matrix(res.all[ord.inx,c("logFC", "adj.P.Val")]);
  ov_qs_save(dm.mat, "allMeta.mat.qs");
  colnames(dm.mat) <- c("AverageFc", "Pval");
  
  sig.inx <- which(dm.mat[,"Pval"] <= BHth);
  analSet$meta.mat <- dm.mat[sig.inx, , drop = FALSE];
  analSet$meta.mat.all <- dm.mat;
  #saveSet(analSet, "analSet");
  saveSet(paramSet, "paramSet");
  analSet$merge.mat <- dm.mat;

  res <- SetupMetaStats(BHth, paramSet, analSet);

  saveSet(res[[1]], "paramSet");
  saveSet(res[[2]], "analSet");

  msgSet <- readSet(msgSet, "msgSet");
  msgSet$current.msg <- paste0("Direct merging tested the merged table as it was measured, before any batch correction",
      if(nlevels(factor(inmex.meta$data.lbl)) > 1) ", with the study as a term of the model (group + study)" else "", ". ",
      reading$sentence, if(nzchar(reading$sentence)) " " else "",
      if(isTRUE(paramSet$performedBatch)) "The batch-corrected table is for plots and export, not for this test." else "");
  saveSet(msgSet, "msgSet");

  return(saveSet(res[[2]], "analSet", length(sig.inx)));
}

GetMetaGeneIDType<-function(){
  inmex.meta <- ov_qs_read("inmex_meta.qs");
  return(inmex.meta$id.type);
}

GetMetaResultGeneIDs<-function(){
  analSet <- readSet(analSet, "analSet");

  rnms <- rownames(as.matrix(analSet$meta.mat.all));# already sorted based on meta-p values
  if(length(rnms) > 1000){
    rnms <- rnms[1:1000];
  }
  return(rnms);
}

# note, due to limitation of get/post
# maximum gene symb for list is top 500
GetMetaResultGeneSymbols<-function(){
  analSet <- readSet(analSet, "analSet");

  ids <- rownames(as.matrix(analSet$meta.mat.all));
  if(length(ids) > 1000){
    ids <- ids[1:1000];
  }
  inmex.meta <- ov_qs_read("inmex_meta.qs");
  if(inmex.meta$id.type == "entrez"){ # row name gene symbols
    ids <- inmex.meta$gene.symbls[ids];
  }
  return(ids);
}

GetMetaResultPathSymbols<-function(){
  analSet <- readSet(analSet, "analSet");
  meta.mat.all <- analSet$meta.mat.all;
  return(rownames(meta.mat.all));
}

GetMetaResultGeneIDLinks <- function(){
  paramSet <- readSet(paramSet, "paramSet");
  analSet <- readSet(analSet, "analSet");

  ids <- rownames(as.matrix(analSet$meta.mat.all));
  if(length(ids) > 1000){
    ids <- ids[1:1000];
  }
  #inmex.meta <- ov_qs_read("inmex_meta.qs");
  #symbs <- inmex.meta$gene.symbls[ids];
  # set up links to genbank
  if(paramSet$data.org == "ko"){
    #annots <- paste("<a href='https://www.genome.jp/dbget-bin/www_bget?", ids, "' target='_blank'>", symbs, "</a>", sep=""); 
    annots <- paste("<a href='https://www.genome.jp/dbget-bin/www_bget?", ids, "' target='_blank'>KEGG</a>", sep="");  
  }else{
    #annots <- paste("<a href='http://www.ncbi.nlm.nih.gov/gene?term=", ids, "' target='_blank'>", symbs, "</a>", sep="");
    annots <- paste("<a href='http://www.ncbi.nlm.nih.gov/gene?term=", ids, "' target='_blank'>NCBI</a>", sep="");
  }
  return(annots);
}

GetMetaResultColNames<-function(type="averageFc"){
  paramSet <- readSet(paramSet, "paramSet");
  analSet <- readSet(analSet, "analSet");

  if(type == "averageFc"){
    agree.nms <- if(.metaHasAgreement(analSet)) c("Agree", "Discordant") else character(0);
    if("AverageFc" %in% colnames(analSet$meta.mat)){
      c(agree.nms, colnames(analSet$meta.mat));
    }else{
      c(agree.nms, "AverageFc", colnames(analSet$meta.mat));
    }
  }else{
  mdata.all <- paramSet$mdata.all;
  sel.nms <- names(mdata.all)[mdata.all==1];
  agree.nms <- if(.metaHasAgreement(analSet)) c("Agree", "Discordant") else character(0);
  n.meta <- ncol(analSet$meta.mat.all) + length(agree.nms);

  # note, max 9 data columns can be displayed
  if(length(sel.nms) + n.meta > 9){
    max.col <- 9 - n.meta;
    sel.nms <- sel.nms[1:max.col];
  }
  
  # the names of the matrix GetMetaResultMatrix returns: its combined columns are meta.mat.all's (AverageFc included),
  # not meta.mat's - naming them from meta.mat shifted every combined value one column to the left
  c(substring(sel.nms, 0, nchar(sel.nms)-4), agree.nms, colnames(analSet$meta.mat.all));
  }
}

# Direction agreement for a p-value combination: for each feature, the number of studies whose fold change has the
# sign of the combined statistic (CombinedTstat is negative when the lower tail, i.e. a negative fold change, won),
# and whether any study points the other way (1 = discordant).
.metaDirectionAgreement <- function(fc.mat, stat, ids = names(stat)){
  idx <- if(is.null(ids)) seq_len(nrow(fc.mat)) else match(ids, rownames(fc.mat));
  s <- sign(as.matrix(fc.mat)[idx, , drop = FALSE]);
  d <- sign(as.numeric(stat));
  agree <- rowSums(s == d, na.rm = TRUE);
  discordant <- as.integer(rowSums(s == -d & d != 0, na.rm = TRUE) > 0);
  agree[is.na(idx)] <- NA; discordant[is.na(idx)] <- NA;   # a feature with no per-study fold change is left blank
  cbind(Agree = agree, Discordant = discordant);
}

.metaHasAgreement <- function(analSet){
  !is.null(analSet$meta.mat.all) && "CombinedTstat" %in% colnames(analSet$meta.mat.all) && !is.null(analSet$fc.mat);
}

# single.type return logFC or p value for individual data analysis
GetMetaResultMatrix<-function(single.type="averageFc"){

  analSet <- readSet(analSet, "analSet");
  paramSet <- readSet(paramSet, "paramSet");

  if(single.type == "averageFc"){
    dat.mat <- analSet$avg.fc.mat;
  }else if(single.type == "fc"){
    dat.mat <- analSet$fc.mat;
  }else{
    dat.mat <- analSet$pval.mat;
  }

  # direction agreement across studies (p-value combination only), placed before the combined columns so the
  # combined p-value stays the last column
  agree <- NULL;
  if(.metaHasAgreement(analSet)){
    agree <- .metaDirectionAgreement(analSet$fc.mat, analSet$meta.mat.all[, "CombinedTstat"], rownames(analSet$meta.mat.all));
  }
  n.meta <- ncol(analSet$meta.mat.all) + if(is.null(agree)) 0 else ncol(agree);

  # note, max 9 data columns can be displayed
  if(ncol(dat.mat) + n.meta > 9){
    max.col <- 9 - n.meta;
    dat.mat <- dat.mat[,1:max.col];
  }
  if(single.type == "averageFc"){
  meta.mat2 <- do.call(cbind, Filter(Negate(is.null), list(agree, analSet$meta.mat.all))); # R 4.5: cbind() of a data frame with a NULL fails
  }else{
  meta.mat2 <- do.call(cbind, Filter(Negate(is.null), list(dat.mat, agree, analSet$meta.mat.all)));
  }
  # display at most 1000 genes
  if(nrow(meta.mat2) > 1000){
    meta.mat2 <- meta.mat2[1:1000,]; # already sorted based on meta-p values
  }
  result <- signif(as.matrix(meta.mat2), 5)

  # === ARROW EXPORT for Java JSF DataTable (zero-copy access) ===
  tryCatch({
    gene_ids <- rownames(result)

    # Get symbols
    inmex.meta <- ov_qs_read("inmex_meta.qs")
    if (inmex.meta$id.type == "entrez") {
      symbols <- inmex.meta$gene.symbls[gene_ids]
    } else {
      symbols <- gene_ids
    }

    # Generate links
    if (paramSet$data.org == "ko") {
      links <- paste0("<a href='https://www.genome.jp/dbget-bin/www_bget?", gene_ids, "' target='_blank'>KEGG</a>")
    } else {
      links <- paste0("<a href='http://www.ncbi.nlm.nih.gov/gene?term=", gene_ids, "' target='_blank'>NCBI</a>")
    }

    # Get sig count
    sig_count <- ifelse(!is.null(analSet$meta.sig.count), analSet$meta.sig.count, 0)

    ExportMetaResultTableArrow(
      meta_mat = result,
      gene_ids = gene_ids,
      symbols = symbols,
      links = links,
      sig_count = sig_count,
      filename = "meta_res_table"
    )
  }, error = function(e) { warning(paste("Arrow export failed:", e$message)) })

  return(result);
}

GetMetaStat<-function(){
  analSet <- readSet(analSet, "analSet");
  return (analSet$meta.stat$stat);
}

GetMetaStatNames<-function(){
  analSet <- readSet(analSet, "analSet");
  return (names(analSet$meta.stat$stat));
}

combinePvals <- function(pvalonesided,nrep,BHth=0.05, method) {
  listres <- vector("list",3);
  nbstudies <- length(pvalonesided);
  nbreptot <- sum(nrep);
  if (nbreptot <2) {
    AddErrMsg("The argument \"nrep\" must be a vector with at least two values higher than 1");
    return(0);
  }
  
  weight <- sqrt(nrep/nbreptot);
  fstatmeta <- function(g){
    vecptime=unlist(lapply(pvalonesided, FUN = function(x) x[g]));
    vec <- qnorm(1 - vecptime);
    stattestg <- sum(weight[1:length(pvalonesided)] * vec[1:length(pvalonesided)], na.rm = TRUE);
    stattestg;
  }
  
  fishersum <- function(pvec){
    return(sum(-2*log(pvec)))
  }
  
  if(method=="stouffer"){
    statpvalc=-unlist(lapply(rep(1:length(as.vector(pvalonesided[[1]])), 1), function(x) fstatmeta(x)));
    rpvalpvalc=2*pnorm(-abs(statpvalc)); # not 2*(1-pnorm(abs(z))): that is exactly 0 beyond |z| of 8.3, and PerformPvalCombination then replaces a 0 by half the smallest p of the table
  }else{ # fisher
    data <- data.frame(pvalonesided);
    #data[data == 0] <- 1*10^-10;
    
    #note, p value are calculated for one side
    # pt (lower.tail=T by default) which tests if group A < group B
    # for one side
    fsum1 <- apply(data, 1, fishersum);
    rpvalpvalc1 <- 1-pchisq(fsum1, df=(ncol(data)*2));
    
    # for the other side
    data <- 1-data;
    fsum2 <- apply(data, 1, fishersum);
    rpvalpvalc2 <- 1-pchisq(fsum2, df=(ncol(data)*2));
    
    # report the min of two direction calculation
    # both directions were tested, so double the smaller p (otherwise the type I error is 2x nominal)
    rpvalpvalc <- pmin(1, 2 * pmin(rpvalpvalc1, rpvalpvalc2));
    
    # adding direction information
    statpvalc <- pmax(fsum1, fsum2);
    # if A<B sig, then it should be negative 
    statpvalc[statpvalc == fsum1]<- -statpvalc[statpvalc == fsum1];
  }
  
  rpvalpvalc <- p.adjust(rpvalpvalc,method="BH");
  res <- which(rpvalpvalc<=BHth);
  listres[[1]] <- res
  listres[[2]] <- statpvalc;
  listres[[3]] <- rpvalpvalc
  names(listres) <- c("DEindices", "CombinedStat", "CombinedP")
  listres
}

#combine effect size
combineES <- function (ES, varES, BHth = 0.05, method){
  if(method == "rem"){
    useREM <- TRUE;
  }else{
    useREM <- FALSE;
  }
  
  num.studies <- dim(ES)[2];
  
  Qvals <- f.Q.NA(ES, varES)
  if (useREM) {
    varES <- varES + tau2.NA(Qvals, num.studies, my.weights = 1/varES)
  }
  wt <- 1/varES
  MUvals <- rowSums(ES * wt, na.rm = TRUE)/rowSums(wt, na.rm = TRUE)
  MUsES <- sqrt(abs(1/rowSums(wt, na.rm = TRUE)))
  zSco <- MUvals/MUsES
  rpvalESc <- 2 * (1 - pnorm(abs(zSco)))
  res <- which(p.adjust(rpvalESc, method = "BH") <= BHth);
  listres <- list();
  listres[[1]] <- res
  listres[[2]] <- zSco
  listres[[3]] <- MUvals; # pool effect size
  listres[[4]] <- wt; # wt for each studies, it is matrix with one column for each studies
  names(listres) <- c("DEindices", "TestStatistic", "PooledEffectSize", "Weights")
  listres
}

# first two biased ES, var, last two unbiased

f.Q.NA <- function(dadj, varadj) {
  w <- 1/varadj
  tmp1 <- w * dadj
  mu <- rowSums(tmp1, na.rm = TRUE)/rowSums(w, na.rm = TRUE)
  Q <- rowSums(w * (dadj - mu)^2, na.rm = TRUE)
}

tau2.NA <- function(Q, num.studies, my.weights) {
  vwts <- rowSums(my.weights, na.rm = TRUE)
  tmp2 <- rowSums(my.weights^2, na.rm = TRUE)
  tau2 <- pmax(0, (Q - (num.studies - 1))/(vwts - tmp2/vwts))
  return(tau2)
}

##################################
# functions for estimating Cochran’s Q
##################################


#computes Cochran’s Q gene by gene
#dadj and varadj must be matrices, in which every study is a column,
#every row a gene
f.Q <- function(dadj, varadj){
  w<-1/varadj
  tmp1<-w*dadj
  mu<-rowSums(tmp1)/rowSums(w)
  Q<-rowSums(w*(dadj - mu)^2)
}

effectsize <- function(tstat,ntilde,m){
  # m = degrees of freedom of the moderated t (df.prior + df.residual: the moderated effect size of
  # Marot et al. 2009, metaMA). Computed via lgamma and capped: gamma() overflowed for m > ~343
  # (large studies, or limma's df.prior = Inf), which made every effect size NaN.
  m <- pmin(m, 1e6)
  cm=exp(lgamma(m/2) - lgamma((m-1)/2))/sqrt(m/2)
  d=tstat/sqrt(ntilde)
  dprime=cm*d
  terme1=m/((m-2)*ntilde)
  vard=terme1+d^2*(terme1*ntilde-1/cm^2)
  vardprime=cm^2*(terme1+dprime^2*(terme1*ntilde-1/cm^2))
  result=cbind(d,vard,dprime,vardprime)
  colnames(result)=c("d","vard","dprime","vardprime")
  result
}

CalculateGsNet <- function(name, netNm, type, mType, db){
  res <- PerformMetaGseaNet(name, netNm, "pval", db, mType,0.05)
  return(1)
}

setIncludeMeta <- function(metaBool){
    paramSet <- readSet(paramSet, "paramSet");
    paramSet$meta.selected <- metaBool;
    saveSet(paramSet, "paramSet");
}

DoMetaSigUpdate <- function(BHth=0.05,fc.val=0){
    #save.image("metasig.RData");
    paramSet <- readSet(paramSet, "paramSet");
    analSet <- readSet(analSet, "analSet");
    paramSet$BHth <- BHth;
    paramSet$fc.thresh <- fc.val;

    res <- SetupMetaStats(BHth, paramSet, analSet);
    analSet <- res[[2]];
    saveSet(res[[1]], "paramSet");

    meta.mat.all <- as.data.frame(analSet$meta.mat.all);

    if("VoteCounts" %in% colnames(meta.mat.all)){
        minCount <- BHth;
        paramSet$BHth <- 0.05;
        significant <- (abs(meta.mat.all$AverageFc) >= fc.val & (meta.mat.all[,ncol(meta.mat.all)] >= minCount))
        
    }else{
        significant <- (abs(meta.mat.all$AverageFc) >= fc.val) & (meta.mat.all[,ncol(meta.mat.all)] <= BHth)
    }
    meta.mat.all <- meta.mat.all[order(-significant, meta.mat.all[,ncol(meta.mat.all)]), ]
    meta.mat <- meta.mat.all[significant,];
    analSet$meta.mat.all <- meta.mat.all;
    analSet$meta.mat <- meta.mat;
    analSet$meta.sig.count <- nrow(meta.mat);  # Store sig count for Arrow export

    # the meta set (the overlap with the studies, the Meta_sig column of meta_sig_genes_<method>.csv) is the genes that pass the thresholds just set
    res <- SetupMetaStats(BHth, paramSet, analSet);
    analSet <- res[[2]];

    if(paramSet$meta.method == "metap"){
        paramSet$metap.bhth <- BHth;
        paramSet$metap.fc <- fc.val;
        paramSet$metap.sigTotal <- nrow(analSet$meta.mat);
    }else if(paramSet$meta.method == "effectsize"){
        paramSet$effectsize.bhth <- BHth;
        paramSet$effectsize.fc <- fc.val;
        paramSet$effectsize.sigTotal <- nrow(analSet$meta.mat);

    }else if(paramSet$meta.method == "votecount"){
        paramSet$votecount.bhth <- BHth;
        paramSet$votecount.fc <- fc.val;
        paramSet$votecount.sigTotal <- nrow(analSet$meta.mat);

    }else {
        paramSet$merge.bhth <- BHth;
        paramSet$merge.fc <- fc.val;
        paramSet$merge.sigTotal <- nrow(analSet$meta.mat);


    }

    saveSet(analSet, "analSet");
    saveSet(paramSet, "paramSet");


    return(nrow(analSet$meta.mat));
}


CheckMetaPerformed <- function(type){
  analSet <- readSet(analSet, "analSet");

  if(type == "metap"){
    performed <- !is.null(analSet$metap.mat);
  }else if(type == "effectsize"){
    performed <- !is.null(analSet$effectsize.mat);
  }else if(type == "votecount"){
    performed <- !is.null(analSet$votecount.mat);
  }else if(type == "merge"){
    performed <- !is.null(analSet$merge.mat);

  }
return(performed);
}


ToggleMetaRes <- function( type) {
  analSet <- readSet(analSet, "analSet");

    if(type == "metap"){
      meta.mat <<- analSet$metap.mat
    }else if(type == "effectsize"){
      meta.mat <<- analSet$effectsize.mat
    }else if(type == "votecount"){
      meta.mat <<- analSet$votecount.mat
    }else{
      meta.mat <<- analSet$merge.mat
    }

    mSetObj <- SetupMetaStats(paramSet$BHth, paramSet,analSet);
    .set.mSet(mSetObj)
}

GetMetaParams <- function(type="metap"){
  paramSet <- readSet(paramSet, "paramSet");
    if(type == "metap"){
      fc <- paramSet$metap.fc
      pval <- paramSet$metap.bhth
      total <- paramSet$metap.sigTotal;
    }else if(type == "effectsize"){
      fc <- paramSet$effectsize.fc
      pval <- paramSet$effectsize.bhth  
      total <- paramSet$effectsize.sigTotal;
    }else if(type == "votecount"){
      fc <- paramSet$votecount.fc
      pval <- paramSet$votecount.bhth
      total <- paramSet$votecount.sigTotal;

    }else{
      fc <- paramSet$merge.fc
      pval <- paramSet$merge.bhth
      total <- paramSet$merge.sigTotal;

    }  
#print("getmetaparams");
#print(c(pval, fc, total));
    return(c(pval, fc, total));
}

SanityAttachMeta <- function(sel.nms, paramSet, msgSet) {

  ## -------------------------------------------------
  ## 1) Early-exit if consolidated meta already exists
  ## -------------------------------------------------
  if (!is.null(paramSet$dataSet$cont.inx)) {
    #message("SanityAttachMeta(): consolidated metadata present — skipping.")
    saveSet(paramSet, "paramSet")
    saveSet(msgSet,   "msgSet")
    return(invisible(TRUE))
  }

  ## -------------------------------------------------
  ## 2) Helper to create dummy metadata
  ## -------------------------------------------------
  .makeDummyMeta <- function(ds) {
    info <- data.frame(
      CLASS = factor(ds$cls),
      row.names = colnames(ds$data.norm),     #  ❱❱  row names = sample names
      stringsAsFactors = FALSE
    )

    list(
      meta.info = info,
      disc.inx  = setNames(TRUE,  "CLASS"),   # named logical, length 1
      cont.inx  = setNames(FALSE, "CLASS")
    )
  }

  ## -------------------------------------------------
  ## 3) Ensure every data-set has meta.info
  ## -------------------------------------------------
  for (nm in sel.nms) {
    ds <- readDataset(nm)

    if (is.null(ds$meta.info) || is.null(ds$disc.inx) || is.null(ds$cont.inx)) {
      dummy            <- .makeDummyMeta(ds)
      ds$meta.info     <- dummy$meta.info
      ds$disc.inx      <- dummy$disc.inx
      ds$cont.inx      <- dummy$cont.inx
      RegisterData(ds)
    }
  }

  ## -------------------------------------------------
  ## 4) Build master meta.info (add “dataset” column)
  ## -------------------------------------------------
  meta.list <- lapply(sel.nms, function(nm) {
    mi            <- readDataset(nm)$meta.info
    mi$Dataset    <- nm            # a new discrete column
    mi
  })
  master.meta <- do.call(rbind, meta.list)

  ## -------------------------------------------------
  ## 5) Consolidated index vectors
  ## -------------------------------------------------
  firstDS  <- readDataset(sel.nms[1])            # all now have inx
  disc.inx <- c(firstDS$disc.inx,  setNames(TRUE,  "Dataset"))
  cont.inx <- c(firstDS$cont.inx,  setNames(FALSE, "Dataset"))

  ## -------------------------------------------------
  ## 6) meta.types & meta.status
  ## -------------------------------------------------
  meta.types              <- rep("disc", ncol(master.meta))
  meta.types[names(cont.inx)[cont.inx]] <- "cont"
  names(meta.types)       <- colnames(master.meta)

  meta.status             <- setNames(rep("OK", ncol(master.meta)),
                                      colnames(master.meta))

  ## -------------------------------------------------
  ## 7) Store in paramSet$dataSet
  ## -------------------------------------------------
  paramSet$mdata.all            <- setNames(rep(1L, length(sel.nms)), sel.nms)
  paramSet$dataSet$meta.info    <- master.meta
  paramSet$dataSet$disc.inx     <- disc.inx
  paramSet$dataSet$cont.inx     <- cont.inx
  paramSet$dataSet$meta.types   <- meta.types
  paramSet$dataSet$meta.status  <- meta.status

  saveSet(paramSet, "paramSet")
  saveSet(msgSet,   "msgSet")
  invisible(TRUE)
}
