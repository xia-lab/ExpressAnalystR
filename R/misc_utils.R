##################################################
## R scripts for ExpressAnalyst 
## Various utility methods
## Author: Jeff Xia, jeff.xia@mcgill.ca
###################################################

# qs / qs2 compatibility: read whichever of .qs2 / .qs exists, always save as qs2.
# An earlier version wrote the original qs format (first bytes 0b 0e 0a 0c); it is read only where the qs package happens to be installed (qs left CRAN on 17 Jan 2026 and does not
# build on R 4.6). Without it: one plain sentence. A file qs2 could not read that is not that format is qs2's to explain.
.ov_qs_old <- function(file, ...) {
  if (!identical(readBin(file, "raw", 4L), as.raw(c(0x0b, 0x0e, 0x0a, 0x0c)))) return(qs2::qs_read(file, ...))
  if (requireNamespace("qs", quietly = TRUE)) return(qs::qread(file, ...))
  stop(basename(file), " was saved by an earlier version, in a format this R cannot read. Reopen the project on the R it was made with and save it again, or run the analysis again.", call. = FALSE)
}
ov_qs_read <- function(file, ...) {
  if (file.exists(file)) {
    r <- try(qs2::qs_read(file, ...), silent = TRUE)
    if (!inherits(r, "try-error")) return(r)
    return(.ov_qs_old(file, ...))
  }
  if (endsWith(tolower(file), ".qs")) {
    v2 <- paste0(substr(file, 1, nchar(file) - 3L), ".qs2")
    if (file.exists(v2)) { r <- try(qs2::qs_read(v2, ...), silent = TRUE); if (!inherits(r, "try-error")) return(r); return(.ov_qs_old(v2, ...)) }
  } else if (endsWith(tolower(file), ".qs2")) {
    v1 <- paste0(substr(file, 1, nchar(file) - 4L), ".qs")
    if (file.exists(v1)) { r <- try(qs2::qs_read(v1, ...), silent = TRUE); if (!inherits(r, "try-error")) return(r); return(.ov_qs_old(v1, ...)) }
  }
  stop("ov_qs_read: neither .qs2 nor .qs found for: ", file, call. = FALSE)
}

ov_qs_save <- function(obj, file, ...) {
  .args <- list(...)
  for (.k in c("preset", "nthreads", "check_hash")) .args[[.k]] <- NULL
  do.call(qs2::qs_save, c(list(object = obj, file = file), .args))
  invisible(file)
}

ov_qs_exists <- function(file) {
  if (file.exists(file)) return(TRUE)
  if (endsWith(tolower(file), ".qs"))  return(file.exists(paste0(substr(file, 1, nchar(file) - 3L), ".qs2")))
  if (endsWith(tolower(file), ".qs2")) return(file.exists(paste0(substr(file, 1, nchar(file) - 4L), ".qs")))
  FALSE
}

# Package helpers referenced across the R sources (e.g. helper_functions.R,
# norm_utils.R) as the canonical qs save/read. They were historically expected
# in a 00_qs_compat.R that was never added; define them here, in a file that is
# loaded for every module, as thin aliases over ov_qs_save/ov_qs_read so there is
# a single qs2->qs fallback implementation.
.expressanalyst_qsave <- function(obj, file, ...) ov_qs_save(obj, file, ...)
.expressanalyst_qread <- function(file, ...) ov_qs_read(file, ...)

SetLibPath <- function(path){
  api.lib.path <<- path;
}

#Set path of user folder in tool
SetUserFolderPath <- function(path){
  user.path <<- path;
}

GetExtendRange<-function(vec, unit=10){
  var.max <- max(vec);
  var.min <- min(vec);
  exts <- (var.max - var.min)/unit;
  c(var.min-exts, var.max+exts);
}

# given a data with duplicates, dups is the one with duplicates
RemoveDuplicates <- function(data, lvlOpt, quiet=T, paramSet, msgSet){
  paramSet <- readSet(paramSet, "paramSet");
  msgSet <- readSet(msgSet, "msgSet");
  paramSet$lvlOpt <- lvlOpt;
  all.nms <- rownames(data);
  colnms <- colnames(data);
  dup.inx <- duplicated(all.nms);
  dim.orig  <- dim(data);
  data <- apply(data, 2, as.numeric); # force to be all numeric
  dim(data) <- dim.orig; # keep dimension (will lost when only one item) 
  rownames(data) <- all.nms;
  colnames(data) <- colnms;
  if(sum(dup.inx) > 0){
    uniq.nms <- all.nms[!dup.inx];
    uniq.data <- data[!dup.inx,,drop=F];
    dup.nms <- all.nms[dup.inx];
    uniq.dupnms <- unique(dup.nms);
    uniq.duplen <- length(uniq.dupnms);
    
    # a cell with no value in any of the duplicates stays missing: the mean gave NaN, the maximum -Inf and the sum 0
    merge_col <- function(fun) function(x) if(all(is.na(x))) NA_real_ else fun(x, na.rm=T);
    for(i in 1:uniq.duplen){
      nm <- uniq.dupnms[i];
      hit.inx.all <- which(all.nms == nm);
      hit.inx.uniq <- which(uniq.nms == nm);
      
      # average the whole sub matrix 
      if(lvlOpt == "mean"){
        uniq.data[hit.inx.uniq, ]<- apply(data[hit.inx.all,,drop=F], 2, merge_col(mean));
      }else if(lvlOpt == "median"){
        uniq.data[hit.inx.uniq, ]<- apply(data[hit.inx.all,,drop=F], 2, merge_col(median));
      }else if(lvlOpt == "max"){
        uniq.data[hit.inx.uniq, ]<- apply(data[hit.inx.all,,drop=F], 2, merge_col(max));
      }else{ # sum
        uniq.data[hit.inx.uniq, ]<- apply(data[hit.inx.all,,drop=F], 2, merge_col(sum));
      }
    }
    if(!quiet){
      if(paramSet$numOfLists == 1){
        msgSet$current.msg <- paste(msgSet$current.msg, paste("A total of ", sum(dup.inx), " of duplicates were replaced by their ", lvlOpt, ".", sep=""), collapse="\n");
      }else{
        msgSet$current.msg <- paste(msgSet$current.msg, paste0("<b>", dataSet$listInx, "</b> : ", length(data), " genes;"), collapse="\n");
      }
    }
    saveSet(msgSet, "msgSet");
    return(list(uniq.data,msgSet));
  }else{
    if(!quiet){
      if(paramSet$numOfLists == 1){
        msgSet$current.msg <- paste(msgSet$current.msg, "All IDs are unique.", collapse="\n");
      }else{
        msgSet$current.msg <- paste(msgSet$current.msg, paste0("<b>", dataSet$listInx, "</b> : ", length(data), " genes;"), collapse="\n");
      }
    }
    saveSet(msgSet, "msgSet");
    return(list(data,msgSet));
  }
} 

# utils to remove from
# within, leading and trailing spaces
# remove /
# The labels of a group column in letters, digits and "_", with two different labels never made one: "+" and a closing "-" are signs with a meaning
# (HIV+ and HIV-, Ccr2(+/-)) and are written "pos" and "neg"; labels that would still be the same are numbered.
SafeGroupNames <- function(x){
  x <- trimws(as.character(x));
  lab <- sort(unique(x[!is.na(x) & x != ""]), method="radix");
  if(length(lab) == 0){ return(x); }
  nm <- enc2utf8(lab);
  num <- grepl("^[+-]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][+-]?[0-9]+)?$", nm);
  nm <- gsub("[\u2212\u2013\u2014]", "-", nm);
  nm <- gsub(">=|\u2265", "ge", nm); nm <- gsub("<=|\u2264", "le", nm);
  nm <- gsub(">", "gt", nm, fixed=TRUE); nm <- gsub("<", "lt", nm, fixed=TRUE);
  nm <- gsub("(?<![\\s_])[+](?![\\p{L}\\p{N}])|[+]$", "pos", nm, perl=TRUE);
  nm <- gsub("(?<![\\s_])-(?![\\p{L}\\p{N}])|-$", "neg", nm, perl=TRUE);
  nm <- gsub("(?<=[0-9])[.](?=[0-9])", "\001", nm, perl=TRUE);
  nm <- gsub("[^\\p{L}\\p{N}\001]+", "_", nm, perl=TRUE);
  nm <- gsub("^_+|_+$", "", gsub("\001", ".", nm, fixed=TRUE));
  num <- num | toupper(lab) %in% c("NA", "N/A", "#N/A", "NAN", ".", "?") | (lab == "-" & !("+" %in% lab));   # a missing value stays one
  nm[num] <- lab[num];
  same <- nm == "" | nm %in% nm[duplicated(nm)];
  nm[same] <- paste0(ifelse(nm[same] == "", "group", nm[same]), "_", ave(seq_along(nm[same]), nm[same], FUN=seq_along));
  out <- nm[match(x, lab)];
  out[is.na(out)] <- x[is.na(out)];
  return(out);
}

ClearFactorStrings<-function(query){
  suppressWarnings({
  # remove leading and trailing space
   query<- sub("^[[:space:]]*(.*?)[[:space:]]*$", "\\1", query, perl=TRUE); 
  # kill multiple white space
   query <- gsub(" +","_",query);
 num.inx<- as.numeric(query[query!="NA" & !is.na(query) & query!=""])
  if(all(!is.na(num.inx))){
  query<-factor(query, levels= unique(query))
  }else{
    query <- SafeGroupNames(query);
   query<-factor(query, levels= unique(query))
  }
  })
  return (query);
}


# borrowed from Hmisc
all.numeric <- function (x, what = c("test", "vector"), extras = c(".", "NA")){
  what <- match.arg(what)
  old <- options(warn = -1)
  on.exit(options(old));
  x <- sub("[[:space:]]+$", "", x);
  x <- sub("^[[:space:]]+", "", x);
  inx <- x %in% c("", extras);
  xs <- x[!inx];
  isnum <- !any(is.na(as.numeric(xs)))
  if (what == "test") 
    isnum
  else if (isnum) 
    as.numeric(x)
  else x
}

# need to obtain the full path to convert (from imagemagik) for cropping images
GetBashFullPath<-function(){
  path <- system("which bash", intern=TRUE);
  if((length(path) == 0) && (typeof(path) == "character")){
    print("Could not find bash in the PATH!");
    return("NA");
  }
  return(path);
}


cleanMem <- function() { 
    gc();
}

###########
# improved list of objects
.ls.objects <- function (pos = 1, pattern, order.by,
                         decreasing=FALSE, head=FALSE, n=5) {
  napply <- function(names, fn) sapply(names, function(x)
    fn(get(x, pos = pos)))
  names <- ls(pos = pos, pattern = pattern)
  obj.class <- napply(names, function(x) as.character(class(x))[1])
  obj.mode <- napply(names, mode);
  print(lapply(dataSet, object.size));
  print(lapply(analSet, object.size));
  obj.type <- ifelse(is.na(obj.class), obj.mode, obj.class)
  obj.prettysize <- napply(names, function(x) {
    capture.output(format(utils::object.size(x), units = "auto")) })
  obj.size <- napply(names, object.size)
  obj.dim <- t(napply(names, function(x)
    as.numeric(dim(x))[1:2]))
  vec <- is.na(obj.dim)[, 1] & (obj.type != "function")
  obj.dim[vec, 1] <- napply(names, length)[vec]
  out <- data.frame(obj.type, obj.size, obj.prettysize, obj.dim)
  names(out) <- c("Type", "Size", "PrettySize", "Rows", "Columns")
  if (!missing(order.by))
    out <- out[order(out[[order.by]], decreasing=decreasing), ]
  if (head)
    out <- head(out, n)
  out
}

# shorthand
ShowMemoryUse <- function(..., n=30) {
  sink(); # make sure print to screen
  print(structure(sum(gc()[, 2]) * 1024^2, class = "object_size"), units = "auto");
  print(sessionInfo());
  print(.ls.objects(..., order.by="Size", decreasing=TRUE, head=TRUE, n=n));
  print(warnings());
}

PerformHeatmapEnrichment <- function(dataName="", file.nm, fun.type, IDs){
  paramSet <- readSet(paramSet, "paramSet");
  analSet <- readSet(analSet, "analSet");

  dataSet <- readDataset(dataName); #instead of function parameter
  anal.type <- paramSet$anal.type;
  if(IDs=="NA"){
    if(anal.type=="onedata"){
      gene.vec <- rownames(dataSet$sig.mat);
    }else if(anal.type=="metadata"){
      gene.vec <- rownames(analSet$meta.mat);
    }else{
      gene.vec <- rownames(paramSet$all.ent.mat);
    }
  }else if(IDs=="overlap"){
    # Multi-list overlap view: enrich on the intersection of all uploaded
    # lists, not the union. Each dataset's prot.mat rownames are Entrez IDs;
    # take the intersection across all sel.nms. Falls back to all.ent.mat
    # if state is unexpected (single-list arrives here only on programmer
    # error or if the page reloaded with stale URL).
    mdata.all <- paramSet$mdata.all;
    sel.nms <- names(mdata.all);
    shared <- NULL;
    for(nm in sel.nms){
      ds <- readDataset(nm);
      ids <- rownames(ds$prot.mat);
      shared <- if(is.null(shared)) ids else intersect(shared, ids);
    }
    if(length(shared)==0){
      gene.vec <- rownames(paramSet$all.ent.mat);
    }else{
      gene.vec <- shared;
    }
  }else{
    gene.vec <- unlist(strsplit(IDs, "; "));
  }
  sym.vec <- doEntrez2SymbolMapping(gene.vec, paramSet$data.org, paramSet$data.idType);
  names(gene.vec) <- sym.vec;
  res <- .performEnrichAnalysis(dataSet, file.nm, fun.type, gene.vec, "heatmap");
  return(1);
}

.prepareEnrichNet<-function(dataSet, netNm, type, overlapType, analSet){
    return(my.enrich.net(dataSet, netNm, type, overlapType, analSet));
}

GetListEnrGeneNumber <- function(){
  paramSet <- readSet(paramSet, "paramSet");
  analSet <- readSet(analSet, "analSet");

  mdata.all <- paramSet$mdata.all;
  anal.type <- paramSet$anal.type;
  all.enIDs <- NULL;
  listSizes <- list();
  if(anal.type == "genelist"){
    if(paramSet$numOfLists > 1){
      newDat <- list();
      tot.count <- 0;
      all.nms <- paramSet$listNms;
      for(i in 1:length(all.nms)){
        dataNm <- all.nms[i];
        dataSet <- readDataset(dataNm);
        gene.mat <- dataSet$prot.mat;
        
        # convert to entrez
        expr.val <- gene.mat[,1];
        en.ids <- rownames(gene.mat);
        
        names(expr.val) <- en.ids;
        newDat[[dataNm]] <- expr.val;
        names(en.ids) <- doEntrez2SymbolMapping(en.ids, paramSet$data.org, paramSet$data.idType)
        all.enIDs <- c(all.enIDs, en.ids);
        listSizes[[i]] <- list(
          name = dataNm,
          label = dataNm,
          size = length(en.ids)
          #val = de.prct[i]
        )
      }
      
    }else{
      
      all.enIDs <- rownames(dataSet$prot.mat);
      names(all.enIDs ) <- doEntrez2SymbolMapping(all.enIDs, paramSet$data.org, paramSet$data.idType)
      listSizes[[1]] <- list(
        name = "datalist1",
        label = "datalist1",
        size = length(all.enIDs)
        #val = de.prct[i]
      )
    }
  }else if(anal.type == "onedata"){
    all.enIDs <- rownames(dataSet$sig.mat);
    # No significant features (or unannotated data) -> all.enIDs is NULL/empty;
    # guard so `names(NULL) <- ...` can't error and enrichment degrades to empty.
    if (length(all.enIDs)) names(all.enIDs) <- doEntrez2SymbolMapping(all.enIDs, paramSet$data.org, paramSet$data.idType)
    listSizes[[1]] <- list(
      name = "dataSet1",
      label = "dataSet1",
      size = length(all.enIDs)
      #val = de.prct[i]
    )
  }else{
    newDat <- list();
    tot.count <- 0;
    listSizes <- list();
    all.nms <- names(mdata.all);
    for(i in 1:length(all.nms)){
      dataNm <- all.nms[i];
      dataSet <- readDataset(dataNm);
      gene.mat <- dataSet$sig.mat;
      
      # convert to entrez
      expr.val <- gene.mat[,1];
      en.ids <- rownames(gene.mat);
      
      names(expr.val) <- en.ids;
      newDat[[dataNm]] <- expr.val;
      names(en.ids) <- doEntrez2SymbolMapping(en.ids, paramSet$data.org)
      all.enIDs <- c(all.enIDs, en.ids);
      listSizes[[i]] <- list(
        name = dataNm,
        label = dataNm,
        size = length(en.ids)
      )
    }
  }
  analSet$list.genes <- all.enIDs;
  analSet$listSizes <- listSizes;
  saveSet(analSet, "analSet");
}

.getEnrNetList <- function(dataSet,analSet){
  paramSet <- readSet(paramSet, "paramSet");
  anal.type <- paramSet$anal.type;
  all.enIDs <- NULL;
  listSizes <- list();
  if(anal.type == "genelist"){
    if(paramSet$numOfLists > 1){
        dataSet <- readDataset(paramSet$selDataNm);
        #gene.mat <- dataSet$prot.mat;
        # expr.val <- gene.mat[,1];
        # en.ids <- rownames(gene.mat);
        expr.val <- dataSet$sig.mat[,1];
        en.ids <- dataSet$GeneAnotDB$gene_id;

        names(expr.val) <- en.ids;
        names(en.ids) <- doEntrez2SymbolMapping(en.ids, paramSet$data.org, paramSet$data.idType)
        all.enIDs <- en.ids;
        listSizes[[1]] <- list(
          name = paramSet$selDataNm,
          label = paramSet$selDataNm,
          size = length(en.ids)
        )
           
    }else{

      #all.enIDs <- rownames(dataSet$prot.mat);
      all.enIDs <- dataSet$GeneAnotDB$gene_id;
      names(all.enIDs) <- doEntrez2SymbolMapping(all.enIDs, paramSet$data.org, paramSet$data.idType)
      listSizes[[1]] <- list(
        name = "datalist1",
        label = "datalist1",
        size = length(all.enIDs)
        #val = de.prct[i]
      )
    }
  }else if(anal.type == "onedata"){
    all.enIDs <- rownames(dataSet$sig.mat);
    # No significant features (or unannotated data) -> all.enIDs is NULL/empty;
    # guard so `names(NULL) <- ...` can't error and enrichment degrades to empty.
    if (length(all.enIDs)) names(all.enIDs) <- doEntrez2SymbolMapping(all.enIDs, paramSet$data.org, paramSet$data.idType)
    listSizes[[1]] <- list(
      name = "dataSet1",
      label = "dataSet1",
      size = length(all.enIDs)
      #val = de.prct[i]
    )
  }else{
    if(paramSet$selDataNm == "meta_default"){
      gene.mat <- analSet$meta.mat
      expr.val <- unname(analSet$meta.avgFC[rownames(gene.mat)])
      en.ids <- rownames(gene.mat);
      names(expr.val) <- en.ids;
      names(en.ids) <- doEntrez2SymbolMapping(en.ids, paramSet$data.org, paramSet$data.idType)
      all.enIDs <- en.ids

    }else{
    tot.count <- 0;
    listSizes <- list();
    dataSet <- readDataset(paramSet$selDataNm);
      gene.mat <- dataSet$sig.mat;
      
      # convert to entrezs
      expr.val <- gene.mat[,1];
      en.ids <- rownames(gene.mat);
      
      names(expr.val) <- en.ids;
      names(en.ids) <- doEntrez2SymbolMapping(en.ids, paramSet$data.org, paramSet$data.idType)
      all.enIDs <- en.ids
      }

      listSizes[[1]] <- list(
        name = paramSet$selDataNm,
        label = paramSet$selDataNm,
        size = length(all.enIDs)
      )
     
  }
  analSet$list.genes <- all.enIDs;
  analSet$listSizes <- listSizes;
  return(analSet);
}


InitEnrichmentNetwork <- function(dataName, type){
  dataSet <- readDataset(dataName);
  analSet <- readSet(analSet, "analSet");

  analSet <- .getEnrNetList(dataSet, analSet);
  res <- .performEnrichAnalysis(dataSet, paste0("enrichment_", type), type, analSet$list.genes, "network");
  if(res){
    .prepareEnrichNet(dataSet, paste0('enrichNet_', type), 'list', "mixed", analSet);
  }
  return(res)
}

PerformListEnrichmentView <- function(dataName="", file.nm, fun.type, netNm, IDs){
  dataSet <- readDataset(dataName);
  paramSet <- readSet(paramSet, "paramSet");
  analSet <- readSet(analSet, "analSet");

  if(IDs == "gsea_prev"){
    analSet <- .getEnrNetList(dataSet, analSet);
  }else{
  gene.vec <- unlist(strsplit(IDs, "; "));
  gene.vec <- unique(gene.vec);
  sym.vec <- doEntrez2SymbolMapping(gene.vec, paramSet$data.org, paramSet$data.idType);
  names(gene.vec) <- sym.vec;
  analSet$list.genes <- gene.vec
  saveSet(analSet, "analSet");
  }
  res <- .performEnrichAnalysis(dataSet, file.nm, fun.type, analSet$list.genes, "network");
  if(res){
    .prepareEnrichNet(dataSet, netNm, 'list', "mixed", analSet);
  }
   
  return(res);

}

overlap_ratio <- function(x, y, type) {
  x <- unlist(x)
  y <- unlist(y)
  if(type == "mixed"){
    res <- 0.5 * length(intersect(x, y))/length(unique(y)) + 0.5 * length(intersect(x, y))/length(unique(x));
  }else if(type == "overlap"){
    if(length(x)>length(y)){
      res=length(intersect(x, y))/length(unique(y))
    }else{
      res=length(intersect(x, y))/length(unique(x))
    }
  }else{
    res=length(intersect(x, y))/length(unique(c(x,y)))
  }
  return(res)
}

color_scale <- function(c1="grey", c2="red") {
  pal <- colorRampPalette(c(c1, c2))
  colors <- pal(100)
  return(colors)
}


CalculateDEgeneSetEnr <- function(nms, operation, refNm, filenm){
  paramSet <- readSet(paramSet, "paramSet");
  anal.type <- paramSet$anal.type;
  nms <- strsplit(nms, ";")[[1]];
  if(anal.type == "metadata" || anal.type == "onedata"){
    com.smbls <- PerformSetOperation_DataEnr(nms, operation, refNm);
  }else{
    com.smbls <- PerformSetOperation_ListEnr(nms, operation, refNm);
  }
  
  sink(filenm);
  cat(rjson::toJSON(com.smbls));
  sink();
}

PerformSetOperation_ListEnr <- function(nms, operation, refNm){
  paramSet <- readSet(paramSet, "paramSet");
  mdata.all <- paramSet$mdata.all;
  anal.type <- paramSet$anal.type;
  all.nms <- names(mdata.all);
  include.inx <- all.nms %in% nms;
  my.vec <- all.nms[include.inx];
  if(anal.type == "onedata"){
    my.vec <- c("1");
  }
  if(operation == "diff"){ # make sure reference is the first
    inx <- which(my.vec == refNm);
    my.vec <- my.vec[-inx];
  }
  com.ids <- NULL;
  ids.list <- list()
  for(i in 1:length(my.vec)){
    if(anal.type != "onedata"){
      dataSet <- readDataset(my.vec[i]);
    }
    if(operation == "diff"){
      ids.list[[i]]=dataSet$GeneAnotDB[,"gene_id"]
      #com.ids <- setdiff(com.ids, dataSet$GeneAnotDB[,"gene_id"]);
    }else if(is.null(com.ids)){
      com.ids <- dataSet$GeneAnotDB[,"gene_id"];
    }else{
      if(operation == "intersect"){
        com.ids <- intersect(com.ids, dataSet$GeneAnotDB[,"gene_id"]);
      }else if(operation == "union"){
        com.ids <- union(com.ids, dataSet$GeneAnotDB[,"gene_id"]);
      }
    }
  }
  if(operation == "diff"){
    dataSet <- readDataset(refNm);
    ids <- unique(unlist(ids.list));
    com.ids <-setdiff(dataSet$GeneAnotDB[,"gene_id"], ids);
  }
  
  com.ids <- unique(as.character(com.ids[!is.na(com.ids)])); # make sure it is interpreted as name not index
  com.symbols <- doEntrez2SymbolMapping(com.ids, paramSet$data.org, paramSet$data.idType);
  names(com.symbols) <- com.ids
  
  com.symbols<-com.symbols[!is.null(com.symbols)];
  venn.genes <<- com.ids;
  return(com.symbols);
}

PerformSetOperation_DataEnr <- function(nms, operation, refNm){
  paramSet <- readSet(paramSet, "paramSet");
  anal.type <- paramSet$anal.type;
  my.vec <- nms
  if(operation == "diff"){ # make sure reference is the first
    inx <- which(my.vec == refNm);
    my.vec <- my.vec[-inx];
  }
  com.ids <- NULL;
  ids.list <- list()
  if(anal.type == "onedata"){
    my.vec <- "dat"
  }
  for(nm in my.vec){
    if(anal.type != "onedata"){
      dataSet <- readDataset(nm);
    }
    if(operation == "diff"){
      ids.list[[nm]]=rownames(dataSet$sig.mat);
      #com.ids <- setdiff(com.ids, dataSet$GeneAnotDB[,"gene_id"]);
    }else if(is.null(com.ids)){
      com.ids <- rownames(dataSet$sig.mat);
    }else{
      if(operation == "intersect"){
        com.ids <- intersect(com.ids, rownames(dataSet$sig.mat));
      }else if(operation=="union"){
        com.ids <- union(com.ids, rownames(dataSet$sig.mat));
      }
    }
  }
  if(operation == "diff"){
    dataSet <- readDataset(refNm);
    ids <- unique(unlist(ids.list));
    com.ids <-setdiff(rownames(dataSet$sig.mat), ids);
  } 
  com.symbols <- doEntrez2SymbolMapping(com.ids, paramSet$data.org, paramSet$data.idType);
  names(com.symbols) <- com.ids;
  venn.genes <<- com.ids;
  return(com.symbols);
}

# =============================================================================
# RSclient subprocess execution (Rserve fork — shared by Public and Pro)
# =============================================================================
# RSclient comes with Rserve. Child forks from warm master (~50ms startup).
# On deployments without Rserve, these functions won't be called because
# the exists() guards in leaf isolation blocks will fall through.
# =============================================================================


# Backward-compatible alias: external/community callers of the old name still resolve.
run_func_via_rc_microservice <- function(...) run_func_via_microservice(...)

run_func_via_microservice <- function(func, args = list(), timeout_sec = 60) {
  # RSclient has been retired — always run in a fresh callr subprocess (falling
  # back to in-process below); never dispatch to the nested RSclient fork.
  # Run the closure in a fresh, short-lived R process (a microservice), which then exits and reclaims
  # all memory it used plus any packages it attached. Replaces the old nested Rserve-client path, which
  # reliably crashed the worker with "Fatal error: unable to initialize the JIT" (Rserve error 127) —
  # the failure that left count normalization (logcount/RLE/TMM/MORlog) throwing and downstream DE
  # running on raw counts. Falls back to in-process if callr is unavailable or the child errors, so a
  # caller never breaks. `func` is a self-contained closure that exchanges data via ov_qs_* bridge
  # files, so the child only needs those helpers defined; the result travels back through the files.
  if (requireNamespace("callr", quietly = TRUE)) {
    child_failed <- FALSE
    timed_out <- FALSE
    res <- tryCatch(
      callr::r(
        func = function(func, args) {
          .ov_qs_old <- function(file, ...) { if (!identical(readBin(file, "raw", 4L), as.raw(c(0x0b, 0x0e, 0x0a, 0x0c)))) return(qs2::qs_read(file, ...)); if (requireNamespace("qs", quietly = TRUE)) return(qs::qread(file, ...)); stop(basename(file), " was saved by an earlier version, in a format this R cannot read. Reopen the project on the R it was made with and save it again, or run the analysis again.", call. = FALSE) }
          ov_qs_read <- function(file, ...) {
            if (file.exists(file)) { r <- try(qs2::qs_read(file, ...), silent = TRUE); if (!inherits(r, "try-error")) return(r); return(.ov_qs_old(file, ...)) }
            if (endsWith(tolower(file), ".qs")) { v2 <- paste0(substr(file, 1, nchar(file) - 3L), ".qs2"); if (file.exists(v2)) { r <- try(qs2::qs_read(v2, ...), silent = TRUE); if (!inherits(r, "try-error")) return(r); return(.ov_qs_old(v2, ...)) } }
            else if (endsWith(tolower(file), ".qs2")) { v1 <- paste0(substr(file, 1, nchar(file) - 4L), ".qs"); if (file.exists(v1)) { r <- try(qs2::qs_read(v1, ...), silent = TRUE); if (!inherits(r, "try-error")) return(r); return(.ov_qs_old(v1, ...)) } }
            stop("ov_qs_read: neither .qs2 nor .qs found for: ", file, call. = FALSE)
          }
          ov_qs_save <- function(obj, file, ...) { .a <- list(...); for (.k in c("preset", "nthreads", "check_hash")) .a[[.k]] <- NULL; do.call(qs2::qs_save, c(list(object = obj, file = file), .a)); invisible(file) }
          ov_qs_exists <- function(file) { if (file.exists(file)) return(TRUE); if (endsWith(tolower(file), ".qs")) return(file.exists(paste0(substr(file, 1, nchar(file) - 3L), ".qs2"))); if (endsWith(tolower(file), ".qs2")) return(file.exists(paste0(substr(file, 1, nchar(file) - 4L), ".qs"))); FALSE }
          assign("ov_qs_read", ov_qs_read, globalenv()); assign("ov_qs_save", ov_qs_save, globalenv()); assign("ov_qs_exists", ov_qs_exists, globalenv())
          do.call(func, args)
        },
        args = list(func = func, args = args), timeout = timeout_sec, show = FALSE,
        # supervise: the child dies with this process. callr enforces the timeout from here, so a child left behind when this
        # process is killed would run without any limit.
        supervise = TRUE
      ),
      error = function(e) {
        if (inherits(e, "callr_timeout_error")) {
          # A job that ran out of time is not run again in-process: setTimeLimit cannot stop C code (dist, hclust, BLAS),
          # so it would run without a limit inside this process. The caller sees no result, as for any failed child.
          message("[rc_microservice] child stopped after ", timeout_sec, " s; not run again in-process")
          timed_out <<- TRUE
          return(NULL)
        }
        message("[rc_microservice] child failed (", conditionMessage(e), "); running in-process"); child_failed <<- TRUE; NULL })
    if (timed_out) return(invisible(NULL))
    if (!child_failed) return(res)
  }
  # Fallback: run in-process (correct result; no separate-process memory reclaim).
  setTimeLimit(elapsed = timeout_sec, transient = TRUE)
  on.exit(setTimeLimit(elapsed = Inf), add = TRUE)
  invisible(do.call(func, args))
}

# Run a self-contained closure in an ISOLATED R subprocess and return its result
# through qs bridge files. ExpressAnalystR/ProteoAnalystR CALL this (dim-reduction
# PCA diagnostics, normalization, DE, report) but historically did NOT define it —
# only microbiome/mirnet/metabo/oa/on did — so express/proteo sessions failed with
# `could not find function "rsclient_isolated_exec"` and those figures errored.
# It routes through run_func_via_microservice above, which uses a fresh callr
# subprocess when on.ov is TRUE (this deployment; a nested RSclient fork is
# unstable here) and falls back to in-process otherwise. The name is legacy — the
# executor is callr here, not RSclient.
rsclient_isolated_exec <- function(func_body, input_data, packages = character(0),
                                   timeout = 180, output_type = "qs") {
  bridge_tmp <- file.path(tempdir(), "rsclient_bridge")
  if (!dir.exists(bridge_tmp)) dir.create(bridge_tmp, recursive = TRUE)
  uid <- paste0(sample(letters, 6), collapse = "")
  input_path  <- file.path(bridge_tmp, paste0(uid, "_in.qs"))
  output_path <- file.path(bridge_tmp, paste0(uid, "_out.qs"))
  ov_qs_save(input_data, input_path, preset = "fast"); Sys.sleep(0.02)
  on.exit({ for (p in c(input_path, output_path)) if (file.exists(p)) unlink(p) }, add = TRUE)
  result <- run_func_via_microservice(
    func = function(input_path, output_path, func_body, pkgs) {
      tryCatch({
        for (pkg in pkgs) suppressPackageStartupMessages(library(pkg, character.only = TRUE))
        res <- func_body(ov_qs_read(input_path))
        ov_qs_save(res, output_path, preset = "fast"); Sys.sleep(0.02)
        list(success = TRUE)
      }, error = function(e) list(success = FALSE, message = e$message))
    },
    args = list(input_path = input_path, output_path = output_path,
                func_body = func_body, pkgs = packages),
    timeout_sec = timeout)
  if (file.exists(output_path)) return(ov_qs_read(output_path))
  msg <- if (!is.null(result$message)) result$message else "isolated exec subprocess failed"
  message("[rsclient_isolated_exec] ", msg)
  return(list(success = FALSE, message = msg))
}


#' Execute heavy package function in isolated RSclient fork
#' @param func_body Function(input_data) to run in child
#' @param input_data List serialized via qs to child
#' @param packages Packages to load in child before execution
#' @param timeout Timeout in seconds
#' @param output_type "qs" for complex objects, "arrow" for data frames
#' @return Result from child process

# Round numerics on CSV export. A double carries ~15 significant digits; for normalized
# intensities, log-CPM and p-values that is roughly ten digits of arithmetic noise, and it
# dominates the file: a 16354 x 134 normalized matrix wrote 37.6 MB, 58% of which was
# trailing digits. Applied per COLUMN, never to a whole data.frame -- signif() over a
# character column errors -- and only to doubles, so integer counts and IDs stay exact.
# Digits come from an option so the precision can be tuned without editing every package:
#   options(ov.csv.signif = 8)   # more precision
#   options(ov.csv.signif = 0)   # disable, write full precision
# Any failure returns the input untouched: rounding must never be able to break a write.
.ov_signif_cols <- function(dat, digits = getOption("ov.csv.signif", 6)) {
    tryCatch({
        if (is.null(dat)) return(dat);
        if (is.null(digits) || !is.numeric(digits) || length(digits) != 1 ||
            is.na(digits) || digits <= 0) return(dat);
        if (is.matrix(dat)) {
            if (is.double(dat)) dat <- signif(dat, digits);
            return(dat);
        }
        if (is.data.frame(dat)) {
            for (.j in seq_along(dat)) {
                if (is.double(dat[[.j]])) dat[[.j]] <- signif(dat[[.j]], digits);
            }
        }
        dat;
    }, error = function(e) dat);
}

fast.write <- function(dat, file, row.names=TRUE){
    dat <- .ov_signif_cols(dat);
    tryCatch(
        {
           if(is.data.frame(dat)){
                # there is a rare bug in data.table (R 3.6) which kill the R process in some cases 
                data.table::fwrite(dat, file, row.names=row.names);
           }else{
                write.csv(dat, file, row.names=row.names);  
           }
        }, error=function(e){
            print(e);
            fast.write.csv(dat, file, row.names=row.names);   
        }, warning=function(w){
            print(w);
            fast.write.csv(dat, file, row.names=row.names); 
        });
}

fast.write.csv <- function(dat, file, row.names=TRUE){
    dat <- .ov_signif_cols(dat);
    tryCatch(
        {
           if(is.data.frame(dat)){
                # there is a rare bug in data.table (R 3.6) which kill the R process in some cases 
                data.table::fwrite(dat, file, row.names=row.names);
           }else{
                write.csv(dat, file, row.names=row.names);  
           }
        }, error=function(e){
            print(e);
            write.csv(dat, file, row.names=row.names);   
        }, warning=function(w){
            print(w);
            write.csv(dat, file, row.names=row.names); 
        });
}



gg_color_hue <- function(n) {
  hues = seq(15, 375, length = n + 1)
  hcl(h = hues, l = 65, c = 100)[1:n]
}

# for scatter
gg_color_hue_scatter <- function(grp.num, type="green", filenm=NULL) {
  grp.num <- as.numeric(grp.num)
    if(type == "green"){
    pal18 <- c("#e6194B", "#3cb44b", "#4363d8", "#ffff00", "#f032e6", "#ffe119", "#911eb4", "#f58231", "#bfef45", "#fabebe", "#469990", "#e6beff", "#9A6324", "#800000", "#aaffc3", "#808000", "#ffd8b1", "#000075");
    }else{
    pal18 <- c( "#4363d8","#e6194B" , "#3cb44b", "#f032e6", "#ffe119", "#e6194B", "#f58231", "#bfef45", "#fabebe", "#469990", "#e6beff", "#9A6324", "#800000", "#aaffc3", "#808000", "#ffd8b1", "#42d4f4","#000075", "#ff4500");
    }
if(grp.num <= 18){ # update color and respect default
    colArr <- pal18[1:grp.num];
  }else{
    colArr <- colorRampPalette(pal18)(grp.num);
  }
  if(is.null(filenm)){
    return(colArr);
  }else{
    require(RJSONIO)
    sink(filenm);
    cat(toJSON(colArr));
    sink();
    return(filenm);
  }
}

  GetGeneList <- function(dataSetObj=NA,fileNm, type){
    paramSet <- readSet(paramSet, "paramSet");
    mdata.all <- paramSet$mdata.all;
    all_str <- "";
    if(type == "genelist"){
      if(paramSet$numOfLists > 1){
        dataSet <- list();
        my.vec <- names(mdata.all);
        for(i in 1:length(my.vec)){
          datSet <- readDataset(my.vec[i]);
          if(i == 1){
            all_str = datSet$orig
          }else{
            all_str = paste0(all_str, "\n//", datSet$orig)
          }
        }
      }else{
        all_str = dataSet$orig;
      }
    }else if(type == "onedata"){
      require(readr);
      dataSet <- readDataset(dataName);
      sig.ids <- rownames(dataSet$sig.mat);
      if("logFC" %in% colnames(dataSet$sig.mat)){
        stat.fc <- dataSet$sig.mat$logFC; 
      }else{
        stat.fc <- dataSet$sig.mat[,paramSet$selectedFactorInx]; 
      }
      df <- data.frame(ids=sig.ids, fc=stat.fc);
      all_str <- readr:::format_tsv(df);
      all_str <- paste0("#", all_str);
    }else{
      require(readr);
      my.vec <- names(mdata.all);
      for(i in 1:length(my.vec)){
        dataSet <- readDataset(my.vec[i]);
        sig.ids <- rownames(dataSet$sig.mat);
        stat.fc <- dataSet$sig.mat[,1];
        df <- data.frame(ids=sig.ids, fc=stat.fc);
        df_str <- readr:::format_tsv(df)
        df_str <- paste0("#", df_str);
        if(i == 1){
          all_str <- df_str;
        }else{
          all_str <- paste0(all_str, "\n//", df_str)
        }
      }
    }
    writeLines(all_str, fileNm)
    return(all_str);
  }

ReadList <- function(dataSetObj=NA, fullPath, fileNm){
    fullUrl <- url(paste0(fullPath,"/", fileNm))
    all_str <- paste0(readLines(fullUrl),collapse="\n");
    return(all_str);
}

GetDatNms <- function(){
    paramSet <- readSet(paramSet, "paramSet");
    if(exists("paramSet$mdata.all")){
       mdata.all <- paramSet$mdata.all;
       if(length(names(mdata.all))>1){
       mdata.all.str <- paste0(names(mdata.all), collapse=";");
       }else if(length(names(mdata.all)) == 1){
       mdata.all.str <- names(mdata.all)
       }else{
       mdata.all.str <- "";
       }
    }else{
       mdata.all.str <- "";
    }
    return(mdata.all.str);
}

# Adds an error message
AddErrMsg <- function(msg){
  current.msg <<- c(current.msg, msg);
  msgSet <- readSet(msgSet, "msgSet");
  msgSet$current.msg <- c(msgSet$current.msg, msg);
  message("[ERROR] ", msg);
  saveSet(msgSet, "msgSet");
}


# Clustering the features of an interactive heatmap needs a distance matrix of n * n / 2 numbers,
# built four times over (about 0.4 GB at 10,000 features, 90 GB at 150,000). Above this many
# features they are shown in p-value order and not clustered; the samples are still clustered.
.heatmap.max.clust.features <- 10000;

# The sentence an interactive heatmap carries when its features were not clustered; it is also
# sent to the message log. n.features is the number of features the heatmap shows.
.heatmap.cluster.note <- function(n.features, max.features = .heatmap.max.clust.features){
  note <- paste0("Features were not clustered: the heatmap has ", formatC(n.features, format = "d", big.mark = ","),
                 " features and clustering is limited to ", formatC(max.features, format = "d", big.mark = ","),
                 ". Features are shown in p-value order; samples are clustered.");
  if(exists("AddMsg", mode = "function")){
    AddMsg(note);
  }
  return(note);
}

rowcolFt =  function(x, fac, var.equal, which = 1L) {
  
  if(!(which %in% c(1L, 2L)))
    stop(sQuote("which"), " must be 1L or 2L.")
  
  if(which==2L)
    x = t(x)

  if (typeof(x) == "integer")
      x[] <- as.numeric(x)

  sqr = function(x) x*x
  
  stopifnot(length(fac)==ncol(x), is.factor(fac), is.matrix(x))
  x   <- x[,!is.na(fac), drop=FALSE]
  fac <- fac[!is.na(fac)]

  ## Number of levels (groups)
  k <- nlevels(fac)

  ## xm: a nrow(x) x nlevels(fac) matrix with the means of each factor
  ## level
  xm <- matrix(
     sapply(levels(fac), function(fl) rowMeans(x[,which(fac==fl), drop=FALSE])),
     nrow = nrow(x),
     ncol = nlevels(fac))

  ## x1: a matrix of group means, with as many rows as x, columns correspond to groups 
  x1 <- xm[,fac, drop=FALSE]

  ## degree of freedom 1
  dff    <- k - 1

  if(var.equal){
    ## x0: a matrix of same size as x with overall means
    x0 <- matrix(rowMeans(x), ncol=ncol(x), nrow=nrow(x))
  
    ## degree of freedom 2
    dfr    <- ncol(x) - dff - 1

    ## mean sum of squares
    mssf   <- rowSums(sqr(x1 - x0)) / dff
    mssr   <- rowSums(sqr( x - x1)) / dfr

    ## F statistic
    fstat  <- mssf/mssr

  } else{

    ## a nrow(x) x nlevels(fac) matrix with the group size  of each factor
    ## level
    ni <- t(matrix(tapply(fac,fac,length),ncol=nrow(x),nrow=k))

    ## wi: a nrow(x) x nlevels(fac) matrix with the variance * group size of each factor
    ## level
    sss <- sqr(x-x1)
    x5 <- matrix(
       sapply(levels(fac), function(fl) rowSums(sss[,which(fac==fl), drop=FALSE])),
       nrow = nrow(sss),
       ncol = nlevels(fac))          
    wi <- ni*(ni-1) /x5

    ## u : Sum of wi
    u  <- rowSums(wi)

    ## F statistic
    MR <- rowSums(sqr((1 - wi/u)) * 1/(ni-1))*1/(sqr(k)-1)
    fsno <- 1/dff * rowSums(sqr(xm - rowSums(wi*xm)/u) * wi)
    fsdeno <- 1+ 2* (k-2)*MR
    fstat <- fsno/fsdeno

    ## degree of freedom 2: Vector with length nrow(x)
    dfr <- 1/(3 * MR)
  
  }
  
  res = data.frame(statistic = fstat,
                   p.value   = pf(fstat, dff, dfr, lower.tail=FALSE),
                   row.names = rownames(x))

  attr(res, "df") = c(dff=dff, dfr=dfr)
  return(res)
}

rowcoltt =  function(x, fac, tstatOnly, which, na.rm) {
    
  if (!missing(tstatOnly) && (!is.logical(tstatOnly) || is.na(tstatOnly)))
      stop(sQuote("tstatOnly"), " must be TRUE or FALSE.")
  
  f = checkfac(fac)
  if ((f$nrgrp > 2) || (f$nrgrp <= 0))
    stop("Number of groups is ", f$nrgrp, ", but must be >0 and <=2 for 'rowttests'.")

  if (typeof(x) == "integer")
      x[] <- as.numeric(x)

  cc = .rowcolttests(x, f$fac, f$nrgrp, which, na.rm)
    
  res = data.frame(statistic = cc$statistic,
                   dm        = cc$dm,
                   row.names = dimnames(x)[[which]])

  if (!tstatOnly)
    res = cbind(res, p.value = 2*pt(abs(res$statistic), cc$df, lower.tail=FALSE))

  attr(res, "df") = cc$df    
  return(res)
}

## rowcoltt() and checkfac() follow genefilter (W. Huber, Artistic-2.0), whose compiled routine this
## package no longer carries. .rowcolttests() gives the same numbers in vectorised base R: the one- or
## two-sample (pooled variance) t statistic, mean difference and degrees of freedom of every row
## (which = 1) or column (which = 2) of x. 'fac' holds 0/1, NA leaves a sample out; with na.rm = TRUE an
## NA value is left out of its test (a NaN is not an NA: it is kept and makes the statistic NaN), and a
## test with an empty group is NA throughout.
.rowcolttests = function(x, fac, nrgrp, which, na.rm) {
  if (!is.matrix(x) || !is.double(x))
    stop("Invalid argument 'x': must be a real matrix.")
  if (!is.logical(na.rm) || length(na.rm) != 1L || is.na(na.rm))
    stop("'na.rm' must be TRUE or FALSE")
  xm <- if (which == 2L) t(x) else x
  if (length(fac) != ncol(xm))
    stop(sprintf("length(fac)=%d, %s(x)=%d, should be the same.", length(fac),
                 if (which == 2L) "nrow" else "ncol", ncol(xm)))
  grp <- function(g) {                       # n, mean and sum of squares about the mean, per test
    m <- xm[, which(fac == g), drop = FALSE]
    gone <- if (na.rm) is.na(m) & !is.nan(m) else matrix(FALSE, nrow(m), ncol(m))
    n <- ncol(m) - rowSums(gone)
    mu <- rowSums(replace(m, gone, 0)) / n
    list(n = n, mean = mu, ss = rowSums(replace((m - mu)^2, gone, 0)))
  }
  g0 <- grp(0L)
  if (nrgrp == 1L) {
    df <- g0$n - 1
    dm <- g0$mean
    stat <- sqrt(df * g0$n) * dm / sqrt(g0$ss)
    none <- g0$n == 0
  } else {
    g1 <- grp(1L)
    df <- g0$n + g1$n - 2
    dm <- g0$mean - g1$mean
    stat <- sqrt(df * g0$n * g1$n / (g0$n + g1$n)) * dm / sqrt(g0$ss + g1$ss)
    none <- g0$n == 0 | g1$n == 0
  }
  df[none] <- dm[none] <- stat[none] <- NA_real_
  list(statistic = as.numeric(stat), dm = as.numeric(dm), df = as.numeric(df))
}

checkfac = function(fac) {

  if(is.numeric(fac)) {
    nrgrp = as.integer(max(fac, na.rm=TRUE)+1)
    fac   = as.integer(fac)
  }
  ## this must precede the factor test
  if(is.character(fac))
    fac = factor(fac)

  if (is.factor(fac)) {
    nrgrp = nlevels(fac)
    fac   = as.integer(as.integer(fac)-1)
  } 
  if(!is.integer(fac))
    stop("'fac' must be factor, character, numeric, or integer.")
  
  if(any(fac<0, na.rm=TRUE))
    stop("'fac' must not be negative.")
    
  return(list(fac=fac, nrgrp=nrgrp))
}


gm_mean <- function(x, na.rm=TRUE){
  exp(sum(log(x[x > 0]), na.rm=na.rm) / length(x))
}


# Text to numbers. A number written with thousands separators ("1,522", as Excel exports a formatted cell)
# is that number, not a missing value; any other text is NA, as with as.numeric.
.text.to.number <- function(x){
  if(is.factor(x)){
    x <- as.character(x);
  }
  if(is.character(x)){
    inx <- grepl("^\\s*[+-]?[1-9][0-9]{0,2}(,[0-9]{3})+(\\.[0-9]+)?\\s*$", x);
    x[inx] <- gsub(",", "", x[inx], fixed=TRUE);
  }
  return(as.numeric(x));
}

# obtain a numeric matrix, exclude comments if any
.to.numeric.mat <- function(dat1){
  to_numeric_column <- function(vec){
    if(inherits(vec, "integer64")){
      return(as.numeric(as.character(vec)))
    }
    .text.to.number(vec)
  }


  comments.inx <- grep("^#", dat1[,1]);
  if(length(comments.inx) == 0){
    data.mat <- dat1[,-1,drop=FALSE];
    row.nms <- dat1[,1];
  } else {
    data.mat <- dat1[-comments.inx,-1,drop=FALSE];
    row.nms <- dat1[-comments.inx,1];
  }

  if(nrow(data.mat) == 0 || ncol(data.mat) == 0){
    return(matrix(nrow = 0, ncol = 0))
  }

  converted <- vapply(seq_len(ncol(data.mat)), function(i) to_numeric_column(data.mat[[i]]), numeric(nrow(data.mat)))
  dat.mat <- matrix(converted, nrow = nrow(data.mat), ncol = ncol(data.mat))
  if(length(row.nms) > 0){
    rownames(dat.mat) <- row.nms
  }
  colnames(dat.mat) <- colnames(data.mat)
  return(dat.mat);
}

sanitizeSmallNumbers <- function(mat, tol=1e-10) {
  if (is.null(mat) || !is.matrix(mat)) {
    return(mat);
  }
  mat[abs(mat) < tol] <- 0;
  mat;
}


# note, this may leads to duplicate names, use make.unque as last step
.cleanNames <- function(query, type){

  if(type=="sample_name"){
    query <- gsub("[^[:alnum:]./_-]", "", query);
  }else{
    query <- gsub("[^[:alnum:][:space:],'./_-]", "", query)
  }
  return(make.unique(query));
}

# Offers the data a figure is drawn from to whoever asked to keep it. A consumer that sets
# options(ov.plot_data_hook = function(img, data, draw, args) ...) receives the figure's stem,
# the data its Draw<X>() function reads, that function's name and the arguments it takes
# after the data. Nothing set: nothing happens. Base R only - the package names nothing outside itself.
.ov_plot_data <- function(img, data, draw, args = list()) {
  h <- getOption("ov.plot_data_hook")
  if (is.function(h)) tryCatch(h(img, data, draw, args), error = function(e) NULL)
  invisible(NULL)
}

saveSet <- function(obj=NA, set="", output=1){
     if(set == ""){
        set <- obj$objName;
      }

      # Only update globals for small objects (paramSet, msgSet, cmdSet)
      # imgSet (~55MB), analSet (~8MB), dataSet (~6MB) are read from disk by readSet
      if(set == "paramSet"){
        paramSet <<- obj;
      }else if(set == "msgSet"){
        msgSet <<- obj;
      }else if(set == "cmdSet"){
        cmdSet <<- obj;
      }

      ov_qs_save(obj, paste0(set, ".qs"));
      Sys.sleep(0.05);
      return(output);
}

readSet <- function(obj = NULL, set = "") {
  # ov_qs_exists + ov_qs_read check BOTH .qs2 and legacy .qs, so existing user
  # projects persisted as .qs keep working while new writes land in .qs2.
  file_path <- paste0(set, ".qs")

  if (ov_qs_exists(file_path)) {
    obj <- ov_qs_read(file_path)
  } else {
    # Every caller follows the same convention: X <- readSet(X, "X"), passing its own
    # same-named global as the "already have it in memory" fallback. R arguments are lazy,
    # so `obj` is not really a value yet here — it is a promise to look `X` up in the
    # CALLER's environment, and merely asking is.null(obj) forces that lookup. When the
    # global does not exist either (a code path that never ran in this session — set.qs was
    # never written — or state that did not survive a project reload, which restores via
    # Rload.RData rather than by re-running Init.Data()), forcing it throws "object 'X' not
    # found" right here, before this function gets to answer the question at all — live,
    # 14 Sep 2026: "[Enrichment Heatmap] object 'imgSet' not found" on a gene-list session
    # that had never run an enrichment heatmap. Force it defensively instead: a missing
    # default is exactly the case the warning below already documents and handles: it must
    # never depend on every one of this function's ~15 call sites re-guarding it for itself.
    obj <- tryCatch(obj, error = function(e) NULL)
    if (is.null(obj)) {
      warning(sprintf("readSet: File '%s' not found and no default object supplied.", file_path))
      return(invisible(NULL))
    }
  }

  invisible(obj)  # Suppress console output in R Markdown
}

load_qs <- function(url) {
  tmp <- tempfile(pattern = "load_qs_", fileext = ".qs", tmpdir = getwd())
  on.exit(unlink(tmp), add = TRUE)
  writeBin(curl::curl_fetch_memory(url)$content, tmp)
  ov_qs_read(tmp)
}

readDataset <- function(dataName = "", quiet = FALSE) {

  #── 1 · quick sanity check ----------------------------------------------------
  if (length(dataName) == 0L || dataName == "") {
    if (!quiet) warning("readDataset: empty dataName")
    return(invisible(NULL))
  }

  #── 2 · choose source --------------------------------------------------------
  tryCatch({

      if (exists("dataSets") &&
          !is.null(dataSets) &&
          !is.null(dataSets[[dataName]])) {

        obj <- dataSets[[dataName]]                         # in‑memory copy

      } else {                                              # fall back to .qs
        qsfile <- replace_extension_with_qs(dataName)
        obj <- ov_qs_read(qsfile)
      }

    invisible(obj)  # Suppress console output in R Markdown

  }, error = function(e) {                                  #── 3 · graceful fail
    if (!quiet)
      warning(sprintf("readDataset: cannot load '%s' – %s",
                      dataName, e$message), call. = FALSE)
    invisible(NULL)
  })
}


getCurrentMsg <- function(){
    msgSet <- readSet(msgSet, "msgSet");
    return(msgSet$current.msg);
}

GetErrMsg <- function(){
    return(current.msg);
}

ClearErrMsg <- function(){
    current.msg <<- "";
    msgSet <- readSet(msgSet, "msgSet");
    msgSet$current.msg <- "";
    saveSet(msgSet, "msgSet");
}

getPrefilterMsg <- function(){
    msgSet <- readSet(msgSet, "msgSet");
    return(msgSet$match.msg);
}

getColnumMsg <- function(){
    msgSet <- readSet(msgSet, "msgSet");
    return(msgSet$.msg);
}

PrepareSqliteDB <- function(sqlite_Path, onweb = TRUE) {
  if(onweb) {return(TRUE)};
  if(file.exists(sqlite_Path)) {return(TRUE)};

  dbNM <- basename(sqlite_Path);
  # TODO(distribution): serve reference DBs from durable registry.omicsverse.com/R2
  DonwloadLink <- paste0("https://www.xialab.ca/resources/sqlite/", dbNM);
  ok <- tryCatch({
    download.file(DonwloadLink, sqlite_Path, mode = "wb");
    file.exists(sqlite_Path) && file.info(sqlite_Path)$size > 0;
  }, error = function(e) FALSE, warning = function(w) FALSE);
  if(!ok){
    if(file.exists(sqlite_Path)) unlink(sqlite_Path);  # drop partial/empty download
    AddErrMsg(paste0("Reference database '", dbNM, "' unavailable — check internet, or use the bundled image / mount OMICS_LIB_DIR."));
    return(FALSE);
  }
  return(TRUE);
}

saveDataQs <-function(data, name, module.nm, dataName){
  if(module.nm == "metadata"){
    ov_qs_save(data, file=paste0(dataName, "_data/", name));
  }else{
    ov_qs_save(data, file=name);
  }
}

readDataQs <-function(name, module.nm, dataName){
  if(module.nm == "metadata"){
    dat <- ov_qs_read(file=paste0(dataName, "_data/", name));
  }else{
    dat <- ov_qs_read(file=name);
  }
  return(dat);
}


PrepareReport <- function(objective, abstract, animalDetails, exposureDetails, chipDetails){
  dataSet$reportSummary$obj <<- objective;
  dataSet$reportSummary$abstract <<- abstract;
  dataSet$reportSummary$animal <<- animalDetails;
  dataSet$reportSummary$exposure <<- exposureDetails;
  dataSet$reportSummary$chip <<- ecotoxchipDetails;
  data.orig <- ov_qs_read("data.raw.qs"); 
  dataSet$reportSummary$read.msg <<- paste("In this analysis, the uploaded data files were combined into a ", nrow(data.orig),
                                          " (wells) by ", ncol(data.orig), " (samples) data matrix.", sep="");
}

convertPNG2PDF <- function(filenm){
  library(png)
  
  nm <- strsplit(filenm, "[.]")[[1]][1]
  img <- readPNG(filenm)

  pdf(paste0(nm, ".pdf"))
  grid::grid.raster(img)
  dev.off()  
  
  return(1)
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

.signif_df <-function(df, num_digits=4){
  library(dplyr)
df_updated <- df %>%
  mutate_if(is.numeric, ~ signif(., digits = num_digits))
  return(df_updated);
}

generate_continuous_colors <- function(n, primary_color="red", filenm=NULL) {
  colors <- colorRampPalette(c("white", primary_color))(n)
  if(is.null(filenm)){
    return(colors);
  }else{
    library(RJSONIO)
    sink(filenm);
    cat(toJSON(colors));
    sink();
    return(filenm);
  }
}

makeReadable <- function(str){
    if(length(str) != 1) {
        cat("Warning: 'str' is not a single value\n")
        return(str)
    }
    result <- switch(str,
                 pct = "Percent",
                 abs = "Absolute",
                 log = "Log2",
                 rle = "RLE",
                 array = "Microarray",
                 count= "RNA-Seq",
                 hsa = "H. sapiens (human)",
                 mmu = "M. musculus (mouse)",
                 rno = "R. norvegicus (rat)",
                 cel = "C. elegans (roundworm)",
                 dme = "D. melanogaster (fruitfly)",
                 dre = "D. rerio (zebrafish)",
                 sce = "S. cerevisiae (yeast)",
                 eco = "E. coli",
                 ath = "A. thaliana (Arabidopsis)",
                 bta = "B. taurus (cow)",
                 gga = "G. gallus (chicken)",
                 mun = "M. unguiculatus (Mongolian gerbil)",
                 bsu = "B. subtilis",
                 pae = "P. aeruginosa",
                 mtb = "M. tuberculosis",
                 smm = "S. mansoni (schistosomiasis)",
                 tbr = "T. brucei (trypanosoma)",
                 pfa = "P. falciparum (malaria)",
                 cjo = "C. japonica (japanese quail)",
                 xla = "X. laevis (African clawed frog)",
                 ppr = "P. promelas (fathead minnow; custom)",
                 fhm = "P. promelas (fathead minnow; NCBI)",
                 nlf = "L. pipiens (northern leopard frog)",
                 omk = "O. mykiss (rainbow trout)",
                 ham = "H. americanus (American lobster)",
                 cdi = "C. dilutus",
                 dma = "D. magna",
                 rsu = "R. subcapitata",
                 haz = "H. azteca",
                 fcd = "F. candida",
                 "entrez" = "Entrez ID",
                 "refseq" = "RefSeq ID",
                   "gb" = "Genbank ID",
                   "symbol" = "Official Gene Symbol",
                   "embl_gene" = "Ensembl Gene ID",
                   "embl_transcript" = "Ensemble Transcript ID",
                   "embl_protein" = "Ensembl Protein ID",
                   "uniprot" = "Uniprot Accession ID",
                   "hgu95a" = "Affymetrix Human Genome U95 (chip hgu95a)",
                   "hgu95av2" = "Affymetrix Human Genome U95 (chip hgu95av2)",
                   "hgu95b" = "Affymetrix Human Genome U95 (chip hgu95b)",
                   "hgu95c" = "Affymetrix Human Genome U95 (chip hgu95c)",
                   "hgu95d" = "Affymetrix Human Genome U95 (chip hgu95d)",
                   "hgu95e" = "Affymetrix Human Genome U95 (chip hgu95e)",
                   "hgu133a" = "Affymetrix Human Genome U133 (chip hgu133a)",
                   "hgu133b" = "Affymetrix Human Genome U133 (chip hgu133b)",
                   "hgu133plus2" = "Affymetrix Human Genome U133plus2 (hgu133plus2)",
                   "hgu133plus2pm" = "Affymetrix Human Genome U133plus2_PM (hgu133plus2pm)",
                   "lumiht12v3" = "Illumina HumanHT-12 V3 BeadArray",
                   "lumiht12v4" = "Illumina HumanHT-12 V4 BeadArray",
                   "lumiref8v2" = "Illumina HumanRef-8 V2 BeadArray",
                   "lumiref8v3" = "Illumina HumanRef-8 V3 BeadArray",
                   "lumiwg6v2" = "Illumina HumanWG-6 V2 BeadArray",
                   "lumiwg6v3" = "Illumina HumanWG-6 V3 BeadArray",
                   "agi4100a" = "Agilent Human 1 cDNA Microarray (4100A)",
                   "agi4101a" = "Agilent Human 2 cDNA Microarray (4101A)",
                   "agi4110b" = "Agilent Human 1A cDNA Microarray (4110B)",
                   "agi4111a" = "Agilent Human 1B cDNA Microarray (4111A)",
                   "agi4112a" = "Agilent Human Genome Whole Microarray (4x44k/4112)",
                   "agi4845a" = "Agilent Human AMADID 026652 Microarray (4845A)",
                   "lumiwg6v1" = "Illumina MouseWG-6 v1.0 Bead Array",
                   "lumiwg6v11" = "Illumina MouseWG-6 v1.1 Bead Array",
                   "lumiwg6v2" = "Illumina MouseWG-6 v2.0 Bead Array",
                   "lumiref8v1" = "Illumina MouseRef-8 v1.0 Bead Array",
                   "lumiref8v2" = "Illumina MouseRef-8 v2.0 Bead Array",
                   "mgu74a" = "Affymetrix Murine Genome U74v2 (chip mgu74a)",
                   "mgu74av2" = "Affymetrix Murine Genome U74v2 (chip mgu74av2)",
                   "mgu74b" = "Affymetrix Murine Genome U74v2 (chip mgu74b)",
                   "mgu74bv2" = "Affymetrix Murine Genome U74v2 (chip mgu74bv2)",
                   "mgu74c" = "Affymetrix Murine Genome U74v2 (chip mgu74c)",
                   "mgu74cv2" = "Affymetrix Murine Genome U74v2 (chip mgu74cv2)",
                   "moe430a" = "Affymetrix Mouse Expression Set 430 (chip moe430a)",
                   "moe430b" = "Affymetrix Mouse Expression Set 430 (chip moe430b)",
                   "moe430_2" = "Affymetrix GeneChip Mouse Genome 430 2.0",
                   "mgi_st1" = "Affymetrix Mouse Gene 1.0 ST Array",
                   "mgu4101a" = "Agilent Mouse Array (chip mgug4104a)",
                   "mgu4120a" = "Agilent Mouse Array (chip mgug4120a)",
                   "mgu4121a" = "Agilent Mouse Array (chip mgug4121a)",
                   "mgu4122a" = "Agilent Mouse Array (chip mgug4122a)",
                   "kegg" = "KEGG",
                    "reactome" = "Reactome",
                    "go_bp" = "GO:BP",
                    "go_mf" = "GO:MF",
                    "go_cc" = "GO:CC",
                    "panth" = "PANTHER Slim",
                    "motif_set" = "Motif",
                    "onedata" = "Gene Expression Analysis",
                    "genelist" = "Gene List Analysis",
                    "metadata" = "Gene Expression Meta-analysis",
                    "raw" = "Raw RNA-seq data processing",
                 str)
}

AddFeatureToReport <- function(id, imgName){
    imgSet <- readSet(imgSet, "imgSet");
    if (is.null(imgSet$featureList)) {
      imgSet$featureList <- list()
    }
    imgSet$featureList[[id]] <- imgName; 
    saveSet(imgSet, "imgSet");
}

initMetaTable <- function(paired = TRUE){
   sink(file = "metaTable.txt", append = F)
   cat("sample\tforward_file\treverse_file\tgroup\n")
   sink()
   return(1)
}

insertMetaInfo <- function(str){
   sink(file = "metaTable.txt", append = T)
   cat(str)
   sink()
   return(1)
}



CheckDetailsTablePerformed <-function(type){
  paramSet <- readSet(paramSet, "paramSet");
  dataSet <- readDataset(paramSet$dataName);

  performed <- T;
  if(grepl("bmd", type)){
    performed <- !is.null(dataSet$html.resTable);
  }

  #print(paste("checkPerformed=", type, "====",performed));

return(performed)
}

BuildCEMiNet <- function(dataName,
                         filter      = TRUE,
                         min_ngen    = 30,
                         cor_method  = "pearson",
                         verbose     = TRUE,
                         force_beta  = NULL) {  # passed through to cemitool():
                                                # TRUE keeps the best available
                                                # soft-threshold power when none
                                                # reaches scale-free topology

  ## Call the implementation (loaded at session init)
  res <- my.build.cemi.net(
    dataName   = dataName,
    filter     = filter,
    min_ngen   = min_ngen,
    cor_method = cor_method,
    verbose    = verbose,
    force_beta = force_beta
  )
  return(res);
}

GetNetsNameString <- function(){
  # net.stats is created when a network is decomposed into modules; before that
  # there are no networks to name, so return an empty string rather than raise
  # "object 'net.stats' not found". This copy must stay self-contained: some
  # modules load misc_utils.R without utils_coexp_net.R.
  if(!exists("net.stats", envir = .GlobalEnv, inherits = FALSE)) return("");
  paste(rownames(net.stats), collapse="||");
}

# A ROW'S LABEL IS KEYED BY ITS ROW'S ID, NEVER BY ITS POSITION. A result table is re-sorted after its labels are made (by the adjusted p-value, the
# significant rows first, a new comparison...), and a label vector kept by position then names another row: the DE table showed one gene's or site's
# name next to another's ID and link. A label vector is stored with .keyByRow and read with .rowLabels for the rows the table has NOW, so no re-sort,
# present or future, can separate a name from its row.
.keyByRow <- function(labels, ids) {
  labels <- as.character(labels); ids <- as.character(ids)
  if (length(labels) != length(ids)) {   # labels that cannot be matched to rows: each row is labelled with its ID, never with a guess
    message(".keyByRow: ", length(labels), " labels for ", length(ids), " rows; the rows are labelled with their IDs")
    labels <- ids
  }
  names(labels) <- ids
  labels
}
# The labels of these rows, in this order. A row the labels do not know is labelled with its ID; an unkeyed vector (a project saved before labels
# were keyed) is used as it is only when it has one label per row.
.rowLabels <- function(labels, ids) {
  ids <- as.character(ids)
  if (is.null(labels) || length(labels) == 0) return(ids)
  if (!is.null(names(labels))) {
    out <- unname(as.character(labels[ids]))
    unknown <- !(ids %in% names(labels))
    out[unknown] <- ids[unknown]
    return(out)
  }
  if (length(labels) == length(ids)) return(as.character(labels))
  ids
}
