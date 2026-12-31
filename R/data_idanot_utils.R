##################################################
## R script for ExpressAnalyst
## Description: functions for id annotation onedata and metadata
##
## Authors: 
## Jeff Xia, jeff.xia@mcgill.ca
## Guangyan Zhou, guangyan.zhou@mail.mcgill.ca
###################################################

# read in the data and perform
# gene ID mapping using built in libraries
# matchMin is minimal matched probe (%)
# idType: INVEX supported ID types
# lvlOpt: "NA" to keep original, other values will merge original ID to entrez gene IDs

# return the total matched gene number
# note: unmapped IDs will be retained as 
# original label (i.e. intergenic regions) in further analysis
#'Perform data annotation
#'@description Read data and perform gene ID mapping using built in databases
#'@param dataSetObj Input the name of the created datasetObj (see Init.Data).
#'@param org three letters annotation of organism (i.e hsa, mmu)
#'@param dataType Either "array" (microarray) or "count" (rna-seq)
#'@param idType original id type of genes
#'@param lvlOpt merging original ID to entrez gene IDs. "NA" to keep original IDs without merging
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'
PerformDataAnnot <- function(dataName="", org="hsa", dataType="array", idType="entrez", lvlOpt="mean"){

  dataSet <- readDataset(dataName);
  paramSet <- readSet(paramSet, "paramSet");
  msgSet <- readSet(msgSet, "msgSet");
  current.msg <- "";
  
  if(org == "custom"){
    idType <- "custom";
  }
  paramSet$data.org <- org;
  paramSet$data.idType <- idType;
  
  dataSet$type <- dataType;
  unlink(c("data.unremoved.qs", "data.removed.qs"));   # a new annotation is a new input
  dataSet$id.orig <- dataSet$id.current <- idType;
  dataSet$annotated <- F;
  # should not contain duplicates, however sanity check
  if(dataType=="prot"){
    data.proc <- ov_qs_read("int.mat.qs");
  }else{
    data.proc <- ov_qs_read("data.raw.qs");
  }
  data.anot <- data.proc;

  # Entrez ID aligned to rownames(data.proc), captured before any duplicate
  # collapse so the annotated download can keep one row per original (e.g.
  # Ensembl) feature. NULL when no annotation is performed.
  annot.entrez.vec <- NULL;

  if (toupper(org) != 'NA' & toupper(idType) != 'NA'){   # NA check is case-insensitive (na/NA/Na all = unresolved)
    feature.vec <- rownames(data.proc);
    
    anot.id <- .doAnnotation(feature.vec, idType, paramSet);
    # Save named vector (feature → entrez) when the annotation is USABLE: at least half of
    # the IDs matched, OR at least .annot.min.matched genes did. The percentage alone refused a
    # healthy whole-genome Ensembl table (58,336 features, 34.8% = 20,300 genes matched: the
    # unmatched rows are non-coding genes and pseudogenes, which have no Entrez ID) and every
    # functional step was skipped (omicsassist.ai, 20 Sep 2026). Below both, the original IDs
    # are used for stats and functional analysis is cancelled by the orchestrator.
    hit.check <- !is.na(anot.id);
    if (.annot.usable(sum(hit.check), length(anot.id))) {
      ov_qs_save(anot.id, "annotation.qs");
    }
    anot.id <- unname(anot.id);
    # anot.id here is aligned to feature.vec == rownames(data.proc); keep a copy
    # for the annotated download before the gene-level collapse below.
    annot.entrez.vec <- anot.id;
    print(head(anot.id));
    if(idType %in% c("s2f", "generic", "ko")){
      symbol.map <- .doGeneIDMapping(anot.id , idType, paramSet, "matrix");
    }else{
      symbol.map <- .doGeneIDMapping(anot.id , "entrez", paramSet, "matrix");
    }
    symbol.map <- symbol.map[which(symbol.map$gene_id %in% anot.id),];

    saveDataQs(symbol.map, "symbol.map.qs", paramSet$anal.type, dataName);
    
    hit.inx <- !is.na(anot.id);
    matched.len <- sum(hit.inx);
    perct <- round(matched.len/length(feature.vec),3)*100;
    if (!.annot.usable(matched.len, length(feature.vec))){
      current.msg <- paste('Only ', perct, '% ID were matched (', matched.len, ' of ', length(feature.vec), '). You may want to choose another ID type or use default.', sep="");
      # Even when annotation is poor, raw rownames may already contain
      # duplicates (e.g. probes mapping to the same gene symbol in the input
      # file). Without dedup, limma::topTable downstream errors when assigning
      # tbl$ID as rownames. Collapse here using lvlOpt (mean for arrays, sum
      # for counts) — same as the matched-annotation branch already does.
      if (anyDuplicated(rownames(data.anot))) {
        n.dup <- sum(duplicated(rownames(data.anot)));
        collapse.opt <- if (lvlOpt != "NA") lvlOpt else "mean";
        res <- RemoveDuplicates(data.anot, collapse.opt, quiet = TRUE, paramSet, msgSet);
        data.anot <- res[[1]];
        msgSet   <- res[[2]];
        current.msg <- paste(current.msg,
          sprintf("%d duplicate IDs were collapsed by %s.", n.dup, collapse.opt));
      }
    } else {
      current.msg <- paste("ID annotation: ", "Total [", length(anot.id), 
                           "] Matched [", matched.len, "] Unmatched [", sum(!hit.inx),"]", collapse="\n");    
      if (matched.len < length(feature.vec) * 0.5) {
        current.msg <- paste(current.msg, "Fewer than half of the IDs matched, which is expected for a",
                             "whole-genome Ensembl table (non-coding genes and pseudogenes have no Entrez ID);",
                             "functional analysis runs on the matched genes. Check Organism and ID type if that looks low.");
      }
      
      if (lvlOpt != 'NA' | idType == "entrez"){
        # do actual summarization to gene level
        matched.entrez <- anot.id[hit.inx];
        data.anot <- data.proc[hit.inx,];
        rownames(data.anot) <- matched.entrez;
        current.msg <- paste(current.msg, "Data is now transformed to gene-level (Entrez) expression.");
        paramSet$lvl.opt <- lvlOpt;
        res <- RemoveDuplicates(data.anot, lvlOpt, quiet=F, paramSet, msgSet);
        data.anot <- res[[1]];
        msgSet <- res[[2]];
        dataSet$id.current <- "entrez";
        dataSet$annotated <- T; 
      } else {
        current.msg <- paste(current.msg, "No gene level summarization was performed.");
      }
    }
  } else { # no conversion will be performed
    feature.vec <- rownames(data.proc);
    anot.id <- feature.vec
    perct <- 100;
    hit.inx <- !is.na(anot.id);
    matched.len <- length(feature.vec); # dummies
    minLvl <- 1;
    current.msg <- paste("No annotation was performed. Make sure organism and gene ID are specified correctly!");

    # Without entrez-level annotation we don't get the dedup that RemoveDuplicates
    # normally performs. Duplicate rownames downstream cause limma::topTable to
    # spill rownames into an "ID" column and break GetSigGenes. Collapse here.
    if (anyDuplicated(rownames(data.anot))) {
      n.dup <- sum(duplicated(rownames(data.anot)));
      collapse.opt <- if (lvlOpt != "NA") lvlOpt else "mean";
      res <- RemoveDuplicates(data.anot, collapse.opt, quiet = TRUE, paramSet, msgSet);
      data.anot <- res[[1]];
      msgSet   <- res[[2]];
      feature.vec <- rownames(data.anot);
      anot.id     <- feature.vec;
      hit.inx     <- !is.na(anot.id);
      matched.len <- length(feature.vec);
      current.msg <- paste(current.msg,
        sprintf("%d duplicate IDs were collapsed by %s. For proper annotation, please specify organism and ID type.",
                n.dup, collapse.opt));
    }
  }
  id.map <- data.frame(
    original_id = feature.vec,
    entrez_id = ifelse(is.na(anot.id), "", as.character(anot.id)),
    match_status = !is.na(anot.id),
    stringsAsFactors = FALSE
  );
  ov_qs_save(id.map, file="id.map.qs");
  # need to save the ids (mixed gene annotation and original id) 
  # in case, users needs to keep unannotated features
  # this need to be updated to gether with data from now on
  dataSet$data.norm <- data.anot;
  
  ov_qs_save(data.anot, file="orig.data.anot.qs"); # keep original copy, not in mem
  col.sum <- colSums(dataSet$data.norm);
  totalCount <-  sum(col.sum);
  avgCount <- totalCount / ncol(dataSet$data.norm);
  minCount <- min(col.sum);
  maxCount <- max(col.sum);
  missNum = which(is.na(dataSet$data.norm)|dataSet$data.norm=="NA"|dataSet$data.norm=="")
  msgSet$current.msg <- current.msg;
  msgSet$summaryVec <- c(matched.len, perct, length(anot.id), sum(!hit.inx), ncol(dataSet$data.norm), ncol(dataSet$meta.info), sprintf("%4.2e", signif(totalCount ,3)), sprintf("%4.2e",signif(avgCount, 3)), sprintf("%4.2e",signif(minCount, 3)), sprintf("%4.2e",signif(maxCount,3)), .eaPrimaryGroupNames(dataSet$meta.info, dataSet$disc.inx.orig),length(missNum))  
  if(length(missNum)>0){
    RemoveMissingPercent(dataSet$name, 0.5)
    ImputeMissingVar(dataSet$name, method="min")
    file.copy("data.annotated.qs", "data.unremoved.qs", overwrite = TRUE)
  }else{
    ov_qs_save(data.anot, file="data.missed.qs");
  }

  data.anot <- sanitizeSmallNumbers(data.anot);
  .write.annotated.download(data.proc, annot.entrez.vec, dataSet, file="data_annotated.csv");
  .save.annotated.data(data.anot);

  saveSet(paramSet, "paramSet");
  saveSet(msgSet, "msgSet");
  # Return 0 when < 50% matched so Java performDataAnnot can throw and trigger
  # the orchestrator's annotationFailed flag → functional steps are cancelled.
  # RegisterData still runs so dataSet$annotated <- F (set at the top of this
  # function) is persisted; otherwise downstream readDataset() calls return
  # the pre-annotation dataSet whose `annotated` field is NULL, and
  # `if (dataSet$annotated)` / `... || dataSet$annotated` throw on length-zero.
  if (!.annot.usable(matched.len, length(feature.vec))) {
    RegisterData(dataSet, matched.len);
    return(0);
  }
  return(RegisterData(dataSet, matched.len));
}

# The one rule for "the annotation is usable" (20 Sep 2026): at least half of the IDs matched,
# or at least this many genes did — enough for enrichment whatever the fraction, since a
# whole-genome Ensembl table cannot reach 50% (Entrez covers the protein-coding minority).
# Used by the annotation.qs save, the message and the return value above, so they agree.
.annot.min.matched <- 2000L;
.annot.usable <- function(matched, total) {
  matched >= total * 0.5 || matched >= .annot.min.matched;
}

# Write the user-facing annotated data download (data_annotated.csv).
#
# Unlike the internal gene-level matrix (which collapses several original IDs
# onto a single Entrez ID), this keeps one row per original feature. So when
# several Ensembl IDs map to the same Entrez ID they appear as separate
# duplicate-Entrez rows (ensembl_id1 -> entrez, ensembl_id2 -> entrez). The
# first data row (i.e. the second row of the file) carries the sample class
# labels, one per sample column.
.write.annotated.download <- function(data.proc, entrez.vec, dataSet, file="data_annotated.csv"){
  tryCatch({
    orig.ids <- rownames(data.proc);
    samples  <- colnames(data.proc);

    entrez.col <- rep("", length(orig.ids));
    if(!is.null(entrez.vec) && length(entrez.vec) == length(orig.ids)){
      entrez.col <- ifelse(is.na(entrez.vec), "", as.character(entrez.vec));
    }

    # Map matched Entrez IDs to gene symbols (best effort; leave blank on failure)
    symbol.col <- rep("", length(orig.ids));
    nz <- nzchar(entrez.col);
    if(any(nz)){
      mapped <- try(doEntrez2SymbolMapping(entrez.col[nz]), silent=TRUE);
      if(!inherits(mapped, "try-error") && length(mapped) == sum(nz)){
        mapped[is.na(mapped)] <- "";
        symbol.col[nz] <- mapped;
      }
    }

    expr <- as.data.frame(sanitizeSmallNumbers(data.proc), check.names=FALSE, stringsAsFactors=FALSE);
    expr[] <- lapply(expr, as.character);

    body <- data.frame(EnsemblID  = as.character(orig.ids),
                       EntrezID   = entrez.col,
                       GeneSymbol = symbol.col,
                       check.names = FALSE, stringsAsFactors = FALSE);
    body <- cbind(body, expr);

    # Sample class labels (first metadata factor), aligned to the sample columns.
    cls.vec <- rep("", length(samples));
    if(!is.null(dataSet$cls) && !is.null(dataSet$meta.info)){
      cls.named <- as.character(dataSet$cls);
      names(cls.named) <- rownames(dataSet$meta.info);
      m <- cls.named[samples];
      m[is.na(m)] <- "";
      cls.vec <- unname(m);
    }
    class.row <- c("Class", "", "", cls.vec);
    class.row <- setNames(as.list(class.row), colnames(body));
    class.row <- as.data.frame(class.row, check.names=FALSE, stringsAsFactors=FALSE);

    out <- rbind(class.row, body);
    write.csv(out, file=file, row.names=FALSE);
  }, error = function(e){
    warning("annotated download write failed, falling back to plain matrix: ", e$message);
    fast.write(sanitizeSmallNumbers(data.proc), file=file);
  });
}



# Annotating genes to internal database
AnnotateGeneData <- function(dataName, org, lvlOpt, idtype){
  paramSet <- readSet(paramSet, "paramSet");
  msgSet <- readSet(msgSet, "msgSet");
  dataSet <- readDataset(dataName);
  
  if(org == "NA"){
    msgSet$current.msg <- "Invalid organism!"
    saveSet(msgSet, "msgSet");
    return(1)
  }
  
  data.raw <- readDataQs("data.raw.qs", paramSet$anal.type, dataName);
  gene.vec <- rownames(data.raw);
  
  #record the info
  paramSet$data.org <- org
  dataSet$q.type.gene <- idtype;
  
  dataSet$gene.org <- org;
  dataSet$gene <- gene.vec;
  if(idtype == "NA"){
    enIDs <- gene.vec;
    symbol.map <- data.frame(gene_id=enIDs, symbol=enIDs, name=enIDs);
  }else{
    if(idtype %in% c("entrez", "symbol", "refseq", "gb", "embl_gene","embl_protein", "embl_transcript", "orf", "tair", "wormbase", "ko", "custom", "s2f")){
      enIDs <- .doGeneIDMapping(gene.vec, idtype, paramSet, "vec");
    }else{
      enIDs <- .doProbeMapping(gene.vec, idtype, paramSet);
      names(enIDs) <- gene.vec;
    }
  
  
  tblNm <- getEntrezTableName(org, "entrez");
  symbol.map <- queryGeneDB(tblNm, org);
  symbol.map <- symbol.map[which(symbol.map$gene_id %in% enIDs),];
  }
  saveDataQs(symbol.map, "symbol.map.qs", paramSet$anal.type, dataName);

  
  if(idtype == "kos"){
    kos <- enIDs$kos;
    enIDs <- enIDs$entrezs;
    dataSet$kos.name.map <- kos
  }
  
  # Handle case when only KOs are mapped with no corresponding entrez id
  na.inx <- is.na(enIDs);
  
  if(sum(!na.inx) == 0 && idtype == "kos"){
    na.inx <- is.na(kos);
  }
  
  dataSet$gene.name.map <- list(
    hit.values=enIDs,
    match.state = ifelse(is.na(enIDs), 0, 1)
  );
  
  hit.inx <- which(!is.na(enIDs));
  matched.len <- length(hit.inx);
  if(matched.len > 1){
    data.norm <- data.raw[hit.inx,];
    matched.entrez <- enIDs[hit.inx];
    
    
    # now, deal with duplicated entrez id
    # first, average duplicate rows
    dataSet$lvl.opt <- lvlOpt;
    res <- RemoveDuplicates(data.norm, lvlOpt, quiet=F, paramSet, msgSet);
    int.mat <- res[[1]];
    msgSet <- res[[2]];
    # update
    
    data.annotated <-int.mat;
    rownames(int.mat) <- matched.entrez
    if(idtype %in% c("mir_id", "mir_acc", "mirnet")){
      rownames(data.annotated) <- rownames(int.mat);
    }else{
      rownames(data.annotated) <- matched.entrez
    }
    dataSet$enrich_ids = rownames(int.mat);
    names(dataSet$enrich_ids) = doEntrez2SymbolMapping(rownames(int.mat), paramSet$data.org, paramSet$data.idType)
    
    dataSet$id.type <- "entrez";
    
  }else{
    data.annotated <- data.raw;
    dataSet$enrich_ids = rownames(data.annotated)
    dataSet$id.type <- "none";
  }

  if(idtype != "NA"){
    # OPTIMIZED: Calculate mapping ratio once instead of twice
    mapping_ratio <- length(unique(enIDs))/length(gene.vec)
    if(mapping_ratio < 0.3){
      msg <- paste("Less than ", round(mapping_ratio * 100, 2), "% features were mapped");
      msgSet$current.msg <- msg;
      saveSet(msgSet, "msgSet");
      return(0)
    }else{
      msg <- paste("A total of ", length(unique(enIDs)), "unique features were mapped");
    }
  }else{
    msg <- paste("There is a total of ", length(unique(gene.vec)), "unique features.");
  }
  
  saveDataQs(data.annotated, "data.annotated.qs", paramSet$anal.type, dataName);
  saveDataQs(data.annotated, "data.unremoved.qs", paramSet$anal.type, dataName);
  unlink(.data.path("data.removed.qs", paramSet$anal.type, dataName));
  msgSet$current.msg <- msg;
  saveSet(msgSet, "msgSet");
  saveSet(paramSet, "paramSet");
  return(RegisterData(dataSet));
}

#Convert a vector of ids to vector of entrez ids
.doAnnotation <- function(feature.vec, idType, paramSet){
  if(idType %in% c("entrez", "symbol", "refseq", "gb", "embl_gene","embl_protein","uniprot", "embl_transcript", "orf", "tair", "wormbase", "ko", "custom", "cds", "s2f", "string", "transcript")){
    anot.id <- .doGeneIDMapping(feature.vec, idType, paramSet, "vec");
  }else{
    anot.id <- .doProbeMapping(feature.vec, idType, paramSet);
    names(anot.id) <- feature.vec;
  }
  return(anot.id);        
}

.doGeneIDMapping <- function(feature.vec, idType, paramSet, outputType = "vec", keepNA = F) {
  org <- paramSet$data.org;
  
  if (is.null(feature.vec)) {
    db.map <- queryGeneDB("entrez", org);
    feature.vec <- db.map[, "gene_id"];
    idType <- "entrez";
  }
  
  col.nm <- "";
  db.nm <- "";
  
  if (org == "zhangshugang" || org == "cro" || org == "hpolygyrus") {
      q.mat <- do.call(rbind, strsplit(feature.vec, "\\."));
      feature.vec <- q.mat[, 1];
  }

  if (idType %in% c("s2f", "ko") || paramSet$data.idType %in% c("s2f", "ko")) {
    col.nm <- "gene_id";
    db.nm <- paste0("entrez_", idType);
  } else if (idType == "symbol") {
    col.nm <- "symbol";
    db.nm <- "entrez";
  } else if (idType == "entrez") {
    col.nm <- "gene_id";
    db.nm <- "entrez";
  } else if (idType == "custom") {
    db.nm <- "custom";
    col.nm <- "gene_id";
  } else if (idType == "cds") {
    col.nm <- "accession";
    db.nm <- "entrez_cds";
  } else {
    if (!(idType == "refseq" && org == "fcd") &&
        !(idType == "string" && org == "cel") &&
        !(org == "dimmitis")) {
      feature.vec <- sub("\\.[^.]+$", "", feature.vec);
    }
    col.nm <- "accession";
    if (idType == "tair") {
      db.nm <- "tair";
    } else {
      db.nm <- paste0("entrez_", idType);
    }
  }
  
  db.map <- queryGeneDB(db.nm, org);
  # Guard: an unsupported/mismatched idType resolves db.nm to a table that does
  # not exist, so queryGeneDB returns a non-2D object and the db.map[, col.nm]
  # indexing below dies with the cryptic "incorrect number of dimensions". Fail
  # with a clear, actionable message instead (surfaced to the user via the
  # workflow loader's geterrmessage()).
  if (is.null(dim(db.map)) || !(col.nm %in% colnames(db.map))) {
    stop("Unsupported ID type '", idType, "' for organism '", org,
         "': annotation table '", db.nm, "' with a '", col.nm,
         "' column was not found. Check that the selected gene ID type matches the input.");
  }
  if (org == "smm" && idType == "symbol") {
    q.mat <- do.call(rbind, strsplit(feature.vec, "\\."));
    feature.vec <- q.mat[, 1];
    q.mat <- do.call(rbind, strsplit(db.map[, col.nm], "\\."));
    db.map[, col.nm] <- q.mat[, 1];
  }
  
  hit.inx <- match(feature.vec, db.map[, col.nm]);

  # Fallback for ids in a namespace the primary table does not carry. KEGG keys
  # fly and worm genes by locus tag (Dmel_CG10160, CELE_C01B4.6), and a list in
  # that form matches nothing here: the run then continues with an empty gene
  # set and reports no enrichment rather than an error. When most of the input
  # failed to map, retry only the unmatched ids against entrez_locustag.
  # queryGeneDB returns 0 when the table is absent, so an installation without
  # it simply keeps the original result.
  if (length(hit.inx) > 0 && sum(is.na(hit.inx)) > 0.5 * length(hit.inx)) {
    # Self-contained: the map ships beside the gene-set libraries so a deployment
    # needs nothing but resources/data. The sqlite table is only a legacy source.
    lt <- NULL;
    lib.root <- if (exists("api.lib.path")) api.lib.path else paramSet$lib.path;
    lt.file  <- .get.ea.org.lib.path(lib.root, org, "locustag.rds");
    if (file.exists(lt.file)) {
      lt <- tryCatch(readRDS(lt.file), error = function(e) NULL);
    }
    if (is.null(lt)) {
      tb <- tryCatch(queryGeneDB("entrez_locustag", org), error = function(e) NULL);
      if (!is.null(dim(tb)) && all(c("gene_id", "accession") %in% colnames(tb)))
        lt <- setNames(as.character(tb[, "gene_id"]), tb[, "accession"]);
    }
    if (!is.null(lt) && length(lt)) {
      na.inx <- which(is.na(hit.inx));
      alt.gene <- unname(lt[feature.vec[na.inx]]);
      # hit.inx indexes db.map rows, so resolve the recovered entrez ids back to
      # their row there rather than substituting the id itself.
      recovered <- match(alt.gene, db.map[, "gene_id"]);
      n.rec <- sum(!is.na(recovered));
      if (n.rec > 0) {
        hit.inx[na.inx] <- recovered;
        message("[id-map] ", n.rec, " of ", length(na.inx),
                " unmatched ids resolved via locus tag (", org, ")");
      }
    }
  }

  if(outputType == "vec"){
    entrezs <- db.map[hit.inx, "gene_id"];
    
    mode(entrezs) <- "character";
    rm(db.map, feature.vec); gc();
    return(entrezs);
  } else {
    entrezs <- db.map[hit.inx, ];
    
    entrezs <- entrezs[,c(2,1)];
    unmapped_flag <- is.na(entrezs[, 1]) | is.na(entrezs[, 2]);  # Flag unmapped entries
    
    if (!keepNA) {
      na.inx <- is.na(entrezs[, 1]);
      entrezs[, 1][na.inx] <- feature.vec[na.inx];
      na.inx <- is.na(entrezs[, 2]);
      entrezs[, 2][na.inx] <- feature.vec[na.inx];
    } else {
      unmapped.inx <- is.na(entrezs$gene_id);
      if (any(unmapped.inx)) {
        entrezs$accession[unmapped.inx] <- feature.vec[unmapped.inx];
      }
    }
    
    colnames(entrezs) <- c("accession", "gene_id");
    entrezs <- cbind( entrezs,orig = feature.vec, unmapped = unmapped_flag);  # Add orig and unmapped columns
    return(entrezs);
  }
}


# from probe ID to entrez ID 
.doProbeMapping <- function(probe.vec, platform, paramSet){
  org <- paramSet$data.org;

  if(exists("api.lib.path")){
    lib.path <- api.lib.path;
  }else{
    lib.path <- paramSet$lib.path;
  }
  platform.path <- .get.ea.org.lib.path(lib.path, org, paste0(platform, ".rds"));

  if(!paramSet$on.public.web && !file.exists(platform.path)){
    nmdb <- basename(platform.path);
    download.file(platform.path, destfile = nmdb, method="libcurl", mode = "wb");
    platform.path <- nmdb;
  }
  

  probe.map <- readRDS(platform.path);
  if(is.null(probe.vec)){
    entrez <- probe.map[, "entrez"];
  }else{
    hit.inx <- match(probe.vec, probe.map[, "probe"]);
    entrez <- probe.map[hit.inx, "entrez"];
  }
  return(entrez);
}


queryGeneDB <- function(db.nm, org){
  if(org == "na"){
      print("Not available when organism is not specified");
      return(0);
  }
  paramSet <- readSet(paramSet, "paramSet");    
  if(db.nm == "custom" || org == "custom"){
    db.map <- ov_qs_read("anot_table.qs");
  }else{
    require('RSQLite');
    
    db.path <- paste(paramSet$sqlite.path, org, "_genes.sqlite", sep="")
    if (exists("ov_require_ref_sqlite", mode = "function")) get("ov_require_ref_sqlite", mode = "function")(db.path);  # an optional hook a host application may define; standalone, nothing to do
    if(!PrepareSqliteDB(db.path, paramSet$on.public.web)){
      AddErrMsg("Sqlite database is missing, please check your internet connection!");
      return(0);
    }
    conv.db <- dbConnect(SQLite(), db.path); 
    tbls <- dbListTables(conv.db)
    if(!db.nm %in% tbls){
        return(0);
    }
    db.map <- dbReadTable(conv.db, db.nm);
    dbDisconnect(conv.db); cleanMem();
  }
  
  return(db.map)
}

getEntrezTableName <- function(data.org, data.idType){
    if(data.org == "generic"){
        tblNm <- paste0("entrez_", data.idType);
    }else{
        tblNm <- "entrez";
    }
    return(tblNm);
}


doEntrez2SymbolMapping <- function(entrez.vec,data.org="NA", data.idType="NA"){
  if(data.org == "NA" && data.idType=="NA"){
    paramSet <- readSet(paramSet, "paramSet");
    data.org <- paramSet$data.org;
    data.idType <- paramSet$data.idType;
  }

  # no organism (none confirmed, or none in the session: data.org NULL, NA or "NA") - there is no table to map with
  if(is.null(data.org) || length(data.org) == 0 || is.na(data.org[1]) || tolower(data.org[1]) %in% c("na", "")){
    return(entrez.vec); # nothing to do
  }
  tblNm <- getEntrezTableName(data.org, data.idType);
  gene.map <-  queryGeneDB(tblNm, data.org);
  gene.map[] <- lapply(gene.map, as.character)
  if("accession" %in% colnames(gene.map) && !"symbol" %in% colnames(gene.map)) {
    colnames(gene.map)[colnames(gene.map) == "accession"] <- "symbol"
  }

  # Handle case where gene.map might not have proper dimensions
  symbols <- entrez.vec;  # Default to using original IDs
  tryCatch({
    if(!is.null(gene.map) && (is.matrix(gene.map) || is.data.frame(gene.map))) {
      if(ncol(gene.map) >= 2 && "gene_id" %in% colnames(gene.map) && "symbol" %in% colnames(gene.map)) {
        hit.inx <- match(entrez.vec, gene.map[, "gene_id"]);
        symbols <- gene.map[hit.inx, "symbol"];
        # if not gene symbol, use id by itself
        na.inx <- is.na(symbols);
        symbols[na.inx] <- entrez.vec[na.inx];
      }
    }
  }, error = function(e) {
    # If conversion fails, just use original IDs
    symbols <<- entrez.vec;
  })

  return(symbols);
}
# note, entrez.vec could contain NA / NULL – cannot rely on rownames
doEntrezIDAnot <- function(entrez.vec,
                           data.org   = "NA",
                           data.idType = "NA") {

  if (data.org == "NA" && data.idType == "NA") {
    paramSet  <- readSet(paramSet, "paramSet")
    data.org  <- paramSet$data.org
    data.idType <- paramSet$data.idType
  }

  if (tolower(data.org) == "na") {
    # No organism context – fall back to a dummy annotation frame
    return(data.frame(
      gene_id = entrez.vec,
      symbol  = entrez.vec,
      name    = rep("NA", length(entrez.vec)),
      stringsAsFactors = FALSE
    ))
  }

  ## ── 2 · database lookup ---------------------------------------------------
  tblNm   <- getEntrezTableName(data.org, data.idType)
  gene.map <- queryGeneDB(tblNm, data.org)
  gene.map[] <- lapply(gene.map, as.character)  # uniform character columns
  if("accession" %in% colnames(gene.map) && !"symbol" %in% colnames(gene.map)) {
    colnames(gene.map)[colnames(gene.map) == "accession"] <- "symbol"
  }

  # Handle case where gene.map might not have proper dimensions
  anot.mat <- NULL
  tryCatch({
    if(!is.null(gene.map) && (is.matrix(gene.map) || is.data.frame(gene.map))) {
      if(ncol(gene.map) >= 3 && all(c("gene_id", "symbol", "name") %in% colnames(gene.map))) {
        hit.inx   <- match(entrez.vec, gene.map[, "gene_id"])
        anot.mat  <- gene.map[hit.inx, c("gene_id", "symbol", "name")]

        ## ── 3 · fill NAs with original IDs ---------------------------------------
        na.inx <- is.na(hit.inx)
        anot.mat[na.inx, "gene_id"] <- entrez.vec[na.inx]
        anot.mat[na.inx, "symbol"]  <- entrez.vec[na.inx]
        anot.mat[na.inx, "name"]    <- "NA"
      }
    }
  }, error = function(e) {
    # Conversion failed, will create default matrix below
    anot.mat <<- NULL
  })

  # If conversion failed or gene.map was invalid, create default annotation matrix
  if(is.null(anot.mat)) {
    anot.mat <- data.frame(
      gene_id = entrez.vec,
      symbol  = entrez.vec,
      name    = rep("NA", length(entrez.vec)),
      stringsAsFactors = FALSE
    )
  }

  rownames(anot.mat) <- NULL
  return(anot.mat)
}


doIdMappingGeneric <- function(orig.vec, gene.map, colNm1, colNm2, type="vec"){
  
  hit.inx <- match(orig.vec, gene.map[, colNm1]);
  if(colNm2 =="symbol"){
    if(!colNm2 %in% colnames(gene.map)){
        colnames(gene.map)[which(colnames(gene.map) == "accession")] <- "symbol";
    }
  }
  if(type == "vec"){
  result.vec <- gene.map[hit.inx, colNm2];
  
  # if not gene symbol, use id by itself
  na.inx <- is.na(result.vec);
  result.vec[na.inx] <- orig.vec[na.inx];
  return(result.vec);
  }else{
  na.inx <- is.na(hit.inx);
  anot.mat <- gene.map[hit.inx,];
  anot.mat[na.inx, "symbol"] <- orig.vec[na.inx];
  anot.mat[na.inx, "name"] <- orig.vec[na.inx];
  return(anot.mat);
  }
}

##########################################
############# private utility methods ####
##########################################

firstup <- function(x) {
  substr(x, 1, 1) <- toupper(substr(x, 1, 1))
  x
}

        #'Generate Gene Mapping Report
        #'@description Generate a CSV file with gene mapping information using id.map.qs
        #'@param dataName The name of the dataset
        #'@return The filename of the generated CSV
        #'@export
        GenerateGeneMappingReport <- function(dataName=""){
          output_file <- "gene_mapping_report.csv";
            id.map <- ov_qs_read("id.map.qs");
            write.csv(id.map, file=output_file, row.names=FALSE);
            return(output_file);
          
        
        }
        

# The groups of the comparison column, by name: the primary factor is the FIRST column of the sample sheet (the proposal and UpdatePrimaryMeta move it
# there). The data integrity page shows this as "Group names"; it was a sentence about the sheet's FACTORS ("2 discrete factors: Treatment, Donor;"),
# which the "Number of experimental factors" line above it already counts. A continuous first column has no groups, and says so.
.eaPrimaryGroupNames <- function(meta.info, disc.inx = NULL){
  if(is.null(meta.info) || ncol(meta.info) == 0){
    return("");
  }
  prim.nm <- names(meta.info)[1];
  prim.disc <- if(!is.null(disc.inx) && prim.nm %in% names(disc.inx)){
    isTRUE(disc.inx[[prim.nm]]);
  }else{
    !is.numeric(meta.info[, 1]);
  }
  if(prim.disc){
    return(paste(levels(droplevels(factor(meta.info[, 1]))), collapse = "; "));
  }
  return(paste0("none (", prim.nm, " is continuous)"));
}
