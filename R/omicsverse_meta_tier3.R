# ============================================================================
# omicsverse_meta_tier3.R  —  shared supervised design-matrix builders
# ----------------------------------------------------------------------------
# Ported (subset) from the OmicsVerse monorepo file of the same name so the
# standalone ExpressAnalyst build has the functions that data_deanal_utils.R
# delegates to. In the monorepo this file is shared by ExpressAnalystR and
# ProteoAnalystR; here we carry only the two PURE functions actually used:
#   ov_covariate_setup() -> data_deanal_utils.R:114 (SetupMetaFactors)
#   ov_design_matrix()   -> data_deanal_utils.R:140 (.ov_group_design)
# Keep this byte-for-byte in sync with
#   OmicsVerse/src/main/webapp/resources/rscripts/omicsverse_meta_tier3.R
# (only the ov_meta_*/ov_tier3_* validation layer, which depends on
# omicsverse_metadata_core.R, is intentionally omitted — it is unused here).
# ============================================================================

# ============================================================================
# ov_covariate_setup(meta, primaryVar, adj, cont.inx) -> list or NULL
#   Decide which samples are modellable, derive the primary factor over those
#   samples, and build the covariate frame with each column typed the way the
#   model needs it (numeric for continuous, factor otherwise). Returns NULL when
#   the comparison is not modellable (primary absent, or fewer than two groups
#   once unmodellable samples are dropped) so the caller can fail in its idiom.
# ============================================================================
ov_covariate_setup <- function(meta, primaryVar, adj = character(0), cont.inx = NULL) {
  if (is.null(meta) || is.null(primaryVar) || identical(primaryVar, "NA") ||
      !(primaryVar %in% colnames(meta))) return(NULL)
  adj <- adj[nzchar(adj) & adj != "NA"]
  adj <- intersect(adj, colnames(meta))
  adj <- setdiff(adj, primaryVar)
  vars.all <- c(primaryVar, adj)
  # Drop any sample carrying "NA" in a MODELLED column. Filtering on the primary alone would
  # leave the covariate frame longer than the class vector, and the model fit then fails on a
  # dimension mismatch rather than on anything a user could act on.
  rmidx <- which(apply(meta[, vars.all, drop = FALSE], 1, function(x) any(x == "NA")))
  meta.f <- if (length(rmidx) > 0) meta[-rmidx, , drop = FALSE] else meta
  cls <- droplevels(factor(meta.f[, primaryVar]))
  uniq <- levels(cls)[levels(cls) != "NA"]
  if (length(uniq) < 2) return(NULL)
  af <- NULL
  if (length(adj) > 0) {
    af <- meta.f[, adj, drop = FALSE]
    for (v in adj) {
      is.cont <- !is.null(cont.inx) && v %in% names(cont.inx) && isTRUE(cont.inx[[v]])
      af[[v]] <- if (is.cont) as.numeric(as.character(af[[v]])) else droplevels(factor(af[[v]]))
    }
  }
  list(cls = cls, levels = uniq, adj.frame = af, adj.vars = adj,
       rmidx = if (length(rmidx) > 0) rmidx else NULL)
}

# ============================================================================
# ov_design_matrix(grp, cov.frame = NULL, ref = NULL) -> model.matrix
#   No-intercept group design, optionally augmented with additive covariate
#   columns: ~ 0 + group (+ cov1 + cov2 + ...). Group columns are renamed to the
#   bare factor levels so limma::makeContrasts(levels = design) applies directly;
#   covariate columns ride along as nuisance terms (0 weight in group contrasts).
#   `ref` relevels the group so the baseline level is first (for the contrasts).
# ============================================================================
ov_design_matrix <- function(grp, cov.frame = NULL, ref = NULL) {
  grp <- factor(grp)
  if (!is.null(ref)) {
    if (!ref %in% levels(grp)) stop(sprintf("ov_design_matrix: ref '%s' is not a level of grp", ref))
    grp <- stats::relevel(grp, ref = ref)
  }
  if (!is.null(cov.frame) && ncol(cov.frame) > 0) {
    # limma::makeContrasts hard-stops on design column names that are not syntactically
    # valid R names ("The levels must be syntactically valid names in R"), and every caller
    # feeds this design straight into makeContrasts(levels = design). A covariate column
    # named e.g. "Age (yrs)" therefore has to be sanitised HERE, once, rather than in each
    # tool's own builder.
    colnames(cov.frame) <- make.names(colnames(cov.frame))
    # LEVELS matter as much as column names: model.matrix pastes them onto the column name, so a
    # Batch covariate with levels "Site A"/"Site B" yields the design column "BatchSite B" and
    # makeContrasts stops on it. Site / batch / instrument labels routinely contain spaces and
    # hyphens, so sanitise the levels of every discrete covariate here as well.
    for (.cv in seq_len(ncol(cov.frame))) {
      if (is.factor(cov.frame[[.cv]]) || is.character(cov.frame[[.cv]])) {
        .f <- factor(cov.frame[[.cv]])
        levels(.f) <- make.names(levels(.f), unique = TRUE)
        cov.frame[[.cv]] <- .f
      }
    }
    df  <- data.frame(.grp = grp, cov.frame, check.names = FALSE)
    rhs <- paste(c("0", ".grp", colnames(cov.frame)), collapse = " + ")
    design <- stats::model.matrix(stats::as.formula(paste("~", rhs)), data = df)
    gc <- match(paste0(".grp", levels(grp)), colnames(design))
    ok <- !is.na(gc)
    colnames(design)[gc[ok]] <- levels(grp)[ok]
  } else {
    design <- stats::model.matrix(~ 0 + grp)
    colnames(design) <- levels(grp)
  }
  design
}

# reference-level contrasts: each non-baseline group level vs the baseline.
.ov_ref_contrasts <- function(design, grp_levels, ref) {
  cntr <- setdiff(grp_levels, ref)
  cm <- matrix(0, nrow = ncol(design), ncol = length(cntr),
               dimnames = list(colnames(design), paste(cntr, "-", ref)))
  for (i in seq_along(cntr)) { cm[cntr[i], i] <- 1; cm[ref, i] <- -1 }
  cm
}
