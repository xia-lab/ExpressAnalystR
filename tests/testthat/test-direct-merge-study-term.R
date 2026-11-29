context("Direct merging tests the merged table as it was measured, with the study as a term of the model")

# These tests run against the package sources (devtools::load_all / pkgload) or an installed ExpressAnalystR.
ea <- function(f) get(f, envir = asNamespace("ExpressAnalystR"))

# A merged table where the groups A and B are partly crossed with three studies (study 1 is mostly A, study 3 mostly B); 60 of 200
# features differ between the groups by 2 on top of the study shifts. `truth` is the group difference of those features without any study.
crossed.table <- function(per.study = c(A1 = 18, B1 = 2, A2 = 10, B2 = 10, A3 = 2, B3 = 18), seed = 5, p = 200, n.de = 60) {
  set.seed(seed)
  grp <- rep(substr(names(per.study), 1, 1), per.study)
  std <- rep(paste0("study", substr(names(per.study), 2, 2)), per.study)
  n <- length(grp)
  eff <- c(rnorm(n.de, 2, 0.4), rep(0, p - n.de))
  base <- matrix(rnorm(n * p, 10, 1), n, p)
  base[grp == "B", ] <- base[grp == "B", ] + rep(eff, each = sum(grp == "B"))
  b.shift <- matrix(rnorm(3 * p, 0, 1.5), 3, p); b.scale <- matrix(runif(3 * p, 0.7, 1.4), 3, p)
  obs <- base
  for (i in 1:3) {
    idx <- std == paste0("study", i)
    obs[idx, ] <- sweep(base[idx, ] - 10, 2, b.scale[i, ], "*") + 10 + rep(b.shift[i, ], each = sum(idx))
  }
  dimnames(obs) <- list(paste0("S", seq_len(n)), paste0("g", seq_len(p)))
  list(expr = t(obs), group = grp, study = std, truth = mean(eff[1:n.de]), n.de = n.de)
}
group.difference <- function(m, s) mean(rowMeans(m[1:s$n.de, s$group == "B"]) - rowMeans(m[1:s$n.de, s$group == "A"]))

# the merged table the way CheckMetaDataIntegrity leaves it: inmex_meta.qs (what the corrections change) and inmex.meta.orig.qs (as merged)
in.workdir <- function(code) {
  work <- tempfile("ea_meta_"); dir.create(work); old.wd <- setwd(work); on.exit(setwd(old.wd), add = TRUE)
  force(code)
}
save.merged <- function(s, corrected = NULL) {
  base <- list(data = s$expr, id.type = "entrez", gene.symbls = setNames(rownames(s$expr), rownames(s$expr)),
               cls.lbl = factor(s$group), data.lbl = s$study)
  q <- ea("ov_qs_save")
  q(base, "inmex.meta.orig.qs")
  cur <- base; if (!is.null(corrected)) cur$data <- corrected
  q(cur, "inmex_meta.qs")
  ea("saveSet")(list(current.msg = ""), "msgSet")
  ea("saveSet")(list(), "analSet")
  assign("dataSets", list(), envir = globalenv())
  ea("saveSet")(list(performedBatch = !is.null(corrected), performedDE = TRUE, mdata.all = setNames(rep(1, 3), c("study1", "study2", "study3")),
                     anal.type = "metadata"), "paramSet")
}

# Direct merging: the merged table as it was measured, with the study as a term of the model
merge.once <- function(s, corrected = NULL, BHth = 0.05) {
  save.merged(s, corrected)
  seen <- NULL
  testthat::local_mocked_bindings(SetupMetaStats = function(BHth, paramSet, analSet) { seen <<- analSet; list(paramSet, analSet) }, .package = "ExpressAnalystR")
  n <- ExpressAnalystR::PerformMetaMerge(BHth)
  list(n = n, res = if (ea("ov_qs_exists")("allMeta.mat.qs")) ea("ov_qs_read")("allMeta.mat.qs"), msg = ea("readSet")(NULL, "msgSet")$current.msg, analSet = seen)
}

test_that("direct merging tests the table before ComBat with the study in the model, and says so", {
  in.workdir({
    s <- crossed.table()
    # what the old step tested: the merged table after ComBat with no groups (58% of the group difference left)
    old.way <- sva::ComBat(dat = s$expr, batch = s$study, mod = model.matrix(~1, data.frame(g = s$group)), par.prior = TRUE, prior.plots = FALSE)
    r <- merge.once(s, corrected = old.way)
    expect_gt(mean(r$res[seq_len(s$n.de), "logFC"]) / s$truth, 0.9)
    # the same numbers as limma on the merged table before the correction with the study as a term
    f <- limma::eBayes(limma::lmFit(s$expr, model.matrix(~ 0 + factor(s$group) + factor(s$study))))
    colnames(f$design) <- c("A", "B", "study2", "study3")
    ct <- limma::eBayes(limma::contrasts.fit(limma::lmFit(s$expr, f$design), limma::makeContrasts("B - A", levels = f$design)))
    own <- limma::topTable(ct, number = Inf, sort.by = "none")
    expect_equal(unname(r$res[rownames(own), "adj.P.Val"]), unname(own$adj.P.Val), tolerance = 1e-8)
    expect_match(r$msg, "before any batch correction")
    expect_match(r$msg, "study as a term of the model")
    expect_match(r$msg, "plots and export")
  })
})

test_that("direct merging with no correction made still has the study in the model", {
  in.workdir({
    s <- crossed.table()
    r <- merge.once(s)
    expect_gt(mean(r$res[seq_len(s$n.de), "logFC"]) / s$truth, 0.9)   # without the study term the crossed studies pull the estimate away
    expect_match(r$msg, "study as a term of the model")
    expect_no_match(r$msg, "plots and export")
  })
})

test_that("direct merging of studies that are the groups is refused with the reason", {
  in.workdir({
    s <- crossed.table(per.study = c(A1 = 12, A2 = 12, B3 = 12, B4 = 12))
    s$study <- rep(c("study1", "study2", "study3", "study4"), each = 12)
    r <- merge.once(s)
    expect_identical(as.numeric(r$n), 0)
    expect_match(r$msg, "Direct merging was not run")
    expect_match(r$msg, "cannot tell the batch from the groups")
  })
})

test_that("a study named as its file is (E-GEOD-1.txt) is a term of the model all the same", {
  in.workdir({
    s <- crossed.table()
    s$study <- paste0(sub("^study", "E-GEOD-", s$study), ".txt")   # not a name makeContrasts reads as it is
    r <- merge.once(s)
    expect_gt(mean(r$res[seq_len(s$n.de), "logFC"]) / s$truth, 0.9)
  })
})

test_that("PerformLimma without a study is as it was", {
  set.seed(2)
  x <- matrix(rnorm(40 * 10), 40, 10, dimnames = list(paste0("g", 1:40), paste0("s", 1:10))); g <- factor(rep(c("A", "B"), 5))
  a <- ea("GetLimmaResTable")(ea("PerformLimma")(x, g)$fit.obj)
  own <- limma::topTable(limma::eBayes(limma::lmFit(x, model.matrix(~ g))), coef = 2, number = Inf, sort.by = "none")
  expect_equal(a[rownames(own), "P.Value"], own$P.Value, tolerance = 1e-8)
})
