context("Batch correction keeps the comparison: the sample groups are given to ComBat, and a batch that is the groups is refused")

# A table where the groups A and B are partly crossed with three batches (batch 1 is mostly A, batch 3 mostly B); 60 of 200 genes
# differ between the groups by 2 on top of the batch shifts. `truth` is the group difference of those genes without any batch.
crossed.table <- function(per.batch = c(A1 = 18, B1 = 2, A2 = 10, B2 = 10, A3 = 2, B3 = 18), seed = 5, p = 200, n.de = 60) {
  set.seed(seed)
  grp <- rep(substr(names(per.batch), 1, 1), per.batch)
  bat <- rep(paste0("batch", substr(names(per.batch), 2, 2)), per.batch)
  n <- length(grp)
  eff <- c(rnorm(n.de, 2, 0.4), rep(0, p - n.de))
  base <- matrix(rnorm(n * p, 10, 1), n, p)
  base[grp == "B", ] <- base[grp == "B", ] + rep(eff, each = sum(grp == "B"))
  b.shift <- matrix(rnorm(3 * p, 0, 1.5), 3, p); b.scale <- matrix(runif(3 * p, 0.7, 1.4), 3, p)
  obs <- base
  for (i in 1:3) {
    idx <- bat == paste0("batch", i)
    obs[idx, ] <- sweep(base[idx, ] - 10, 2, b.scale[i, ], "*") + 10 + rep(b.shift[i, ], each = sum(idx))
  }
  dimnames(obs) <- list(paste0("S", seq_len(n)), paste0("g", seq_len(p)))
  list(expr = t(obs), group = grp, batch = bat, truth = mean(eff[1:n.de]), n.de = n.de)
}

# PerformExpressBatchCorrection reads the dataset file; the page's session store is replaced by a function that keeps what it was given
correct <- function(s, ...) {
  work <- tempfile("ea_batch_"); dir.create(work); old.wd <- setwd(work); on.exit(setwd(old.wd), add = TRUE)
  meta <- data.frame(group = s$group, batch = s$batch, row.names = colnames(s$expr))
  ExpressAnalystR:::ov_qs_save(list(name = "d1.txt", data.norm = s$expr, meta.info = meta, analysis.var = "group"), "d1.qs")
  kept <- NULL
  testthat::local_mocked_bindings(.finalize.express.batch.result = function(dataName, dataSet, batchVar, numBatches, maxAbsDelta, protected = NULL, reading = "") {
    kept <<- list(table = dataSet$data.norm, protected = protected, reading = reading); 1 }, .package = "ExpressAnalystR")
  ExpressAnalystR::PerformExpressBatchCorrection("d1.txt", "batch", ...)
  kept
}
group.difference <- function(m, s) mean(rowMeans(m[1:s$n.de, s$group == "B"]) - rowMeans(m[1:s$n.de, s$group == "A"]))

test_that("ComBat is given the groups: a group difference that is partly crossed with the batches is kept", {
  s <- crossed.table()
  r <- correct(s)
  expect_equal(r$protected, "group")
  # model.matrix(~1) keeps 58% here: the batches that are mostly A or mostly B take part of the group difference with them
  expect_gt(group.difference(r$table, s) / s$truth, 0.9)
})

test_that("a batch that is the groups is refused with the reason, and no table is made", {
  s <- crossed.table(per.batch = c(A1 = 12, A2 = 12, B3 = 12, B4 = 12))
  s$batch <- rep(c("batch1", "batch2", "batch3", "batch4"), each = 12)
  expect_error(correct(s), "cannot tell the batch from the groups")
})

test_that("with no groups to keep the correction is as it was, and says so", {
  s <- crossed.table()
  work <- tempfile("ea_batch_"); dir.create(work); old.wd <- setwd(work); on.exit(setwd(old.wd), add = TRUE)
  meta <- data.frame(group = s$group, batch = s$batch, row.names = colnames(s$expr))
  ExpressAnalystR:::ov_qs_save(list(name = "d1.txt", data.norm = s$expr, meta.info = meta), "d1.qs")   # no analysis variable
  kept <- NULL
  testthat::local_mocked_bindings(.finalize.express.batch.result = function(dataName, dataSet, batchVar, numBatches, maxAbsDelta, protected = NULL, reading = "") { kept <<- list(protected = protected); 1 }, .package = "ExpressAnalystR")
  ExpressAnalystR::PerformExpressBatchCorrection("d1.txt", "batch")
  expect_null(kept$protected)
})

test_that("each study is tested on its own values, not on the table ComBat corrected", {
  work <- tempfile("ea_de_"); dir.create(work); old.wd <- setwd(work); on.exit(setwd(old.wd), add = TRUE)
  set.seed(3)
  G <- 300; n <- 16; grp <- factor(rep(c("A", "B"), n / 2))
  X <- matrix(rnorm(G * n, 10, 1), G, n); X[1:50, grp == "B"] <- X[1:50, grp == "B"] + 1.2
  dimnames(X) <- list(paste0("g", 1:G), paste0("s", 1:n))
  meta <- data.frame(group = grp, row.names = colnames(X))
  q <- ExpressAnalystR:::ov_qs_save
  q(list(data = X, data.lbl = rep("d1", n), cls.lbl = grp, id.type = "entrez"), "inmex.meta.orig.qs")
  # the merged table after ComBat: other values for the same samples
  q(list(data = X * 0.5 + 3 + matrix(rnorm(G * n, 0, 0.3), G, n), data.lbl = rep("d1", n), cls.lbl = grp, id.type = "entrez"), "inmex_meta.qs")
  ExpressAnalystR:::saveSet(list(performedBatch = TRUE, anal.type = "metadata"), "paramSet")
  ExpressAnalystR:::saveSet(list(current.msg = ""), "msgSet")
  ds <- list(name = "d1", data.norm = X, meta.info = meta, disc.inx = c(group = TRUE), type = "array", enrich_ids = setNames(rownames(X), rownames(X)))
  seen <- NULL
  testthat::local_mocked_bindings(RegisterData = function(dataSet, ...) { seen <<- dataSet; invisible(1) }, .package = "ExpressAnalystR")
  ExpressAnalystR:::.multiCovariateRegression(ds, "group", "A", "anova", "NA", "NA", FALSE, TRUE, TRUE)
  own <- limma::topTable(limma::eBayes(limma::lmFit(X, model.matrix(~group, meta))), coef = 2, number = Inf, sort.by = "none")
  expect_equal(seen$comp.res[rownames(own), "P.Value"], own$P.Value, tolerance = 1e-8)
})

test_that("the reading of the groups in the batches says none, ok, partial or confounded", {
  rd <- ExpressAnalystR:::.batch.group.reading
  expect_equal(rd(rep(c("A", "B"), 12), rep(c("s1", "s2", "s3"), each = 8))$kind, "ok")
  expect_equal(rd(rep("A", 12), rep(c("b1", "b2"), each = 6))$kind, "none")
  expect_equal(rd(c(rep("A", 10), rep("B", 2), rep("A", 2), rep("B", 10)), rep(c("b1", "b2"), each = 12))$kind, "partial")
  expect_equal(rd(c(rep("A", 11), rep("B", 13)), rep(c("b1", "b2"), c(12, 12)))$kind, "confounded")
})
