# 600 cells in three groups, each dominated by one of three topics
mk_W <- function(seed = 1) {
  set.seed(seed)
  n <- 200
  W <- rbind(cbind(runif(n, .6, .9), runif(n, 0, .2), runif(n, 0, .2)),
             cbind(runif(n, 0, .2), runif(n, .6, .9), runif(n, 0, .2)),
             cbind(runif(n, 0, .2), runif(n, 0, .2), runif(n, .6, .9)))
  W <- W / rowSums(W)
  dimnames(W) <- list(paste0("cell", seq_len(nrow(W))), paste0("k", 1:3))
  W
}
# S-LDSC cannot separate topics 1 and 2 (high rank FDR); fine-mapping can
noisy   <- list(enrichment = c(4, 4.2, 1), Sigma = diag(c(1, 1, 0.01)))
precise <- list(enrichment = c(2, 6, 1), Sigma = diag(c(0.05, 0.05, 0.001)))
flat    <- list(enrichment = c(1, 1, 1), Sigma = diag(0.5, 3))   # no significant cells

test_that("the selection rule: gate on the S-LDSC rank FDR, then strictly lower", {
  ch <- scads:::.choose_enrichment
  expect_false(ch(0.05, 0.01, 0.1)$use_finemap)   # S-LDSC within the gate
  expect_false(ch(0.10, 0.01, 0.1)$use_finemap)   # at the gate: not above it
  expect_true(ch(0.30, 0.20, 0.1)$use_finemap)    # above the gate, fine-mapped lower
  expect_false(ch(0.30, 0.30, 0.1)$use_finemap)   # not strictly lower
  expect_false(ch(0.30, 0.50, 0.1)$use_finemap)
  expect_true(ch(1, 0.99, 0.1)$use_finemap)
  expect_true(ch(0.05, 0.01, 0)$use_finemap)      # the gate is an argument
  expect_match(ch(0.05, 0.01, 0.1)$reason, "not above the gate")
})

test_that("the selection rule needs at least min_cells significant cells in both versions", {
  ch <- scads:::.choose_enrichment
  expect_true(ch(0.30, 0.20, 0.1, 20, 20, 20)$use_finemap)
  expect_false(ch(NA, 0.20, 0.1, 0, 500, 20)$use_finemap)   # S-LDSC calls no cell: kept
  expect_false(ch(0.30, 0.20, 0.1, 19, 500, 20)$use_finemap)
  expect_match(ch(NA, 0.20, 0.1, 0, 500, 20)$reason, "fewer than 20")
  expect_false(ch(0.30, NA, 0.1, 500, 0, 20)$use_finemap)   # fine-mapped calls no cell
  expect_false(ch(0.30, 0.20, 0.1, 500, 19, 20)$use_finemap)
  expect_true(ch(0.30, 0.20, 0.1, 5, 5, 5)$use_finemap)     # min_cells is an argument
})

test_that("select_enrichment uses the fine-mapped version when S-LDSC ranks unreliably", {
  W <- mk_W()
  sel <- select_enrichment(noisy, precise, W = W, n_draws = 300, verbose = FALSE)
  rs <- rank_fdr(W, noisy$enrichment, noisy$Sigma, n_draws = 300, seed = 1)
  rf <- rank_fdr(W, precise$enrichment, precise$Sigma, n_draws = 300, seed = 1)
  expect_equal(sel$fdr_top10, c(sldsc = rs$fdr_top10, finemap = rf$fdr_top10))
  expect_gt(sel$fdr_top10[["sldsc"]], 0.1)
  expect_lt(sel$fdr_top10[["finemap"]], sel$fdr_top10[["sldsc"]])
  expect_identical(sel$version, "finemap")
  expect_equal(sel$enrichment, precise$enrichment)
  expect_equal(sel$Sigma, precise$Sigma)
  expect_equal(sel$n_sig, c(sldsc = rs$n_sig, finemap = rf$n_sig))
  expect_equal(sel$cells, score_cells(W, precise$enrichment, precise$Sigma))
  expect_equal(sel$rank_fdr$finemap$curve, rf$curve)
  # a higher gate keeps S-LDSC
  expect_identical(select_enrichment(noisy, precise, W = W, gate = 0.9, n_draws = 300,
                                     verbose = FALSE)$version, "sldsc")
})

test_that("select_enrichment keeps S-LDSC when it is reliable or fine-mapping is not better", {
  W <- mk_W()
  # S-LDSC within the gate: kept even though both are near zero
  s1 <- select_enrichment(precise, precise, W = W, n_draws = 300, verbose = FALSE)
  expect_lte(s1$fdr_top10[["sldsc"]], 0.1)
  expect_identical(s1$version, "sldsc")
  # fine-mapped version with fewer than 20 significant cells: no rank FDR, S-LDSC kept
  s2 <- select_enrichment(noisy, flat, W = W, n_draws = 300, verbose = FALSE)
  expect_lt(s2$n_sig[["finemap"]], 20)
  expect_true(is.na(s2$fdr_top10[["finemap"]]))
  expect_identical(s2$version, "sldsc")
  expect_equal(s2$enrichment, noisy$enrichment)
  expect_match(s2$reason, "fine-mapped version calls")
  # S-LDSC with no significant cell: kept, even though the fine-mapped version ranks well
  s3 <- select_enrichment(flat, precise, W = W, n_draws = 300, verbose = FALSE)
  expect_lt(s3$n_sig[["sldsc"]], 20)
  expect_true(is.na(s3$fdr_top10[["sldsc"]]))
  expect_identical(s3$version, "sldsc")
  expect_equal(s3$min_cells, 20)
  expect_match(s3$reason, "S-LDSC calls")
})

test_that("the size floor is applied to both versions", {
  W <- mk_W()
  sm <- c(FALSE, TRUE, FALSE)
  sel <- select_enrichment(c(noisy, list(small = sm)), precise, W = W, n_draws = 200,
                           verbose = FALSE)
  expect_equal(sel$small, sm)
  rf <- rank_fdr(W, precise$enrichment, precise$Sigma, small = sm, n_draws = 200, seed = 1)
  expect_equal(sel$rank_fdr$finemap$fdr_top10, rf$fdr_top10)
  expect_equal(sel$rank_fdr$finemap$n_sig, rf$n_sig)
  expect_equal(select_enrichment(noisy, precise, W = W, small = sm, n_draws = 200,
                                 verbose = FALSE)$fdr_top10, sel$fdr_top10)
})

test_that("select_enrichment takes a get_cs() result and a finemap_enrichment()-style list", {
  nTopics <- 3; nPeaks <- 90; nCells <- 120
  pn <- paste0("chr1:", seq(1000, by = 501, length.out = nPeaks),
               "-", seq(1500, by = 501, length.out = nPeaks))
  Pmat <- matrix(0, nPeaks, nTopics, dimnames = list(pn, paste0("k", 1:nTopics)))
  Pmat[1:30, 1] <- 1; Pmat[31:60, 2] <- 1; Pmat[61:90, 3] <- 1
  Lmat <- mk_W()[seq(1, 600, by = 5), ]
  tr <- list(Pmat = Pmat, Lmat = Lmat)
  d <- file.path(tempdir(), "mock_select"); unlink(d, recursive = TRUE)
  for (k in 1:nTopics) {
    rd <- file.path(d, paste0("k", k, "_output"), "results")
    dir.create(rd, recursive = TRUE)
    write.table(data.frame(Category = "L2_0", `Prop._SNPs` = 0.01,
      `Prop._h2` = 0.05, `Prop._h2_std_error` = 0.01,
      Enrichment = noisy$enrichment[k], Enrichment_std_error = 1,
      Coefficient = 1e-8, `Coefficient_std_error` = 1e-9,
      `Coefficient_z-score` = 2.0, check.names = FALSE),
      file = file.path(rd, "TestTrait.results"), sep = "\t",
      row.names = FALSE, quote = FALSE)
  }
  cs <- get_cs(tr, d, "TestTrait", nTopics, Sigma = noisy$Sigma, fdr_draws = 0)
  expect_equal(cs$cs_dat$small, rep(FALSE, nTopics))
  # score_cells reproduces get_cs()
  sc <- score_cells(cs$cs_dat$W, noisy$enrichment, noisy$Sigma)
  expect_equal(sc$cs, cs$cs, tolerance = 1e-10)
  expect_equal(sc$z_cell, cs$z_cell, tolerance = 1e-10)
  expect_equal(sc$p_cell, cs$p_cell, tolerance = 1e-10)
  expect_equal(sc$var_cell, rowSums((cs$cs_dat$W %*% noisy$Sigma) * cs$cs_dat$W),
               ignore_attr = TRUE)

  fm <- precise
  s1 <- select_enrichment(cs, fm, n_draws = 200, verbose = FALSE)
  s2 <- select_enrichment(noisy, fm, topic_res = tr, n_draws = 200, verbose = FALSE)
  expect_equal(s1$W, s2$W, ignore_attr = TRUE)
  expect_equal(s1$fdr_top10, s2$fdr_top10)
  expect_identical(s1$version, s2$version)
  expect_error(select_enrichment(noisy, fm, verbose = FALSE), "give W or topic_res")
  expect_error(select_enrichment(noisy, list(enrichment = 1:2, Sigma = diag(2)), W = s1$W,
                                 verbose = FALSE), "different numbers of topics")
  unlink(d, recursive = TRUE)
})

test_that("the chosen version feeds cell_type_heterogeneity() and rank_fdr()", {
  skip_if_not_installed("CompQuadForm")
  # fine-mapped enrichments end to end on the synthetic reference
  snps <- data.frame(chr = rep(1:2, each = 2000), snp = paste0("rs", 1:4000),
                     bp = rep(seq(1000, 2e6, by = 1000), 2), maf = 0.3)
  ref <- finemap_reference(snps, hm3 = snps[seq(1, 4000, by = 10), ], n_blocks = 8)
  beds <- list(k1 = data.frame(chr = 1, start = 0, end = 3e5),
               k2 = data.frame(chr = 2, start = 1e6, end = 1.2e6),
               k3 = data.frame(chr = 1, start = 1.5e6, end = 1.6e6))
  set.seed(2)
  fm <- data.frame(snp = paste0("rs", c(sample(1:300, 6), sample(3001:3200, 12),
                                        sample(1400:1700, 4), sample(2100:2500, 4))))
  fm$pip <- runif(nrow(fm), 0.05, 0.9)
  fme <- finemap_enrichment(fm, beds, ref, verbose = FALSE)
  W <- mk_W()
  sel <- select_enrichment(noisy, fme, W = W, n_draws = 200, verbose = FALSE)
  tr <- list(Pmat = diag(3), Lmat = W)            # equal topic sizes: W unchanged
  grp <- rep(c("A", "B", "C"), each = 200)
  ht <- cell_type_heterogeneity(tr, sel$enrichment, sel$Sigma, grp)
  expect_equal(nrow(ht), 3)
  expect_true(all(ht$p >= 0 & ht$p <= 1))
  ht_fm <- cell_type_heterogeneity(tr, fme$enrichment, fme$Sigma, grp)
  expect_true(all(is.finite(ht_fm$stat)))
  r <- rank_fdr(W, fme$enrichment, fme$Sigma, n_draws = 100, seed = 1)
  expect_true(is.list(r) && "fdr_top10" %in% names(r))
})

test_that("defaults: 5,000 rank FDR draws and a 0.1 gate", {
  expect_equal(formals(rank_fdr)$n_draws, 5000)
  expect_equal(formals(get_cs)$fdr_draws, 5000)
  expect_equal(formals(select_enrichment)$n_draws, 5000)
  expect_equal(formals(select_enrichment)$gate, 0.1)
  expect_equal(formals(select_enrichment)$min_cells, 20)
  expect_equal(formals(select_enrichment)$seed, 1)
  expect_equal(formals(finemap_enrichment)$min_pip, 0.001)
})
