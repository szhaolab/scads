# Small synthetic reference: 2 chromosomes, a SNP every kb (rs<i> at i kb on
# chr1, rs<2000 + i> at i kb on chr2), 8 jackknife blocks of equal HapMap3 counts.
mk_ref <- function(maf = 0.3, n_blocks = 8) {
  snps <- data.frame(chr = rep(1:2, each = 2000), snp = paste0("rs", 1:4000),
                     bp = rep(seq(1000, 2e6, by = 1000), 2),
                     maf = rep_len(maf, 4000), stringsAsFactors = FALSE)
  finemap_reference(snps, hm3 = snps[seq(1, 4000, by = 10), c("chr", "bp")],
                    n_blocks = n_blocks)
}
mk_beds <- function() list(k1 = data.frame(chr = "chr1", start = 0, end = 3e5),
                           k2 = data.frame(chr = "chr2", start = 1e6, end = 1.2e6))
mk_fm <- function() data.frame(snp = paste0("rs", c(100, 110, 3100, 3101, 3700)),
                               pip = c(0.6, 0.3, 0.5, 0.4, 0.2), stringsAsFactors = FALSE)

test_that("finemap_reference builds equal-count jackknife blocks", {
  ref <- mk_ref()
  expect_s3_class(ref, "scads_fm_reference")
  expect_equal(nrow(ref$blocks), 8)
  # 400 HapMap3 SNPs, 50 per block: block starts every 500 kb on each chromosome
  expect_equal(ref$blocks$chr, rep(1:2, each = 4))
  expect_equal(ref$blocks$bp, rep(c(1000, 501000, 1001000, 1501000), 2))
  expect_error(finemap_reference(ref$snps, ref$snps[1:5, ], n_blocks = 200), "fewer SNPs")
})

test_that("shares, locus-matched chance and enrichment match a hand calculation", {
  res <- finemap_enrichment(mk_fm(), mk_beds(), mk_ref(), verbose = FALSE)
  # PIP shares: 0.9 of 2.0 in each topic
  expect_equal(unname(res$share), c(0.45, 0.45))
  expect_equal(res$n_variants, 5)
  expect_equal(res$n_loci, 3)            # gaps > 500 kb separate the loci
  # locus A: window 1-360 kb, 300 of 360 SNPs in k1; locus B: window
  # 850-1351 kb on chr2, 200 of 502 SNPs in k2; locus C: none
  expect_equal(res$loci$n_window_snps, c(360, 502, 501))
  ch <- c(0.9 * 300 / 360, 0.9 * 200 / 502) / 2
  expect_equal(unname(res$chance), ch)
  expect_equal(unname(res$enrichment), c(0.45, 0.45) / ch)
  expect_equal(unname(res$enrichment[1]), 1.2)
  expect_equal(res$topic_table$topic, c("k1", "k2"))
  expect_true(all(res$topic_table$informative))
})

test_that("the covariance is the delete-one-block jackknife with chance fixed", {
  fm <- mk_fm(); ref <- mk_ref()
  res <- finemap_enrichment(fm, mk_beds(), ref, verbose = FALSE)
  # brute force: remove each block's variants, recompute the shares
  v <- res$variants
  inK <- cbind(v$chr == 1 & v$bp <= 3e5, v$chr == 2 & v$bp > 1e6 & v$bp <= 1.2e6)
  Eb <- t(sapply(seq_len(nrow(ref$blocks)), function(b) {
    keep <- v$block != b
    colSums(v$pip[keep] * inK[keep, , drop = FALSE]) / sum(v$pip[keep]) / res$chance
  }))
  nb <- nrow(Eb)
  S <- (nb - 1) / nb * crossprod(sweep(Eb, 2, colMeans(Eb)))
  expect_equal(unname(res$Sigma), unname(S))
  expect_equal(unname(res$E_blocks), unname(Eb))
  expect_equal(unname(res$se), sqrt(diag(unname(S))))
  # variants fall in blocks 1 (chr1 < 501 kb), 7 and 8 (chr2 1001-1501 kb, > 1501 kb)
  expect_equal(sort(unique(v$block)), c(1, 7, 8))
})

test_that("the chance share is frequency-matched within loci", {
  # odd SNPs MAF 0.02 (bin 2), even SNPs MAF 0.3 (bin 6); topic k1 holds only the
  # odd SNPs in the first 300 kb
  ref <- mk_ref(maf = c(0.02, 0.3))
  odd <- seq(1, 299, by = 2)
  beds <- list(k1 = data.frame(chr = 1, start = odd * 1000 - 1, end = odd * 1000),
               k2 = data.frame(chr = 2, start = 1e6, end = 1.2e6))
  # locus A: rs101 (bin 2, PIP 0.6) and rs100 (bin 6, PIP 0.3); locus B on chr2
  fm <- data.frame(snp = c("rs101", "rs100", "rs3100"), pip = c(0.6, 0.3, 0.5),
                   locus = c("A", "A", "B"))
  res <- finemap_enrichment(fm, beds, ref, verbose = FALSE)
  # window of A = 1-351 kb: 176 bin-2 SNPs (150 in k1) and 175 bin-6 SNPs (none)
  chA <- (0.6 * 150 / 176 + 0.3 * 0) / 0.9
  expect_equal(unname(res$locus_chance["A", "k1"]), chA)
  expect_false(isTRUE(all.equal(chA, 150 / 351)))          # not the pooled share
  expect_equal(unname(res$chance["k1"]), chA * 0.9 / 1.4)
  expect_equal(res$pct_maf_matched, 100)
})

test_that("empty MAF bins and unmatched variants use the window's common SNPs", {
  ref <- mk_ref(maf = c(0.02, 0.3))
  odd <- seq(1, 299, by = 2)
  beds <- list(k1 = data.frame(chr = 1, start = odd * 1000 - 1, end = odd * 1000))
  # rsNEW is not in the reference: no MAF, its locus uses the common (bin-6) SNPs,
  # none of which is in k1
  fm <- data.frame(snp = c("rsNEW", "rs3100"), chr = c(1, 2), pos = c(100500, 1100000),
                   pip = c(0.8, 0.5), locus = c(1, 2))
  expect_warning(res <- finemap_enrichment(fm, beds, ref, verbose = FALSE), "chance share 0")
  expect_equal(unname(res$locus_chance["1", "k1"]), 0)
  expect_equal(res$pct_maf_matched, 50)
  # a variant whose MAF bin has no window SNPs (rs3999: MAF 0.45, placed on chr1)
  ref$snps$maf[ref$snps$snp == "rs3999"] <- 0.45
  fm2 <- data.frame(snp = c("rs3999", "rs3100"), chr = c(1, 2), pos = c(100500, 1100000),
                    pip = c(0.8, 0.5), locus = c(1, 2))
  expect_warning(res2 <- finemap_enrichment(fm2, beds, ref, verbose = FALSE), "chance share 0")
  expect_equal(unname(res2$locus_chance["1", "k1"]), 0)    # common SNPs are even, not in k1
})

test_that("variants: largest PIP per SNP, PIP threshold, positions from the reference", {
  ref <- mk_ref()
  fm <- rbind(mk_fm(), data.frame(snp = c("rs100", "rs500"), pip = c(0.1, 0.0005)))
  res <- finemap_enrichment(fm, mk_beds(), ref, verbose = FALSE)
  expect_equal(res$n_variants, 5)                          # rs100 once, rs500 dropped
  expect_equal(res$variants$pip[res$variants$snp == "rs100"], 0.6)
  expect_equal(res$variants$bp[res$variants$snp == "rs3100"], 1100000)
  expect_equal(res$variants$chr[res$variants$snp == "rs3100"], 2)
  # min_pip is an argument
  expect_equal(finemap_enrichment(fm, mk_beds(), ref, min_pip = 0.25,
                                  verbose = FALSE)$n_variants, 4)
  # without positions, variants missing from the reference are dropped with a message
  fm3 <- rbind(mk_fm(), data.frame(snp = "rsMISSING", pip = 0.5))
  expect_message(r3 <- finemap_enrichment(fm3, mk_beds(), ref, verbose = FALSE),
                 "not in the reference")
  expect_equal(r3$n_variants, 5)
  # recognised column names, and cols = for others
  fm4 <- mk_fm(); names(fm4) <- c("rsid", "susie_pip")
  expect_equal(finemap_enrichment(fm4, mk_beds(), ref, verbose = FALSE)$enrichment,
               res$enrichment)
  fm5 <- mk_fm(); names(fm5) <- c("ID", "prob")
  expect_equal(finemap_enrichment(fm5, mk_beds(), ref, cols = c(snp = "ID", pip = "prob"),
                                  verbose = FALSE)$enrichment, res$enrichment)
  expect_error(finemap_enrichment(data.frame(x = 1), mk_beds(), ref), "needs a column")
})

test_that("a given locus column replaces the gap clustering", {
  fm <- mk_fm(); fm$locus <- c(1, 1, 2, 2, 2)              # B and C as one locus
  res <- finemap_enrichment(fm, mk_beds(), mk_ref(), verbose = FALSE)
  expect_equal(res$n_loci, 2)
  # one window for B + C: 850 kb - 1950 kb on chr2
  expect_equal(res$loci$n_window_snps[res$loci$locus == "2"], 1101)
  # the gap is an argument: with 1 Mb, B and C merge as well
  expect_equal(finemap_enrichment(mk_fm(), mk_beds(), mk_ref(), locus_gap = 1e6,
                                  verbose = FALSE)$n_loci, 2)
})

test_that("a topic with no reference SNPs in any window is set to 1 with zero variance", {
  beds <- c(mk_beds(), list(k3 = data.frame(chr = 2, start = 1e5, end = 2e5)))
  expect_warning(res <- finemap_enrichment(mk_fm(), beds, mk_ref(), verbose = FALSE),
                 "chance share 0")
  expect_equal(unname(res$enrichment["k3"]), 1)
  expect_equal(unname(res$Sigma["k3", ]), c(0, 0, 0))
  expect_false(res$topic_table$informative[3])
})

test_that("topic_beds accepts GRanges and the get_annot_beds() directory", {
  skip_if_not_installed("GenomicRanges")
  ref <- mk_ref()
  res <- finemap_enrichment(mk_fm(), mk_beds(), ref, verbose = FALSE)
  gr <- list(GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 3e5)),
             GenomicRanges::GRanges("chr2", IRanges::IRanges(1e6 + 1, 1.2e6)))
  expect_equal(unname(finemap_enrichment(mk_fm(), gr, ref, verbose = FALSE)$enrichment),
               unname(res$enrichment))

  d <- file.path(tempdir(), "fm_beds"); unlink(d, recursive = TRUE)
  for (k in 1:2) {
    dir.create(file.path(d, paste0("k", k, "_output")), recursive = TRUE)
    b <- mk_beds()[[k]]
    write.table(b, file.path(d, paste0("k", k, "_output"), paste0("k", k, "_annotations.bed")),
                quote = FALSE, sep = "\t", row.names = FALSE, col.names = FALSE)
  }
  expect_equal(finemap_enrichment(mk_fm(), d, ref, verbose = FALSE)$enrichment, res$enrichment)
  unlink(d, recursive = TRUE)
})

test_that("read_topic_beds reads the get_annot_beds() files or rebuilds them", {
  nP <- 60
  pn <- paste0("chr1:", seq(1000, by = 1000, length.out = nP), "-",
               seq(1500, by = 1000, length.out = nP))
  Pmat <- matrix(0, nP, 3, dimnames = list(pn, paste0("k", 1:3)))
  Pmat[1:20, 1] <- 1; Pmat[15:40, 2] <- 1; Pmat[41:60, 3] <- 1
  Fmat <- matrix(runif(nP * 3), nP, 3, dimnames = list(pn, NULL))
  tr <- list(Fmat = Fmat, Pmat = Pmat)
  d <- file.path(tempdir(), "rtb"); unlink(d, recursive = TRUE)
  get_annot_beds(tr, d)
  from_files <- read_topic_beds(d)
  from_model <- read_topic_beds(topic_res = tr)
  expect_named(from_files, c("k1", "k2", "k3"))
  expect_equal(from_files, from_model)
  expect_equal(nrow(from_files$k2), 26)
  expect_equal(from_files$k1$start[1], 1000)
  unlink(d, recursive = TRUE)
  expect_error(read_topic_beds(), "give ldsc_res_dir or topic_res")
})

test_that("read_finemap_reference reads bim, frq and HapMap3 weight files", {
  skip_if_not_installed("data.table")
  skip_if_not_installed("R.utils")
  ref <- mk_ref()
  d <- file.path(tempdir(), "fm_ref"); unlink(d, recursive = TRUE)
  for (sub in c("plink", "frq", "w")) dir.create(file.path(d, sub), recursive = TRUE)
  for (c in 1:2) {
    s <- ref$snps[ref$snps$chr == c, ]
    write.table(data.frame(s$chr, s$snp, 0, s$bp, "A", "G"),
                file.path(d, "plink", paste0("ref.", c, ".bim")),
                quote = FALSE, sep = "\t", row.names = FALSE, col.names = FALSE)
    write.table(data.frame(CHR = s$chr, SNP = s$snp, A1 = "A", A2 = "G", MAF = s$maf, NCHROBS = 978),
                file.path(d, "frq", paste0("ref.", c, ".frq")),
                quote = FALSE, sep = " ", row.names = FALSE)
    h <- s[seq(1, nrow(s), by = 10), ]
    gz <- gzfile(file.path(d, "w", paste0("w.", c, ".l2.ldscore.gz")), "w")
    write.table(data.frame(CHR = h$chr, SNP = h$snp, BP = h$bp, L2 = 1),
                gz, quote = FALSE, sep = "\t", row.names = FALSE)
    close(gz)
  }
  r <- read_finemap_reference(onekg_path = file.path(d, "plink", "ref."),
                              frqfile_pref = file.path(d, "frq", "ref."),
                              weights_pref = file.path(d, "w", "w."),
                              chrs = 1:2, n_blocks = 8, verbose = FALSE)
  expect_equal(r$blocks, ref$blocks)
  expect_equal(r$snps$maf, ref$snps$maf)
  expect_equal(r$snps$snp, ref$snps$snp)
  unlink(d, recursive = TRUE)
})
