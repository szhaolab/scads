#' Fine-Mapped Topic Enrichment
#'
#' An alternative to the S-LDSC topic enrichments, computed from statistical
#' fine-mapping of the GWAS (for example SuSiE). The enrichment of topic `k` is
#' the share of the fine-mapped posterior inclusion probability (PIP) mass that
#' falls in the topic's peaks, relative to the share expected by chance at the
#' same loci and allele frequencies, `e_k = share_k / chance_k`. It enters the
#' cell score, its test, the rank FDR and the heterogeneity test exactly as the
#' S-LDSC enrichment does; [select_enrichment()] chooses between the two for an
#' analysis.
#'
#' @section Variants:
#' `finemap` has one row per variant and fine-mapped locus (or run). A variant
#' fine-mapped more than once keeps its largest PIP, and variants with PIP below
#' `min_pip` (default 0.001, the input threshold of SCAVENGE) are dropped.
#' Positions must be on the genome build of the topic annotations; without
#' positions in `finemap` they are taken from `reference` by rsID, and variants
#' not found there are dropped. Each variant's minor allele frequency (MAF) is
#' taken from `reference` by rsID (by position when `finemap` has no rsIDs);
#' a variant without a MAF still counts in the PIP shares but not in the
#' frequency matching.
#'
#' @section Share:
#' `share_k = sum_j pip_j 1[j in topic k] / sum_j pip_j`. A variant at position
#' `bp` is in a topic when `start < bp <= end` for one of the topic's BED
#' intervals (0-based, half-open, as `make_annot.py` reads them for S-LDSC).
#'
#' @section Chance share:
#' Locus- and frequency-matched. Variants are grouped into loci by the `locus`
#' column of `finemap` or, without it, by clustering at gaps larger than
#' `locus_gap` (500 kb). A locus's window is the reference SNPs within `window`
#' (250 kb) of its fine-mapped variants. The window SNPs are stratified into the
#' MAF bins `maf_breaks` (7 bins), the share of window SNPs in topic `k` is
#' computed within each bin, and the locus's chance share is the average of the
#' bin shares weighted by the locus's PIP mass in each bin. A bin with no window
#' SNPs uses the window's common SNPs (MAF >= `common_maf`), and so does a locus
#' none of whose variants has a MAF. `chance_k` is the average of the locus
#' chance shares weighted by each locus's total PIP mass.
#'
#' @section Covariance:
#' `Sigma` is the delete-one-block jackknife covariance of `share / chance` over
#' the `reference` blocks: by default 200 contiguous blocks with equal numbers of
#' HapMap3 regression SNPs (see [read_finemap_reference()]). Deleting block `b`
#' removes its variants from the PIP shares; the chance shares are held fixed.
#'
#' @section Topics without chance share:
#' A topic whose peaks contain none of the reference SNPs in the locus windows
#' (chance share 0) has no defined enrichment.
#' Its enrichment is set to 1 with zero variance (equivalent to flooring it in the
#' score) and a warning names it; `topic_table$informative` is `FALSE`.
#'
#' @param finemap Data frame of fine-mapped variants with columns for the rsID,
#'   PIP and, optionally, chromosome, position and locus id. Recognised column
#'   names (first match wins): rsID `snp`, `rsid`, `SNP`, `RSID`; PIP `pip`,
#'   `susie_pip`, `PIP`; chromosome `chr`, `CHR`, `chrom`, `chromosome`;
#'   position `pos`, `bp`, `BP`, `POS`, `position`; locus `locus_id`, `locus`,
#'   `region`. Use `cols` for other names. For a `susieR` fit of one locus,
#'   `data.frame(snp = names(fit$pip), pip = fit$pip, chr = ..., pos = ...,
#'   locus = ...)`.
#' @param topic_beds The topic annotations: a list with one BED-like data frame
#'   (chromosome, start, end in the first three columns; 0-based starts) or
#'   `GRanges` per topic, in topic order, as returned by [read_topic_beds()];
#'   or the directory holding `k<k>_output/k<k>_annotations.bed`, the files
#'   [get_annot_beds()] writes for S-LDSC.
#' @param reference Reference panel: the list returned by
#'   [read_finemap_reference()] (1000 Genomes files) or [finemap_reference()]
#'   (tables already in memory).
#' @param min_pip Minimum PIP. Default 0.001.
#' @param window Half-width of a locus's window, in bp. Default 250,000.
#' @param locus_gap Gap, in bp, that separates loci when `finemap` has no locus
#'   column. Default 500,000.
#' @param maf_breaks Break points of the MAF bins. Default
#'   `c(0, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5)`, 7 bins.
#' @param common_maf MAF threshold of the common SNPs used when a bin is empty.
#'   Default 0.05.
#' @param cols Optional named character vector mapping `snp`, `pip`, `chr`,
#'   `pos`, `locus` to column names of `finemap`, e.g.
#'   `c(pip = "PIP_L5", locus = "region_id")`.
#' @param verbose Print a summary. Default `TRUE`.
#' @return A list with
#'   - `enrichment`: length-K fine-mapped topic enrichments
#'   - `Sigma`: `K x K` jackknife covariance of `enrichment`
#'   - `se`: `sqrt(diag(Sigma))`
#'   - `share`, `chance`: the PIP shares and chance shares
#'   - `topic_table`: one row per topic with `topic`, `enrichment`, `se`,
#'     `share`, `chance`, `pip_in_topic` and `informative`
#'   - `n_variants`, `n_loci`, `total_pip`, `pct_maf_matched`: variants and loci
#'     used, their total PIP and the percentage of variants with a reference MAF
#'   - `loci`: one row per locus with `locus`, `chr`, `start`, `end` (window),
#'     `n_variants`, `pip_mass` and `n_window_snps`
#'   - `locus_chance`: `n_loci x K` matrix of the loci's chance shares
#'   - `variants`: the variants used, with `snp`, `chr`, `bp`, `pip`, `locus`,
#'     `maf` and jackknife `block`
#'   - `E_blocks`: `n_blocks x K` delete-one-block enrichments
#'   - `n_blocks`, `settings`
#' @seealso [read_finemap_reference()], [read_topic_beds()],
#'   [select_enrichment()], [score_cells()]
#' @examples
#' # A toy reference: 2 chromosomes, a SNP every kb, and 2 topics
#' snps <- data.frame(chr = rep(1:2, each = 2000), snp = paste0("rs", 1:4000),
#'                    bp = rep(seq(1000, 2e6, by = 1000), 2),
#'                    maf = rep(c(0.02, 0.15, 0.35), length.out = 4000))
#' ref <- finemap_reference(snps, hm3 = snps[seq(1, 4000, by = 10), ], n_blocks = 10)
#' beds <- list(k1 = data.frame(chr = "chr1", start = 0, end = 3e5),
#'              k2 = data.frame(chr = "chr2", start = 6e5, end = 8e5))
#' fm <- data.frame(snp = paste0("rs", c(100, 101, 2100, 2101, 2700)),
#'                  pip = c(0.6, 0.3, 0.5, 0.4, 0.2))
#' res <- finemap_enrichment(fm, beds, ref)
#' res$topic_table
#' @export
finemap_enrichment <- function(finemap, topic_beds, reference,
                               min_pip = 0.001, window = 2.5e5, locus_gap = 5e5,
                               maf_breaks = c(0, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5),
                               common_maf = 0.05, cols = NULL, verbose = TRUE) {
  ref  <- .check_fm_reference(reference)
  beds <- .standardize_beds(topic_beds)
  K <- length(beds)
  tnames <- names(beds)
  bed_ir <- lapply(beds, .bed_ranges)

  # --- variants: largest PIP per variant, PIP threshold, positions, MAF ---
  fm <- .standardize_finemap(finemap, cols)
  has_rsid <- !is.null(fm$snp)
  key <- if (has_rsid) fm$snp else paste(fm$chr, fm$bp, sep = ":")
  o <- order(-fm$pip)
  fm <- fm[o, , drop = FALSE]; key <- key[o]
  fm <- fm[!duplicated(key), , drop = FALSE]
  fm <- fm[!is.na(fm$pip) & fm$pip >= min_pip, , drop = FALSE]
  if (is.null(fm$chr) || is.null(fm$bp)) {
    i <- match(fm$snp, ref$snps$snp)
    if (anyNA(i))
      message(sum(is.na(i)), " fine-mapped variant(s) not in the reference and ",
              "without a position were dropped")
    fm <- fm[!is.na(i), , drop = FALSE]
    i <- i[!is.na(i)]
    fm$chr <- ref$snps$chr[i]
    fm$bp  <- ref$snps$bp[i]
  }
  fm$chr <- .chr_int(fm$chr)
  fm$bp  <- as.numeric(fm$bp)
  bad <- is.na(fm$chr) | is.na(fm$bp)
  if (any(bad)) {
    message(sum(bad), " fine-mapped variant(s) without an autosomal position were dropped")
    fm <- fm[!bad, , drop = FALSE]
  }
  if (nrow(fm) < 2) stop("fewer than two fine-mapped variants with PIP >= ", min_pip)
  im <- if (has_rsid) match(fm$snp, ref$snps$snp) else
    match(paste(fm$chr, fm$bp), paste(ref$snps$chr, ref$snps$bp))
  fm$maf  <- ref$snps$maf[im]
  fm$mbin <- findInterval(fm$maf, maf_breaks, rightmost.closed = TRUE)

  # --- loci: the given ids (split by chromosome if needed), or gaps > locus_gap ---
  if (is.null(fm$locus) || all(is.na(fm$locus))) {
    fm <- fm[order(fm$chr, fm$bp), , drop = FALSE]
    fm$locus <- cumsum(c(TRUE, diff(fm$bp) > locus_gap | diff(fm$chr) != 0))
  } else {
    if (anyNA(fm$locus)) stop("the locus column of finemap has missing values")
    nchr <- tapply(fm$chr, fm$locus, function(x) length(unique(x)))
    if (any(nchr > 1)) {
      warning(sum(nchr > 1), " locus id(s) span more than one chromosome; ",
              "each chromosome is treated as its own locus", call. = FALSE)
      fm$locus <- paste0(fm$locus, "_chr", fm$chr)
    }
  }

  # --- jackknife blocks and topic membership of the variants ---
  blk <- ref$blocks
  nb <- nrow(blk)
  fm$block <- pmax(findInterval(fm$chr * 1e9 + fm$bp, blk$chr * 1e9 + blk$bp), 1L)
  INK <- .in_topics(fm$chr, fm$bp, bed_ir)

  # --- PIP shares and their delete-one-block values ---
  pip <- fm$pip
  tot <- sum(pip)
  inmass <- colSums(pip * INK)
  share <- inmass / tot
  totb <- numeric(nb)
  tb <- tapply(pip, fm$block, sum)
  totb[as.integer(names(tb))] <- tb
  inb <- matrix(0, nb, K)
  ib <- rowsum(pip * INK, fm$block)
  inb[as.integer(rownames(ib)), ] <- ib
  if (any(tot - totb <= tot * 1e-12))
    stop("all fine-mapped PIP mass lies in one jackknife block; ",
         "the covariance cannot be estimated")
  share_blocks <- sweep(-inb, 2, inmass, "+") / (tot - totb)

  # --- locus- and frequency-matched chance share ---
  lid <- split(seq_len(nrow(fm)), fm$locus)
  nl <- length(lid)
  snps <- ref$snps
  chr_rows <- split(seq_len(nrow(snps)), snps$chr)
  loci <- data.frame(locus = names(lid), chr = NA_integer_, start = NA_real_,
                     end = NA_real_, n_variants = lengths(lid), pip_mass = NA_real_,
                     n_window_snps = 0L, stringsAsFactors = FALSE)
  loc_ch <- matrix(NA_real_, nl, K, dimnames = list(names(lid), tnames))
  for (l in seq_len(nl)) {
    ii <- lid[[l]]
    cl <- fm$chr[ii[1]]
    lo <- min(fm$bp[ii]) - window
    hi <- max(fm$bp[ii]) + window
    loci$chr[l] <- cl; loci$start[l] <- lo; loci$end[l] <- hi
    loci$pip_mass[l] <- sum(pip[ii])
    rows <- chr_rows[[as.character(cl)]]
    if (is.null(rows)) next
    bpc <- snps$bp[rows]
    a <- findInterval(lo, bpc, left.open = TRUE) + 1L
    b <- findInterval(hi, bpc)
    if (b < a) next
    w <- rows[a:b]
    loci$n_window_snps[l] <- length(w)
    IN <- .in_topics(snps$chr[w], snps$bp[w], bed_ir)
    wmaf <- snps$maf[w]
    wbin <- findInterval(wmaf, maf_breaks, rightmost.closed = TRUE)
    common <- !is.na(wmaf) & wmaf >= common_maf
    fallback <- if (any(common)) common else rep(TRUE, length(w))
    pm <- tapply(pip[ii], fm$mbin[ii], sum)
    pm <- pm[!is.na(pm)]
    loc_ch[l, ] <- if (!length(pm)) colMeans(IN[fallback, , drop = FALSE]) else {
      vals <- vapply(names(pm), function(bn) {
        sel <- !is.na(wbin) & wbin == as.integer(bn)
        if (!any(sel)) sel <- fallback
        colMeans(IN[sel, , drop = FALSE])
      }, numeric(K))
      as.vector(matrix(vals, nrow = K) %*% as.numeric(pm)) / sum(pm)
    }
  }
  ok <- stats::complete.cases(loc_ch)
  if (!any(ok)) stop("no locus window contains reference SNPs; check that the ",
                     "reference and the fine-mapped positions use the same build")
  if (any(!ok))
    warning(sum(!ok), " locus window(s) without reference SNPs are left out of ",
            "the chance share", call. = FALSE)
  chance <- colSums(loc_ch[ok, , drop = FALSE] * loci$pip_mass[ok]) / sum(loci$pip_mass[ok])

  # --- enrichment and its jackknife covariance (chance held fixed) ---
  enrichment <- share / chance
  E_blocks <- sweep(share_blocks, 2, chance, "/")
  Ec <- sweep(E_blocks, 2, colMeans(E_blocks))
  Sigma <- ((nb - 1) / nb) * crossprod(Ec)
  informative <- is.finite(chance) & chance > 0
  if (any(!informative)) {
    warning(sum(!informative), " topic(s) contain none of the reference SNPs in the ",
            "locus windows (chance share 0): ", paste(tnames[!informative], collapse = ", "),
            "; their enrichment is set to 1 with zero variance", call. = FALSE)
    enrichment[!informative] <- 1
    E_blocks[, !informative] <- 1
    Sigma[!informative, ] <- 0
    Sigma[, !informative] <- 0
  }
  names(enrichment) <- names(share) <- names(chance) <- tnames
  dimnames(Sigma) <- list(tnames, tnames)
  colnames(E_blocks) <- tnames
  se <- sqrt(diag(Sigma))

  topic_table <- data.frame(topic = tnames, enrichment = enrichment, se = se,
                            share = share, chance = chance, pip_in_topic = inmass,
                            informative = informative, row.names = NULL,
                            stringsAsFactors = FALSE)
  pct_maf <- 100 * mean(!is.na(fm$mbin))
  if (verbose) {
    cat(sprintf(paste0("Fine-mapped topic enrichment: %d variants (PIP >= %g) in %d loci, ",
                       "total PIP %.1f; MAF matched for %.1f%% of variants; %d jackknife blocks\n"),
                nrow(fm), min_pip, nl, tot, pct_maf, nb))
  }
  rownames(fm) <- NULL
  list(enrichment = enrichment, Sigma = Sigma, se = se, share = share, chance = chance,
       topic_table = topic_table,
       n_variants = nrow(fm), n_loci = nl, total_pip = tot, pct_maf_matched = pct_maf,
       loci = loci, locus_chance = loc_ch,
       variants = fm[, intersect(c("snp", "chr", "bp", "pip", "locus", "maf", "block"),
                                 names(fm)), drop = FALSE],
       E_blocks = E_blocks, n_blocks = nb,
       settings = list(min_pip = min_pip, window = window, locus_gap = locus_gap,
                       maf_breaks = maf_breaks, common_maf = common_maf))
}


#' Reference Panel for the Fine-Mapped Topic Enrichment
#'
#' `finemap_reference()` builds the reference used by [finemap_enrichment()] from
#' tables already in memory; `read_finemap_reference()` reads it from the
#' standard 1000 Genomes EUR files distributed with S-LDSC (Zenodo record
#' 10515792, hg19): PLINK `.bim` files for SNP positions, `.frq` files for MAF,
#' and the HapMap3 regression weights (`weights.hm3_noMHC.<chr>.l2.ldscore.gz`)
#' for the jackknife blocks.
#'
#' The jackknife blocks are `n_blocks` contiguous blocks with equal numbers of
#' HapMap3 regression SNPs, the SNPs S-LDSC regresses on; a block is defined by
#' the position of its first SNP and extends to the next block's first SNP.
#'
#' @param snps Data frame of reference SNPs with chromosome (`chr` or `CHR`),
#'   rsID (`snp`, `rsid` or `SNP`), position (`bp`, `pos` or `BP`) and minor allele
#'   frequency (`maf` or `MAF`).
#' @param hm3 Data frame with chromosome (`chr` or `CHR`) and position (`bp`,
#'   `pos` or `BP`) of the regression SNPs that define the jackknife blocks.
#' @param n_blocks Number of jackknife blocks. Default 200, as S-LDSC.
#' @param ldscore_dir Directory of the extracted S-LDSC reference data (the layout
#'   in `vignette("QuickStart")`); used to build the three default prefixes.
#' @param onekg_path Prefix of the PLINK files, as in [scads()]
#'   (`<onekg_path><chr>.bim`).
#' @param frqfile_pref Prefix of the PLINK frequency files, as in [scads()]
#'   (`<frqfile_pref><chr>.frq`).
#' @param weights_pref Prefix of the HapMap3 regression weights, as in [scads()]
#'   (`<weights_pref><chr>.l2.ldscore.gz`).
#' @param chrs Chromosomes to read. Default `1:22`.
#' @param verbose Print progress. Default `TRUE`.
#' @return A list of class `scads_fm_reference` with `snps` (data frame `chr`,
#'   `snp`, `bp`, `maf`, sorted by position) and `blocks` (data frame `block`,
#'   `chr`, `bp`: the first regression SNP of each block).
#' @seealso [finemap_enrichment()]
#' @examples
#' snps <- data.frame(chr = 1, snp = paste0("rs", 1:1000), bp = 1:1000 * 1000,
#'                    maf = 0.2)
#' ref <- finemap_reference(snps, hm3 = snps[seq(1, 1000, by = 5), ], n_blocks = 4)
#' ref$blocks
#' \dontrun{
#' ref <- read_finemap_reference(ldscore_dir = "~/LDSCORE")
#' }
#' @export
finemap_reference <- function(snps, hm3, n_blocks = 200) {
  s <- .pick_cols(snps, list(chr = c("chr", "CHR"), snp = c("snp", "rsid", "SNP"),
                             bp = c("bp", "pos", "BP"), maf = c("maf", "MAF")), "snps")
  s$chr <- .chr_int(s$chr)
  s$bp  <- as.numeric(s$bp)
  s$maf <- as.numeric(s$maf)
  s <- s[!is.na(s$chr) & !is.na(s$bp), , drop = FALSE]
  s <- s[order(s$chr, s$bp), , drop = FALSE]
  rownames(s) <- NULL
  w <- .pick_cols(hm3, list(chr = c("chr", "CHR"), bp = c("bp", "pos", "BP")), "hm3")
  w$chr <- .chr_int(w$chr)
  w$bp  <- as.numeric(w$bp)
  w <- w[!is.na(w$chr) & !is.na(w$bp), , drop = FALSE]
  w <- w[order(w$chr, w$bp), , drop = FALSE]
  N <- nrow(w)
  if (N < n_blocks) stop("hm3 has fewer SNPs (", N, ") than n_blocks (", n_blocks, ")")
  # equal numbers of regression SNPs per block, as sig_feasibility.R
  b <- ceiling(seq_len(N) / (N / n_blocks))
  first <- !duplicated(b)
  blocks <- data.frame(block = b[first], chr = w$chr[first], bp = w$bp[first])
  structure(list(snps = s, blocks = blocks), class = "scads_fm_reference")
}

#' @rdname finemap_reference
#' @export
read_finemap_reference <- function(ldscore_dir = NULL,
                                   onekg_path = file.path(ldscore_dir, "1000G_EUR_Phase3_plink",
                                                          "1000G.EUR.QC."),
                                   frqfile_pref = file.path(ldscore_dir, "1000G_Phase3_frq",
                                                            "1000G.EUR.QC."),
                                   weights_pref = file.path(ldscore_dir,
                                                            "1000G_Phase3_weights_hm3_no_MHC",
                                                            "weights.hm3_noMHC."),
                                   chrs = 1:22, n_blocks = 200, verbose = TRUE) {
  if (!requireNamespace("data.table", quietly = TRUE))
    stop("data.table is required for read_finemap_reference()")
  if (!length(onekg_path) || !length(frqfile_pref) || !length(weights_pref))
    stop("give ldscore_dir, or all of onekg_path, frqfile_pref and weights_pref")
  fread <- data.table::fread
  snps <- data.table::rbindlist(lapply(chrs, function(c) {
    b <- fread(paste0(onekg_path, c, ".bim"), header = FALSE, select = c(1, 2, 4),
               col.names = c("chr", "snp", "bp"), showProgress = FALSE)
    q <- fread(paste0(frqfile_pref, c, ".frq"), select = c("SNP", "MAF"),
               showProgress = FALSE)
    maf <- if (identical(b$snp, q$SNP)) q$MAF else q$MAF[match(b$snp, q$SNP)]
    if (verbose) { cat("chr", c, "\r", sep = ""); utils::flush.console() }
    data.table::data.table(chr = b$chr, snp = b$snp, bp = b$bp, maf = maf)
  }))
  hm3 <- data.table::rbindlist(lapply(chrs, function(c)
    fread(paste0(weights_pref, c, ".l2.ldscore.gz"), select = c("CHR", "BP"),
          showProgress = FALSE)))
  if (verbose) cat(sprintf("Reference: %d SNPs; %d HapMap3 regression SNPs in %d blocks\n",
                           nrow(snps), nrow(hm3), n_blocks))
  finemap_reference(snps, hm3, n_blocks = n_blocks)
}


#' Topic Annotation Regions as BED Data Frames
#'
#' Returns the per-topic annotation regions SCADS uses for S-LDSC, one BED data
#' frame per topic, for [finemap_enrichment()]. They are read from the
#' `k<k>_output/k<k>_annotations.bed` files that [get_annot_beds()] writes, or,
#' with `topic_res`, rebuilt from the topic model in the same way (the peaks with
#' `Pmat >= cutoff`).
#'
#' @param ldsc_res_dir Directory holding `k<k>_output/` for each topic (the
#'   `outdir` of [scads()]).
#' @param nTopics Number of topics. Detected from the `k<k>_output` directories
#'   when `NULL`.
#' @param topic_res Topic-model results with `Pmat` (and `Fmat`), as returned by
#'   [run_fastTopics()]; used when `ldsc_res_dir` is `NULL`.
#' @param cutoff Cutoff on `Pmat` for a peak to be in a topic, as
#'   [get_annot_beds()]. Default 0.9.
#' @return A named list (`k1`, `k2`, ...) of data frames with columns `chr`,
#'   `start`, `end`.
#' @seealso [finemap_enrichment()], [get_annot_beds()]
#' @export
read_topic_beds <- function(ldsc_res_dir = NULL, nTopics = NULL, topic_res = NULL,
                            cutoff = 0.9) {
  if (!is.null(ldsc_res_dir)) {
    if (!dir.exists(ldsc_res_dir)) stop("ldsc_res_dir does not exist: ", ldsc_res_dir)
    if (is.null(nTopics)) {
      d <- list.files(ldsc_res_dir, pattern = "^k[0-9]+_output$")
      if (!length(d)) stop("no k<k>_output directories in ", ldsc_res_dir)
      nTopics <- max(as.integer(sub("^k([0-9]+)_output$", "\\1", d)))
    }
    out <- lapply(seq_len(nTopics), function(k) {
      f <- file.path(ldsc_res_dir, paste0("k", k, "_output"), paste0("k", k, "_annotations.bed"))
      if (!file.exists(f) || file.size(f) == 0) {
        warning("no annotation regions for topic k", k, " (", f, ")", call. = FALSE)
        return(data.frame(chr = character(0), start = numeric(0), end = numeric(0)))
      }
      nc <- length(strsplit(readLines(f, n = 1), "\t")[[1]])
      b <- utils::read.table(f, header = FALSE, sep = "\t", stringsAsFactors = FALSE,
                             colClasses = c("character", "numeric", "numeric",
                                            rep("NULL", max(0, nc - 3))),
                             comment.char = "")
      stats::setNames(b, c("chr", "start", "end"))
    })
  } else if (!is.null(topic_res)) {
    P <- topic_res$Pmat
    if (is.null(P)) stop("topic_res must contain 'Pmat'")
    rn <- rownames(if (!is.null(topic_res$Fmat)) topic_res$Fmat else P)
    if (is.null(rn)) stop("Row names must contain peak ranges")
    bed <- parse_peak_ranges(rn)
    out <- lapply(seq_len(ncol(P)), function(k) {
      b <- bed[as.numeric(P[, k]) >= cutoff, , drop = FALSE]
      rownames(b) <- NULL
      stats::setNames(b, c("chr", "start", "end"))
    })
  } else {
    stop("give ldsc_res_dir or topic_res")
  }
  names(out) <- paste0("k", seq_along(out))
  out
}


#' Score Cells from Topic Enrichments
#'
#' The SCADS cell score, its test and BH-adjusted FDR from the cell topic weights
#' and any vector of topic enrichments with its covariance, S-LDSC or
#' fine-mapped. The computation is that of [get_cs()]: topics flagged in `small`
#' or with negative enrichment are floored to `e_k = 1` and contribute no variance,
#' `cs_i = sum_k w_ik e_k`, and `z_i = (cs_i - 1) / sqrt(var_i)`.
#'
#' @param W `I x K` matrix of cell topic weights, rows summing to one
#'   (`w_ik` proportional to `l_ik` times the number of peaks in topic `k`; the
#'   `cs_dat$W` of [get_cs()]).
#' @param enrichment Length-K vector of topic enrichments.
#' @param Sigma `K x K` covariance of `enrichment`.
#' @param small Logical length-K vector of topics floored for annotation size
#'   (see [get_cs()]). Default none.
#' @param alternative `"greater"` (default, one-sided test of enrichment) or
#'   `"two.sided"`.
#' @return A data frame with one row per cell: `cs`, `z_cell`, `p_cell` (`NA`
#'   where the variance is zero), `fdr_cell` (BH over all cells) and `var_cell`,
#'   the variance of `cs`.
#' @seealso [select_enrichment()], [get_cs()]
#' @export
score_cells <- function(W, enrichment, Sigma, small = NULL,
                        alternative = c("greater", "two.sided")) {
  alternative <- match.arg(alternative)
  enrichment <- as.numeric(enrichment)
  K <- length(enrichment)
  W <- as.matrix(W)
  if (ncol(W) != K) stop("W must have ", K, " columns, one per topic")
  if (!is.matrix(Sigma) || any(dim(Sigma) != c(K, K)))
    stop("Sigma must be a ", K, " x ", K, " matrix")
  if (is.null(small)) small <- rep(FALSE, K)
  if (length(small) != K) stop("small must have length ", K)
  drop <- small | enrichment < 0
  ef <- ifelse(drop, 1, enrichment)
  Sf <- Sigma; Sf[drop, ] <- 0; Sf[, drop] <- 0
  cs <- as.vector(W %*% ef)
  v  <- rowSums((W %*% Sf) * W)
  z  <- (cs - 1) / sqrt(v)
  p  <- rep(NA_real_, length(z))
  ok <- is.finite(z)
  p[ok] <- if (alternative == "two.sided") 2 * stats::pnorm(-abs(z[ok])) else
    stats::pnorm(z[ok], lower.tail = FALSE)
  data.frame(cs = cs, z_cell = z, p_cell = p, fdr_cell = stats::p.adjust(p, "BH"),
             var_cell = v, row.names = rownames(W))
}


#' Choose Between the S-LDSC and the Fine-Mapped Topic Enrichments
#'
#' Applies the selection rule of the SCADS paper to one analysis: the S-LDSC topic
#' enrichments are used unless their cell ranking is unreliable and the
#' fine-mapped enrichments ([finemap_enrichment()]) rank the cells more reliably.
#'
#' @section The rule (as used in the SCADS paper):
#' For each version, with its own enrichments, its own covariance and its own
#' significant cells (one-sided BH < `alpha` against a score of 1), the
#' resolvable-error rank FDR at the top 10% of significant cells is computed with
#' [rank_fdr()] (`n_draws` draws, seed `seed`), with the annotation-size floor of
#' [get_cs()] applied to both. A rank FDR needs at least `min_cells` (default
#' 20) significant cells, so that the top 10% holds at least two cells; with
#' fewer it is not defined. The fine-mapped version is used only if
#' - S-LDSC calls at least `min_cells` significant cells and its rank FDR is
#'   above `gate` (default 0.1), **and**
#' - the fine-mapped version calls at least `min_cells` significant cells and its
#'   rank FDR is strictly lower than the S-LDSC rank FDR;
#'
#' otherwise S-LDSC is used. In particular, S-LDSC is kept when it calls fewer
#' than `min_cells` cells: the rule repairs an unreliable ranking of the top
#' cells, it does not add detections. S-LDSC remains the default because it uses
#' the whole genome rather than the fine-mapped loci; the fine-mapped version is
#' the fallback when S-LDSC cannot separate the topics that compete for the top
#' cells.
#'
#' @section Downstream:
#' `enrichment` and `Sigma` of the result are those of the chosen version, ready
#' for [cell_type_heterogeneity()] and [rank_fdr()]; `cells` holds its cell
#' scores ([score_cells()]) and `rank_fdr` the full [rank_fdr()] output of both
#' versions.
#'
#' @param sldsc The S-LDSC version: a [get_cs()] result (enrichments from
#'   `ldsc_res_table`, `Sigma_used`, the size floor and the cell weights
#'   `cs_dat$W`), or a list with `enrichment`, `Sigma` and optionally `small`.
#' @param finemap The fine-mapped version: a [finemap_enrichment()] result, or a
#'   list with `enrichment` and `Sigma`.
#' @param W Optional `I x K` cell topic weights. By default built from
#'   `topic_res`, or taken from `sldsc$cs_dat$W`.
#' @param topic_res Optional topic-model results (`Pmat`, `Lmat`) to build `W`.
#' @param small Optional logical length-K vector of topics floored for annotation
#'   size, applied to both versions. By default taken from `sldsc` (a [get_cs()]
#'   result's floored small topics, or `sldsc$small`); otherwise none.
#' @param gate S-LDSC rank FDR at or below which S-LDSC is always kept. Default 0.1.
#' @param min_cells Minimum number of significant cells for a version's rank FDR
#'   to count. Default 20 (two cells in the top 10%).
#' @param alpha BH level defining the significant cells. Default 0.05.
#' @param n_draws Number of enrichment draws for each rank FDR. Default 5000.
#' @param seed Random seed for the rank FDR draws. Default 1.
#' @param alternative Test used for the returned `cells` of the chosen version:
#'   `"greater"` (default) or `"two.sided"`. The rank FDRs always use the
#'   one-sided significant cells.
#' @param verbose Print the decision. Default `TRUE`.
#' @return A list with
#'   - `version`: `"sldsc"` or `"finemap"`, the version chosen
#'   - `reason`: the rule's reason, in words
#'   - `fdr_top10`: named rank FDRs at the top 10% (`sldsc`, `finemap`); `NA`
#'     for a version with fewer than `min_cells` significant cells
#'   - `n_sig`: named numbers of significant cells of the two versions
#'   - `gate`, `min_cells`
#'   - `enrichment`, `Sigma`: the chosen version's raw (unfloored) enrichments and
#'     covariance
#'   - `small`: the size floor used
#'   - `cells`: the chosen version's cell scores, as [score_cells()]
#'   - `rank_fdr`: list of the [rank_fdr()] results, `sldsc` and `finemap`
#'   - `W`: the cell topic weights
#' @seealso [finemap_enrichment()], [rank_fdr()], [score_cells()],
#'   [cell_type_heterogeneity()]
#' @export
select_enrichment <- function(sldsc, finemap, W = NULL, topic_res = NULL, small = NULL,
                              gate = 0.1, min_cells = 20, alpha = 0.05, n_draws = 5000,
                              seed = 1,
                              alternative = c("greater", "two.sided"), verbose = TRUE) {
  alternative <- match.arg(alternative)
  s <- .enrichment_version(sldsc, "sldsc")
  f <- .enrichment_version(finemap, "finemap")
  K <- length(s$enrichment)
  if (length(f$enrichment) != K)
    stop("sldsc and finemap have different numbers of topics (", K, " and ",
         length(f$enrichment), ")")
  if (is.null(W)) W <- if (!is.null(topic_res)) .topic_weights(topic_res) else s$W
  if (is.null(W)) stop("give W or topic_res (or a get_cs() result as sldsc)")
  W <- as.matrix(W)
  if (is.null(small)) small <- if (!is.null(s$small)) s$small else rep(FALSE, K)
  small <- as.logical(small)

  rf <- list(
    sldsc   = rank_fdr(W, s$enrichment, s$Sigma, small = small, alpha = alpha,
                       n_draws = n_draws, seed = seed),
    finemap = rank_fdr(W, f$enrichment, f$Sigma, small = small, alpha = alpha,
                       n_draws = n_draws, seed = seed))
  nsig <- c(sldsc = rf$sldsc$n_sig, finemap = rf$finemap$n_sig)
  top10 <- vapply(rf, function(r)
    if (r$n_sig < min_cells || is.na(r$fdr_top10)) NA_real_ else r$fdr_top10, 0)
  ch <- .choose_enrichment(top10[["sldsc"]], top10[["finemap"]], gate,
                           nsig[["sldsc"]], nsig[["finemap"]], min_cells)
  v <- if (ch$use_finemap) f else s
  version <- if (ch$use_finemap) "finemap" else "sldsc"
  if (verbose)
    cat(sprintf(paste0("Rank FDR at the top 10%% of significant cells: S-LDSC %.3f (%d cells), ",
                       "fine-mapped %.3f (%d cells)\nUsing the %s enrichments: %s\n"),
                top10[["sldsc"]], nsig[["sldsc"]], top10[["finemap"]], nsig[["finemap"]],
                if (ch$use_finemap) "fine-mapped" else "S-LDSC", ch$reason))
  list(version = version, reason = ch$reason, fdr_top10 = top10,
       n_sig = nsig, gate = gate, min_cells = min_cells,
       enrichment = v$enrichment, Sigma = v$Sigma, small = small,
       cells = score_cells(W, v$enrichment, v$Sigma, small = small,
                           alternative = alternative),
       rank_fdr = rf, W = W)
}


## ---- internal helpers ---------------------------------------------------------

# The selection rule on the two rank FDRs and numbers of significant cells (a rank FDR
# with fewer than min_cells significant cells is not defined: NA).
.choose_enrichment <- function(fdr_sldsc, fdr_finemap, gate, n_sldsc = Inf, n_finemap = Inf,
                               min_cells = 20) {
  if (n_sldsc < min_cells || is.na(fdr_sldsc)) {
    list(use_finemap = FALSE, reason = sprintf(
      "S-LDSC calls %s significant cells, fewer than %g, so its rank FDR is not defined",
      format(n_sldsc), min_cells))
  } else if (!(fdr_sldsc > gate)) {
    list(use_finemap = FALSE, reason = sprintf(
      "the S-LDSC rank FDR (%.3f) is not above the gate (%g)", fdr_sldsc, gate))
  } else if (n_finemap < min_cells || is.na(fdr_finemap)) {
    list(use_finemap = FALSE, reason = sprintf(
      "the S-LDSC rank FDR (%.3f) is above the gate (%g) but the fine-mapped version calls %s significant cells, fewer than %g",
      fdr_sldsc, gate, format(n_finemap), min_cells))
  } else if (fdr_finemap < fdr_sldsc) {
    list(use_finemap = TRUE, reason = sprintf(
      "the S-LDSC rank FDR (%.3f) is above the gate (%g) and the fine-mapped rank FDR (%.3f) is lower",
      fdr_sldsc, gate, fdr_finemap))
  } else {
    list(use_finemap = FALSE, reason = sprintf(
      "the S-LDSC rank FDR (%.3f) is above the gate (%g) but the fine-mapped rank FDR (%.3f) is not lower",
      fdr_sldsc, gate, fdr_finemap))
  }
}

# enrichment, Sigma, small and W of one version (a get_cs() result or a list)
.enrichment_version <- function(x, what) {
  if (!is.list(x)) stop(what, " must be a list")
  if (!is.null(x$ldsc_res_table)) {
    sm <- if (!is.null(x$cs_dat$small)) x$cs_dat$small else
      if (!is.null(x$topic_qc)) x$topic_qc$small & x$topic_qc$floored else NULL
    out <- list(enrichment = as.numeric(x$ldsc_res_table$Enrichment),
                Sigma = x$Sigma_used, small = sm, W = x$cs_dat$W)
  } else {
    if (is.null(x$enrichment) || is.null(x$Sigma))
      stop(what, " must be a get_cs() result or a list with enrichment and Sigma")
    out <- list(enrichment = as.numeric(x$enrichment), Sigma = x$Sigma, small = x$small,
                W = NULL)
  }
  out$Sigma <- as.matrix(out$Sigma)
  K <- length(out$enrichment)
  if (any(dim(out$Sigma) != c(K, K)))
    stop("the Sigma of ", what, " must be a ", K, " x ", K, " matrix")
  out
}

# cell topic weights w_ik = l_ik a_k / sum_k l_ik a_k, as get_cs()
.topic_weights <- function(topic_res) {
  if (is.null(topic_res$Pmat) || is.null(topic_res$Lmat))
    stop("topic_res must contain 'Pmat' and 'Lmat'")
  L <- as.matrix(topic_res$Lmat)
  W <- sweep(L, 2, as.numeric(Matrix::colSums(topic_res$Pmat)), "*")
  W / rowSums(W)
}

.chr_int <- function(x)
  suppressWarnings(as.integer(sub("^chr", "", as.character(x), ignore.case = TRUE)))

# pick columns by aliases (first match wins); a missing optional column is NULL
.pick_cols <- function(df, aliases, what, required = names(aliases)) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  out <- list()
  for (nm in names(aliases)) {
    hit <- intersect(aliases[[nm]], names(df))
    if (length(hit)) out[[nm]] <- df[[hit[1]]]
    else if (nm %in% required)
      stop(what, " needs a column ", paste0("'", aliases[[nm]], "'", collapse = " or "))
  }
  as.data.frame(out, stringsAsFactors = FALSE)
}

.standardize_finemap <- function(finemap, cols = NULL) {
  aliases <- list(snp = c("snp", "rsid", "SNP", "RSID"), pip = c("pip", "susie_pip", "PIP"),
                  chr = c("chr", "CHR", "chrom", "chromosome"),
                  bp = c("pos", "bp", "BP", "POS", "position"),
                  locus = c("locus_id", "locus", "region"))
  if (!is.null(cols)) {
    names(cols)[names(cols) == "pos"] <- "bp"
    for (nm in intersect(names(cols), names(aliases))) aliases[[nm]] <- cols[[nm]]
  }
  fm <- .pick_cols(finemap, aliases, "finemap", required = "pip")
  if (is.null(fm$snp) && (is.null(fm$chr) || is.null(fm$bp)))
    stop("finemap needs rsIDs or chromosome and position")
  fm$pip <- as.numeric(fm$pip)
  if (!is.null(fm$snp)) fm$snp <- as.character(fm$snp)
  fm
}

.check_fm_reference <- function(reference) {
  if (!is.list(reference) || is.null(reference$snps) || is.null(reference$blocks))
    stop("reference must come from read_finemap_reference() or finemap_reference()")
  reference
}

# list of topic regions -> list of data.frame(chr = integer, start, end)
.standardize_beds <- function(topic_beds) {
  if (is.character(topic_beds) && length(topic_beds) == 1)
    topic_beds <- read_topic_beds(ldsc_res_dir = topic_beds)
  if (!is.list(topic_beds) || is.data.frame(topic_beds) || !length(topic_beds))
    stop("topic_beds must be a list of BED data frames, one per topic, or a directory")
  out <- lapply(topic_beds, function(b) {
    if (inherits(b, "GRanges")) {
      g <- as.data.frame(b)
      b <- data.frame(chr = as.character(g$seqnames), start = g$start - 1, end = g$end)
    }
    b <- as.data.frame(b, stringsAsFactors = FALSE)
    if (ncol(b) < 3) stop("each topic BED needs chromosome, start and end columns")
    d <- data.frame(chr = .chr_int(b[[1]]), start = as.numeric(b[[2]]),
                    end = as.numeric(b[[3]]))
    d[!is.na(d$chr) & !is.na(d$start) & !is.na(d$end), , drop = FALSE]
  })
  if (is.null(names(out)) || any(names(out) == ""))
    names(out) <- paste0("k", seq_along(out))
  out
}

# BED intervals (0-based start) -> per-chromosome IRanges of 1-based positions
.bed_ranges <- function(b) {
  if (!nrow(b)) return(list())
  lapply(split(seq_len(nrow(b)), b$chr), function(i)
    IRanges::IRanges(start = as.integer(b$start[i]) + 1L, end = as.integer(b$end[i])))
}

# n x K logical matrix: is position bp on chromosome chr in topic k
.in_topics <- function(chr, bp, bed_ir) {
  out <- matrix(FALSE, length(bp), length(bed_ir))
  for (cc in unique(chr)) {
    i <- which(chr == cc)
    q <- IRanges::IRanges(start = as.integer(bp[i]), width = 1L)
    for (k in seq_along(bed_ir)) {
      r <- bed_ir[[k]][[as.character(cc)]]
      if (!is.null(r)) out[i, k] <- IRanges::overlapsAny(q, r)
    }
  }
  out
}
