#!/usr/bin/env Rscript
# ==============================================================================
# SPICARA POPGEN
# Population genetics of Spicara spp. from DArTseq SNP data:
#   - genetic diversity on common SNP panels (Ho, He, uHe, rarefied allelic
#     richness, ratio-based FIS) with block-bootstrap confidence intervals
#   - Weir & Cockerham F-statistics (global and pairwise FST, FIS)
#   - principal component analysis (PCA) of genotype dosages
#   - sensitivity analyses (call-rate thresholds, LD pruning)
#
# Input : DArT "SNP_mapping" report (one row per SNP, CSV) containing the
#         columns AlleleID, CloneID, RepAvg, CallRate, and one column per
#         sample named SP26<site letter><number> (e.g. SP26B07).
#         Genotypes are diploid and biallelic. No raw reads are used.
#
# Usage : Rscript 01_spicara_popgen.R INPUT_SNP_mapping.csv OUTDIR [metadata.csv]
#         The optional metadata CSV may contain: sample_id, species, site_code.
#         Its species / site_code values override those parsed from the report.
#
# Output (in OUTDIR): tables/, figures/, objects/, analysis.log,
#         analysis_notes.txt, INTERPRETATION.txt, sessionInfo.txt
#
# Required packages: data.table, ggplot2, ggrepel, hierfstat
#
# Notes:
#   - Run in a clean R session.
#   - No plate/batch adjustment, splitting or permutation is performed.
# ==============================================================================

main <- function() {
  options(stringsAsFactors = FALSE, warn = 1)
  set.seed(26012026)
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 1L) {
    stop("Usage: Rscript 01_spicara_popgen.R INPUT_SNP_mapping.csv OUTDIR [metadata.csv]")
  }
  INPUT <- args[1L]
  OUTDIR <- if (length(args) >= 2L) args[2L] else "Spicara_popgen_results"
  META_FILE <- if (length(args) >= 3L) args[3L] else NULL

  # ---------- Parameters ----------
  RUN_UNIQUE_MAPPING <- TRUE      # also analyse the uniquely mapped SNP subset
  RUN_LD_SENSITIVITY <- TRUE      # LD-pruned PCA (single-species panels only)
  LD_R2_MAX <- 0.20               # r^2 threshold for LD pruning
  LD_WINDOW_BP <- 1000000         # LD pruning window (bp)
  LD_MIN_PAIR_N <- 10L            # minimum individuals to estimate a pairwise r
  DUP_MIN_OVERLAP <- 500L         # minimum shared loci to flag potential duplicates
  DUP_CONCORDANCE <- 0.995        # genotype concordance flagging potential duplicates
  N_BOOT_MIN_BLOCKS <- 20L        # minimum number of blocks required for bootstrap
  SAVE_PCA_OBJECT <- FALSE        # save the prcomp object to disk
  # No automatic removal based on HWE, FIS, Ho, duplicates or relatedness.

  ENCODING <- "auto"           # "auto", "dart" (0=ref, 1=alt, 2=het) or "dosage"
  REP_MIN <- 0.99              # minimum DArT reproducibility (RepAvg)
  QC_CORE_CALLRATE <- 0.90     # call rate defining the QC core panel (built within each species)
  QC_INDIVIDUAL_MIN <- 0.80    # individuals are excluded only on this QC panel
  LOCUS_CALL_MIN <- 0.80       # locus call rate in every group (analysis panel, after individual QC)
  SENSITIVITY_THRESHOLDS <- c(0.70, 0.80, 0.90)
  MIN_MAC <- 3L                # minimum minor allele count (structure panel / PCA only)
  MIN_N_GROUP <- 5L            # minimum group size for inference
  MIN_LOCI <- 30L              # minimum number of loci for an analysis
  MIN_QC_LOCI <- 100L          # minimum number of loci in QC panels
  N_BOOT <- 499L               # 199 exploratory; 999 or more for final results
  BOOT_BP <- 1000000           # physical block size for bootstrap (bp)
  RUN_THRESHOLD_SENSITIVITY <- TRUE
  RUN_SENSITIVITY_ANALYSES <- FALSE  # TRUE: PCA/FST/tests also for the 70% and 90% thresholds
  EXPORT_PDF <- TRUE

  packages <- c("data.table", "ggplot2", "ggrepel", "hierfstat")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing packages, please install: ", paste(missing, collapse = ", "))
  for (d in c("", "tables", "figures", "objects")) {
    dir.create(file.path(OUTDIR, d), recursive = TRUE, showWarnings = FALSE)
  }
  sink(file.path(OUTDIR, "analysis.log"), split = TRUE)
  on.exit(sink(), add = TRUE)

  # ---------- Helper functions ----------
  notes <- character()
  note <- function(...) {
    z <- paste0(...); notes <<- c(notes, z); cat(z, "\n")
  }
  safe <- function(label, expr) {
    tryCatch(force(expr), error = function(e) {
      note("FAILED [", label, "]: ", conditionMessage(e)); NULL
    })
  }
  # Write a table to OUTDIR/tables
  csv <- function(x, name, rows = FALSE) {
    utils::write.csv(x, file.path(OUTDIR, "tables", name), row.names = rows, na = "")
  }
  clean <- function(x) gsub("[^A-Za-z0-9_]+", "_", x)
  # Check consistency between genotype matrix, sample metadata and locus metadata
  validate <- function(p) {
    stopifnot(is.matrix(p$G), nrow(p$G) == nrow(p$meta), ncol(p$G) == nrow(p$loci),
      identical(rownames(p$G), as.character(p$meta$sample_id)),
      identical(colnames(p$G), as.character(p$loci$locus_id)))
    invisible(TRUE)
  }
  # Subset a panel (genotypes + metadata + loci) by rows and/or columns
  subpanel <- function(p, rows = seq_len(nrow(p$G)), cols = seq_len(ncol(p$G))) {
    q <- list(G = p$G[rows, cols, drop = FALSE],
      meta = droplevels(p$meta[rows, , drop = FALSE]), loci = p$loci[cols, , drop = FALSE])
    validate(q); q
  }
  # Numeric column extraction (NA vector if the column is absent)
  num <- function(d, nm) {
    if (!nm %in% names(d)) return(rep(NA_real_, nrow(d)))
    suppressWarnings(as.numeric(d[[nm]]))
  }
  getcol <- function(nms, pattern) {
    z <- grep(pattern, nms, value = TRUE, ignore.case = TRUE)
    if (!length(z)) return(NULL)
    if (length(z) > 1L) stop("Ambiguous column: ", pattern)
    z
  }
  # Mean imputation per locus (used for PCA only)
  impute <- function(g) {
    mu <- colMeans(g, na.rm = TRUE)
    if (any(!is.finite(mu))) stop("Locus entirely missing before imputation.")
    ij <- which(is.na(g), arr.ind = TRUE)
    if (nrow(ij)) g[ij] <- mu[ij[, 2L]]
    g
  }

  # Sampling site dictionary (site code = letter following "SP26" in sample IDs)
  dict <- data.frame(
    site_code = c("M", "C", "L", "T", "A", "B", "V"),
    site = c("Maddalena", "Carnon", "Livorno-Cecina", "Taverne-Nord", "Alistro", "Bastia", "Saint-Jean-Cap-Ferrat"),
    region = c("Sardinia", "Occitanie", "Tuscany", "Corsica", "Corsica", "Corsica", "PACA"),
    country = c("Italy", "France", "Italy", "France", "France", "France", "France"))
  # Fixed colour per site and fixed point shape per species (consistent across all figures)
  site_colors <- c(M = "#0072B2", C = "#D55E00", L = "#009E73", T = "#CC79A7",
    A = "#E69F00", B = "#56B4E9", V = "#555555")
  species_shapes <- c("Spicara smaris" = 16, "Spicara maena" = 17, "Spicara flexuosum" = 15)
  cat("Start:", format(Sys.time()), "\n", R.version.string, "\n")
  note("Pooled data: no adjustment for technical batch; no automatic factorial test.")

  # ---------- Robust import of the DArT report ----------
  if (dir.exists(INPUT)) {
    fs <- list.files(INPUT, pattern = "SNP.*mapping.*\\.csv$", full.names = TRUE, ignore.case = TRUE)
    if (length(fs) != 1L) stop("Please provide the exact path of the SNP_mapping file.")
    INPUT <- fs
  }
  if (!file.exists(INPUT)) stop("File not found: ", INPUT)
  if (!grepl("SNP.*mapping", basename(INPUT), ignore.case = TRUE)) {
    stop("Use the SNP_mapping report (one row per SNP), not the SNP_2 report.")
  }
  # The report starts with a preamble (e.g. species per sample); locate the header line
  con <- file(INPUT, "rt"); pre <- readLines(con, n = 200L, warn = FALSE); close(con)
  pre <- sub("^\ufeff", "", pre)
  hh <- grep('^"?AlleleID"?,', pre)
  if (!length(hh)) stop("AlleleID header not found.")
  h <- hh[1L]
  dat <- data.table::fread(INPUT, skip = h - 1L, data.table = FALSE,
    na.strings = c("-", "", "NA"), check.names = FALSE, showProgress = FALSE)
  if (anyDuplicated(names(dat))) stop("Duplicated column names.")
  samples <- grep("^SP26[A-Z][0-9]+$", names(dat), value = TRUE)
  if (length(samples) < 2L) stop("No SP26 sample columns found.")
  si <- match(samples, names(dat))
  # Parse one preamble line and return its values for the sample columns
  parse_line <- function(z) {
    if (!nzchar(trimws(z))) return(rep(NA_character_, length(si)))
    d <- utils::read.csv(text = z, header = FALSE, colClasses = "character", row.names = NULL,
      check.names = FALSE, comment.char = "", na.strings = character(), strip.white = TRUE, fill = TRUE)
    a <- unname(unlist(d, use.names = FALSE))
    if (nrow(d) != 1L || length(a) != ncol(dat)) stop("Preamble not aligned with the data.")
    a[si]
  }
  pp <- if (h > 1L) lapply(pre[seq_len(h - 1L)], parse_line) else list()
  # Species are read from the preamble line containing the most "Spicara <epithet>" matches
  pattern <- paste0(
    "(?i)\\bSpicara[[:space:]]+",
    "(smaris|maena|flexuosa|flexuosum)\\b"
  )
  scores <- vapply(pp, function(z) sum(grepl(pattern, z, perl = TRUE), na.rm = TRUE), integer(1))
  species <- rep(NA_character_, length(samples))
  if (length(scores) && max(scores) > 0L) {
    candidates <- which(scores == max(scores))
    if (length(candidates) > 1L && !all(vapply(candidates,
      function(i) identical(pp[[i]], pp[[candidates[1L]]]), logical(1)))) stop("Conflicting species metadata.")
    species <- vapply(pp[[candidates[1L]]], function(z) {
      if (is.na(z)) return(NA_character_)
      hit <- regmatches(z, gregexpr(pattern, z, perl = TRUE))[[1L]]
      if (length(hit) != 1L) return(NA_character_)
      paste("Spicara", tolower(sub("(?i)^Spicara[[:space:]]+", "", hit, perl = TRUE)))
    }, character(1))
  }
  md <- data.frame(sample_id = samples, species = species,
    site_code = sub("^SP26([A-Z]).*$", "\\1", samples))
  # Optional external metadata overrides species / site_code
  if (!is.null(META_FILE)) {
    ex <- utils::read.csv(META_FILE, colClasses = "character", check.names = FALSE)
    if (!"sample_id" %in% names(ex) || anyDuplicated(ex$sample_id)) stop("Invalid metadata file.")
    jj <- match(samples, ex$sample_id)
    if (anyNA(jj)) stop("Some individuals are missing from the metadata file.")
    for (v in intersect(c("species", "site_code"), names(ex))) md[[v]] <- trimws(ex[[v]][jj])
  }

  # ============================================================
  # TAXONOMIC AND IDENTIFICATION CORRECTIONS
  #
  # 1. Spicara flexuosa -> Spicara flexuosum (name normalisation)
  # 2. SP26B07 -> Spicara flexuosum (individual reassignment)
  # 3. All individuals from Carnon (site code C) -> Spicara flexuosum
  #
  # Applied BEFORE species validation, factor conversion, per-species
  # quality control, and panel construction.
  # ============================================================

  md$species <- trimws(as.character(md$species))
  md$site_code <- trimws(as.character(md$site_code))
  md$sample_id <- trimws(as.character(md$sample_id))

  # Keep the original identification for traceability
  md$species_before_curation <- md$species

  # An empty string means that no correction was applied
  md$curation_reason <- rep("", nrow(md))

  append_reason <- function(current, new_reason) {
    ifelse(nzchar(current), paste(current, new_reason, sep = " ; "), new_reason)
  }

  # A. Name normalisation: flexuosa -> flexuosum
  idx_old_name <- which(!is.na(md$species) & tolower(md$species) == "spicara flexuosa")
  if (length(idx_old_name)) {
    md$species[idx_old_name] <- "Spicara flexuosum"
    md$curation_reason[idx_old_name] <- append_reason(
      md$curation_reason[idx_old_name],
      "Name normalised: Spicara flexuosa -> Spicara flexuosum")
  }

  # B. Individual reassignment: SP26B07
  idx_B07 <- which(md$sample_id == "SP26B07")
  if (length(idx_B07) != 1L) {
    stop("Cannot correct SP26B07: ", length(idx_B07),
      " occurrence(s) in the metadata. Check the sample ID and the input file.")
  }
  md$species[idx_B07] <- "Spicara flexuosum"
  md$curation_reason[idx_B07] <- append_reason(
    md$curation_reason[idx_B07],
    "Identification corrected: SP26B07 -> Spicara flexuosum")

  # C. Reassignment of all Carnon individuals (site code C in the dictionary)
  idx_Carnon <- which(md$site_code == "C")
  if (!length(idx_Carnon)) {
    stop("No Carnon individual (site code C) detected. Check the file and the site codes.")
  }
  md$species[idx_Carnon] <- "Spicara flexuosum"
  md$curation_reason[idx_Carnon] <- append_reason(
    md$curation_reason[idx_Carnon],
    "Identification corrected: Carnon -> Spicara flexuosum")

  # D. Blocking checks
  stopifnot(
    md$species[idx_B07] == "Spicara flexuosum",
    all(md$species[idx_Carnon] == "Spicara flexuosum"),
    !any(tolower(md$species) == "spicara flexuosa", na.rm = TRUE)
  )

  # E. Traceability of the corrections
  curation_table <- md[, c("sample_id", "site_code", "species_before_curation",
    "species", "curation_reason"), drop = FALSE]
  curation_table$identification_changed <- (
    is.na(curation_table$species_before_curation) |
      curation_table$species_before_curation != curation_table$species)
  csv(curation_table, "species_identification_curation_all.csv")
  csv(curation_table[nzchar(curation_table$curation_reason), , drop = FALSE],
    "species_identification_curation_changes.csv")

  cat("\n=== IDENTIFICATION CORRECTIONS APPLIED ===\n")
  cat("Old name 'flexuosa' normalised:", length(idx_old_name), "individuals\n")
  cat("SP26B07:", md$species_before_curation[idx_B07], "->", md$species[idx_B07], "\n")
  cat("Carnon:", length(idx_Carnon), "individuals assigned to Spicara flexuosum\n")
  cat("\n=== SAMPLE SIZE PER SPECIES AFTER CORRECTION ===\n")
  print(table(md$species, useNA = "ifany"))
  cat("\n=== SAMPLE SIZE PER SPECIES AND SITE CODE ===\n")
  print(table(species = md$species, site_code = md$site_code, useNA = "ifany"))

  if (anyNA(md[, c("sample_id", "species", "site_code")]) || any(!nzchar(md$species)) ||
      any(!md$species %in% names(species_shapes))) stop("Missing or invalid species/site.")
  jj <- match(md$site_code, dict$site_code)
  if (anyNA(jj)) stop("Unknown site code.")
  md <- cbind(md, dict[jj, c("site", "region", "country"), drop = FALSE])
  rownames(md) <- samples
  md$species <- factor(md$species, levels = names(species_shapes))
  for (v in c("site", "region", "country")) md[[v]] <- factor(md[[v]])
  csv(md, "metadata_imported.csv")
  csv(as.data.frame.matrix(table(md$species, md$site)), "design_species_by_site.csv", TRUE)

  # ---------- Genotype encoding detection and conversion ----------
  # DArT "SNP_mapping" codes: 0 = ref homozygote, 1 = alt homozygote, 2 = heterozygote.
  # The encoding is inferred by comparing observed genotype frequencies with the
  # frequencies reported by DArT (FreqHomRef, FreqHomSnp, FreqHets).
  if (!all(c("AlleleID", "CloneID", "RepAvg") %in% names(dat))) stop("Required DArT columns missing.")
  raw <- as.matrix(dat[, samples, drop = FALSE]); was_na <- is.na(raw)
  suppressWarnings(storage.mode(raw) <- "numeric")
  if (any(is.na(raw) & !was_na)) stop("Non-numeric values were coerced to NA.")
  rm(was_na)
  if (any(!is.na(raw) & !raw %in% 0:2)) stop("Encoding other than 0/1/2/NA.")
  obs <- cbind(rowMeans(raw == 0, na.rm = TRUE), rowMeans(raw == 1, na.rm = TRUE), rowMeans(raw == 2, na.rm = TRUE))
  exp <- cbind(num(dat, "FreqHomRef"), num(dat, "FreqHomSnp"), num(dat, "FreqHets"))
  ok <- complete.cases(obs, exp)
  err <- c(dart = NA_real_, dosage = NA_real_)
  if (any(ok)) {
    err["dart"] <- mean(abs(obs[ok, , drop = FALSE] - exp[ok, , drop = FALSE]))
    err["dosage"] <- mean(abs(obs[ok, , drop = FALSE] - exp[ok, c(1, 3, 2), drop = FALSE]))
  }
  csv(data.frame(encoding = names(err), mean_absolute_error = unname(err)), "encoding_check.csv")
  enc <- ENCODING
  if (enc == "auto") {
    if (any(!is.finite(err)) || abs(diff(err)) < 1e-4 || min(err) > 0.02) stop("Ambiguous encoding: check ENCODING.")
    enc <- names(which.min(err))
  }
  if (!enc %in% c("dart", "dosage")) stop("Invalid ENCODING.")
  # Consistency of the imported call rate with the one reported by DArT
  delta <- rowMeans(!is.na(raw)) - num(dat, "CallRate")
  csv(data.frame(locus = dat$AlleleID, delta_callrate = delta), "import_callrate_check.csv")
  if (any(abs(delta) > 0.01, na.rm = TRUE)) stop("CallRate inconsistent with the report.")
  # Convert to standard dosage: 0 = ref homozygote, 1 = heterozygote, 2 = alt homozygote
  if (enc == "dart") raw[] <- c(0, 2, 1)[raw + 1L]
  cat("Raw encoding:", enc, "; standard dosage: 0=ref, 1=het, 2=alt.\n")
  G <- t(raw); rownames(G) <- samples
  chr <- getcol(names(dat), "^Chrom_"); pos <- getcol(names(dat), "^ChromPosSnp"); aln <- getcol(names(dat), "^AlnCnt")
  lm <- data.frame(locus_id = make.unique(as.character(dat$AlleleID)), original_row = seq_len(nrow(dat)),
    clone_id = as.character(dat$CloneID), reproducibility = num(dat, "RepAvg"),
    chromosome = if (is.null(chr)) rep(NA_character_, nrow(dat)) else as.character(dat[[chr]]),
    position = if (is.null(pos)) rep(NA_real_, nrow(dat)) else num(dat, pos),
    alignment_count = if (is.null(aln)) rep(NA_real_, nrow(dat)) else num(dat, aln))
  colnames(G) <- lm$locus_id
  base <- list(G = G, meta = md, loci = lm); validate(base)
  cat("Import:", nrow(G), "individuals;", ncol(G), "SNPs.\n")
  rm(G, md, lm, raw, obs, exp, dat); invisible(gc())

  # ---------- Technical base: reproducibility, valid tags, individual QC ----------
  flow <- data.frame(stage = "import", N = nrow(base$G), L = ncol(base$G))
  k <- is.finite(base$loci$reproducibility) & base$loci$reproducibility >= REP_MIN &
    !is.na(base$loci$clone_id) & nzchar(base$loci$clone_id)
  base <- subpanel(base, cols = which(k))
  flow <- rbind(flow, data.frame(stage = "reproducibility_valid_tag", N = nrow(base$G), L = ncol(base$G)))
  if (ncol(base$G) < MIN_QC_LOCI) stop("Insufficient technical base.")

  # Individual QC core: one SNP per tag, chosen without favouring polymorphism
  # (highest reproducibility, then locus ID as a deterministic tie-breaker).
  ord <- order(base$loci$clone_id, -base$loci$reproducibility, base$loci$locus_id)
  qcbase <- subpanel(base, cols = sort(ord[!duplicated(base$loci$clone_id[ord])]))
  # Per-species QC: core loci = well-called loci; individuals retained if core call rate is high enough
  qc <- lapply(unique(as.character(base$meta$species)), function(sp) {
    ii <- which(qcbase$meta$species == sp)
    x <- qcbase$G[ii, , drop = FALSE]
    core <- colMeans(!is.na(x)) >= QC_CORE_CALLRATE
    if (sum(core) < MIN_QC_LOCI) stop("Insufficient QC core for ", sp,
      "; inspect the data before changing any threshold.")
    cr <- rowMeans(!is.na(x[, core, drop = FALSE]))
    data.frame(qcbase$meta[ii, , drop = FALSE], n_core = sum(core),
      core_callrate = cr, retained = cr >= QC_INDIVIDUAL_MIN)
  })
  qc <- do.call(rbind, qc)
  qc <- qc[match(base$meta$sample_id, qc$sample_id), , drop = FALSE]
  csv(qc, "individual_QC_fixed.csv")
  base <- subpanel(base, rows = which(qc$retained))
  base$meta$species_site <- paste(base$meta$species, base$meta$site_code, sep = "__")
  if (any(table(base$meta$species) == 0L)) stop("A species disappeared after QC.")
  flow <- rbind(flow, data.frame(stage = "individual_QC", N = nrow(base$G), L = ncol(base$G)))
  csv(flow, "technical_filtering.csv")
  csv(base$meta, "metadata_retained.csv")
  csv(as.data.frame(table(species = base$meta$species, site = base$meta$site)), "sampling_design.csv")
  saveRDS(base, file.path(OUTDIR, "objects", "base_after_individual_QC.rds"))

  # Save a ggplot as PNG (and PDF if EXPORT_PDF)
  fig <- function(g, stem, width = 10, height = 6) {
    ggplot2::ggsave(file.path(OUTDIR, "figures", paste0(stem, ".png")), g,
      width = width, height = height, dpi = 320, limitsize = FALSE)
    if (EXPORT_PDF) ggplot2::ggsave(file.path(OUTDIR, "figures", paste0(stem, ".pdf")),
      g, width = width, height = height, limitsize = FALSE)
  }
  counts <- as.data.frame(table(species = base$meta$species, site_code = base$meta$site_code))
  fig(ggplot2::ggplot(counts, ggplot2::aes(site_code, species, fill = Freq)) +
    ggplot2::geom_tile(color = "white") + ggplot2::geom_text(ggplot2::aes(label = Freq)) +
    ggplot2::scale_fill_viridis_c() + ggplot2::theme_bw() +
    ggplot2::labs(x = "Site", y = NULL, fill = "N", title = "Sampling design after QC"),
    "sampling_design", 10, 4)

  # ---------- Observed heterozygosity diagnostic per species x site cell ----------
  # Diagnostic only: loci are NOT filtered on Ho/FIS (avoids circular filtering).
  diagnostics <- list()
  for (z in unique(base$meta$species_site)) {
    x <- base$G[base$meta$species_site == z, , drop = FALSE]
    nn <- colSums(!is.na(x)); hh <- colMeans(x == 1, na.rm = TRUE)
    diagnostics[[z]] <- data.frame(locus_id = base$loci$locus_id, species_site = z,
      n_called = nn, callrate = nn / nrow(x), Ho = hh,
      high_Ho_flag = nn >= 5 & is.finite(hh) & hh > 0.60)
  }
  csv(do.call(rbind, diagnostics), "locus_heterozygosity_diagnostic_NOT_an_exclusion.csv")
  rm(diagnostics)

  # Potential duplicates: pairs of individuals with very high genotype concordance.
  # Flagged for review only; nothing is removed automatically.
  duplicate_check <- function(p, prefix) {
    pairs <- utils::combn(seq_len(nrow(p$G)), 2L)
    ans <- lapply(seq_len(ncol(pairs)), function(t) {
      i <- pairs[1L, t]; j <- pairs[2L, t]
      k <- !is.na(p$G[i, ]) & !is.na(p$G[j, ])
      n <- sum(k)
      cc <- if (n) mean(p$G[i, k] == p$G[j, k]) else NA_real_
      data.frame(sample1 = p$meta$sample_id[i], sample2 = p$meta$sample_id[j],
        n_overlap = n, concordance = cc, flag_review = n >= DUP_MIN_OVERLAP &
        is.finite(cc) & cc >= DUP_CONCORDANCE)
    })
    csv(do.call(rbind, ans), paste0(prefix, "_duplicate_diagnostic.csv"))
  }

  # ---------- Panel construction: call-rate threshold applied in EVERY observed cell ----------
  # Monomorphic loci are kept for diversity estimates (no MAC/MAF filter here).
  # Returns a "callable" panel (diversity, F-statistics) and a "structure" panel
  # (MAC-filtered, used for PCA).
  build <- function(src, prefix, threshold = LOCUS_CALL_MIN, mapped = FALSE) {
    p <- src
    fl <- data.frame(stage = "input", N = nrow(p$G), L = ncol(p$G))
    add <- function(z) fl <<- rbind(fl, data.frame(stage = z, N = nrow(p$G), L = ncol(p$G)))
    if (mapped) {
      # Keep only uniquely aligned SNPs with a valid chromosome and position
      k <- !is.na(p$loci$alignment_count) & p$loci$alignment_count == 1 &
        !is.na(p$loci$chromosome) & nzchar(p$loci$chromosome) &
        is.finite(p$loci$position) & p$loci$position >= 0
      p <- subpanel(p, cols = which(k)); add("unique_mapping")
    }
    if (!ncol(p$G)) return(NULL)
    cells <- split(seq_len(nrow(p$G)), p$meta$species_site)
    # Singleton cells cannot be used for Ho/uHe: excluded from THIS analysis
    usable <- cells[lengths(cells) >= 2L]
    csv(data.frame(cell = names(cells), N = lengths(cells),
      diversity_eligible = lengths(cells) >= 2L,
      inference_eligible = lengths(cells) >= MIN_N_GROUP), paste0(prefix, "_group_sizes.csv"))
    if (!length(usable)) return(NULL)
    p <- subpanel(p, rows = sort(unlist(usable, use.names = FALSE)))
    cells <- split(seq_len(nrow(p$G)), p$meta$species_site)
    k <- rep(TRUE, ncol(p$G))
    for (ii in cells) {
      n <- colSums(!is.na(p$G[ii, , drop = FALSE]))
      k <- k & n >= 2L & n / length(ii) >= threshold
    }
    p <- subpanel(p, cols = which(k)); add("callrate_each_observed_cell")
    if (!ncol(p$G)) { csv(fl, paste0(prefix, "_filtering.csv")); return(NULL) }
    # One SNP per tag AFTER call-rate filtering; deterministic choice, no MAF/Ho used
    ord <- order(p$loci$clone_id, -p$loci$reproducibility, p$loci$locus_id)
    chosen <- sort(ord[!duplicated(p$loci$clone_id[ord])])
    p <- subpanel(p, cols = chosen); add("one_SNP_per_tag")
    csv(fl, paste0(prefix, "_filtering.csv"))
    if (ncol(p$G) < MIN_LOCI) { note(prefix, ": fewer than ", MIN_LOCI, " loci."); return(NULL) }
    # Bootstrap blocks: tags in "all_quality" mode (approximation, residual LD unknown);
    # 1 Mb physical blocks in "unique_mapping" mode.
    p$loci$bootstrap_block <- paste0("TAG_", p$loci$clone_id)
    if (mapped) p$loci$bootstrap_block <- paste(p$loci$chromosome,
      floor(p$loci$position / BOOT_BP), sep = ":")
    attr(p, "bootstrap_unit") <- if (mapped) "physical_blocks_1Mb" else "tags_residual_LD_unknown"
    # Minor allele count (used for the structure panel)
    p$loci$MAC <- pmin(colSums(p$G, na.rm = TRUE),
      2 * colSums(!is.na(p$G)) - colSums(p$G, na.rm = TRUE))
    st <- subpanel(p, cols = which(p$loci$MAC >= MIN_MAC))
    attr(st, "bootstrap_unit") <- attr(p, "bootstrap_unit")
    csv(p$loci, paste0(prefix, "_callable_loci.csv"))
    indiv <- data.frame(p$meta, callrate = rowMeans(!is.na(p$G)),
      Ho_panel = rowMeans(p$G == 1, na.rm = TRUE))
    csv(indiv, paste0(prefix, "_individual_QC.csv"))
    qg <- ggplot2::ggplot(indiv, ggplot2::aes(site_code, callrate, color = site_code)) +
      ggplot2::geom_boxplot(outlier.shape = NA) +
      ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.12, height = 0, seed = 26012026)) +
      ggplot2::facet_wrap(~species) + ggplot2::scale_color_manual(values = site_colors) +
      ggplot2::theme_bw() + ggplot2::labs(x = "Site", y = "Individual call rate", title = prefix)
    fig(qg, paste0(prefix, "_callrate_by_group"), 12, 5)
    saveRDS(list(callable = p, structure = st), file.path(OUTDIR, "objects", paste0(prefix, "_panels.rds")))
    list(callable = p, structure = st)
  }

  # ---------- Paired block bootstrap, shared by all groups ----------
  # The same resampled blocks are used for every group, so that contrasts
  # between groups are computed on paired bootstrap replicates.
  boot_indices <- function(p) {
    blocks <- split(seq_len(ncol(p$G)), p$loci$bootstrap_block)
    if (length(blocks) < N_BOOT_MIN_BLOCKS || N_BOOT < 1L) return(list())
    lapply(seq_len(N_BOOT), function(b) unlist(blocks[
      sample.int(length(blocks), length(blocks), replace = TRUE)], use.names = FALSE))
  }
  # 95% percentile interval
  interval <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) < max(30L, ceiling(0.8 * N_BOOT))) return(c(NA_real_, NA_real_))
    unname(stats::quantile(x, c(0.025, 0.975)))
  }

  # ---------- Genetic diversity (no MAC/MAF filter) ----------
  # Per group (pooled species and species x site cells): Ho, He, unbiased He (uHe),
  # exact rarefied allelic richness (Ar), and ratio-based FIS, with bootstrap CIs
  # and paired contrasts between groups.
  diversity <- function(p, prefix) {
    groups <- c(split(seq_len(nrow(p$G)), paste0("species:", p$meta$species)),
      split(seq_len(nrow(p$G)), paste0("cell:", p$meta$species_site)))
    stats_locus <- lapply(groups, function(ii) {
      x <- p$G[ii, , drop = FALSE]; n <- colSums(!is.na(x))
      a <- colSums(x, na.rm = TRUE); f <- a / (2 * n)
      H <- 2 * f * (1 - f)
      data.frame(n = n, a = a, Ho = colMeans(x == 1, na.rm = TRUE), He = H,
        uHe = H * 2 * n / (2 * n - 1))
    })
    # Rarefaction size = minimum number of gene copies actually observed over all groups and loci
    rare_m <- as.integer(min(vapply(stats_locus, function(d) min(2L * d$n), numeric(1))))
    if (rare_m < 4L) stop("Rarefaction impossible: fewer than two called individuals.")
    # Exact rarefied allelic richness (not an uncorrected mean number of alleles)
    for (g in names(stats_locus)) {
      d <- stats_locus[[g]]; C <- 2 * d$n; A <- d$a
      ratio <- function(a) ifelse(a >= rare_m, exp(lchoose(a, rare_m) - lchoose(C, rare_m)), 0)
      d$Ar <- 2 - ratio(A) - ratio(C - A)
      stats_locus[[g]] <- d
    }
    # Multilocus summaries over a set of loci
    calc <- function(d, idx) {
      ho <- mean(d$Ho[idx]); he <- mean(d$He[idx]); uh <- mean(d$uHe[idx])
      c(Ho = ho, He = he, uHe = uh, Ar = mean(d$Ar[idx]),
        FIS_ratio_He = if (he > 0) 1 - ho / he else NA_real_,
        FIS_ratio_uHe = if (uh > 0) 1 - ho / uh else NA_real_)
    }
    draws <- boot_indices(p); metrics <- names(calc(stats_locus[[1L]], seq_len(ncol(p$G))))
    boots <- array(NA_real_, c(length(draws), length(groups), length(metrics)),
      dimnames = list(NULL, names(groups), metrics))
    rows <- list(); long <- list()
    for (j in seq_along(groups)) {
      g <- names(groups)[j]; d <- stats_locus[[j]]; ii <- groups[[j]]
      est <- calc(d, seq_len(ncol(p$G)))
      for (b in seq_along(draws)) boots[b, j, ] <- calc(d, draws[[b]])
      sp <- unique(as.character(p$meta$species[ii])); si <- unique(p$meta$site_code[ii])
      level <- if (startsWith(g, "cell:")) "species_site" else "species_pooled"
      for (m in metrics) {
        ci <- interval(boots[, j, m])
        long[[length(long) + 1L]] <- data.frame(group = g, level = level, species = sp,
          site_code = if (length(si) == 1L) si else "pooled", N = length(ii),
          n_loci = nrow(d), metric = m, estimate = est[m], CI_low = ci[1L], CI_high = ci[2L],
          inference_eligible = length(ii) >= MIN_N_GROUP, bootstrap_unit = attr(p, "bootstrap_unit"))
      }
      rows[[j]] <- data.frame(group = g, level = level, species = sp,
        site_code = if (length(si) == 1L) si else "pooled", N = length(ii), L = nrow(d),
        mean_n_called = mean(d$n), P_polymorphic = mean(d$a > 0 & d$a < 2 * d$n),
        rarefaction_gene_copies = rare_m, as.list(est), check.names = FALSE)
      csv(data.frame(locus_id = p$loci$locus_id, group = g, d),
        paste0(prefix, "_per_locus_", clean(g), ".csv"))
    }
    tab <- do.call(rbind, rows); lng <- do.call(rbind, long)
    csv(tab, paste0(prefix, "_diversity_summary.csv"))
    csv(lng, paste0(prefix, "_diversity_CI_long.csv"))
    # Comparisons via paired bootstrap contrasts of loci; no t-test on individuals/SNPs
    contrast_rows <- list()
    contrast <- function(a, b, label, type) {
      if (!length(a) || !length(b)) return(invisible(NULL))
      for (m in c("Ho", "uHe", "Ar", "FIS_ratio_uHe")) {
        delta <- mean(lng$estimate[match(paste(a, m), paste(lng$group, lng$metric))]) -
          mean(lng$estimate[match(paste(b, m), paste(lng$group, lng$metric))])
        va <- if (length(draws)) rowMeans(matrix(boots[, a, m, drop = FALSE], nrow = length(draws))) else numeric()
        vb <- if (length(draws)) rowMeans(matrix(boots[, b, m, drop = FALSE], nrow = length(draws))) else numeric()
        ci <- interval(va - vb)
        contrast_rows[[length(contrast_rows) + 1L]] <<- data.frame(comparison = label,
          type = type, metric = m, delta_A_minus_B = delta, CI_low = ci[1L], CI_high = ci[2L],
          bootstrap_unit = attr(p, "bootstrap_unit"), multiplicity_adjusted = FALSE)
      }
    }
    sp <- unique(as.character(p$meta$species))
    if (length(sp) >= 2L) for (pair in utils::combn(sp, 2L, simplify = FALSE)) {
      a <- pair[1L]; b <- pair[2L]
      if (sum(p$meta$species == a) >= MIN_N_GROUP && sum(p$meta$species == b) >= MIN_N_GROUP)
        contrast(paste0("species:", a), paste0("species:", b), paste(a, b, sep = " minus "), "pooled_species_descriptive")
      sa <- unique(p$meta$site_code[p$meta$species == a]); sb <- unique(p$meta$site_code[p$meta$species == b])
      shared <- intersect(sa, sb)
      shared <- shared[vapply(shared, function(s) sum(p$meta$species == a & p$meta$site_code == s) >= MIN_N_GROUP &&
        sum(p$meta$species == b & p$meta$site_code == s) >= MIN_N_GROUP, logical(1))]
      if (length(shared)) {
        ga <- paste0("cell:", a, "__", shared); gb <- paste0("cell:", b, "__", shared)
        contrast(ga, gb, paste(a, b, paste(shared, collapse = "+"), sep = " | "), "shared_sites_equal_weight")
        for (s in shared) contrast(paste0("cell:", a, "__", s), paste0("cell:", b, "__", s),
          paste(a, b, s, sep = " | "), "species_within_site")
      }
    }
    for (s in sp) {
      sites <- unique(p$meta$site_code[p$meta$species == s])
      sites <- sites[vapply(sites, function(t) sum(p$meta$species == s & p$meta$site_code == t) >= MIN_N_GROUP, logical(1))]
      if (length(sites) >= 2L) for (pair in utils::combn(sites, 2L, simplify = FALSE))
        contrast(paste0("cell:", s, "__", pair[1L]), paste0("cell:", s, "__", pair[2L]),
          paste(s, pair[1L], pair[2L], sep = " | "), "sites_within_species")
    }
    if (length(contrast_rows)) csv(do.call(rbind, contrast_rows), paste0(prefix, "_paired_diversity_contrasts.csv"))
    for (lev in unique(lng$level)) {
      z <- lng[lng$level == lev & lng$metric %in% c("Ho", "uHe", "Ar", "FIS_ratio_uHe"), ]
      g <- ggplot2::ggplot(z, ggplot2::aes(x = species, y = estimate, color = site_code, shape = inference_eligible)) +
        ggplot2::geom_point(position = ggplot2::position_dodge(width = 0.65), size = 2.6) +
        ggplot2::geom_errorbar(ggplot2::aes(ymin = CI_low, ymax = CI_high),
          position = ggplot2::position_dodge(width = 0.65), width = 0.15, na.rm = TRUE) +
        ggplot2::facet_wrap(~metric, scales = "free_y", ncol = 2) + ggplot2::theme_bw() +
        ggplot2::labs(x = NULL, y = "Estimate and 95% bootstrap CI", color = "Site", shape = "N >= threshold",
          title = paste(prefix, lev), subtitle = "CIs are conditional on the panel; FIS_ratio_uHe = 1 - Ho/uHe") +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 25, hjust = 1))
      if (lev == "species_site") g <- g + ggplot2::scale_color_manual(values = site_colors)
      fig(g, paste0(prefix, "_diversity_", lev), 12, 8)
    }
    invisible(tab)
  }

  # ---------- Weir & Cockerham F-statistics (no imputation, no MAF/MAC filter) ----------
  # Global and pairwise FST / FIS across groups (species, species x site, or site),
  # using hierfstat::wc, with block-bootstrap CIs over loci.
  wc_analysis <- function(p, group, prefix) {
    sizes <- table(p$meta[[group]]); good <- names(sizes)[sizes >= MIN_N_GROUP]
    if (length(good) < 2L) return(invisible(NULL))
    run <- function(grps, label) {
      ii <- which(as.character(p$meta[[group]]) %in% grps)
      gr <- factor(as.character(p$meta[[group]][ii]), levels = grps)
      x <- p$G[ii, , drop = FALSE]
      k <- rep(TRUE, ncol(x))
      for (z in grps) k <- k & colSums(!is.na(x[gr == z, , drop = FALSE])) >= 2L
      ac <- colSums(x, na.rm = TRUE); nc <- 2 * colSums(!is.na(x))
      k <- k & ac > 0 & ac < nc   # keep loci polymorphic in the compared groups
      if (sum(k) < MIN_LOCI) return(NULL)
      x <- x[, k, drop = FALSE]
      # hierfstat genotype coding: 11 / 12 / 22
      hf <- data.frame(pop = as.integer(gr), matrix(c(11L, 12L, 22L)[x + 1L], nrow = nrow(x)), check.names = FALSE)
      fit <- suppressWarnings(hierfstat::wc(hf, diploid = TRUE))
      # Explicit check of the variance decomposition: a/(a+b+c) and b/(b+c)
      if (!all(c("lsiga", "lsigb", "lsigw") %in% names(fit$sigma.loc)))
        stop("Unexpected WC component names: check hierfstat.")
      v <- as.matrix(fit$sigma.loc[, c("lsiga", "lsigb", "lsigw"), drop = FALSE])
      if (nrow(v) != ncol(x) || ncol(v) != 3L) stop("Unexpected sigma.loc format: check the hierfstat version.")
      valid <- apply(v, 1L, function(z) all(is.finite(z)))
      v <- v[valid, , drop = FALSE]
      if (nrow(v) < MIN_LOCI) return(NULL)
      ratio <- function(w) {
        s <- colSums(w)
        c(FST = if (sum(s) != 0) s[1L] / sum(s) else NA_real_,
          FIS = if (sum(s[2:3]) != 0) s[2L] / sum(s[2:3]) else NA_real_)
      }
      point <- ratio(v)
      if (is.finite(fit$FST) && abs(point[1L] - fit$FST) > 1e-7)
        stop("Incompatible WC components: do not use the CIs before checking.")
      if (is.finite(fit$FIS) && abs(point[2L] - fit$FIS) > 1e-7)
        stop("Incompatible WC FIS components: check hierfstat.")
      loc <- p$loci[which(k)[valid], , drop = FALSE]
      blocks <- split(seq_len(nrow(v)), loc$bootstrap_block)
      boots <- matrix(NA_real_, nrow = 0, ncol = 2)
      if (N_BOOT > 0 && length(blocks) >= N_BOOT_MIN_BLOCKS) {
        boots <- t(replicate(N_BOOT, {
          jj <- unlist(blocks[sample.int(length(blocks), length(blocks), replace = TRUE)], use.names = FALSE)
          ratio(v[jj, , drop = FALSE])
        }))
      }
      c1 <- interval(boots[, 1L]); c2 <- interval(boots[, 2L])
      data.frame(analysis = label, group1 = grps[1L],
        group2 = if (length(grps) == 2L) grps[2L] else "MULTI", n_groups = length(grps),
        N = length(ii), L = nrow(v), n_blocks = length(blocks), FST_WC = point[1L],
        FST_low = c1[1L], FST_high = c1[2L], FIS_WC_within_groups = point[2L],
        FIS_low = c2[1L], FIS_high = c2[2L], bootstrap_unit = attr(p, "bootstrap_unit"))
    }
    out <- list(run(good, "global"))
    for (pair in utils::combn(good, 2L, simplify = FALSE)) out[[length(out) + 1L]] <- run(pair, "pairwise")
    out <- Filter(Negate(is.null), out)
    if (!length(out)) return(invisible(NULL))
    tab <- do.call(rbind, out); csv(tab, paste0(prefix, "_", group, "_WC_Fstatistics.csv"))
    z <- tab[tab$analysis == "pairwise", ]
    if (nrow(z)) {
      g <- ggplot2::ggplot(z, ggplot2::aes(group1, group2, fill = FST_WC)) +
        ggplot2::geom_tile(color = "white") + ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", FST_WC)), size = 3) +
        ggplot2::scale_fill_viridis_c(na.value = "grey90") + ggplot2::coord_equal() +
        ggplot2::theme_bw() + ggplot2::labs(x = NULL, y = NULL, fill = "FST WC", title = prefix) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1))
      fig(g, paste0(prefix, "_", group, "_FST_heatmap"), max(9, length(good) * 0.6), max(6, length(good) * 0.5))
    }
    invisible(tab)
  }

  # ---------- LD pruning (sensitivity analysis only) ----------
  # Unimputed dosages, uniquely mapped and positioned loci only. Correlations are
  # computed within a single species (LD is never estimated across mixed species).
  # Loci are scanned along each chromosome; a locus is dropped if r^2 with an
  # already retained locus within the window exceeds LD_R2_MAX.
  ld_prune <- function(p, prefix) {
    if (length(unique(p$meta$species)) != 1L || nrow(p$G) < LD_MIN_PAIR_N) return(NULL)
    k <- p$loci$alignment_count == 1 & !is.na(p$loci$chromosome) & is.finite(p$loci$position)
    k[is.na(k)] <- FALSE
    q <- subpanel(p, cols = which(k))
    if (ncol(q$G) < MIN_LOCI) return(NULL)
    ord <- order(q$loci$chromosome, q$loci$position, q$loci$locus_id)
    retained <- integer()
    for (j in ord) {
      prev <- retained[q$loci$chromosome[retained] == q$loci$chromosome[j] &
        abs(q$loci$position[retained] - q$loci$position[j]) <= LD_WINDOW_BP]
      linked <- FALSE
      for (h in prev) {
        ok <- !is.na(q$G[, j]) & !is.na(q$G[, h])
        if (sum(ok) < LD_MIN_PAIR_N) next
        r <- suppressWarnings(stats::cor(q$G[ok, j], q$G[ok, h]))
        if (is.finite(r) && r * r > LD_R2_MAX) { linked <- TRUE; break }
      }
      if (!linked) retained <- c(retained, j)
    }
    csv(data.frame(locus_id = q$loci$locus_id, retained = seq_len(ncol(q$G)) %in% retained),
      paste0(prefix, "_LD_pruning.csv"))
    q <- subpanel(q, cols = retained)
    if (ncol(q$G) < MIN_LOCI) return(NULL)
    q
  }

  # ---------- PCA: stable site colours and stable species symbols ----------
  # PCA on centred (unscaled) genotype dosages with per-locus mean imputation.
  # Exports scree plot, loadings, scores, variance, legend table, a diagnostic
  # correlation between PCs and call rate, and PC1-PC2 / PC1-PC3 / PC2-PC3 plots.
  pca <- function(p, prefix) {
    validate(p)
    if (anyDuplicated(p$meta$sample_id)) {
      stop("Duplicated individual IDs in the PCA panel.")
    }

    # 1. PCA on dosages (mean imputation per locus)
    Y <- impute(p$G)
    fit <- stats::prcomp(Y, center = TRUE, scale. = FALSE,
      rank. = min(10L, nrow(Y) - 1L, ncol(Y)))
    variance <- 100 * fit$sdev^2 / sum(fit$sdev^2)
    scree <- data.frame(axis = seq_len(min(20L, length(variance))),
      variance = head(variance, 20L))
    fig(ggplot2::ggplot(scree, ggplot2::aes(axis, variance)) +
      ggplot2::geom_col(fill = "#0072B2") + ggplot2::theme_bw() +
      ggplot2::labs(x = "Axis", y = "Variance (%)", title = prefix), paste0(prefix, "_PCA_scree"), 8, 5)

    csv(data.frame(locus_id = rownames(fit$rotation), fit$rotation,
      check.names = FALSE), paste0(prefix, "_PCA_loadings.csv"))
    # Diagnostic: correlation between PC scores and individual call rate
    cr <- rowMeans(!is.na(p$G))
    diag_pca <- lapply(seq_len(min(5L, ncol(fit$x))), function(j) {
      r <- suppressWarnings(stats::cor(fit$x[, j], cr, method = "spearman"))
      data.frame(axis = j, rho_PC_callrate = r)
    })
    csv(do.call(rbind, diag_pca), paste0(prefix, "_PCA_missingness_diagnostic.csv"))
    n_axes <- min(3L, ncol(fit$x))
    scores <- data.frame(p$meta, fit$x[, seq_len(n_axes), drop = FALSE], check.names = FALSE)

    # 2. Species x site combinations actually observed
    species_order <- names(species_shapes)
    site_order <- dict$site_code
    species_values <- as.character(scores$species)
    site_values <- as.character(scores$site_code)
    if (any(!species_values %in% species_order)) stop("Species without a defined symbol in species_shapes.")
    if (any(!site_values %in% names(site_colors))) stop("Site without a defined colour in site_colors.")
    if (any(!site_values %in% site_order)) stop("Site missing from the dictionary.")

    counts <- as.data.frame(
      table(species = factor(species_values, levels = species_order),
        site_code = factor(site_values, levels = site_order)),
      stringsAsFactors = FALSE)
    names(counts)[names(counts) == "Freq"] <- "N"

    # No legend entry for absent combinations
    legend_df <- counts[counts$N > 0L, , drop = FALSE]
    legend_df$species <- as.character(legend_df$species)
    legend_df$site_code <- as.character(legend_df$site_code)
    legend_df <- legend_df[order(match(legend_df$species, species_order),
      match(legend_df$site_code, site_order)), , drop = FALSE]
    rownames(legend_df) <- NULL
    dict_idx <- match(legend_df$site_code, dict$site_code)
    legend_df$site <- dict$site[dict_idx]
    legend_df$region <- dict$region[dict_idx]
    legend_df$key <- paste(legend_df$species, legend_df$site_code, sep = "__")
    legend_df$label <- sprintf("%s - (%s) %s - N=%d",
      legend_df$species, legend_df$region, legend_df$site, legend_df$N)
    # Colour depends only on the site; symbol depends only on the species
    legend_df$color <- unname(site_colors[legend_df$site_code])
    legend_df$shape <- unname(species_shapes[legend_df$species])
    group_colors <- setNames(legend_df$color, legend_df$key)
    group_shapes <- setNames(legend_df$shape, legend_df$key)
    scores$species_site <- factor(paste(species_values, site_values, sep = "__"),
      levels = legend_df$key)
    stopifnot(!anyNA(scores$species_site), sum(legend_df$N) == nrow(scores))

    # 3. Export numerical results and legend
    csv(scores, paste0(prefix, "_PCA_scores.csv"))
    csv(data.frame(PC = seq_along(variance), variance_percent = variance),
      paste0(prefix, "_PCA_variance.csv"))
    csv(legend_df, paste0(prefix, "_PCA_legend.csv"))
    if (SAVE_PCA_OBJECT) saveRDS(fit, file.path(OUTDIR, "objects", paste0(prefix, "_PCA.rds")))
    if (n_axes < 2L) return(invisible(fit))

    # 4. PCA planes to plot
    axis_pairs <- list(c(1L, 2L))
    if (n_axes >= 3L) axis_pairs <- c(axis_pairs, list(c(1L, 3L), c(2L, 3L)))
    # Figure size adapted to sample labels and the detailed legend
    figure_width <- 17
    figure_height <- max(9, 2 + 0.27 * nrow(legend_df))
    label_size <- 2.6

    # 5. Plots
    for (axes in axis_pairs) {
      ax <- paste0("PC", axes)
      g <- ggplot2::ggplot(scores,
        ggplot2::aes(x = .data[[ax[1L]]], y = .data[[ax[2L]]],
          color = species_site, shape = species_site)) +
        ggplot2::geom_point(size = 2.9, alpha = 0.90, stroke = 0.7) +
        # Sample IDs in black for readability; this layer is excluded from the legend
        ggrepel::geom_text_repel(
          mapping = ggplot2::aes(x = .data[[ax[1L]]], y = .data[[ax[2L]]], label = sample_id),
          inherit.aes = FALSE, color = "black", size = label_size, seed = 26012026,
          box.padding = 0.35, point.padding = 0.25, force = 1.5, force_pull = 1,
          max.overlaps = Inf, max.time = 10, max.iter = 100000,
          min.segment.length = 0, segment.color = "grey55", segment.size = 0.25,
          segment.alpha = 0.7, show.legend = FALSE) +
        # Colour and shape scales share name, breaks and labels: merged into one legend
        ggplot2::scale_color_manual(name = "Species - site", values = group_colors,
          breaks = legend_df$key, labels = legend_df$label, drop = FALSE) +
        ggplot2::scale_shape_manual(name = "Species - site", values = group_shapes,
          breaks = legend_df$key, labels = legend_df$label, drop = FALSE) +
        ggplot2::guides(
          color = ggplot2::guide_legend(order = 1, ncol = 1,
            override.aes = list(alpha = 1, size = 3.4)),
          shape = ggplot2::guide_legend(order = 1, ncol = 1)) +
        ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.12)) +
        ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.12)) +
        ggplot2::labs(title = prefix,
          subtitle = sprintf("N=%d individuals; %d SNPs", nrow(p$G), ncol(p$G)),
          x = sprintf("PC%d (%.1f%%)", axes[1L], variance[axes[1L]]),
          y = sprintf("PC%d (%.1f%%)", axes[2L], variance[axes[2L]])) +
        ggplot2::theme_bw(base_size = 11) +
        ggplot2::theme(panel.grid = ggplot2::element_blank(),
          legend.position = "right",
          legend.text = ggplot2::element_text(size = 9),
          legend.title = ggplot2::element_text(size = 10),
          legend.key.height = grid::unit(0.55, "cm"),
          plot.title = ggplot2::element_text(size = 11),
          plot.margin = ggplot2::margin(t = 12, r = 12, b = 12, l = 12))
      stem <- file.path(OUTDIR, "figures", paste0(prefix, "_PCA_", ax[1L], "_", ax[2L]))
      ggplot2::ggsave(filename = paste0(stem, ".png"), plot = g, width = figure_width,
        height = figure_height, units = "in", dpi = 320, limitsize = FALSE)
      if (EXPORT_PDF) {
        ggplot2::ggsave(filename = paste0(stem, ".pdf"), plot = g, width = figure_width,
          height = figure_height, units = "in", limitsize = FALSE)
      }
    }
    invisible(fit)
  }

  # ---------- Orchestration ----------
  # Panels: COMMON_species_site (all species together; the only panel on which
  # species may be compared) plus one panel per species. Each is analysed with all
  # SNPs ("all_quality") and with uniquely mapped SNPs ("unique_mapping").
  sources <- list(COMMON_species_site = base)
  for (sp in unique(as.character(base$meta$species)))
    sources[[clean(sp)]] <- subpanel(base, rows = which(base$meta$species == sp))
  summaries <- list()
  analyze <- function(b, prefix, common) {
    if (is.null(b)) return(invisible(NULL))
    summaries[[length(summaries) + 1L]] <<- data.frame(panel = prefix,
      N = nrow(b$callable$G), callable_L = ncol(b$callable$G), structure_L = ncol(b$structure$G))
    diversity(b$callable, prefix)
    if (common) {
      wc_analysis(b$callable, "species", prefix)
      wc_analysis(b$callable, "species_site", prefix)
    } else wc_analysis(b$callable, "site_code", prefix)
    if (ncol(b$structure$G) >= MIN_LOCI && nrow(b$structure$G) >= 3L) {
      pca(b$structure, prefix)
      if (!common) duplicate_check(b$structure, prefix)
      if (!common && RUN_LD_SENSITIVITY) {
        q <- ld_prune(b$structure, prefix)
        if (!is.null(q)) pca(q, paste0(prefix, "_LDpruned_sensitivity"))
      }
    } else note(prefix, ": PCA not performed, insufficient MAC-filtered panel.")
  }
  modes <- if (RUN_UNIQUE_MAPPING) c(FALSE, TRUE) else FALSE
  for (mapped in modes) for (nm in names(sources)) {
    prefix <- paste(if (mapped) "unique_mapping" else "all_quality", nm, sep = "_")
    b <- build(sources[[nm]], prefix, mapped = mapped)
    # No silent tryCatch: a statistical error stops the pipeline
    analyze(b, prefix, nm == "COMMON_species_site")
  }
  # Call-rate sensitivity: same QC individuals, alternative locus call-rate thresholds.
  # Singleton cells are excluded as in the main analysis.
  if (RUN_THRESHOLD_SENSITIVITY) for (thr in SENSITIVITY_THRESHOLDS) {
    if (abs(thr - LOCUS_CALL_MIN) < 1e-8) next
    for (nm in names(sources)) {
      prefix <- paste0("sensitivity_CR", round(100 * thr), "_", nm)
      b <- build(sources[[nm]], prefix, threshold = thr)
      if (is.null(b)) next
      if (RUN_SENSITIVITY_ANALYSES) analyze(b, prefix, nm == "COMMON_species_site") else {
        diversity(b$callable, prefix)
        summaries[[length(summaries) + 1L]] <- data.frame(panel = prefix,
          N = nrow(b$callable$G), callable_L = ncol(b$callable$G), structure_L = ncol(b$structure$G))
      }
    }
  }
  if (length(summaries)) csv(do.call(rbind, summaries), "PANEL_SUMMARY.csv")
  capture.output(sessionInfo(), file = file.path(OUTDIR, "sessionInfo.txt"))
  pars <- mget(c("ENCODING", "REP_MIN", "QC_CORE_CALLRATE", "QC_INDIVIDUAL_MIN",
    "LOCUS_CALL_MIN", "MIN_MAC", "MIN_N_GROUP", "MIN_LOCI", "N_BOOT", "BOOT_BP",
    "LD_R2_MAX", "LD_WINDOW_BP", "RUN_UNIQUE_MAPPING", "RUN_THRESHOLD_SENSITIVITY",
    "RUN_SENSITIVITY_ANALYSES"), envir = environment())
  saveRDS(pars, file.path(OUTDIR, "objects", "parameters.rds"))
  writeLines(notes, file.path(OUTDIR, "analysis_notes.txt"))
  writeLines(c(
    "LIMITATIONS AND INTERPRETATION",
    "Diversity is relative to ascertained DArT SNPs; it is neither genomic nucleotide diversity (pi) nor Watterson's theta.",
    "Compare species only on COMMON_species_site, never between species-specific panels.",
    "Loci monomorphic within a group are kept for diversity. No MAC/MAF filter for diversity/FST.",
    "FIS_ratio_He = 1 - mean(Ho)/mean(He). FIS_ratio_uHe uses uHe; it is not the WC FIS.",
    "Species-level FIS pooling all sites is descriptive and sensitive to the Wahlund effect.",
    "WC FIS with groups = sites estimates within-site deficit in each species, not that of the pooled sample.",
    "WC FIS with groups = species on the common panel remains sensitive to within-species geographic structure.",
    "Shared_sites_equal_weight: mean contrast between species over their eligible shared sites only.",
    "Without shared sites, a species effect adjusted for site is not identifiable without further assumptions.",
    "No species*site factorial model is imposed automatically on an incomplete or confounded design.",
    "No p-values or automatic decisions on contrasts. 95% CIs are pointwise, not simultaneous.",
    "Bootstrap is conditional on the observed individuals and panel; it excludes SNP discovery uncertainty.",
    "All_quality: tag-level CIs assume approximate independence; residual LD may make them too narrow.",
    "Unique_mapping: arbitrary 1 Mb physical blocks; test other block sizes and mapping quality.",
    "Unique mapping on a single-species reference guarantees neither orthology nor absence of reference bias.",
    "One SNP per tag does not remove longer-distance LD. LD pruning is used only as a within-species PCA sensitivity analysis.",
    "Do not automatically filter on HWE or FIS before estimating FIS. Ho > 0.6 is a flag, not proof of paralogy.",
    "Potential duplicates and related individuals must be confirmed, then followed by a sensitivity analysis with documented exclusions.",
    "No plate adjustment. Technical effects may be confounded with species/site.",
    "The aggregated report does not allow true read-level QC or a per-genotype depth filter.",
    "PCA: centred, unstandardised dosages; panel-wide mean imputation used for PCA only.",
    "Within-species PCA on a species-specific panel: do not reuse the global PCA to conclude absence of local structure.",
    "These PCA/FST results alone do not demonstrate hybridisation, migration, adaptation or distinct species.",
    "Check logs, QC tables, extreme Ho, call rates, loadings and PC-call rate correlation before interpretation."
  ), file.path(OUTDIR, "INTERPRETATION.txt"))
  cat("Finished:", format(Sys.time()), "\nResults:", normalizePath(OUTDIR), "\n")
  invisible(TRUE)
}
main()
