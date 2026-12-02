#!/usr/bin/env Rscript
# ==============================================================================
# SPICARA STAIRWAY PLOT 2
# Folded site frequency spectra (SFS), Stairway Plot 2 blueprints and Ne(t)
# figures, per species, from DArTseq SNP genotypes.
#
# What it does:
#   1. Imports a DArT "SNP_mapping" report and applies documented species
#      identification corrections.
#   2. Applies technical SNP filters and per-species individual QC.
#   3. For each species (all sites pooled, and optionally its largest site),
#      builds a folded SFS with hypergeometric projection to a common number of
#      gene copies, choosing the projection size that maximises the expected
#      number of segregating SNPs.
#   4. Writes Stairway Plot 2 blueprint files for several sensitivity variants
#      (singleton masking, total-length multipliers) plus a shell launcher.
#   5. Optionally runs Stairway Plot 2 (Java) and plots Ne through time from
#      any existing "final.summary" results.
#
# Demographic results are EXPLORATORY (see INTERPRETATION_STAIRWAY.txt).
#
# Input : DArT SNP_mapping CSV with columns AlleleID, CloneID, RepAvg, CallRate
#         and one column per sample named SP26<site letter><number>.
# Usage : Rscript 05_spicara_stairway.R INPUT_SNP_mapping.csv OUTDIR [metadata.csv]
#         The optional metadata CSV may contain: sample_id, species, site_code.
#         Its values override those parsed from the report.
#
# Workflow: run once to create the SFS and blueprints; run Stairway Plot 2
#           (stairway/run_stairway.sh, or set RUN_STAIRWAY <- TRUE); then re-run
#           this script to draw the Ne(t) figures from the results.
#
# Required packages: data.table, ggplot2
# External software (optional): Java + Stairway Plot 2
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
    stop("Usage: Rscript 05_spicara_stairway.R INPUT_SNP_mapping.csv OUTDIR [metadata.csv]")
  }
  INPUT <- args[1L]
  OUTDIR <- if (length(args) >= 2L) args[2L] else "Spicara_stairway"
  META_FILE <- if (length(args) >= 3L) args[3L] else NULL

  # ---------- Parameters ----------
  ENCODING <- "auto"                # "auto", "dart" (0=ref, 1=alt, 2=het) or "dosage"
  REP_MIN <- 0.99                   # minimum DArT reproducibility (RepAvg)
  QC_CORE_CALLRATE <- 0.90          # call rate defining the QC core panel (per species)
  QC_INDIVIDUAL_MIN <- 0.80         # minimum individual call rate on the QC core panel
  MIN_QC_LOCI <- 100L               # minimum number of loci in the QC core
  MIN_IND_STAIRWAY <- 8L            # minimum individuals per analysed group
  MIN_SNP_SFS <- 500L               # minimum expected polymorphic SNPs in the projected SFS
  MAX_PROJ_COPIES <- 200L           # cap on gene copies after projection
  PROJ_OVERRIDE <- c()              # manual projection size, e.g. c("Spicara_smaris__all_sites" = 120)

  # --- Demographic parameters: PLACEHOLDER VALUES, MUST BE JUSTIFIED ---
  TAG_LENGTH_BP <- 69               # length of a DArTseq tag (approximation)
  L_MULTIPLIER <- c(1)              # sensitivity: c(1, 2, 5) = unreported invariant tags
  MU <- 1e-8                        # mutations/site/generation: replace with a justified value
  GEN_TIME <- c("Spicara smaris" = 2, "Spicara maena" = 2, "Spicara flexuosum" = 2) # years/generation
  BIN_MIN_VARIANTS <- c(1L, 2L)     # 2 = singletons masked (sensitivity)
  RUN_LARGEST_SITE <- TRUE          # sensitivity: also analyse only the largest site of each species

  # --- Stairway Plot 2 (Java) ---
  STAIRWAY_DIR <- ""                # path to the "stairway_plot_es" folder; empty = blueprints only
  RUN_STAIRWAY <- FALSE             # TRUE = run Java automatically (requires STAIRWAY_DIR)
  NINPUT <- 200L                    # number of subsampled SFS replicates
  EXPORT_PDF <- TRUE
  packages <- c("data.table", "ggplot2")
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
  site_colors <- c(M = "#0072B2", C = "#D55E00", L = "#009E73", T = "#CC79A7",
    A = "#E69F00", B = "#56B4E9", V = "#555555")
  species_shapes <- c("Spicara smaris" = 16, "Spicara maena" = 17, "Spicara flexuosum" = 15)
  cat("Start:", format(Sys.time()), "\n", R.version.string, "\n")
  note("Pooled data: no adjustment for technical batch. Tests are not batch-adjusted.")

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
  # Species are read from the preamble line with the most "Spicara <epithet>" matches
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
  # DArT codes: 0 = ref homozygote, 1 = alt homozygote, 2 = heterozygote.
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

  # ---------- Technical and individual QC (same as in the other analyses) ----------
  keep <- is.finite(base$loci$reproducibility) & base$loci$reproducibility >= REP_MIN &
    !is.na(base$loci$clone_id) & nzchar(base$loci$clone_id)
  base <- subpanel(base, cols = which(keep))
  ord <- order(base$loci$clone_id, -base$loci$reproducibility, base$loci$locus_id)
  qcb <- subpanel(base, cols = sort(ord[!duplicated(base$loci$clone_id[ord])]))
  qc <- lapply(unique(as.character(qcb$meta$species)), function(sp) {
    ii <- which(qcb$meta$species == sp); x <- qcb$G[ii, , drop = FALSE]
    core <- colMeans(!is.na(x)) >= QC_CORE_CALLRATE
    if (sum(core) < MIN_QC_LOCI) stop("Insufficient QC core for ", sp)
    cr <- rowMeans(!is.na(x[, core, drop = FALSE]))
    data.frame(qcb$meta[ii, , drop = FALSE], n_core = sum(core), core_callrate = cr, retained = cr >= QC_INDIVIDUAL_MIN)
  })
  qc <- do.call(rbind, qc); qc <- qc[match(base$meta$sample_id, qc$sample_id), , drop = FALSE]
  csv(qc, "individual_QC.csv"); rm(qcb)
  base <- subpanel(base, rows = which(qc$retained))
  base$meta$species <- droplevels(base$meta$species)
  note("After individual QC: ", nrow(base$G), " individuals; excluded: ", paste(qc$sample_id[!qc$retained], collapse = ", "))
  print(table(base$meta$species, base$meta$site_code))

  SP_DIR <- file.path(OUTDIR, "stairway"); dir.create(SP_DIR, showWarnings = FALSE)
  sp_colors <- c("Spicara smaris" = "#0072B2", "Spicara maena" = "#D55E00", "Spicara flexuosum" = "#009E73")

  # ---------- Folded SFS with hypergeometric projection ----------
  # For a group, keep one SNP per tag: highest number of called gene copies WITHIN
  # the group, then reproducibility. Polymorphism is never used for the choice.
  # Returns, per retained SNP: called gene copies (n), alternate allele count (a).
  prepare <- function(p) {
    n <- 2L * colSums(!is.na(p$G)); a <- colSums(p$G, na.rm = TRUE)
    o <- order(p$loci$clone_id, -n, -p$loci$reproducibility, p$loci$locus_id)
    k <- sort(o[!duplicated(p$loci$clone_id[o])])
    list(n = n[k], a = a[k], loci = p$loci[k, , drop = FALSE])
  }
  # Expected number of segregating SNPs after projecting every locus down to m copies
  seg_expected <- function(n, a, m) {
    ok <- n >= m
    if (!any(ok)) return(c(loci = 0, seg = 0))
    p0 <- stats::dhyper(0, a[ok], n[ok] - a[ok], m); pm <- stats::dhyper(m, a[ok], n[ok] - a[ok], m)
    c(loci = sum(ok), seg = sum(1 - p0 - pm))
  }
  # Folded SFS (expected counts of minor-allele classes 1..m/2) after projection to m copies;
  # also returns the expected number of monomorphic loci
  folded_sfs <- function(n, a, m) {
    ok <- n >= m; n <- n[ok]; a <- a[ok]
    P <- vapply(0:m, function(j) stats::dhyper(j, a, n - a, m), numeric(length(n)))
    f <- vapply(seq_len(m / 2), function(k) if (k == m - k) sum(P[, k + 1]) else sum(P[, k + 1]) + sum(P[, m - k + 1]), numeric(1))
    list(sfs = f, mono = sum(P[, 1]) + sum(P[, m + 1]), loci = length(n))
  }

  # Groups to analyse: each species with all sites pooled, plus (optionally) its largest site
  groups <- list()
  for (sp in levels(base$meta$species)) {
    ii <- which(base$meta$species == sp)
    groups[[length(groups) + 1L]] <- list(sp = sp, subset = "all_sites", idx = ii, name = clean(paste0(sp, "__all_sites")))
    if (RUN_LARGEST_SITE) {
      tt <- table(base$meta$site_code[ii]); top <- names(which.max(tt))
      if (length(tt) > 1L) groups[[length(groups) + 1L]] <- list(sp = sp, subset = paste0("site_", top),
        idx = ii[base$meta$site_code[ii] == top], name = clean(paste0(sp, "__site_", top)))
    }
  }
  summary_list <- list(); sfs_out <- list(); blueprints <- list()
  for (g in groups) {
    if (length(g$idx) < MIN_IND_STAIRWAY) { note(g$name, ": ", length(g$idx), " individuals, fewer than ", MIN_IND_STAIRWAY, "; skipped."); next }
    p <- subpanel(base, rows = g$idx); pr <- prepare(p)
    # Choose the projection size m (even) maximising the expected number of segregating SNPs
    cand <- seq(8L, min(MAX_PROJ_COPIES, max(pr$n)), by = 2L)
    sc <- do.call(rbind, lapply(cand, function(m) { z <- seg_expected(pr$n, pr$a, m); data.frame(m = m, loci = z[1], seg = z[2]) }))
    sc <- sc[sc$seg >= MIN_SNP_SFS, , drop = FALSE]
    if (!nrow(sc)) { note(g$name, ": no m with at least ", MIN_SNP_SFS, " expected SNPs; skipped."); next }
    csv(sc, paste0(g$name, "_projection_candidates.csv"))
    m <- if (g$name %in% names(PROJ_OVERRIDE)) as.integer(PROJ_OVERRIDE[[g$name]]) else sc$m[which.max(sc$seg)]
    if (m %% 2L) stop("The number of projected copies must be even: ", g$name)
    fs <- folded_sfs(pr$n, pr$a, m)
    csv(data.frame(minor_allele_count = seq_len(m / 2), expected_SNP_count = fs$sfs), paste0(g$name, "_folded_SFS_m", m, ".csv"))
    summary_list <- c(summary_list, list(data.frame(group = g$name, species = g$sp, subset = g$subset, individuals = length(g$idx),
      max_copies = max(pr$n), projected_copies = m, tags_used = fs$loci,
      expected_SNPs = sum(fs$sfs), expected_singletons = fs$sfs[1], expected_monomorphic = fs$mono)))
    gp <- ggplot2::ggplot(sc, ggplot2::aes(m, seg)) + ggplot2::geom_line(color = "#0072B2") + ggplot2::geom_point(size = 1) +
      ggplot2::geom_vline(xintercept = m, linetype = 2) + ggplot2::theme_bw() +
      ggplot2::labs(title = g$name, subtitle = "Expected polymorphic SNPs vs. projected gene copies; dashed line: chosen value",
        x = "Gene copies after projection", y = "Expected polymorphic SNPs")
    ggplot2::ggsave(file.path(OUTDIR, "figures", paste0(g$name, "_projection_choice.png")), gp, width = 8, height = 5, dpi = 220)
    # One Stairway Plot 2 blueprint per variant (L multiplier x minimum SFS bin)
    for (mult in L_MULTIPLIER) for (bmin in BIN_MIN_VARIANTS) {
      if (bmin > m / 2) next
      Lval <- round(fs$loci * TAG_LENGTH_BP * mult)   # total number of sites represented
      id <- paste0(g$name, "__m", m, "__L", mult, "x__bin", bmin)
      pdir <- file.path(normalizePath(SP_DIR), id); dir.create(pdir, showWarnings = FALSE, recursive = TRUE)
      # Numbers of random breakpoints (nrand) used by Stairway Plot 2
      nr <- unique(pmax(1L, c(floor((m - 2) / 4), floor((m - 2) / 2), floor(3 * (m - 2) / 4), m - 2)))
      bp <- file.path(pdir, paste0(id, ".blueprint"))
      writeLines(c(paste0("popid: ", id), paste0("nseq: ", m), paste0("L: ", Lval), "whether_folded: true",
        paste0("SFS: ", paste(round(fs$sfs), collapse = " ")),
        paste0("smallest_size_of_SFS_bin_used_for_estimation: ", bmin),
        paste0("largest_size_of_SFS_bin_used_for_estimation: ", m / 2),
        "pct_training: 0.67", paste0("nrand: ", paste(nr, collapse = " ")),
        paste0("project_dir: ", pdir), paste0("stairway_plot_dir: ", if (nzchar(STAIRWAY_DIR)) normalizePath(STAIRWAY_DIR, mustWork = FALSE) else "PATH/TO/stairway_plot_es"),
        paste0("ninput: ", NINPUT), paste0("mu: ", MU), paste0("year_per_generation: ", GEN_TIME[[g$sp]]),
        paste0("plot_title: ", id), "xrange: 0.1,100000", "yrange: 0,0", "xspacing: 2", "yspacing: 2", "fontsize: 12"), bp)
      blueprints[[id]] <- list(file = bp, dir = pdir, species = g$sp, subset = g$subset, mult = mult, bin = bmin, m = m, L = Lval)
    }
    sfs_out[[g$name]] <- fs
  }
  if (!length(summary_list)) stop("No analysable group.")
  summary_tab <- do.call(rbind, summary_list); csv(summary_tab, "Stairway_SFS_summary.csv")
  print(summary_tab)
  bp_df <- do.call(rbind, lapply(names(blueprints), function(i) data.frame(id = i, species = blueprints[[i]]$species, subset = blueprints[[i]]$subset,
    L_multiplier = blueprints[[i]]$mult, min_bin = blueprints[[i]]$bin, nseq = blueprints[[i]]$m, L = blueprints[[i]]$L, blueprint = blueprints[[i]]$file)))
  csv(bp_df, "Stairway_blueprints.csv")
  # Shell launcher that runs every blueprint through Stairway Plot 2
  sh <- c("#!/usr/bin/env bash", "# Run from this folder. Adjust STAIRWAY_DIR if needed.",
    paste0("STAIRWAY_DIR=", shQuote(if (nzchar(STAIRWAY_DIR)) normalizePath(STAIRWAY_DIR, mustWork = FALSE) else "PATH/TO/stairway_plot_es")), "set -e")
  for (i in names(blueprints)) sh <- c(sh, paste0("cd ", shQuote(blueprints[[i]]$dir)),
    paste0("java -cp \"$STAIRWAY_DIR\" Stairbuilder ", shQuote(basename(blueprints[[i]]$file))),
    paste0("bash ", shQuote(paste0(basename(blueprints[[i]]$file), ".sh"))))
  writeLines(sh, file.path(SP_DIR, "run_stairway.sh"))

  # ---------- Optional execution of Stairway Plot 2 ----------
  if (RUN_STAIRWAY) {
    if (!nzchar(STAIRWAY_DIR) || !dir.exists(STAIRWAY_DIR)) stop("Invalid STAIRWAY_DIR.")
    if (!nzchar(Sys.which("java"))) stop("Java not found in PATH.")
    for (i in names(blueprints)) {
      old <- setwd(blueprints[[i]]$dir)
      r1 <- system2("java", c("-cp", shQuote(normalizePath(STAIRWAY_DIR)), "Stairbuilder", shQuote(basename(blueprints[[i]]$file))))
      shf <- paste0(basename(blueprints[[i]]$file), ".sh")
      if (r1 == 0L && file.exists(shf)) system2("bash", shQuote(shf)) else note("Stairbuilder failed for ", i)
      setwd(old)
    }
  }

  # ---------- Read existing results and draw figures ----------
  # Parse a Stairway Plot 2 "final.summary" file (median and 75% / 95% intervals of Ne)
  read_summary <- function(f) {
    d <- utils::read.table(f, header = TRUE, sep = "\t", check.names = FALSE, comment.char = "", stringsAsFactors = FALSE)
    pick <- function(pat) { z <- grep(pat, names(d), value = TRUE); if (!length(z)) stop("Column not found: ", pat, " in ", f); z[1] }
    data.frame(year = d[[pick("^year")]], Ne = d[[pick("^Ne_median")]], lo95 = d[[pick("^Ne_2\\.5")]], hi95 = d[[pick("^Ne_97\\.5")]],
      lo75 = d[[pick("^Ne_12\\.5")]], hi75 = d[[pick("^Ne_87\\.5")]])
  }
  res <- list()
  for (i in names(blueprints)) {
    f <- list.files(blueprints[[i]]$dir, pattern = "final\\.summary$", recursive = TRUE, full.names = TRUE)
    if (!length(f)) next
    d <- tryCatch(read_summary(f[1]), error = function(e) { note("Cannot read ", i, ": ", conditionMessage(e)); NULL })
    if (is.null(d)) next
    d$id <- i; d$species <- blueprints[[i]]$species; d$subset <- blueprints[[i]]$subset
    d$mult <- blueprints[[i]]$mult; d$bin <- blueprints[[i]]$bin; res[[i]] <- d
  }
  # Save a ggplot as PNG (and PDF if EXPORT_PDF)
  save_fig <- function(g, stem, w, h) {
    ggplot2::ggsave(file.path(OUTDIR, "figures", paste0(stem, ".png")), g, width = w, height = h, dpi = 320)
    if (EXPORT_PDF) ggplot2::ggsave(file.path(OUTDIR, "figures", paste0(stem, ".pdf")), g, width = w, height = h,
      device = if (capabilities("cairo")) grDevices::cairo_pdf else "pdf")
  }
  if (length(res)) {
    R <- do.call(rbind, res); csv(R, "Stairway_Ne_all_curves.csv")
    th <- ggplot2::theme_bw() + ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "bottom")
    xl <- "Time before present (years; depends on mu and generation time)"
    main_curves <- R[R$subset == "all_sites" & R$bin == min(BIN_MIN_VARIANTS) & R$mult == L_MULTIPLIER[1], ]
    if (nrow(main_curves)) {
      g <- ggplot2::ggplot(main_curves, ggplot2::aes(year, Ne, color = species, fill = species)) +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = lo95, ymax = hi95), alpha = .15, color = NA) +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = lo75, ymax = hi75), alpha = .25, color = NA) +
        ggplot2::geom_line(linewidth = .9) + ggplot2::facet_wrap(~species, scales = "free") +
        ggplot2::scale_x_log10() + ggplot2::scale_y_log10() +
        ggplot2::scale_color_manual(values = sp_colors, guide = "none") + ggplot2::scale_fill_manual(values = sp_colors, guide = "none") +
        ggplot2::labs(x = xl, y = "Ne (log scale)", title = "Stairway Plot 2: Ne through time",
          subtitle = "Median; shaded areas: 75% and 95% of SFS subsamples. Exploratory: see caveats.") + th
      save_fig(g, "Stairway_Ne_by_species", 14, 5)
      g2 <- ggplot2::ggplot(main_curves, ggplot2::aes(year, Ne, color = species)) +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = lo95, ymax = hi95, fill = species), alpha = .12, color = NA) + ggplot2::geom_line(linewidth = .9) +
        ggplot2::scale_x_log10() + ggplot2::scale_y_log10() + ggplot2::scale_color_manual("Species", values = sp_colors) +
        ggplot2::scale_fill_manual("Species", values = sp_colors) + ggplot2::labs(x = xl, y = "Ne (log scale)", title = "Comparison of the three species (same mu and L; assumptions not validated)") + th
      save_fig(g2, "Stairway_Ne_overlay", 10, 6)
    }
    R$variant <- paste0("bin>=", R$bin, " ; L x", R$mult)
    g3 <- ggplot2::ggplot(R, ggplot2::aes(year, Ne, color = variant, linetype = subset)) + ggplot2::geom_line(linewidth = .7) +
      ggplot2::facet_wrap(~species, scales = "free") + ggplot2::scale_x_log10() + ggplot2::scale_y_log10() +
      ggplot2::labs(x = xl, y = "Ne (log scale)", color = "Variant", linetype = "Subset", title = "Sensitivity: singletons, length L, site") + th
    save_fig(g3, "Stairway_sensitivity", 15, 6)
  } else note("No final.summary file found: run Stairway Plot 2 (stairway/run_stairway.sh), then re-run this script to draw the figures.")
  writeLines(notes, file.path(OUTDIR, "analysis_notes.txt")); capture.output(sessionInfo(), file = file.path(OUTDIR, "sessionInfo.txt"))
  writeLines(c("INTERPRETATION AND LIMITATIONS",
    "Stairway Plot assumes a single panmictic population and independent SNPs: geographic structure can create spurious declines or expansions.",
    "The SFS comes from DArTseq SNPs discovered across all samples: ascertainment bias is possible for rare frequencies.",
    "L (total sites) is unknown: a 69 bp tag is an approximation, and tags without SNPs are absent from the SNP report. A proportional error in L mainly shifts the Ne values and the time axis, with little effect on the shape.",
    "mu and generation time are placeholder values: they set the absolute scale of the curves and are not estimated from the data.",
    "Singletons are sensitive to genotyping errors; compare the bin>=1 and bin>=2 variants.",
    "With a small sample, recent and ancient episodes are poorly resolved. Intervals reflect SFS subsampling, not uncertainty in mu, L, structure or ascertainment.",
    "The three species are not comparable in absolute Ne without justified assumptions on mu, generation time and L for each."),
    file.path(OUTDIR, "INTERPRETATION_STAIRWAY.txt"))
  cat("Finished:", format(Sys.time()), "\nResults:", normalizePath(OUTDIR), "\n")
  invisible(TRUE)
}
main()
