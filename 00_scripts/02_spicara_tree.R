#!/usr/bin/env Rscript
# ==============================================================================
# SPICARA NEIGHBOR-JOINING TREE
# Distance-based (neighbor-joining, NJ) tree of all individuals, built from
# DArTseq SNP genotypes.
#
# What it does:
#   1. Imports a DArT "SNP_mapping" report (one row per SNP) and parses species
#      and site information from the sample IDs / report preamble.
#   2. Applies documented species-identification corrections.
#   3. Applies technical SNP filters and per-species individual QC.
#   4. Builds a tree panel: SNPs called in every species, one SNP per tag,
#      minimum minor allele count.
#   5. Computes pairwise genotype distances that tolerate missing data.
#   6. Builds an NJ tree with locus-level bootstrap supports.
#   7. Reports each individual's nearest neighbour to help check identifications.
#   8. Draws the tree (colour = site, symbol = species).
#
# Input : DArT SNP_mapping CSV with columns AlleleID, CloneID, RepAvg, CallRate
#         and one column per sample named SP26<site letter><number>.
# Usage : Rscript 04_spicara_tree.R INPUT_SNP_mapping.csv OUTDIR [metadata.csv]
#         The optional metadata CSV may contain: sample_id, species, site_code.
#         Its values override those parsed from the report.
#
# Output (in OUTDIR): tables/, figures/, objects/, analysis.log,
#         analysis_notes.txt, INTERPRETATION_TREE.txt, sessionInfo.txt
#
# Required packages: data.table, ggplot2, ape
# Optional packages: ggtree (nicer figures), phangorn (midpoint-rooted tree)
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
    stop("Usage: Rscript 04_spicara_tree.R INPUT_SNP_mapping.csv OUTDIR [metadata.csv]")
  }
  INPUT <- args[1L]
  OUTDIR <- if (length(args) >= 2L) args[2L] else "Spicara_tree"
  META_FILE <- if (length(args) >= 3L) args[3L] else NULL

  # ---------- Parameters ----------
  ENCODING <- "auto"      # "auto", "dart" (0=ref, 1=alt, 2=het) or "dosage"
  REP_MIN <- 0.99         # minimum DArT reproducibility (RepAvg)
  QC_CORE_CALLRATE <- 0.90   # call rate defining the QC core panel (per species)
  QC_INDIVIDUAL_MIN <- 0.80  # minimum individual call rate on the QC core panel
  LOCUS_CALL_MIN <- 0.80  # locus call rate required in EACH species for the tree panel
  MIN_MAC <- 3L           # drops uninformative singletons for tree building
  MIN_QC_LOCI <- 100L     # minimum number of loci in the QC core
  MIN_LOCI <- 100L        # minimum number of loci in the tree panel
  MIN_SHARED_LOCI <- 500L # minimum shared loci for any pair of individuals
  N_BOOT <- 100L          # 0 = no bootstrap; 500 or more for the final version
  BOOT_MIN_SUPPORT <- 70  # minimum support displayed on the tree (%)
  MAPPED_ONLY <- FALSE    # TRUE = uniquely mapped loci only
  TIP_LABELS <- TRUE      # draw sample IDs at the tips
  EXPORT_PDF <- TRUE
  packages <- c("data.table", "ggplot2", "ape")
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
  # Fixed colour per site and fixed point shape per species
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
  # Keep reproducible SNPs with a valid tag, then pick one SNP per tag
  # (highest reproducibility) to build the per-species QC core.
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
  note("After individual QC: ", nrow(base$G), " individuals; excluded: ",
    paste(qc$sample_id[!qc$retained], collapse = ", "))
  print(table(base$meta$species))

  # ---------- Tree panel ----------
  p <- base
  if (MAPPED_ONLY) {
    k <- !is.na(p$loci$alignment_count) & p$loci$alignment_count == 1 & !is.na(p$loci$chromosome) & is.finite(p$loci$position)
    p <- subpanel(p, cols = which(k))
  }
  # Locus call rate must reach the threshold within EACH species
  k <- rep(TRUE, ncol(p$G))
  for (sp in levels(p$meta$species)) {
    ii <- which(p$meta$species == sp)
    if (length(ii)) k <- k & colMeans(!is.na(p$G[ii, , drop = FALSE])) >= LOCUS_CALL_MIN
  }
  p <- subpanel(p, cols = which(k))
  # One SNP per tag, then minimum minor allele count
  o <- order(p$loci$clone_id, -p$loci$reproducibility, p$loci$locus_id)
  p <- subpanel(p, cols = sort(o[!duplicated(p$loci$clone_id[o])]))
  a <- colSums(p$G, na.rm = TRUE); n2 <- 2 * colSums(!is.na(p$G))
  p <- subpanel(p, cols = which(pmin(a, n2 - a) >= MIN_MAC))
  if (ncol(p$G) < MIN_LOCI) stop("Insufficient tree panel: ", ncol(p$G), " loci.")
  note("Tree panel: ", nrow(p$G), " individuals; ", ncol(p$G), " SNPs (one per tag, MAC >= ", MIN_MAC, ").")
  csv(p$loci, "Tree_loci.csv")
  csv(data.frame(p$meta, callrate_panel = rowMeans(!is.na(p$G))), "Tree_individuals.csv")

  # ---------- Genotype distance with missing data ----------
  # d_ij = sum |g_i - g_j| / (2 x number of shared loci), using only loci
  # called in both individuals. Computed with cross-products of genotype indicator
  # matrices. Returns the distance matrix D and the shared-locus counts V.
  geno_dist <- function(G) {
    ok <- !is.na(G)
    A0 <- (ok & G == 0) * 1; A1 <- (ok & G == 1) * 1; A2 <- (ok & G == 2) * 1; M <- ok * 1
    S <- tcrossprod(A0, A1) + tcrossprod(A1, A0) + tcrossprod(A1, A2) + tcrossprod(A2, A1) +
      2 * (tcrossprod(A0, A2) + tcrossprod(A2, A0))
    V <- tcrossprod(M); D <- S / (2 * V); diag(D) <- 0
    list(D = D, V = V)
  }
  dd <- geno_dist(p$G); D <- dd$D; V <- dd$V
  rownames(D) <- colnames(D) <- rownames(V) <- colnames(V) <- p$meta$sample_id
  low <- which(V < MIN_SHARED_LOCI & upper.tri(V), arr.ind = TRUE)
  if (nrow(low)) {
    csv(data.frame(ind1 = rownames(V)[low[, 1]], ind2 = colnames(V)[low[, 2]], shared_loci = V[low]),
      "Tree_pairs_insufficient_shared_loci.csv")
    stop(nrow(low), " pairs share fewer than ", MIN_SHARED_LOCI, " loci. See the CSV; do not impute.")
  }
  if (anyNA(D)) stop("Missing distances: inspect highly incomplete individuals.")
  csv(as.data.frame(D), "Tree_distance_matrix.csv", TRUE)
  csv(as.data.frame(V), "Tree_shared_loci_per_pair.csv", TRUE)

  # ---------- Neighbor-joining tree and bootstrap over loci ----------
  tr <- ape::nj(D)
  tr$edge.length <- pmax(tr$edge.length, 0)  # NJ can yield small negative branch lengths
  if (N_BOOT > 0L) {
    fun <- function(x) { d <- geno_dist(x)$D; d[!is.finite(d)] <- max(d[is.finite(d)]); ape::nj(d) }
    cnt <- ape::boot.phylo(tr, p$G, fun, B = N_BOOT, quiet = TRUE)
    tr$node.label <- round(100 * cnt / N_BOOT)
  }
  ape::write.tree(tr, file.path(OUTDIR, "tables", "Tree_NJ.nwk"))
  saveRDS(list(tree = tr, dist = D), file.path(OUTDIR, "objects", "Tree_NJ.rds"))

  # ---------- Identification check: nearest neighbour ----------
  Dn <- D; diag(Dn) <- Inf
  nn <- apply(Dn, 1L, which.min)
  neighbour <- data.frame(sample_id = p$meta$sample_id, species = p$meta$species, site_code = p$meta$site_code,
    nearest = p$meta$sample_id[nn], nearest_species = p$meta$species[nn], nearest_site = p$meta$site_code[nn],
    distance = Dn[cbind(seq_len(nrow(Dn)), nn)], shared_loci = V[cbind(seq_len(nrow(V)), nn)])
  neighbour$species_differs <- neighbour$species != neighbour$nearest_species
  csv(neighbour, "Tree_nearest_neighbour.csv")
  if (any(neighbour$species_differs)) note("Individuals whose nearest neighbour belongs to another species: ",
    paste(neighbour$sample_id[neighbour$species_differs], collapse = ", "), " (to be checked, not proof of error).")

  # ---------- Legend consistent with the PCA figures: colour = site, symbol = species ----------
  species_order <- names(species_shapes)
  cnt_df <- as.data.frame(table(species = factor(as.character(p$meta$species), species_order),
    site_code = factor(p$meta$site_code, dict$site_code)), stringsAsFactors = FALSE)
  names(cnt_df)[3] <- "N"; lg <- cnt_df[cnt_df$N > 0, ]
  lg <- lg[order(match(lg$species, species_order), match(lg$site_code, dict$site_code)), ]
  lg$site <- dict$site[match(lg$site_code, dict$site_code)]; lg$region <- dict$region[match(lg$site_code, dict$site_code)]
  lg$key <- paste(lg$species, lg$site_code, sep = "__")
  lg$label <- sprintf("%s - (%s) %s - N=%d", lg$species, lg$region, lg$site, lg$N)
  lg$color <- unname(site_colors[lg$site_code]); lg$shape <- unname(species_shapes[lg$species])
  csv(lg, "Tree_legend.csv")
  meta <- data.frame(label = p$meta$sample_id, species_site = factor(paste(p$meta$species, p$meta$site_code, sep = "__"), lg$key),
    species = p$meta$species, site_code = p$meta$site_code)
  stopifnot(!anyNA(meta$species_site))
  cols <- setNames(lg$color, lg$key); shp <- setNames(lg$shape, lg$key)
  subtitle_txt <- sprintf("NJ; %d individuals; %d SNPs; distance = mean dosage difference per shared locus%s",
    nrow(p$G), ncol(p$G), if (N_BOOT > 0) sprintf("; supports >= %d %% (%d bootstrap replicates)", BOOT_MIN_SUPPORT, N_BOOT) else "")
  fig_height <- max(9, 2 + .27 * nrow(lg))
  # Save a ggplot as PNG (and PDF if EXPORT_PDF)
  save_fig <- function(g, stem, w = 17, h = fig_height) {
    ggplot2::ggsave(file.path(OUTDIR, "figures", paste0(stem, ".png")), g, width = w, height = h, dpi = 320, limitsize = FALSE)
    if (EXPORT_PDF) ggplot2::ggsave(file.path(OUTDIR, "figures", paste0(stem, ".pdf")), g, width = w, height = h, limitsize = FALSE,
      device = if (capabilities("cairo")) grDevices::cairo_pdf else "pdf")
  }

  # ---------- Tree figures ----------
  if (requireNamespace("ggtree", quietly = TRUE)) {
    # Add metadata, bootstrap supports, coloured/shaped tips, labels and legend
    decorate <- function(gt, title) {
      gt <- ggtree::`%<+%`(gt, meta)
      if (N_BOOT > 0L) gt <- gt + ggtree::geom_text2(ggplot2::aes(subset = !isTip & !is.na(suppressWarnings(as.numeric(label))) &
        suppressWarnings(as.numeric(label)) >= BOOT_MIN_SUPPORT, label = label), size = 2, hjust = 1.15, vjust = -0.4, color = "grey35")
      gt <- gt + ggtree::geom_tippoint(ggplot2::aes(color = species_site, shape = species_site), size = 2.9, alpha = .95)
      if (TIP_LABELS) gt <- gt + ggtree::geom_tiplab(size = 2.1, color = "black", offset = 0.002)
      gt + ggplot2::scale_color_manual("Species - site", values = cols, breaks = lg$key, labels = lg$label, drop = FALSE) +
        ggplot2::scale_shape_manual("Species - site", values = shp, breaks = lg$key, labels = lg$label, drop = FALSE) +
        ggplot2::guides(color = ggplot2::guide_legend(ncol = 1, override.aes = list(size = 3.4)), shape = ggplot2::guide_legend(ncol = 1)) +
        ggplot2::labs(title = title, subtitle = subtitle_txt) + ggplot2::theme(legend.position = "right",
          legend.text = ggplot2::element_text(size = 9), plot.margin = ggplot2::margin(12, 12, 12, 12))
    }
    save_fig(decorate(ggtree::ggtree(tr, layout = "equal_angle"), "Unrooted NJ tree"), "Tree_NJ_unrooted")
    if (requireNamespace("phangorn", quietly = TRUE)) {
      mid <- phangorn::midpoint(tr)
      save_fig(decorate(ggtree::ggtree(mid) + ggtree::geom_treescale(), "NJ tree, midpoint-rooted (arbitrary)"),
        "Tree_NJ_midpoint_rooted", 14, max(fig_height, 0.16 * nrow(p$G) + 3))
    } else note("phangorn not installed: midpoint-rooted tree not produced.")
  } else {
    # Fallback with base ape graphics when ggtree is unavailable
    note("ggtree not installed: using the ape version of the unrooted tree.")
    draw_tree <- function() {
      ape::plot.phylo(tr, type = "unrooted", show.tip.label = TIP_LABELS, cex = .45, no.margin = FALSE,
        main = "Unrooted NJ tree", sub = subtitle_txt, label.offset = 0.002)
      ape::tiplabels(pch = shp[as.character(meta$species_site)][match(tr$tip.label, meta$label)],
        col = cols[as.character(meta$species_site)][match(tr$tip.label, meta$label)], cex = 1.3, frame = "none", bg = NA)
      legend("topright", legend = lg$label, col = lg$color, pch = lg$shape, cex = .65, bty = "n")
    }
    png(file.path(OUTDIR, "figures", "Tree_NJ_unrooted.png"), width = 17, height = fig_height, units = "in", res = 320); draw_tree(); dev.off()
    if (EXPORT_PDF) { pdf(file.path(OUTDIR, "figures", "Tree_NJ_unrooted.pdf"), width = 17, height = fig_height); draw_tree(); dev.off() }
  }
  writeLines(notes, file.path(OUTDIR, "analysis_notes.txt"))
  capture.output(sessionInfo(), file = file.path(OUTDIR, "sessionInfo.txt"))
  writeLines(c("LIMITATIONS",
    "Distance tree (NJ) built from DArTseq SNP genotypes; it is neither a maximum-likelihood phylogeny nor a species tree.",
    "Within a species, structure may be reticulated (gene flow, incomplete lineage sorting): short branches and their supports do not describe a single genealogy.",
    "Without an outgroup, rooting is arbitrary; the unrooted tree is the primary representation.",
    "The bootstrap resamples SNPs (one per tag) as if they were independent; linkage disequilibrium can inflate supports.",
    "Highly incomplete individuals may cluster because of missing data; check Tree_individuals.csv.",
    "A nearest neighbour from another species is a signal to check (identification, contamination, hybridisation), not proof."),
    file.path(OUTDIR, "INTERPRETATION_TREE.txt"))
  cat("Finished:", format(Sys.time()), "\nResults:", normalizePath(OUTDIR), "\n")
  invisible(TRUE)
}
main()
