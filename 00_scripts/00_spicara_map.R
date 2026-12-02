#!/usr/bin/env Rscript
# ==============================================================================
# SPICARA SAMPLING MAP
# Map of sampling sites and species, built from a sampling spreadsheet.
#
# Style: colour = sampling site, symbol = species (same convention as the
#        NJ tree and PCA figures).
#
# What it does:
#   1. Reads individual-level sampling data (species, site coordinates) from
#      the "data" sheet of an Excel file.
#   2. Applies the same species-identification corrections as the genomic
#      analyses (name normalisation, SP26B07, all Carnon individuals).
#   3. Aggregates individuals per species x site and offsets symbols
#      horizontally when several species share a site.
#   4. Draws the map (Natural Earth background) and exports PNG and PDF.
#
# Input : Excel file with a sheet named "data" containing the columns
#         Ind_number, Genus, Species, Latitude_site, Longitude_site.
#         Sample IDs follow SP26<site letter><number> (e.g. SP26B07).
# Usage : Rscript 10_spicara_map.R sampling_data.xlsx [OUTDIR]
#         e.g. Rscript 10_spicara_map.R Spicara_DNA_sampling.xlsx Spicara_map
#
# Output (in OUTDIR): map_individuals_corrected.csv, map_legend.csv,
#         Spicara_map.png, Spicara_map.pdf
#
# Required packages: readxl, ggplot2, sf, rnaturalearth, rnaturalearthdata,
#                    ggrepel
# ==============================================================================

pkgs <- c("readxl", "ggplot2", "sf", "rnaturalearth", "rnaturalearthdata", "ggrepel")
miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) stop("Please install: ", paste(miss, collapse = ", "))
library(ggplot2); library(sf)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("Usage: Rscript 10_spicara_map.R sampling_data.xlsx [OUTDIR]")
}
INPUT  <- args[1L]
OUTDIR <- if (length(args) >= 2L) args[2L] else "Spicara_map"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

# ---------- Site dictionary, colours and symbols (same as the tree) ----------
dict <- data.frame(
  site_code = c("M", "C", "L", "T", "A", "B", "V"),
  site    = c("Maddalena", "Carnon", "Livorno-Cecina", "Taverne-Nord",
              "Alistro", "Bastia", "Saint-Jean-Cap-Ferrat"),
  region  = c("Sardinia", "Occitanie", "Tuscany", "Corsica", "Corsica", "Corsica", "PACA"),
  country = c("Italy", "France", "Italy", "France", "France", "France", "France"))
# Fixed colour per site and fixed point shape per species
site_colors    <- c(M = "#0072B2", C = "#D55E00", L = "#009E73", T = "#CC79A7",
                    A = "#E69F00", B = "#56B4E9", V = "#555555")
species_shapes <- c("Spicara smaris" = 16, "Spicara maena" = 17, "Spicara flexuosum" = 15)

# ---------- Excel import ----------
x <- as.data.frame(readxl::read_excel(INPUT, sheet = "data"))
md <- data.frame(
  sample_id = trimws(as.character(x$Ind_number)),
  species   = trimws(paste(x$Genus, x$Species)),
  lat       = as.numeric(x$Latitude_site),
  lon       = as.numeric(x$Longitude_site),
  stringsAsFactors = FALSE)
# Site code = letter following "SP26" in the sample ID
md$site_code <- sub("^SP26([A-Z]).*$", "\\1", md$sample_id)

# ---------- Identification corrections (same as in the genomic scripts) ----------
md$species_before_curation <- md$species
md$species[tolower(md$species) == "spicara flexuosa"] <- "Spicara flexuosum"   # A: name normalisation
idx_B07 <- which(md$sample_id == "SP26B07")                                    # B: individual reassignment
if (length(idx_B07) != 1L) stop("SP26B07: ", length(idx_B07), " occurrence(s).")
md$species[idx_B07] <- "Spicara flexuosum"
idx_Carnon <- which(md$site_code == "C")                                       # C: all Carnon individuals
if (!length(idx_Carnon)) stop("No Carnon individual (code C).")
md$species[idx_Carnon] <- "Spicara flexuosum"
stopifnot(!anyNA(md$lat), !anyNA(md$lon),
          all(md$species %in% names(species_shapes)),
          all(md$site_code %in% dict$site_code))
print(table(md$species, md$site_code))
write.csv(md, file.path(OUTDIR, "map_individuals_corrected.csv"), row.names = FALSE)

# ---------- Aggregation by species x site ----------
site_xy <- aggregate(cbind(lon, lat) ~ site_code, data = md, FUN = mean)
agg <- as.data.frame(table(species = md$species, site_code = md$site_code),
                     stringsAsFactors = FALSE)
names(agg)[3] <- "N"; agg <- agg[agg$N > 0, ]
agg <- merge(agg, site_xy, by = "site_code")
agg <- merge(agg, dict, by = "site_code")

# Horizontal offset when several species share a site (otherwise symbols overlap)
DX <- 0.16
agg <- agg[order(agg$site_code, match(agg$species, names(species_shapes))), ]
agg$k <- ave(seq_len(nrow(agg)), agg$site_code, FUN = seq_along)
agg$n_sp <- ave(agg$k, agg$site_code, FUN = max)
agg$lon_plot <- agg$lon + (agg$k - (agg$n_sp + 1) / 2) * DX
agg$lat_plot <- agg$lat

# Legend: same format as the tree
agg$key   <- paste(agg$species, agg$site_code, sep = "__")
agg <- agg[order(match(agg$species, names(species_shapes)), match(agg$site_code, dict$site_code)), ]
agg$label <- sprintf("%s - (%s) %s - N=%d", agg$species, agg$region, agg$site, agg$N)
agg$color <- unname(site_colors[agg$site_code])
agg$shape <- unname(species_shapes[agg$species])
cols <- setNames(agg$color, agg$key); shp <- setNames(agg$shape, agg$key)
write.csv(agg, file.path(OUTDIR, "map_legend.csv"), row.names = FALSE)

# ---------- Base map ----------
world <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
xlim <- c(min(agg$lon) - 1.2, max(agg$lon) + 1.2)
ylim <- c(min(agg$lat) - 0.9, max(agg$lat) + 0.9)

sites_lab <- unique(agg[, c("site_code", "site", "lon", "lat")])

p <- ggplot() +
  geom_sf(data = world, fill = "grey93", colour = "grey55", linewidth = 0.25) +
  # thin line linking each symbol to the true GPS position of the site
  geom_segment(data = agg, aes(x = lon, y = lat, xend = lon_plot, yend = lat_plot),
               colour = "grey40", linewidth = 0.2) +
  geom_point(data = sites_lab, aes(lon, lat), shape = 3, size = 1.5, colour = "black") +
  geom_point(data = agg, aes(lon_plot, lat_plot, colour = key, shape = key),
             size = 4.5, alpha = 0.95) +
  ggrepel::geom_text_repel(data = sites_lab, aes(lon, lat, label = site),
                           size = 3.3, fontface = "bold", min.segment.length = 0,
                           nudge_y = 0.35, box.padding = 0.5, seed = 26012026) +
  scale_colour_manual("Species - site", values = cols, breaks = agg$key, labels = agg$label) +
  scale_shape_manual("Species - site", values = shp,  breaks = agg$key, labels = agg$label) +
  guides(colour = guide_legend(ncol = 1, override.aes = list(size = 3.8)),
         shape  = guide_legend(ncol = 1)) +
  coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
  labs(title = "Spicara: sampling sites and species",
       subtitle = sprintf("%d individuals; colour = site, symbol = species (after identification corrections)",
                          nrow(md)),
       x = "Longitude (°E)", y = "Latitude (°N)") +
  theme_bw(base_size = 11) +
  theme(panel.background = element_rect(fill = "#dbeaf5"),
        panel.grid = element_line(colour = "white", linewidth = 0.2),
        legend.position = "right", legend.text = element_text(size = 9))

ggsave(file.path(OUTDIR, "Spicara_map.png"), p, width = 13, height = 8, dpi = 320)
ggsave(file.path(OUTDIR, "Spicara_map.pdf"), p, width = 13, height = 8,
       device = if (capabilities("cairo")) grDevices::cairo_pdf else "pdf")
cat("Map written to:", normalizePath(OUTDIR), "\n")
