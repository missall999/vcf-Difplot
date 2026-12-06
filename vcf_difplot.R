#!/usr/bin/env Rscript

# VCF Variant Position Plotting Script
# Reads a tab-delimited file from GATK VariantsToTable and plots variant
# positions where two samples' genotypes differ.

# --- Load libraries and early version checks --------------------------------
suppressPackageStartupMessages({
  library(ggplot2)
  library(optparse)
  library(data.table)
})

if (packageVersion("ggplot2") < "3.4.0") {
  stop("This script requires ggplot2 >= 3.4.0. Update: install.packages('ggplot2')", call. = FALSE)
}

# --- Constants ---------------------------------------------------------------
MAX_DISPLAY_ROWS <- 20

# Built-in colour presets. Each entry is a list with:
#   segment  - variant segment colour
#   border   - chromosome rectangle border colour
#   density  - 2-3 colour gradient for the density plot (low -> high)
#   palettes - discrete colours used for the chromosome bands / density legend
# All values are plain R colour names or hex codes, so no extra package is
# needed. Names are chosen to match common journal figure styles.
COLOR_PRESETS <- list(
  # Nature/Cell style: muted blue-gray body, vivid accent for hits
  "nature" = list(
    label   = "Nature (muted blue-gray, orange accents)",
    segment = "#D1495B",
    border  = "#2B2D42",
    density = c("#F1F3F5", "#8D99AE", "#2B2D42"),
    palettes = c("#8D99AE", "#2B2D42")
  ),
  # Science/AAAS style: teal-to-crimson, high contrast
  "science" = list(
    label   = "Science (teal to crimson)",
    segment = "#C8102E",
    border  = "#1D3557",
    density = c("#F7F7F7", "#2A9D8F", "#C8102E"),
    palettes = c("#2A9D8F", "#C8102E")
  ),
  # Lancet / NEJM style: classic navy + brick red
  "lancet" = list(
    label   = "Lancet (navy and brick red)",
    segment = "#B22222",
    border  = "#003049",
    density = c("#FFF8F0", "#4A7C9B", "#003049"),
    palettes = c("#4A7C9B", "#003049")
  ),
  # Colorblind-safe (Okabe-Ito derived), good for print and screen
  "okabe_ito" = list(
    label   = "Okabe-Ito (colour-blind safe)",
    segment = "#D55E00",
    border  = "#0072B2",
    density = c("#F0F0F0", "#56B4E9", "#0072B2"),
    palettes = c("#56B4E9", "#0072B2")
  ),
  # Viridis-like sequential, perceptually uniform
  "viridis" = list(
    label   = "Viridis (perceptually uniform)",
    segment = "#FDE725",
    border  = "#440154",
    density = c("#440154", "#21918C", "#FDE725"),
    palettes = c("#440154", "#21918C")
  ),
  # Grayscale, for journals that forbid colour
  "grayscale" = list(
    label   = "Grayscale (print-safe)",
    segment = "#B2182B",
    border  = "#333333",
    density = c("#F7F7F7", "#999999", "#252525"),
    palettes = c("#999999", "#252525")
  ),
  # Legacy: the original red-on-lightgray look
  "classic" = list(
    label   = "Classic (red on light gray)",
    segment = "red",
    border  = "black",
    density = c("#F5F5F5", "#FDBB84", "#B30000"),
    palettes = c("#FDBB84", "#B30000")
  )
)

DEFAULT_PRESET <- "nature"

# --- Command-line options ----------------------------------------------------
# One list serves both modes: a variant-difference plot from a VariantsToTable
# export, and an introgression-segment map from a VCF. --mode picks the mode;
# with 'auto' a .vcf/.vcf.gz input selects the introgression mode.
# ---------------------------------------------------------------------------
option_list <- list(
  make_option(c("-I", "--interactive"), action="store_true", default=FALSE,
              help="Enter interactive mode: prompts for each parameter"),
  make_option(c("-i", "--input"), type="character", default=NULL,
              help="Input file: GATK VariantsToTable table, or a VCF (.vcf/.vcf.gz)", metavar="FILE"),
  make_option(c("--mode"), type="character", default="auto",
              help="diff | introgression | auto (by input extension) [default=%default]", metavar="NAME"),
  make_option(c("-o", "--output"), type="character", default="variant_plot.pdf",
              help="Output plot file (pdf/png/jpg/svg) [default=%default]", metavar="FILE"),
  make_option(c("-b", "--basename"), type="character", default=NULL,
              help="Baseline sample name", metavar="NAME"),
  make_option(c("-B", "--basecol"), type="integer", default=NULL,
              help="Baseline GT column index (1-based, among GT columns only)", metavar="INT"),
  make_option(c("-c", "--copname"), type="character", default=NULL,
              help="Comparison sample name", metavar="NAME"),
  make_option(c("-C", "--copcol"), type="integer", default=NULL,
              help="Comparison GT column index (1-based, among GT columns only)", metavar="INT"),
  make_option(c("-l", "--chrlength"), type="character", default=NULL,
              help="Chromosome length file (2+ cols; first two used: CHROM LENGTH). Supports .fai", metavar="FILE"),
  make_option(c("-u", "--unit"), type="numeric", default=1e6,
              help="Position unit divisor (1e6=Mb, 1e3=kb, 1=bp) [default=%default]", metavar="NUM"),
  make_option(c("--baseHetcheck"), action="store_true", default=FALSE,
              help="Only include positions where baseline is homozygous"),
  make_option(c("--copHetcheck"), action="store_true", default=FALSE,
              help="Only include positions where comparison is homozygous"),
  make_option(c("--preset"), type="character", default=DEFAULT_PRESET,
              help=paste0("Colour preset: ", paste(names(COLOR_PRESETS), collapse=", "),
                          " [default=%default]"), metavar="NAME"),
  make_option(c("--segmentColor"), type="character", default=NULL,
              help="Color for variant segments (overrides --preset)", metavar="COLOR"),
  make_option(c("--segmentSize"), type="numeric", default=0.05,
              help="Thickness of variant segments [default=%default]", metavar="NUM"),
  make_option(c("--chrBorderColor"), type="character", default=NULL,
              help="Color for chromosome borders (overrides --preset)", metavar="COLOR"),
  make_option(c("--chrBorderSize"), type="numeric", default=0.3,
              help="Thickness of chromosome borders [default=%default]", metavar="NUM"),
  make_option(c("--segmentAlpha"), type="numeric", default=0.6,
              help="Alpha transparency for variant segments (0-1) [default=%default]", metavar="NUM"),
  make_option(c("--homDiffColor"), type="character", default=NULL,
              help="Color for homozygous differences [default: preset segment color]", metavar="COLOR"),
  make_option(c("--hetDiffColor"), type="character", default=NULL,
              help="Color for heterozygous differences [default: preset secondary color]", metavar="COLOR"),
  make_option(c("--diffZygosity"), type="character", default="both",
              help="Which differences to draw: both, hom, het [default=%default]", metavar="NAME"),
  make_option(c("--output_table"), type="character", default=NULL,
              help="Write variant positions + genotypes to this file", metavar="FILE"),
  make_option(c("--table_min_len_diff"), type="integer", default=NULL,
              help=paste("Only write --output_table rows whose LEN_DIFF is at least",
                         "this value. 1 drops length-neutral substitutions (SNPs and",
                         "equal-length indels). Default: keep every row"), metavar="INT"),
  # SNP-density plot options (drawn with ggplot2, no CMplot dependency)
  make_option(c("--density"), action="store_true", default=FALSE,
              help="Additionally generate a SNP-density plot"),
  make_option(c("--density_bin_size"), type="numeric", default=1e6,
              help="Density window size in bp [default=%default]", metavar="NUM"),
  make_option(c("--density_den_col"), type="character", default=NULL,
              help="Density gradient colors, comma-separated (overrides --preset)", metavar="COLORS"),
  make_option(c("--density_dpi"), type="integer", default=300,
              help="Density plot output DPI [default=%default]", metavar="INT"),
  make_option(c("--density_width"), type="numeric", default=NULL,
              help="Density plot width in inches (default: auto)", metavar="NUM"),
  make_option(c("--density_height"), type="numeric", default=NULL,
              help="Density plot height in inches (default: auto)", metavar="NUM"),
  make_option(c("--density_main"), type="character", default=NULL,
              help="Density plot title (default: auto-generated)", metavar="TEXT"),
  make_option(c("--list_presets"), action="store_true", default=FALSE,
              help="List available colour presets and exit"),
  make_option(c("-v", "--version"), action="store_true", default=FALSE,
              help="Print version and exit"),
  # --- introgression-segment options (used when --mode selects it) ---
  make_option(c("--line"), type="character", default=NULL,
              help="Introgression line sample name(s), comma separated", metavar="NAME[,NAME]"),
  make_option(c("-p", "--parent"), type="character", default=NULL,
              help="Recurrent parent sample name", metavar="NAME"),
  make_option(c("-d", "--donor"), type="character", default=NULL,
              help="Donor parent sample name (optional, raises confidence)", metavar="NAME"),
  make_option(c("--generation"), type="character", default="auto",
              help=paste("Mating design: auto (inferred), F2/F5, BC2, BC3F2",
                         "[default=%default]"), metavar="DESIGN"),
  make_option(c("--method"), type="character", default="hmm",
              help="Detection method: hmm, viterbi, window, run [default=%default]", metavar="NAME"),
  make_option(c("--engine"), type="character", default="auto",
              help="VCF reader: vcfr, datatable, auto [default=%default]", metavar="NAME"),
  make_option(c("--chrom"), type="character", default=NULL,
              help="Restrict to these chromosomes, comma separated", metavar="LIST"),
  make_option(c("--pass_only"), action="store_true", default=TRUE,
              help="Keep only FILTER=PASS records [default=on]"),
  make_option(c("--no_pass_only"), action="store_false", dest="pass_only",
              help="Keep records regardless of FILTER"),
  make_option(c("--min_qual"), type="numeric", default=0,
              help="Minimum QUAL [default=%default]"),
  make_option(c("--min_gq"), type="numeric", default=20,
              help="Minimum GQ per genotype [default=%default]"),
  make_option(c("--min_dp"), type="numeric", default=NULL,
              help="Minimum DP per genotype; default: half the median depth, 5-10"),
  make_option(c("--max_dp"), type="numeric", default=NULL,
              help="Maximum DP per genotype; default: three times the median depth"),
  make_option(c("--keep_indel"), action="store_true", default=FALSE,
              help="Also use indels (default: SNPs only)"),
  make_option(c("--allow_multi"), action="store_true", default=FALSE,
              help="Also use multi-allelic records (default: biallelic only)"),
  make_option(c("--max_missing"), type="numeric", default=0.3,
              help="Marker missing-rate ceiling over the parent samples [default=%default]"),
  make_option(c("--thin"), type="numeric", default=0,
              help="Keep at most one marker per N bp (0 = no thinning) [default=%default]"),
  make_option(c("--min_diag"), type="integer", default=50,
              help="Warn when a line carries fewer diagnostic markers [default=%default]"),
  make_option(c("--error"), type="numeric", default=NULL,
              help="HMM emission error; default: the recurrent parent's heterozygous call rate"),
  make_option(c("--recomb"), type="numeric", default=1e-8,
              help="Recombination rate in Morgan per bp [default=%default]"),
  make_option(c("--post_thresh"), type="numeric", default=0.85,
              help="Posterior needed to call a state (hmm only) [default=%default]"),
  make_option(c("--share"), type="character", default="auto",
              help="Donor/parent allele sharing in single-parent mode; 'auto' or a number [default=%default]",
              metavar="NUM|auto"),
  make_option(c("--window"), type="numeric", default=1e6,
              help="Window width for --method window [default=%default]"),
  make_option(c("--win_step"), type="numeric", default=NULL,
              help="Window step [default: same as --window]"),
  make_option(c("--win_lo"), type="numeric", default=0.5,
              help="Mean dosage above which a window is introgression [default=%default]"),
  make_option(c("--win_hi"), type="numeric", default=1.5,
              help="Mean dosage above which a window is homozygous donor [default=%default]"),
  make_option(c("--min_markers"), type="integer", default=10,
              help="Minimum diagnostic markers per segment [default=%default]"),
  make_option(c("--min_len"), type="numeric", default=1e5,
              help="Minimum segment length in bp [default=%default]"),
  make_option(c("--min_density"), type="numeric", default=NULL,
              help="Minimum diagnostic markers per Mb; default: a tenth of the genome density"),
  make_option(c("--max_gap"), type="numeric", default=1e6,
              help="Longest marker gap a segment may bridge [default=%default]"),
  make_option(c("--fill_gap"), type="numeric", default=NULL,
              help="Merge same-class segments closer than this (bp); default: inferred"),
  make_option(c("--marker_table"), type="character", default=NULL,
              help="Write per-marker donor dosage to this TSV", metavar="FILE"),
  make_option(c("--hetColor"), type="character", default=NULL,
              help="Colour for heterozygous blocks [default: preset segment colour]", metavar="COLOR"),
  make_option(c("--homoColor"), type="character", default=NULL,
              help="Colour for homozygous donor blocks [default: preset border colour]", metavar="COLOR"),
  make_option(c("--chrBodyColor"), type="character", default=NULL,
              help="Chromosome body fill [default: lightgray]", metavar="COLOR"),
  make_option(c("--title"), type="character", default=NULL,
              help="Plot title (default: auto-generated)", metavar="TEXT"),
  make_option(c("--width"), type="numeric", default=12,
              help="Plot width in inches [default=%default]"),
  make_option(c("--height"), type="numeric", default=NULL,
              help="Plot height in inches (default: auto)"),
  make_option(c("--dpi"), type="integer", default=300,
              help="Raster resolution [default=%default]")
)
SCRIPT_VERSION <- "3.0.1"

opt_parser <- OptionParser(option_list=option_list,
  description=paste(
    "\nTwo modes on one input (-i):",
    "\n  table   a GATK VariantsToTable export -> variant-difference plot",
    "\n  VCF     a .vcf/.vcf.gz                -> introgression-segment map",
    "\nA .vcf/.vcf.gz input selects the VCF mode automatically; --mode overrides.",
    "\n\nExamples:",
    "\n  Rscript vcf_difplot.R -i input.table -b s1 -c s2 -o out.pdf",
    "\n  Rscript vcf_difplot.R -i pop.vcf.gz --line L1 --parent RP --donor DP -o seg.pdf\n"))
opt <- parse_args(opt_parser)

if (isTRUE(opt$version)) {
  cat("vcf_difplot.R", SCRIPT_VERSION, "\n")
  quit(save = "no", status = 0L)
}

if (isTRUE(opt$list_presets)) {
  cat("Available colour presets:\n\n")
  for (nm in names(COLOR_PRESETS)) {
    p <- COLOR_PRESETS[[nm]]
    cat(sprintf("  %-12s %s\n", nm, p$label))
    cat(sprintf("  %-12s segment=%s  border=%s  density=%s\n\n",
                "", p$segment, p$border, paste(p$density, collapse=" -> ")))
  }
  cat("Use --preset NAME to select one, or override individual colours with\n")
  cat("--segmentColor / --homDiffColor / --hetDiffColor / --chrBorderColor /\n")
  cat("--density_den_col.\n")
  quit(save = "no", status = 0L)
}

# Interactive mode ignores the other command-line parameters (see --help).
# Reset to parser defaults before any validation so an unrelated CLI value
# cannot make the prompt fail before it starts.
opt_defaults <- NULL
if (isTRUE(opt$interactive)) {
  opt_defaults <- parse_args(opt_parser, args = character(0))
  opt_defaults$interactive <- TRUE
  opt <- opt_defaults
}

# --- Parameter sanity checks (both modes) ------------------------------------
# Values that would otherwise fail deep inside a device call or, worse, produce
# a plausible but wrong result.
check_positive <- function(x, name) {
  if (!is.null(x) && (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0))
    stop("--", name, " must be a positive number", call. = FALSE)
}
check_positive(opt$width, "width")
check_positive(opt$height, "height")
check_positive(opt$dpi, "dpi")
check_positive(opt$recomb, "recomb")
if (!opt$diffZygosity %in% c("both", "hom", "het"))
  stop("--diffZygosity must be both, hom or het", call. = FALSE)
if (!identical(tolower(opt$share), "auto")) {
  share_num <- suppressWarnings(as.numeric(opt$share))
  if (is.na(share_num) || share_num < 0 || share_num > 0.6)
    stop("--share must be 'auto' or a number between 0 and 0.6", call. = FALSE)
}

# Resolve the colour preset. Individual colour flags override preset values.
if (is.null(COLOR_PRESETS[[opt$preset]])) {
  stop("Unknown --preset '", opt$preset, "'. Available: ",
       paste(names(COLOR_PRESETS), collapse = ", "), call. = FALSE)
}
preset <- COLOR_PRESETS[[opt$preset]]

if (is.null(opt$segmentColor))    opt$segmentColor    <- preset$segment
if (is.null(opt$chrBorderColor))  opt$chrBorderColor  <- preset$border
if (is.null(opt$density_den_col)) opt$density_den_col <- paste(preset$density, collapse = ",")

# Difference classes: homozygous differences follow --segmentColor so the
# legacy flag keeps working; heterozygous ones take the preset's second colour.
if (is.null(opt$homDiffColor)) opt$homDiffColor <- opt$segmentColor
if (is.null(opt$hetDiffColor)) opt$hetDiffColor <- preset$palettes[1]

# The introgression map reuses the same preset: heterozygous blocks take the
# accent colour, homozygous blocks the dark border colour, drawn on the same
# light-gray chromosome body as the difference plot.
if (is.null(opt$hetColor))     opt$hetColor     <- preset$segment
if (is.null(opt$homoColor))    opt$homoColor    <- preset$border
if (is.null(opt$chrBodyColor)) opt$chrBodyColor <- "lightgray"
preset$het  <- opt$hetColor
preset$homo <- opt$homoColor
preset$body <- opt$chrBodyColor

# Parse the density colors once; reused by validation and the density call.
density_den_cols <- trimws(strsplit(opt$density_den_col, ",")[[1]])
# --- Helper functions --------------------------------------------------------
`%||%` <- function(a, b) if (is.null(a)) b else a
msg  <- function(...) message(...)

# Read column names from a tab-delimited file.
read_header_cols <- function(filepath) {
  names(fread(filepath, nrows = 0L, sep = "\t"))
}

# Resolve a sample specification (name OR column index) to a GT column name.
resolve_sample <- function(name, col, gt_cols, sample_names, label) {
  if (!is.null(name)) {
    if (!is.null(col)) warning("Both ", label, " name and column specified. Using name.")
    idx <- match(name, sample_names)
    if (is.na(idx)) {
      stop(label, " sample not found: '", name, "'\nAvailable: ",
           paste(sample_names, collapse = ", "), call. = FALSE)
    }
  } else if (!is.null(col)) {
    if (col < 1 || col > length(gt_cols)) {
      stop(label, " GT column index out of range (1-", length(gt_cols), ")", call. = FALSE)
    }
    idx <- col
  } else {
    stop("Specify ", label, " sample name or GT column index", call. = FALSE)
  }
  message("Using ", label, " sample: ", sample_names[idx])
  gt_cols[idx]
}

# Unified genotype parser. Processes only unique GT values for speed, then maps
# back via match(). Returns list(norm, homo, ploidy, missing) aligned to input.
#
# Malformed genotypes (empty allele, '.', '*', consecutive separators) are
# marked missing. A trailing/leading separator such as "A/" or "/A" is
# malformed too: strsplit() would silently turn "A/" into a single allele and
# the value would be mistaken for a haploid genotype.
parse_gt <- function(gt) {
  gt <- as.character(gt)
  u <- unique(gt)
  s <- gsub("|", "/", u, fixed = TRUE)

  # Detect a leading/trailing separator before splitting, so "A/" is not
  # reinterpreted as haploid "A".
  edge_sep <- grepl("^/|/$", s)
  al <- strsplit(s, "/", fixed = TRUE)

  bad <- vapply(al, function(a) {
    length(a) == 0L || any(a == "") || any(a == ".") || any(a == "*")
  }, logical(1L), USE.NAMES = FALSE)
  bad <- bad | edge_sep | is.na(u) | u == ""

  norm <- vapply(al, function(a) {
    if (length(a) == 1L) a <- c(a, a)
    paste(sort(a), collapse = "/")
  }, character(1L), USE.NAMES = FALSE)
  norm[bad] <- NA_character_

  homo <- vapply(al, function(a) length(unique(a)) == 1L, logical(1L), USE.NAMES = FALSE)
  homo[bad] <- NA

  ploidy <- lengths(al)
  ploidy[bad] <- NA_integer_

  i <- match(gt, u)
  list(norm = norm[i], homo = homo[i], ploidy = ploidy[i], missing = bad[i])
}

# Collapse a homozygous genotype to a single allele: "A/A" -> "A", "G|G" -> "G".
# Heterozygous / polyploid genotypes are returned unchanged so no information is
# lost when the homozygosity filters are off.
collapse_homo_gt <- function(gt) {
  gt <- as.character(gt)
  u <- unique(gt)
  out <- vapply(u, function(g) {
    if (is.na(g) || !nzchar(g)) return(NA_character_)
    al <- strsplit(gsub("|", "/", g, fixed = TRUE), "/", fixed = TRUE)[[1L]]
    if (length(al) >= 1L && all(al == al[1L])) al[1L] else g
  }, character(1L), USE.NAMES = FALSE)
  out[match(gt, u)]
}

# Length of the longest allele carried by a genotype, used for the "how many bp
# does this differ by" column. Using the maximum makes the value independent of
# the order in which a heterozygous genotype lists its alleles.
gt_allele_len <- function(gt) {
  gt <- as.character(gt)
  u <- unique(gt)
  out <- vapply(u, function(g) {
    if (is.na(g) || !nzchar(g)) return(NA_integer_)
    al <- strsplit(gsub("|", "/", g, fixed = TRUE), "/", fixed = TRUE)[[1L]]
    al <- unique(al)
    if (length(al) == 0L) return(NA_integer_)
    as.integer(max(nchar(al)))
  }, integer(1L), USE.NAMES = FALSE)
  out[match(gt, u)]
}

# VCF genotype indices -> allele strings, so a VCF can be compared exactly like
# a VariantsToTable export ("A/T", "GTTTTT/G"). Haploid calls are expanded to
# diploid, missing and wildcard alleles become NA, and multi-allelic records map
# each index to the matching ALT.
gt_index_to_allele <- function(gt, ref, alt) {
  gt <- as.character(gt)
  norm <- gsub("|", "/", gt, fixed = TRUE)
  a1 <- sub("/.*$", "", norm)
  a2 <- sub("^[^/]*/", "", norm)
  alt_first <- sub(",.*$", "", alt)
  map_allele <- function(a) {
    out <- rep(NA_character_, length(a))
    sel0 <- !is.na(a) & a == "0"
    out[sel0] <- ref[sel0]
    sel1 <- !is.na(a) & a == "1"
    out[sel1] <- alt_first[sel1]
    # Index 0 is the REF allele and must not be overwritten by the multi-ALT
    # branch. Indices 2+ select the matching ALT.
    multi <- !is.na(a) & grepl(",", alt) & grepl("^[0-9]+$", a) & a != "0"
    if (any(multi)) {
      idx <- suppressWarnings(as.integer(a[multi]))
      alts <- strsplit(alt[multi], ",", fixed = TRUE)
      out[multi] <- vapply(seq_along(idx), function(k) {
        j <- idx[k]
        if (is.na(j) || j < 1L || j > length(alts[[k]])) NA_character_ else alts[[k]][j]
      }, character(1L))
    }
    out
  }
  m1 <- map_allele(a1); m2 <- map_allele(a2)
  out <- ifelse(is.na(m1) | is.na(m2), NA_character_, paste(m1, m2, sep = "/"))

  # VCF also allows polyploid genotypes. The vectorised path above covers
  # haploid/diploid calls; map every allele for the rare polyploid rows.
  poly <- grepl("/.*/", norm)
  if (any(poly)) {
    map_one <- function(g, r, a) {
      if (is.na(g) || !nzchar(g)) return(NA_character_)
      parts <- strsplit(g, "/", fixed = TRUE)[[1L]]
      if (!length(parts) || any(parts %in% c(".", "*", ""))) return(NA_character_)
      if (!all(grepl("^[0-9]+$", parts))) return(NA_character_)
      idx <- suppressWarnings(as.integer(parts))
      alleles <- c(r, strsplit(a, ",", fixed = TRUE)[[1L]])
      if (anyNA(idx) || any(idx < 0L | idx >= length(alleles))) return(NA_character_)
      paste(alleles[idx + 1L], collapse = "/")
    }
    out[poly] <- vapply(which(poly), function(i) map_one(norm[i], ref[i], alt[i]),
                        character(1L))
  }
  out
}
# Genomic sort key: plain numbers first, then X, Y, MT, then anything else.
# The numeric part is taken from the start of the name after a "chr" prefix, so
# assembly-suffixed names such as Chr1_RagTag keep their order; without this
# every chromosome collapses to the same key and a table sorted by key then
# position interleaves chromosomes.
chr_sort_key <- function(chrom) {
  s <- toupper(sub("^[Cc][Hh][Rr]", "", chrom))
  num <- suppressWarnings(as.numeric(sub("^([0-9]+).*$", "\\1", s)))
  special <- c(X = 1e4, Y = 1e4 + 1, M = 1e4 + 2, MT = 1e4 + 2)
  key <- ifelse(!is.na(num), num,
                ifelse(s %in% names(special), special[s],
                       ifelse(grepl("^UN", s), 1e4 + 4,
                              ifelse(grepl("^SY", s), 1e4 + 5, 1e4 + 3))))
  key[!is.finite(key)] <- 2e4
  key
}

# Validate a color string (case-insensitive, accepts R names and hex).
validate_color <- function(color_str, param_name) {
  if (is.null(color_str)) return(invisible(NULL))
  ok <- tryCatch({ col2rgb(color_str); TRUE }, error = function(e) FALSE, warning = function(w) FALSE)
  if (!ok) {
    stop("Invalid color for ", param_name, ": '", color_str,
         "'. Use an R color name or hex code (e.g. '#FF5733').", call. = FALSE)
  }
}

# Validate output path/extension early. Returns list(path, ext).
validate_output <- function(output_path) {
  ext <- tolower(tools::file_ext(output_path))
  supported <- c("pdf", "png", "jpg", "jpeg", "svg")
  if (ext == "") {
    warning("Output filename has no extension. Appending '.pdf'.")
    return(list(path = paste0(output_path, ".pdf"), ext = "pdf"))
  } else if (!ext %in% supported) {
    warning("Unsupported output format: '", ext, "'. Using PDF instead.")
    # file_path_sans_ext() only strips the basename's extension, so a dotted
    # directory component (e.g. "my.dir/plot.xyz") is preserved.
    return(list(path = paste0(tools::file_path_sans_ext(output_path), ".pdf"), ext = "pdf"))
  }
  list(path = output_path, ext = ext)
}

# Create the parent directory of a path if it does not exist yet.
ensure_dir <- function(path, what = "output") {
  d <- dirname(path)
  if (!nzchar(d) || dir.exists(d)) return(invisible(TRUE))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(d))
    stop("Cannot create ", what, " directory: ", d, call. = FALSE)
  message("Created ", what, " directory: ", d)
  invisible(TRUE)
}
# --- SNP density plot (self-contained, no CMplot) ----------------------------

# Count variants per fixed-width window along each chromosome.
# Returns a data.frame with CHROM, start, end, mid, count, chr_order.
compute_density <- function(variants, chr_info, bin_size) {
  if (nrow(variants) == 0L) {
    return(data.frame(CHROM = character(0), start = numeric(0), end = numeric(0),
                      mid = numeric(0), count = numeric(0), chr_order = numeric(0),
                      stringsAsFactors = FALSE))
  }
  # Window index within each chromosome; the last (partial) window is kept.
  win <- floor(variants$POS / bin_size)
  key <- paste(variants$CHROM, win, sep = "\r")
  agg <- data.frame(
    CHROM = tapply(variants$CHROM, key, `[`, 1L),
    win   = tapply(win, key, `[`, 1L),
    count = as.integer(table(key)),
    stringsAsFactors = FALSE
  )
  agg$start <- agg$win * bin_size
  # Clamp the window end to the chromosome length so the last window does not
  # spill past the chromosome body.
  chr_len <- chr_info$LENGTH[match(agg$CHROM, chr_info$CHROM)]
  agg$end <- pmin(agg$start + bin_size, chr_len)
  agg$mid <- (agg$start + agg$end) / 2
  agg$chr_order <- chr_info$chr_order[match(agg$CHROM, chr_info$CHROM)]
  agg <- agg[order(agg$chr_order, agg$start), ]
  rownames(agg) <- NULL
  agg
}

# Draw the density plot: one horizontal band per chromosome, filled with a
# colour gradient proportional to the local variant count.
plot_density <- function(dens, chr_info, pos_unit, unit_label, den_cols,
                         title, subtitle, border_color) {
  den_cols <- if (length(den_cols) == 1L) c(den_cols, den_cols) else den_cols
  max_count <- max(dens$count, na.rm = TRUE)
  if (!is.finite(max_count) || max_count <= 0) max_count <- 1

  # Chromosome body (light track) so empty regions are still visible.
  chr_info$LENGTH_scaled <- chr_info$LENGTH / pos_unit

  ggplot() +
    # 1) light track underneath, so regions with no variants still show
    geom_rect(data = chr_info,
              aes(xmin = 0, xmax = LENGTH_scaled,
                  ymin = chr_order - 0.4, ymax = chr_order + 0.4),
              fill = "grey96", colour = NA) +
    # 2) density windows on top of the track
    geom_rect(data = dens,
              aes(xmin = start / pos_unit, xmax = end / pos_unit,
                  ymin = chr_order - 0.4, ymax = chr_order + 0.4,
                  fill = count),
              colour = NA) +
    # 3) outline drawn LAST so the density fill cannot cover it. Drawing the
    #    border on the underlying track would leave gaps wherever a window
    #    covers it.
    geom_rect(data = chr_info,
              aes(xmin = 0, xmax = LENGTH_scaled,
                  ymin = chr_order - 0.4, ymax = chr_order + 0.4),
              fill = NA, colour = border_color, linewidth = 0.3) +
    scale_fill_gradientn(colours = den_cols, limits = c(0, max_count),
                         name = "Variants\nper window") +
    scale_y_reverse(breaks = chr_info$chr_order, labels = chr_info$CHROM) +
    labs(x = paste0("Position (", unit_label, ")"), y = NULL,
         title = title, subtitle = subtitle) +
    theme_bw() +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major.y = element_blank(),
          axis.text.y = element_text(size = 9),
          legend.key.height = grid::unit(1.1, "lines"))
}
# F2/F5/BC2/BC3F2 -> backcross count and selfing count. Fm means m-1 selfings:
# F1 is the cross itself, F2 is one generation of selfing.
parse_generation <- function(x) {
  if (is.null(x) || !nzchar(x)) x <- "F2"
  s <- toupper(gsub("[[:space:]]", "", x))
  m <- regmatches(s, regexec("^(BC([0-9]+))?(F([0-9]+))?$", s))[[1]]
  if (length(m) == 0L)
    stop("Cannot parse --generation '", x, "'. Use F2, F5, BC2 or BC3F2.", call. = FALSE)
  n_bc  <- if (nzchar(m[3])) as.integer(m[3]) else 0L
  f_gen <- if (nzchar(m[5])) as.integer(m[5]) else 0L
  if (n_bc == 0L && f_gen == 0L)
    stop("--generation '", x, "' names neither a backcross nor an F generation.", call. = FALSE)
  n_self <- if (f_gen == 0L) 0L else max(0L, f_gen - 1L)
  list(bc = n_bc, self = n_self, label = x)
}
# ---------------------------------------------------------------------------
# Two-locus genotype model behind the HMM transition matrix
# ---------------------------------------------------------------------------
# A two-locus genotype is an unordered pair of haplotypes; the donor allele is 1:
#   1 = 00, 2 = 01, 3 = 10, 4 = 11
# Ten unordered pairs, listed in .PAIRS. The phase of the double heterozygote
# (01/10 versus 00/11) has to be kept, because recombination between the two
# loci depends on it.
.HAP_BITS <- rbind(c(0L, 0L), c(0L, 1L), c(1L, 0L), c(1L, 1L))
.PAIRS <- rbind(c(1L, 1L), c(1L, 2L), c(1L, 3L), c(1L, 4L), c(2L, 2L),
                c(2L, 3L), c(2L, 4L), c(3L, 3L), c(3L, 4L), c(4L, 4L))

hap_index <- function(a, b) 2L * a + b + 1L

.pair_lookup <- local({
  idx <- integer(16L)
  for (s in seq_len(nrow(.PAIRS))) {
    i <- .PAIRS[s, 1L]; j <- .PAIRS[s, 2L]
    idx[(i - 1L) * 4L + j] <- s
    idx[(j - 1L) * 4L + i] <- s
  }
  idx
})

pair_index <- function(p, q) .pair_lookup[(p - 1L) * 4L + q]

# Gamete distribution (over the 4 haplotypes) of every two-locus genotype.
gamete_matrix <- function(r) {
  G <- matrix(0, nrow(.PAIRS), 4L)
  for (s in seq_len(nrow(.PAIRS))) {
    i <- .PAIRS[s, 1L]; j <- .PAIRS[s, 2L]
    if (i == j) { G[s, i] <- 1; next }
    G[s, i] <- G[s, i] + (1 - r) / 2
    G[s, j] <- G[s, j] + (1 - r) / 2
    a1 <- .HAP_BITS[i, 1L]; b1 <- .HAP_BITS[i, 2L]
    a2 <- .HAP_BITS[j, 1L]; b2 <- .HAP_BITS[j, 2L]
    re1 <- hap_index(a1, b2); re2 <- hap_index(a2, b1)
    G[s, re1] <- G[s, re1] + r / 2
    G[s, re2] <- G[s, re2] + r / 2
  }
  G
}

# Selfing: two gametes drawn independently from the same gamete pool.
self_matrix <- function(r) {
  G <- gamete_matrix(r)
  M <- matrix(0, nrow(.PAIRS), nrow(.PAIRS))
  for (s in seq_len(nrow(.PAIRS))) {
    g <- G[s, ]
    for (p in 1:4) {
      if (g[p] == 0) next
      for (q in p:4) {
        if (g[q] == 0) next
        w <- if (p == q) g[p] * g[q] else 2 * g[p] * g[q]
        M[s, pair_index(p, q)] <- M[s, pair_index(p, q)] + w
      }
    }
  }
  M
}

# Backcross to the recurrent parent (haplotype 00, index 1).
bc_matrix <- function(r) {
  G <- gamete_matrix(r)
  M <- matrix(0, nrow(.PAIRS), nrow(.PAIRS))
  for (s in seq_len(nrow(.PAIRS))) {
    for (q in 1:4) {
      if (G[s, q] == 0) next
      M[s, pair_index(1L, q)] <- M[s, pair_index(1L, q)] + G[s, q]
    }
  }
  M
}

# Joint dosage distribution (3 x 3) of two linked loci in one individual of the
# given design. Rows: dosage at the left locus; columns: dosage at the right.
design_joint <- function(r, n_bc, n_self) {
  v <- numeric(nrow(.PAIRS))
  v[pair_index(1L, 4L)] <- 1              # F1: 00 / 11, coupling phase
  if (n_bc > 0) {
    Mbc <- bc_matrix(r)
    for (k in seq_len(n_bc)) v <- as.vector(v %*% Mbc)
  }
  if (n_self > 0) {
    Mself <- self_matrix(r)
    for (k in seq_len(n_self)) v <- as.vector(v %*% Mself)
  }
  d1 <- .HAP_BITS[.PAIRS[, 1L], 1L] + .HAP_BITS[.PAIRS[, 2L], 1L]
  d2 <- .HAP_BITS[.PAIRS[, 1L], 2L] + .HAP_BITS[.PAIRS[, 2L], 2L]
  J <- matrix(0, 3, 3)
  for (s in seq_along(v)) J[d1[s] + 1L, d2[s] + 1L] <- J[d1[s] + 1L, d2[s] + 1L] + v[s]
  dimnames(J) <- list(0:2, 0:2)
  J
}

# Transition matrix P(state right | state left) plus the marginal dosage
# distribution, for one recombination fraction.
design_transition <- function(r, n_bc, n_self) {
  J <- design_joint(r, n_bc, n_self)
  marg <- rowSums(J)
  T <- matrix(0, 3, 3)
  for (i in 1:3) {
    if (marg[i] > 1e-12) T[i, ] <- J[i, ] / marg[i] else T[i, ] <- marg
  }
  list(T = T, marg = marg / sum(marg))
}

# Haldane's map function: recombination fraction from a distance in Morgans.
haldane_r <- function(d) 0.5 * (1 - exp(-2 * d))

# Transition matrices on a grid of recombination fractions, so the HMM never
# rebuilds one per marker. The grid is log-spaced because small r values, which
# dominate dense marker sets, differ from one another far less than large ones.
transition_grid <- function(n_bc, n_self, span_bp, rho, k = 60L) {
  r_max <- min(0.5, haldane_r(max(span_bp, 1) * rho))
  r_min <- max(1e-9, haldane_r(rho))
  rs <- if (r_max <= r_min) c(r_min, r_max) else
    exp(seq(log(r_min), log(r_max), length.out = k))
  rs <- sort(unique(c(0, rs, 0.5)))
  mats <- lapply(rs, function(r) design_transition(r, n_bc, n_self))
  Tarr <- array(unlist(lapply(mats, `[[`, "T")), dim = c(3, 3, length(rs)))
  marr <- do.call(cbind, lapply(mats, `[[`, "marg"))
  list(r = rs, T = Tarr, marg = marr)
}

# ---------------------------------------------------------------------------
# VCF reading
# ---------------------------------------------------------------------------
# Header of a VCF (plain or gzip): sample names and the ##contig lengths.
vcf_header_info <- function(file, max_lines = 500000L) {
  con <- if (grepl("\\.gz$", file, ignore.case = TRUE)) gzfile(file, "rt") else file(file, "rt")
  on.exit(close(con), add = TRUE)
  samples <- character(0)
  contigs <- data.table(CHROM = character(0), LENGTH = numeric(0))
  n_header <- 0L
  repeat {
    ln <- readLines(con, n = 1L, warn = FALSE)
    if (length(ln) == 0L) break
    n_header <- n_header + 1L
    if (n_header == 1L && !grepl("^(##fileformat=VCF|#CHROM)", ln))
      stop("Not a VCF file: ", basename(file),
           ". A VariantsToTable export is read without --mode introgression.", call. = FALSE)
    if (startsWith(ln, "##contig=")) {
      id <- sub(".*ID=([^,>]+).*", "\\1", ln)
      len <- sub(".*length=([0-9]+).*", "\\1", ln)
      if (grepl("^[0-9]+$", len))
        contigs <- rbind(contigs, data.table(CHROM = id, LENGTH = as.numeric(len)))
    }
    if (startsWith(ln, "#CHROM")) {
      f <- strsplit(ln, "\t", fixed = TRUE)[[1L]]
      samples <- f[-(1:9)]
      break
    }
    if (n_header > max_lines) stop("VCF header exceeds ", max_lines, " lines", call. = FALSE)
  }
  if (!length(samples)) stop("No #CHROM header line found in ", file, call. = FALSE)
  list(samples = samples, contigs = unique(contigs), n_header = n_header)
}

# Diploid genotype indices. Returns two integer vectors; NA for missing,
# malformed, haploid or polyploid calls. Used by the introgression pipeline,
# where the donor allele may be any ALT index, not only the first one.
gt_to_index_pair <- function(gt) {
  gt <- as.character(gt)
  u <- unique(gt)
  parse_one <- function(g) {
    if (is.na(g) || !nzchar(g)) return(c(NA_integer_, NA_integer_))
    a <- strsplit(gsub("|", "/", g, fixed = TRUE), "/", fixed = TRUE)[[1L]]
    if (length(a) != 2L) return(c(NA_integer_, NA_integer_))
    if (any(a %in% c(".", "*", ""))) return(c(NA_integer_, NA_integer_))
    if (!all(grepl("^[0-9]+$", a))) return(c(NA_integer_, NA_integer_))
    as.integer(a)
  }
  mat <- vapply(u, parse_one, integer(2L), USE.NAMES = FALSE)
  idx <- match(gt, u)
  list(a1 = mat[1L, idx], a2 = mat[2L, idx])
}

gt_is_missing <- function(gt) {
  p <- gt_to_index_pair(gt)
  is.na(p$a1) | is.na(p$a2)
}

gt_is_het <- function(gt) {
  p <- gt_to_index_pair(gt)
  !is.na(p$a1) & !is.na(p$a2) & p$a1 != p$a2
}

# Read a VCF into a data.table with CHROM/POS/REF/ALT/FILTER/QUAL and, for every
# requested sample, the GT string plus DP and GQ when the FORMAT carries them.
read_vcf_data <- function(file, samples, engine = "auto", verbose = TRUE) {
  size_mb <- file.info(file)$size / 1e6
  if (engine == "auto") {
    # fread() can only read .gz when R.utils is installed, so a compressed file
    # takes the vcfR path unless the data.table reader is usable.
    gz <- grepl("\\.gz$", file, ignore.case = TRUE)
    use_dt <- isTRUE(size_mb > 300) && (!gz || requireNamespace("R.utils", quietly = TRUE))
    engine <- if (use_dt) "datatable" else "vcfr"
  }
  engine <- match.arg(engine, c("vcfr", "datatable"))
  hdr <- vcf_header_info(file)
  idx <- match(samples, hdr$samples)
  if (anyNA(idx))
    stop("Sample(s) not found in VCF: ", paste(samples[is.na(idx)], collapse = ", "),
         ". Available: ", paste(hdr$samples, collapse = ", "), call. = FALSE)
  if (verbose) msg("  reader: ", engine, " (", round(size_mb, 1), " MB, ",
                   length(hdr$samples), " sample(s) in file)")

  read_with_vcfr <- function() {
    # vcfR's `cols` counts file columns: 1-9 are the fixed fields, sample
    # columns start at 10.
    vcf <- tryCatch(
      read.vcfR(file, cols = c(1:9, 9L + idx), verbose = FALSE, convertNA = TRUE),
      error = function(e) read.vcfR(file, verbose = FALSE, convertNA = TRUE))
    fix <- as.data.table(vcf@fix)
    dx <- data.table(CHROM = fix$CHROM, POS = suppressWarnings(as.numeric(fix$POS)),
                     REF = fix$REF, ALT = fix$ALT,
                     FILTER = fix$FILTER, QUAL = suppressWarnings(as.numeric(fix$QUAL)))

    # extract.gt() splits and re-pastes every genotype, which costs about 16 s
    # on four million records. When FORMAT is the same in every record the raw
    # sample columns can be split once with tstrsplit instead, roughly an order
    # of magnitude cheaper; the extract.gt() path stays as the fallback.
    fmt_col <- if ("FORMAT" %in% colnames(vcf@gt)) vcf@gt[, "FORMAT"] else NULL
    fmt_fields <- if (!is.null(fmt_col))
      unique(unlist(strsplit(fmt_col, ":", fixed = TRUE), use.names = FALSE)) else character(0)
    if (!is.null(fmt_col) && length(unique(fmt_col)) == 1L) {
      fields <- strsplit(fmt_col[1L], ":", fixed = TRUE)[[1L]]
      gt_i <- match("GT", fields)
      dp_i <- match("DP", fields)
      gq_i <- match("GQ", fields)
      if (!is.na(gt_i)) {
        for (k in seq_along(samples)) {
          parts <- tstrsplit(vcf@gt[, samples[k]], ":", fixed = TRUE, fill = NA_character_)
          dx[[paste0(samples[k], "|GT")]] <- parts[[gt_i]]
          dx[[paste0(samples[k], "|DP")]] <-
            if (!is.na(dp_i)) suppressWarnings(as.numeric(parts[[dp_i]])) else NA_real_
          dx[[paste0(samples[k], "|GQ")]] <-
            if (!is.na(gq_i)) suppressWarnings(as.numeric(parts[[gq_i]])) else NA_real_
        }
        return(dx)
      }
    }

    gt_all <- extract.gt(vcf, element = "GT", as.numeric = FALSE)
    dp_all <- if ("DP" %in% fmt_fields) extract.gt(vcf, element = "DP", as.numeric = TRUE) else NULL
    gq_all <- if ("GQ" %in% fmt_fields) extract.gt(vcf, element = "GQ", as.numeric = TRUE) else NULL
    # vcfR returns the requested columns in file order, not in the order they
    # were asked for, so every sample is picked out by name.
    pick <- match(samples, colnames(gt_all))
    if (anyNA(pick))
      stop("Sample column(s) missing from the VCF genotype matrix: ",
           paste(samples[is.na(pick)], collapse = ", "), call. = FALSE)
    for (k in seq_along(samples)) {
      dx[[paste0(samples[k], "|GT")]] <- as.character(gt_all[, pick[k]])
      dx[[paste0(samples[k], "|DP")]] <- if (!is.null(dp_all)) as.numeric(dp_all[, pick[k]]) else NA_real_
      dx[[paste0(samples[k], "|GQ")]] <- if (!is.null(gq_all)) as.numeric(gq_all[, pick[k]]) else NA_real_
    }
    dx
  }

  if (engine == "vcfr") {
    dx <- read_with_vcfr()
  } else {
    # fread() needs R.utils for bgzip-compressed files; when it is not
    # installed, or the file is not plain gzip, fall back to vcfR instead of
    # failing the run.
    dx <- tryCatch({
      cols <- c("#CHROM", "POS", "REF", "ALT", "FILTER", "QUAL", "FORMAT", samples)
      dt <- fread(file, sep = "\t", header = TRUE, skip = hdr$n_header - 1L, select = cols,
                  colClasses = list(character = c("#CHROM", "REF", "ALT", "FILTER", "FORMAT", samples)),
                  showProgress = FALSE)
      setnames(dt, "#CHROM", "CHROM")
      dt[, POS := suppressWarnings(as.numeric(POS))]
      dt[, QUAL := suppressWarnings(as.numeric(QUAL))]
      fmt_all <- unique(dt$FORMAT)
      if (length(fmt_all) != 1L)
        stop("FORMAT varies across records")
      fmt <- strsplit(fmt_all[1L], ":", fixed = TRUE)[[1L]]
      gt_i <- match("GT", fmt)
      if (is.na(gt_i)) stop("FORMAT has no GT field")
      dp_i <- match("DP", fmt)
      gq_i <- match("GQ", fmt)
      for (s in samples) {
        parts <- tstrsplit(dt[[s]], ":", fixed = TRUE, fill = NA_character_)
        dt[[paste0(s, "|GT")]] <- parts[[gt_i]]
        dt[[paste0(s, "|DP")]] <-
          if (!is.na(dp_i)) suppressWarnings(as.numeric(parts[[dp_i]])) else NA_real_
        dt[[paste0(s, "|GQ")]] <-
          if (!is.na(gq_i)) suppressWarnings(as.numeric(parts[[gq_i]])) else NA_real_
        dt[, (s) := NULL]
      }
      dt[, FORMAT := NULL]
      dt
    }, error = function(e) {
      msg("  data.table reader unavailable for this file (", conditionMessage(e), ")")
      msg("  falling back to vcfR")
      read_with_vcfr()
    })
  }
  list(data = dx, header = hdr)
}

# ---------------------------------------------------------------------------
# Marker filtering
# ---------------------------------------------------------------------------
filter_markers <- function(dt, samples, opt, quiet = FALSE, required = samples) {
  say <- function(tag) if (!quiet) msg(sprintf("    %-26s %s", tag, format(nrow(dt), big.mark = ",")))

  if (isTRUE(opt$pass_only)) {
    dt <- dt[is.na(FILTER) | FILTER %in% c("PASS", ".", "")]
    say("FILTER=PASS")
  }
  if (!is.null(opt$min_qual) && opt$min_qual > 0) {
    dt <- dt[!is.na(QUAL) & QUAL >= opt$min_qual]
    say(paste0("QUAL >= ", opt$min_qual))
  }
  if (!isTRUE(opt$allow_multi)) {
    dt <- dt[!grepl(",", ALT, fixed = TRUE)]
    say("biallelic only")
  }
  if (!isTRUE(opt$keep_indel)) {
    # Every ALT allele must be one base long. This admits multi-allelic SNPs
    # such as ALT=C,G without also admitting indels. ALT="." (no alternate
    # allele) and ALT="*" (spanning deletion) are one character long as well
    # but are not SNPs, so they are dropped explicitly.
    alt_chars <- nchar(gsub(",", "", dt$ALT, fixed = TRUE))
    n_alt <- nchar(dt$ALT) - alt_chars + 1L
    dt <- dt[nchar(REF) == 1L & alt_chars == n_alt & !(dt$ALT %in% c(".", "*"))]
    say("SNPs only")
  }
  if (!is.null(opt$chrom)) {
    keep_chr <- trimws(unlist(strsplit(opt$chrom, ",")))
    dt <- dt[CHROM %in% keep_chr]
    say("chromosome subset")
  }
  dt <- dt[!is.na(POS) & POS > 0]
  dt <- dt[!duplicated(paste(CHROM, POS))]
  say("unique positions")

  for (s in samples) {
    col_gt <- paste0(s, "|GT")
    dp <- dt[[paste0(s, "|DP")]]
    gq <- dt[[paste0(s, "|GQ")]]
    bad <- rep(FALSE, nrow(dt))
    if (opt$min_dp > 0 && !all(is.na(dp))) bad <- bad | (!is.na(dp) & dp < opt$min_dp)
    if (opt$max_dp > 0 && !all(is.na(dp))) bad <- bad | (!is.na(dp) & dp > opt$max_dp)
    if (opt$min_gq > 0 && !all(is.na(gq))) bad <- bad | (!is.na(gq) & gq < opt$min_gq)
    if (any(bad)) set(dt, which(bad), col_gt, NA_character_)
  }
  say("DP/GQ per genotype")

  # Marker-level missingness. Only the samples a marker cannot work without are
  # counted: the parents. A missing call in a line is left to the model, which
  # treats it as an uninformative observation instead of throwing the marker
  # away.
  miss <- rep(0, nrow(dt))
  for (s in required) miss <- miss + gt_is_missing(dt[[paste0(s, "|GT")]])
  dt <- dt[miss / length(required) <= opt$max_missing]
  say(paste0("missing <= ", opt$max_missing, " (parents)"))

  if (!is.null(opt$thin) && opt$thin > 0) {
    dt[, .bin := floor(POS / opt$thin)]
    dt <- dt[!duplicated(paste(CHROM, .bin))]
    dt[, .bin := NULL]
    say(paste0("thinned to ", format(opt$thin, big.mark = ","), " bp"))
  }
  if (!quiet) msg(sprintf("    %-26s %s", "kept", format(nrow(dt), big.mark = ",")))
  dt
}

# ---------------------------------------------------------------------------
# Diagnostic markers and donor dosage
# ---------------------------------------------------------------------------
# Donor-allele copies (0, 1, 2) per line and marker, restricted to markers where
# the recurrent parent is homozygous and, when a donor parent is given, the two
# parents are homozygous for different alleles.
build_diagnostic <- function(dt, lines, parent, donor, quiet = FALSE) {
  p <- gt_to_index_pair(dt[[paste0(parent, "|GT")]])
  parent_ok <- !is.na(p$a1) & !is.na(p$a2) & p$a1 == p$a2
  d <- if (!is.null(donor)) gt_to_index_pair(dt[[paste0(donor, "|GT")]]) else NULL
  donor_ok <- if (!is.null(d)) {
    !is.na(d$a1) & !is.na(d$a2) & d$a1 == d$a2 & d$a1 != p$a1
  } else {
    rep(TRUE, nrow(dt))
  }
  ok <- parent_ok & donor_ok
  if (!quiet) msg("  diagnostic markers (parents homozygous",
                  if (!is.null(d)) " and different" else "",
                  "): ", format(sum(ok), big.mark = ","), " / ",
                  format(nrow(dt), big.mark = ","))

  out <- dt[ok, .(CHROM, POS)]
  cols <- list(CHROM = out$CHROM, POS = out$POS)
  for (s in lines) {
    g <- gt_to_index_pair(dt[[paste0(s, "|GT")]])
    valid <- !is.na(g$a1) & !is.na(g$a2)
    if (!is.null(d)) {
      target <- d$a1
      dosage <- (g$a1 == target) + (g$a2 == target)
    } else {
      target <- p$a1
      dosage <- (g$a1 != target) + (g$a2 != target)
    }
    dosage[!valid] <- NA_real_
    cols[[s]] <- dosage[ok]
  }
  out <- as.data.table(cols)
  out[, CHR_KEY := chr_sort_key(CHROM)]
  # CHROM as the second key keeps every contig contiguous even when two names
  # share a sort key (scaffolds, or Chr1 versus a scaffold numbered 1).
  setorder(out, CHR_KEY, CHROM, POS)
  out[, CHR_KEY := NULL]
  list(markers = out, n_diag = sum(ok))
}

# ---------------------------------------------------------------------------
# Segment assembly
# ---------------------------------------------------------------------------
empty_segments <- function() {
  data.table(CHROM = character(0), START = numeric(0), END = numeric(0),
             CLASS = integer(0), CLASS_LABEL = character(0), LENGTH = numeric(0),
             N_MARKERS = numeric(0), MEAN_DOSE = numeric(0), HET_FRAC = numeric(0),
             MAX_POST = numeric(0))
}

# Turn a per-marker class vector into segments. Boundaries are placed halfway to
# the neighbouring marker of the same chromosome, which is the usual interval
# definition for a recombination breakpoint.
calls_from_class <- function(chr, pos, cls, opt, dd = NULL, post = NULL,
                             chr_len = NULL) {
  ok <- which(!is.na(cls))
  if (!length(ok)) return(empty_segments())

  # PREV/NEXT are computed on the full marker set, before uncertain markers are
  # dropped. An NA call therefore still anchors the boundary of its neighbours
  # instead of letting a segment run to the chromosome end.
  full <- data.table(CHROM = chr, POS = pos, CLS = as.integer(cls))
  if (!is.null(dd)) full[, DOSE := dd]
  if (!is.null(post)) full[, POST := post]
  full[, PREV := shift(POS), by = CHROM]
  full[, NEXT := shift(POS, type = "lead"), by = CHROM]
  dt <- full[!is.na(CLS)]
  dt[, GAP := c(TRUE, CHROM[-1L] != CHROM[-.N] | POS[-1L] - POS[-.N] > opt$max_gap)]
  dt[, CHANGE := c(TRUE, CLS[-1L] != CLS[-.N] | GAP[-1L])]
  dt[, SEG := cumsum(CHANGE)]

  agg <- dt[, {
    i1 <- 1L; i2 <- .N
    start <- if (is.na(PREV[i1])) 1 else (as.numeric(PREV[i1]) + as.numeric(POS[i1])) / 2
    end <- if (is.na(NEXT[i2])) {
      if (!is.null(chr_len) && CHROM[1] %in% names(chr_len))
        as.numeric(chr_len[[CHROM[1]]]) else as.numeric(POS[i2])
    } else (as.numeric(POS[i2]) + as.numeric(NEXT[i2])) / 2
    has_dose <- "DOSE" %in% names(dt)
    dose_ok <- has_dose && any(!is.na(DOSE))
    .(START = as.numeric(start), END = as.numeric(end), CLASS = as.integer(CLS[i1]),
      N_MARKERS = if (has_dose) as.numeric(sum(!is.na(DOSE))) else as.numeric(.N),
      MEAN_DOSE = if (dose_ok) mean(DOSE, na.rm = TRUE) else NA_real_,
      HET_FRAC = if (dose_ok) mean(DOSE == 1, na.rm = TRUE) else NA_real_,
      MAX_POST = if ("POST" %in% names(dt) && any(!is.na(POST)))
        max(POST, na.rm = TRUE) else NA_real_)
  }, by = .(CHROM, SEG)]

  finish_segments(agg, opt)
}

# Merge neighbouring same-class segments when the gap between them is shorter
# than `fill_gap`. Different classes are never merged: their shared boundary is
# a real heterozygous/homozygous switch, not a data hole.
close_segments <- function(segs, fill_gap) {
  if (nrow(segs) == 0L || is.null(fill_gap) || fill_gap <= 0) return(segs)
  segs <- copy(segs)
  segs[, CHR_KEY := chr_sort_key(CHROM)]
  setorder(segs, CHR_KEY, CHROM, START)
  segs[, BLK := cumsum(c(TRUE, CHROM[-1L] != CHROM[-.N] |
                           CLASS[-1L] != CLASS[-.N] |
                           START[-1L] - END[-.N] > fill_gap))]
  out <- segs[, {
    dose_ok <- !is.na(MEAN_DOSE) & N_MARKERS > 0
    het_ok <- !is.na(HET_FRAC) & N_MARKERS > 0
    n_dose <- sum(N_MARKERS[dose_ok])
    n_het <- sum(N_MARKERS[het_ok])
    .(
      START = min(START),
      END = max(END),
      CLASS = as.integer(CLASS[1L]),
      N_MARKERS = sum(N_MARKERS),
      MEAN_DOSE = if (n_dose > 0)
        sum(MEAN_DOSE[dose_ok] * N_MARKERS[dose_ok]) / n_dose else NA_real_,
      HET_FRAC = if (n_het > 0)
        sum(HET_FRAC[het_ok] * N_MARKERS[het_ok]) / n_het else NA_real_,
      MAX_POST = if (all(is.na(MAX_POST))) NA_real_ else max(MAX_POST, na.rm = TRUE)
    )
  }, by = .(CHROM, BLK)]
  out[, BLK := NULL]
  out[, CLASS_LABEL := fifelse(CLASS == 1L, "HET", "HOM")]
  out[, LENGTH := END - START]
  out
}

# Drop segments that are too short or too thinly supported, order them, and
# label the class.
finish_segments <- function(segs, opt) {
  if (nrow(segs) == 0L) return(empty_segments())
  segs[, LENGTH := END - START]
  # Class 0 is the recurrent-parent background: it is the reference state, not a
  # finding, so it never becomes a row of the segment table.
  segs <- segs[CLASS %in% c(1L, 2L)]
  if (nrow(segs) == 0L) return(empty_segments())
  segs <- segs[N_MARKERS >= opt$min_markers & LENGTH >= opt$min_len]
  if (nrow(segs) == 0L) return(empty_segments())
  if (!"HET_FRAC" %in% names(segs)) segs[, HET_FRAC := fifelse(CLASS == 1L, 1, 0)]
  if (!is.null(opt$min_density) && opt$min_density > 0) {
    # Markers per Mb. A block supported by 200 markers over 1 Mb sits in a
    # region where almost nothing was genotyped; such blocks are usually built
    # from the few heterozygous calls of a repeat region.
    segs <- segs[N_MARKERS / pmax(LENGTH / 1e6, 1e-9) >= opt$min_density]
    if (nrow(segs) == 0L) return(empty_segments())
  }
  segs[, CLASS_LABEL := fifelse(CLASS == 1L, "HET", "HOM")]
  segs[, CHR_KEY := chr_sort_key(CHROM)]
  setorder(segs, CHR_KEY, CHROM, START)
  segs[, CHR_KEY := NULL]
  if ("SEG" %in% names(segs)) segs[, SEG := NULL]
  segs[]
}

# --- Method 1: single-marker calls + run length -----------------------------
method_run <- function(chr, pos, dd, opt, chr_len = NULL) {
  cls <- as.integer(round(dd))
  calls_from_class(chr, pos, cls, opt, dd = dd, chr_len = chr_len)
}

# --- Method 2: sliding window of mean donor dosage --------------------------
method_window <- function(chr, pos, dd, opt, chr_len = NULL) {
  step <- opt$win_step %||% opt$window
  if (!is.finite(step) || step <= 0) stop("--win_step must be positive", call. = FALSE)
  if (!is.finite(opt$window) || opt$window <= 0) stop("--window must be positive", call. = FALSE)
  min_count <- max(3L, ceiling(opt$min_markers / 2))
  out <- list()
  for (ch in unique(chr)) {
    i <- which(chr == ch)
    p <- pos[i]; d <- dd[i]
    ok <- !is.na(d)
    if (sum(ok) < 3L) next
    p_ok <- p[ok]; d_ok <- d[ok]
    ord <- order(p_ok)
    p_sorted <- p_ok[ord]; d_sorted <- d_ok[ord]
    cs <- c(0, cumsum(d_sorted))
    cs_het <- c(0, cumsum(d_sorted == 1))
    upper <- max(p)
    starts <- seq(0, upper, by = step)
    if (!length(starts)) next
    w <- data.table(START = starts, END = pmin(starts + opt$window, upper))
    lo <- findInterval(w$START, p_sorted, left.open = TRUE)
    hi <- findInterval(w$END, p_sorted, left.open = TRUE)
    # The last window reaches the final marker; include that right edge. Other
    # windows stay half-open so a marker on a boundary is not double-counted.
    if (nrow(w)) hi[nrow(w)] <- findInterval(w$END[nrow(w)], p_sorted)
    counts <- hi - lo
    sums <- cs[hi + 1L] - cs[lo + 1L]
    w[, N_MARKERS := counts]
    w[, MEAN_DOSE := ifelse(counts > 0L, sums / counts, NA_real_)]
    w[, CLASS := fifelse(N_MARKERS < min_count, NA_integer_,
                         fifelse(MEAN_DOSE < opt$win_lo, 0L,
                                 fifelse(MEAN_DOSE > opt$win_hi, 2L, 1L)))]
    # A step wider than the window leaves gaps. Those gaps separate runs; they
    # must not be bridged as if the windows were contiguous.
    if (nrow(w) > 1L) {
      gap_prev <- c(0, w$START[-1L] - w$END[-nrow(w)])
      w[gap_prev > opt$max_gap, CLASS := NA_integer_]
    }

    r <- rle(w$CLASS)
    ends <- cumsum(r$lengths)
    starts_i <- c(1L, head(ends, -1L) + 1L)
    runs <- data.table(start_i = starts_i, end_i = ends, CLASS = r$values)
    runs <- runs[!is.na(CLASS)]
    if (!nrow(runs)) next
    runs[, START := w$START[start_i]]
    runs[, END := w$END[end_i]]
    # Count unique markers per run instead of summing overlapping window
    # counts, which would double-count markers when step < window.
    lo2 <- findInterval(runs$START, p_sorted, left.open = TRUE)
    hi2 <- findInterval(runs$END, p_sorted)
    runs[, N_MARKERS := hi2 - lo2]
    runs[, MEAN_DOSE := ifelse(N_MARKERS > 0L,
                               (cs[hi2 + 1L] - cs[lo2 + 1L]) / N_MARKERS,
                               NA_real_)]
    runs[, HET_FRAC := ifelse(N_MARKERS > 0L,
                              (cs_het[hi2 + 1L] - cs_het[lo2 + 1L]) / N_MARKERS,
                              NA_real_)]
    runs[, MAX_POST := NA_real_]
    out[[length(out) + 1L]] <- runs[, .(CHROM = ch, START, END, CLASS, N_MARKERS,
                                       MEAN_DOSE, HET_FRAC, MAX_POST)]
  }
  if (!length(out)) return(empty_segments())
  finish_segments(rbindlist(out), opt)
}

# --- Method 3/4: three-state HMM --------------------------------------------
# One chain per chromosome over the dosage states 0 (recurrent parent), 1
# (heterozygous donor block) and 2 (homozygous donor block).
hmm_chain <- function(dd, pos, grid, rho, error, mode = c("post", "viterbi"),
                      post_thresh = 0.85, share = 0) {
  mode <- match.arg(mode)
  n <- length(dd)
  if (n == 0L) return(list(cls = integer(0), maxpost = numeric(0)))
  if (n == 1L) return(list(cls = if (is.na(dd)) 0L else as.integer(round(dd)),
                           maxpost = rep(NA_real_, 1L)))

  dist <- c(0, diff(pos))
  r <- haldane_r(pmax(dist, 0) * rho)
  ridx <- findInterval(r, grid$r)
  ridx[ridx < 1L] <- 1L
  ridx <- pmin(ridx, length(grid$r))

  # Emission matrix E[state + 1, observed + 1].
  # `share` is the chance that a marker carries the recurrent parent's allele
  # even though the region comes from the donor, which happens at every site
  # where the donor itself carries that allele. In two-parent mode only markers
  # where the parents differ are used, so share is 0 and the plain error model
  # applies. In single-parent mode share is typically 0.2-0.4; ignoring it makes
  # every shared site look like parental ancestry and shreds a donor block into
  # fragments.
  share <- suppressWarnings(as.numeric(share))
  if (length(share) != 1L || is.na(share)) share <- 0
  share <- min(max(share, 0), 0.6)
  E <- matrix(0, 3, 3)
  # The uninformative rate never drops below the genotyping error floor, so
  # share = 0 reproduces the plain three-state error model exactly.
  s <- max(share, error / 2)
  E[1L, ] <- c(1 - error, error / 2, error / 2)
  E[2L, ] <- c(s, 1 - s - error / 2, error / 2)
  E[3L, ] <- c(s, error / 2, 1 - s - error / 2)
  E <- pmax(E, 1e-12)

  emit <- matrix(1, n, 3L)
  obs <- !is.na(dd)
  if (any(obs)) emit[obs, ] <- t(E[, dd[obs] + 1L, drop = FALSE])

  Tarr <- grid$T
  T11 <- Tarr[1, 1, ]; T12 <- Tarr[1, 2, ]; T13 <- Tarr[1, 3, ]
  T21 <- Tarr[2, 1, ]; T22 <- Tarr[2, 2, ]; T23 <- Tarr[2, 3, ]
  T31 <- Tarr[3, 1, ]; T32 <- Tarr[3, 2, ]; T33 <- Tarr[3, 3, ]
  prior <- grid$marg[, 1L]
  prior <- prior / sum(prior)

  if (mode == "viterbi") {
    d1 <- numeric(n); d2 <- numeric(n); d3 <- numeric(n)
    p1 <- integer(n); p2 <- integer(n); p3 <- integer(n)
    d1[1L] <- log(prior[1L]) + log(emit[1L, 1L])
    d2[1L] <- log(prior[2L]) + log(emit[1L, 2L])
    d3[1L] <- log(prior[3L]) + log(emit[1L, 3L])
    for (t in 2:n) {
      k <- ridx[t]
      a1 <- d1[t - 1L]; a2 <- d2[t - 1L]; a3 <- d3[t - 1L]
      c1 <- a1 + log(max(T11[k], 1e-300)); c2 <- a2 + log(max(T21[k], 1e-300)); c3 <- a3 + log(max(T31[k], 1e-300))
      if (c1 >= c2 && c1 >= c3) { d1[t] <- c1 + log(emit[t, 1L]); p1[t] <- 1L } else
        if (c2 >= c3) { d1[t] <- c2 + log(emit[t, 1L]); p1[t] <- 2L } else
          { d1[t] <- c3 + log(emit[t, 1L]); p1[t] <- 3L }
      c1 <- a1 + log(max(T12[k], 1e-300)); c2 <- a2 + log(max(T22[k], 1e-300)); c3 <- a3 + log(max(T32[k], 1e-300))
      if (c1 >= c2 && c1 >= c3) { d2[t] <- c1 + log(emit[t, 2L]); p2[t] <- 1L } else
        if (c2 >= c3) { d2[t] <- c2 + log(emit[t, 2L]); p2[t] <- 2L } else
          { d2[t] <- c3 + log(emit[t, 2L]); p2[t] <- 3L }
      c1 <- a1 + log(max(T13[k], 1e-300)); c2 <- a2 + log(max(T23[k], 1e-300)); c3 <- a3 + log(max(T33[k], 1e-300))
      if (c1 >= c2 && c1 >= c3) { d3[t] <- c1 + log(emit[t, 3L]); p3[t] <- 1L } else
        if (c2 >= c3) { d3[t] <- c2 + log(emit[t, 3L]); p3[t] <- 2L } else
          { d3[t] <- c3 + log(emit[t, 3L]); p3[t] <- 3L }
    }
    path <- integer(n)
    path[n] <- which.max(c(d1[n], d2[n], d3[n]))
    if (n > 1L) for (t in (n - 1L):1L) {
      path[t] <- switch(path[t + 1L], p1[t + 1L], p2[t + 1L], p3[t + 1L])
    }
    return(list(cls = path - 1L, maxpost = rep(NA_real_, n)))
  }

  # Forward pass, scaled at every step.
  a1 <- prior[1L] * emit[1L, 1L]; a2 <- prior[2L] * emit[1L, 2L]; a3 <- prior[3L] * emit[1L, 3L]
  s <- a1 + a2 + a3; if (s <= 0) s <- 1
  A1 <- numeric(n); A2 <- numeric(n); A3 <- numeric(n)
  A1[1L] <- a1 / s; A2[1L] <- a2 / s; A3[1L] <- a3 / s
  for (t in 2:n) {
    k <- ridx[t]
    b1 <- A1[t - 1L] * T11[k] + A2[t - 1L] * T21[k] + A3[t - 1L] * T31[k]
    b2 <- A1[t - 1L] * T12[k] + A2[t - 1L] * T22[k] + A3[t - 1L] * T32[k]
    b3 <- A1[t - 1L] * T13[k] + A2[t - 1L] * T23[k] + A3[t - 1L] * T33[k]
    b1 <- b1 * emit[t, 1L]; b2 <- b2 * emit[t, 2L]; b3 <- b3 * emit[t, 3L]
    s <- b1 + b2 + b3; if (s <= 0) s <- 1
    A1[t] <- b1 / s; A2[t] <- b2 / s; A3[t] <- b3 / s
  }
  # Backward pass.
  B1 <- numeric(n); B2 <- numeric(n); B3 <- numeric(n)
  B1[n] <- B2[n] <- B3[n] <- 1
  if (n > 1L) for (t in (n - 1L):1L) {
    k <- ridx[t + 1L]
    e1 <- emit[t + 1L, 1L] * B1[t + 1L]
    e2 <- emit[t + 1L, 2L] * B2[t + 1L]
    e3 <- emit[t + 1L, 3L] * B3[t + 1L]
    b1 <- T11[k] * e1 + T12[k] * e2 + T13[k] * e3
    b2 <- T21[k] * e1 + T22[k] * e2 + T23[k] * e3
    b3 <- T31[k] * e1 + T32[k] * e2 + T33[k] * e3
    s <- b1 + b2 + b3; if (s <= 0) s <- 1
    B1[t] <- b1 / s; B2[t] <- b2 / s; B3[t] <- b3 / s
  }
  P1 <- A1 * B1; P2 <- A2 * B2; P3 <- A3 * B3
  s <- P1 + P2 + P3; s[s <= 0] <- 1
  P1 <- P1 / s; P2 <- P2 / s; P3 <- P3 / s
  mx <- pmax(P1, P2, P3)
  cls <- ifelse(P1 == mx, 0L, ifelse(P2 == mx, 1L, 2L))
  cls[mx < post_thresh] <- NA_integer_
  list(cls = cls, maxpost = mx)
}

# Build the HMM transition grid from the marker spacing and the design.
make_hmm_grid <- function(pos, chr, gen, rho) {
  span <- 0
  if (length(pos) > 1L) {
    d <- diff(pos)
    same <- chr[-1L] == chr[-length(chr)]
    span <- suppressWarnings(max(d[same], na.rm = TRUE))
    if (!is.finite(span)) span <- 0
  }
  transition_grid(gen$bc, gen$self, span, rho)
}

# Chance that a marker carries the recurrent parent's allele although the region
# itself came from the donor. Estimated from windows whose mean donor dosage is
# clearly above the background (0.5), because that is where the uninformative
# "shared allele" markers can be counted directly.
estimate_share <- function(chr, pos, dd, window = 1e6, min_n = 20, cap = 0.6) {
  ok <- !is.na(dd)
  if (sum(ok) < 200L) return(0)
  dt <- data.table(CHROM = chr[ok], POS = pos[ok], dd = dd[ok])
  dt[, BIN := floor(POS / window)]
  w <- dt[, .(n = .N, m = mean(dd)), by = .(CHROM, BIN)]
  good <- w[n >= min_n & m >= 0.5]
  if (!nrow(good)) return(0)
  sel <- dt[good, on = .(CHROM, BIN)]
  min(max(mean(sel$dd == 0), 0), cap)
}

# Depth limits from the file: low-depth calls are noise, and depth far above the
# median usually marks a collapsed repeat rather than a real homozygous site.
estimate_depth <- function(dt, samples) {
  dp <- unlist(lapply(samples, function(s) dt[[paste0(s, "|DP")]]), use.names = FALSE)
  dp <- dp[is.finite(dp) & dp > 0]
  med <- if (length(dp)) stats::median(dp) else NA_real_
  if (!is.finite(med)) return(list(median = NA_real_, min_dp = 5, max_dp = 200))
  list(median = med,
       min_dp = as.numeric(min(10, max(5, round(med / 2)))),
       max_dp = as.numeric(max(60, round(3 * med))))
}

# Error rate of the assay: an inbred parent should be homozygous everywhere, so
# its heterozygous call rate is the rate at which a homozygote is misread.
estimate_error <- function(dt, parent) {
  g <- dt[[paste0(parent, "|GT")]]
  valid <- !gt_is_missing(g)
  if (!any(valid)) return(0.02)
  het <- mean(gt_is_het(g)[valid])
  if (!is.finite(het)) return(0.02)
  min(max(het, 0.005), 0.10)
}

# Mating design from the observed het / (het + hom) ratio among donor-carrying
# markers: a backcross leaves donor blocks heterozygous, selfing makes them
# homozygous. Each candidate design predicts that ratio through its marginal
# genotype distribution.
estimate_generation <- function(dd, r = 0.3) {
  het <- sum(dd == 1, na.rm = TRUE); hom <- sum(dd == 2, na.rm = TRUE)
  if (het + hom == 0)
    return(list(bc = 0L, self = 1L, label = "F2", ratio = NA_real_))
  obs <- het / (het + hom)
  # (0, 0) is the F1 itself: every locus is heterozygous, its transition matrix
  # is degenerate, and a genome that is only 13 % heterozygous must not be
  # explained by a design that rules out the other two states.
  grid <- expand.grid(bc = 0:4, self = 0:5)
  grid <- grid[!(grid$bc == 0L & grid$self == 0L), , drop = FALSE]
  grid$dist <- vapply(seq_len(nrow(grid)), function(i) {
    m <- design_transition(r, grid$bc[i], grid$self[i])$marg
    rd <- if (m[2] + m[3] > 0) m[2] / (m[2] + m[3]) else NA_real_
    if (is.na(rd)) Inf else abs(rd - obs)
  }, numeric(1))
  best <- grid[which.min(grid$dist), ]
  label <- if (best$bc == 0 && best$self == 0) "F1"
           else if (best$self == 0) paste0("BC", best$bc)
           else if (best$bc == 0) paste0("F", best$self + 1)
           else paste0("BC", best$bc, "F", best$self + 1)
  list(bc = as.integer(best$bc), self = as.integer(best$self),
       label = label, ratio = obs)
}

# Diagnostic markers per Mb, taken over 1 Mb windows that carry markers at all:
# the floor for a segment is a tenth of that.
estimate_density <- function(chr, pos, window = 1e6, prop = 0.1) {
  dt <- data.table(CHROM = chr, POS = pos)
  dt[, BIN := floor(POS / window)]
  w <- dt[, .N, by = .(CHROM, BIN)]
  if (!nrow(w)) return(0)
  max(1, round(prop * stats::median(w$N)))
}

# Gap to bridge. Two kinds of gap can split one block: holes in the data, and,
# in single-parent mode, stretches where the donor happens to carry the parent's
# allele. Data holes are identified by their low number of called markers; when
# a sharing rate was estimated, ordinary gaps between same-class segments are
# used as well, and their upper quartile sets the distance.
estimate_fill_gap <- function(seg, chr, pos, dd, cap = 1e6, share = 0) {
  if (nrow(seg) < 2L) return(0)
  called <- !is.na(dd)
  n_called <- sum(called)
  span <- sum(vapply(split(pos, chr), function(p) diff(range(p)), numeric(1)), na.rm = TRUE)
  if (n_called == 0 || span <= 0) return(0)
  dens <- n_called / span
  s <- copy(seg)
  setorder(s, CHROM, START)
  gaps <- numeric(0)
  for (i in seq_len(nrow(s) - 1L)) {
    if (s$CHROM[i] != s$CHROM[i + 1L]) next
    if (s$CLASS[i] != s$CLASS[i + 1L]) next
    g <- s$START[i + 1L] - s$END[i]
    if (!is.finite(g) || g <= 0 || g > cap) next
    # A gap can only belong to one block if it is short compared with the
    # pieces on either side. Without this, the largest gap between two real
    # segments of a dense data set swallows the whole chromosome.
    shorter <- min(s$END[i] - s$START[i], s$END[i + 1L] - s$START[i + 1L])
    small <- g <= 0.5 * shorter
    if (share > 0.05) {
      if (small) gaps <- c(gaps, g)
    } else {
      inside <- chr == s$CHROM[i] & pos > s$END[i] & pos < s$START[i + 1L] & called
      if (small || sum(inside) < 0.3 * dens * g) gaps <- c(gaps, g)
    }
  }
  if (!length(gaps)) return(0)
  # Largest qualifying gap: a bigger gap than any hole observed between two
  # pieces of the same block would be bridging across real parental sequence.
  fg <- max(gaps)
  as.numeric(min(cap, fg))
}

# One entry point for all four methods, so the CLI and the benchmark run the
# same code.
detect_segments <- function(chr, pos, dd, method, opt, gen = NULL, grid = NULL,
                            chr_len = NULL) {
  share <- opt$share %||% 0
  if (is.character(share) && identical(tolower(share), "auto"))
    share <- estimate_share(chr, pos, dd)
  share <- suppressWarnings(as.numeric(share))
  if (length(share) != 1L || is.na(share)) share <- 0
  opt$share <- share
  switch(method,
    run = method_run(chr, pos, dd, opt, chr_len),
    window = method_window(chr, pos, dd, opt, chr_len),
    hmm = {
      if (is.null(grid)) grid <- make_hmm_grid(pos, chr, gen, opt$recomb)
      r <- run_hmm_all(chr, pos, dd, grid, opt$recomb, opt$error, "post",
                       opt$post_thresh, share)
      calls_from_class(chr, pos, r$cls, opt, dd = dd, post = r$maxpost, chr_len = chr_len)
    },
    viterbi = {
      if (is.null(grid)) grid <- make_hmm_grid(pos, chr, gen, opt$recomb)
      r <- run_hmm_all(chr, pos, dd, grid, opt$recomb, opt$error, "viterbi",
                       opt$post_thresh, share)
      calls_from_class(chr, pos, r$cls, opt, dd = dd, chr_len = chr_len)
    },
    stop("Unknown method: ", method, call. = FALSE))
}

# Run the HMM per chromosome block, keeping the row order of the input.
run_hmm_all <- function(chr, pos, dd, grid, rho, error, mode, post_thresh,
                        share = 0) {
  n <- length(dd)
  cls <- integer(n); mp <- rep(NA_real_, n)
  # Consecutive blocks of a single chromosome; the table is already sorted.
  brk <- c(TRUE, chr[-1L] != chr[-n])
  starts <- which(brk)
  ends <- c(starts[-1L] - 1L, n)
  for (b in seq_along(starts)) {
    i <- starts[b]:ends[b]
    res <- hmm_chain(dd[i], pos[i], grid, rho, error, mode, post_thresh, share)
    cls[i] <- res$cls
    mp[i] <- res$maxpost
  }
  list(cls = cls, maxpost = mp)
}

# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------
plot_introgression <- function(segs, chr_tab, lines, opt, preset, title, subtitle) {
  rows <- rbindlist(lapply(seq_along(lines), function(k) {
    z <- copy(chr_tab)
    z[, SAMPLE := lines[k]]
    z[, YLAB := if (length(lines) == 1L) CHROM else paste0(lines[k], "   ", CHROM)]
    z[, SAMPLE_ORDER := k]
    z
  }))
  rows[, CHR_KEY := chr_sort_key(CHROM)]
  setorder(rows, SAMPLE_ORDER, CHR_KEY, CHROM)

  # Y decreases downwards: each block starts GAP rows below the previous one.
  SAMPLE_GAP <- if (length(lines) > 1L) 1.6 else 0
  rows[, ROW_IN_SAMPLE := seq_len(.N), by = SAMPLE_ORDER]
  block <- rows[, .(N = .N), by = SAMPLE_ORDER][order(SAMPLE_ORDER)]
  block[, TOP := -cumsum(c(0, head(N + SAMPLE_GAP, -1L)))]
  rows <- merge(rows, block[, .(SAMPLE_ORDER, TOP)], by = "SAMPLE_ORDER")
  setorder(rows, SAMPLE_ORDER, CHR_KEY, CHROM)
  rows[, Y := TOP - (ROW_IN_SAMPLE - 1L)]

  # The separating line sits in the middle of the gap above each later block.
  sep_y <- numeric(0)
  if (length(lines) > 1L) sep_y <- block$TOP[-1L] + SAMPLE_GAP / 2

  if (nrow(segs)) {
    segs <- merge(segs, rows[, .(SAMPLE, CHROM, Y)], by = c("SAMPLE", "CHROM"), all.x = TRUE)
    segs <- segs[!is.na(Y)]
  }

  p <- ggplot() +
    geom_rect(data = rows,
              aes(xmin = 0, xmax = LENGTH / opt$unit, ymin = Y - 0.35, ymax = Y + 0.35),
              fill = preset$body, colour = preset$border, linewidth = opt$chrBorderSize) +
    { if (nrow(segs)) geom_rect(data = segs,
              aes(xmin = START / opt$unit, xmax = END / opt$unit,
                  ymin = Y - 0.35, ymax = Y + 0.35, fill = CLASS_LABEL),
              colour = NA, alpha = opt$segmentAlpha) } +
    # Drawn after the segments so the separator is never covered by a block.
    { if (length(sep_y)) geom_hline(yintercept = sep_y, colour = preset$border,
                                    linewidth = opt$chrBorderSize + 0.7) } +
    scale_fill_manual(values = c(HET = preset$het, HOM = preset$homo),
                      labels = c(HET = "Heterozygous donor block",
                                 HOM = "Homozygous donor block"),
                      limits = c("HET", "HOM"),
                      name = NULL, drop = FALSE) +
    scale_y_continuous(breaks = rows$Y, labels = rows$YLAB,
                       expand = expansion(add = 0.6)) +
    labs(x = paste0("Position (",
                    if (opt$unit == 1e6) "Mb" else if (opt$unit == 1e3) "kb" else
                      if (opt$unit == 1) "bp" else
                        paste0("\u00d7", format(opt$unit, scientific = FALSE), " bp"), ")"),
         y = NULL, title = title, subtitle = subtitle) +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3),
          legend.position = "top", legend.justification = "left",
          plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey30"),
          axis.text.y = element_text(size = 9))
  p
}

# ---------------------------------------------------------------------------
# Introgression mode: VCF in, donor segments out
# ---------------------------------------------------------------------------
# The body below is the option-validated pipeline: read the VCF, keep the
# informative markers, call segments with the HMM, draw the map and write the
# segment table. Everything it needs arrives in `opt`; `preset` carries the
# colours resolved from --preset.
run_introgression <- function(opt, preset) {
  if (!requireNamespace("vcfR", quietly = TRUE))
    stop("The introgression mode needs the vcfR package: BiocManager::install('vcfR')", call. = FALSE)
  if (is.null(opt$input)) stop("Input VCF required (-i)", call. = FALSE)
  if (!file.exists(opt$input)) stop("Input VCF not found: ", opt$input, call. = FALSE)
  if (is.null(opt$line)) stop("Specify at least one line with --line", call. = FALSE)
  if (is.null(opt$parent)) stop("Specify the recurrent parent with --parent", call. = FALSE)
  lines <- trimws(unlist(strsplit(opt$line, ",")))
  lines <- unique(lines[nzchar(lines)])
  if (!length(lines)) stop("--line is empty", call. = FALSE)
  if (opt$parent %in% lines) stop("--parent must differ from --line", call. = FALSE)
  if (!is.null(opt$donor) && opt$donor %in% c(opt$parent, lines))
    stop("--donor must differ from --parent and --line", call. = FALSE)
  if (!opt$method %in% c("hmm", "viterbi", "window", "run"))
    stop("Unknown --method '", opt$method, "'. Use hmm, viterbi, window or run.", call. = FALSE)
  if (!is.numeric(opt$post_thresh) || opt$post_thresh <= 0 || opt$post_thresh > 1)
    stop("--post_thresh must be in (0, 1]", call. = FALSE)
  if (!is.numeric(opt$unit) || opt$unit <= 0) stop("--unit must be positive", call. = FALSE)
  validate_color(opt$hetColor, "--hetColor")
  validate_color(opt$homoColor, "--homoColor")
  validate_color(opt$chrBorderColor, "--chrBorderColor")
  validate_color(opt$chrBodyColor, "--chrBodyColor")

  check_nonneg <- function(x, name) {
    if (!is.null(x) && (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0))
      stop("--", name, " must be non-negative", call. = FALSE)
  }
  check_positive(opt$window, "window")
  check_positive(opt$win_step, "win_step")
  check_positive(opt$max_gap, "max_gap")
  check_nonneg(opt$min_qual, "min_qual")
  check_nonneg(opt$min_gq, "min_gq")
  check_nonneg(opt$min_dp, "min_dp")
  check_nonneg(opt$max_dp, "max_dp")
  check_nonneg(opt$thin, "thin")
  check_nonneg(opt$min_diag, "min_diag")
  check_nonneg(opt$min_markers, "min_markers")
  check_nonneg(opt$min_len, "min_len")
  check_nonneg(opt$min_density, "min_density")
  check_nonneg(opt$fill_gap, "fill_gap")
  if (!is.numeric(opt$segmentAlpha) || opt$segmentAlpha < 0 || opt$segmentAlpha > 1)
    stop("--segmentAlpha must be 0-1", call. = FALSE)
  if (!is.numeric(opt$max_missing) || opt$max_missing < 0 || opt$max_missing > 1)
    stop("--max_missing must be between 0 and 1", call. = FALSE)
  if (!is.numeric(opt$win_lo) || !is.numeric(opt$win_hi) ||
      opt$win_lo < 0 || opt$win_hi > 2 || opt$win_hi < opt$win_lo)
    stop("--win_lo/--win_hi must satisfy 0 <= win_lo <= win_hi <= 2", call. = FALSE)
  if (!is.null(opt$min_dp) && !is.null(opt$max_dp) && opt$min_dp > opt$max_dp)
    stop("--min_dp must not exceed --max_dp", call. = FALSE)
  if (!is.null(opt$error) &&
      (!is.numeric(opt$error) || length(opt$error) != 1L ||
       !is.finite(opt$error) || opt$error <= 0 || opt$error >= 0.5))
    stop("--error must be between 0 and 0.5", call. = FALSE)

  out_info <- validate_output(opt$output)
  opt$output <- out_info$path
  output_ext <- out_info$ext
  ensure_dir(opt$output, "output")
  if (!is.null(opt$output_table)) ensure_dir(opt$output_table, "output table")
  if (!is.null(opt$marker_table)) ensure_dir(opt$marker_table, "marker table")

  gen_auto <- identical(tolower(opt$generation), "auto")
  gen <- if (gen_auto) NULL else parse_generation(opt$generation)
  msg("vcf_difplot.R ", SCRIPT_VERSION, " [introgression]")
  if (gen_auto) msg("Design: inferred from the data (--generation auto)")
  else msg("Design: ", gen$label, " (", gen$bc, " backcross, ", gen$self, " selfing generation(s))")

  # --- Read and filter -----------------------------------------------------
  suppressPackageStartupMessages(library(vcfR))
  msg("Reading VCF: ", opt$input)
  samples <- unique(c(lines, opt$parent, opt$donor))
  rd <- read_vcf_data(opt$input, samples, engine = opt$engine)
  dt <- rd$data
  msg("  records read: ", format(nrow(dt), big.mark = ","))

  # Depth limits and the error rate come from the file itself.
  if (is.null(opt$min_dp) || is.null(opt$max_dp)) {
    dep <- estimate_depth(dt, samples)
    if (is.null(opt$min_dp)) opt$min_dp <- dep$min_dp
    if (is.null(opt$max_dp)) opt$max_dp <- dep$max_dp
    msg(sprintf("  auto depth: median %sx -> --min_dp %s, --max_dp %s",
                format(round(dep$median), big.mark = ","), opt$min_dp, opt$max_dp))
  }
  if (is.null(opt$error)) {
    opt$error <- estimate_error(dt, opt$parent)
    msg(sprintf("  auto error: recurrent parent heterozygous call rate %.3f", opt$error))
  }
  if (!is.numeric(opt$error) || opt$error <= 0 || opt$error >= 0.5)
    stop("--error must be between 0 and 0.5", call. = FALSE)

  msg("Filtering markers:")
  dt <- filter_markers(dt, samples, opt,
                       required = unique(c(opt$parent, opt$donor)))

  # --- Diagnostics ---------------------------------------------------------
  msg("Building donor dosage:")
  diag <- build_diagnostic(dt, lines, opt$parent, opt$donor)
  mk <- diag$markers
  if (nrow(mk) == 0L)
    stop("No diagnostic markers found; check --parent and --donor.", call. = FALSE)

  if (is.null(opt$min_density)) {
    opt$min_density <- estimate_density(mk$CHROM, mk$POS)
    msg("  auto min_density: ", format(opt$min_density, big.mark = ","), " diagnostic markers per Mb")
  }

  chr_len <- setNames(rd$header$contigs$LENGTH, rd$header$contigs$CHROM)
  obs <- mk[, .(L = max(POS)), by = CHROM]
  chr_tab <- data.table(CHROM = unique(mk$CHROM))
  chr_tab[, LENGTH := fifelse(CHROM %in% names(chr_len), chr_len[CHROM], NA_real_)]
  chr_tab[is.na(LENGTH), LENGTH := obs$L[match(CHROM, obs$CHROM)]]
  chr_tab[is.na(LENGTH), LENGTH := 0]

  # --- Detect --------------------------------------------------------------
  msg("Calling segments with method '", opt$method, "'")
  all_segs <- list(); marker_tbl <- list(); inferred_designs <- character(0)

  for (s in lines) {
    dd <- mk[[s]]
    n_ok <- sum(!is.na(dd))
    if (n_ok < opt$min_diag)
      warning("Line ", s, " has only ", n_ok, " diagnostic markers; the call is unreliable.",
              call. = FALSE)

    # Mating design: given, or inferred from the het / (het + hom) ratio.
    g_s <- if (gen_auto) estimate_generation(dd) else gen
    if (gen_auto) inferred_designs <- c(inferred_designs, g_s$label)
    if (gen_auto)
      msg(sprintf("  %s: design inferred %s (het/(het+hom) = %.3f)",
                  s, g_s$label, g_s$ratio))

    opt_s <- as.list(opt)
    opt_s$generation <- g_s
    if (is.null(opt$donor)) {
      if (identical(opt$share, "auto")) {
        opt_s$share <- estimate_share(mk$CHROM, mk$POS, dd)
        msg("  ", s, ": donor/parent allele sharing estimated at ",
            round(opt_s$share, 3))
      } else {
        opt_s$share <- suppressWarnings(as.numeric(opt$share))
        if (is.na(opt_s$share))
          stop("--share must be a number between 0 and 0.6 or 'auto'", call. = FALSE)
      }
    } else {
      opt_s$share <- 0
    }

    opt_raw <- opt_s
    opt_raw$fill_gap <- 0
    opt_raw$min_markers <- 0L
    opt_raw$min_len <- 0
    opt_raw$min_density <- NULL

    raw <- detect_segments(mk$CHROM, mk$POS, dd, opt$method, opt_raw, g_s, NULL, chr_len)
    fg <- opt$fill_gap
    if (is.null(fg)) {
      fg <- estimate_fill_gap(raw, mk$CHROM, mk$POS, dd, share = opt_s$share)
      msg("  ", s, ": fill_gap inferred ", format(round(fg), big.mark = ","), " bp")
    }
    if (!is.numeric(fg) || length(fg) != 1L || !is.finite(fg)) fg <- 0
    merged <- if (fg > 0) close_segments(raw, fg) else raw
    opt_final <- opt_s
    opt_final$fill_gap <- 0
    segs <- finish_segments(merged, opt_final)
    segs[, SAMPLE := s]
    all_segs[[s]] <- segs
    marker_tbl[[s]] <- data.table(SAMPLE = s, CHROM = mk$CHROM, POS = mk$POS, DONOR_DOSE = dd)
    cnt <- segs[, .N, by = CLASS_LABEL]
    msg(sprintf("  %s: %d segment(s) (%s), %.2f Mb in total",
                s, nrow(segs),
                if (nrow(cnt)) paste(cnt$CLASS_LABEL, cnt$N, sep = "=", collapse = ", ") else "none",
                sum(segs$LENGTH) / 1e6))
  }
  segments <- rbindlist(all_segs, use.names = TRUE, fill = TRUE)
  if (nrow(segments) == 0L)
    warning("No segment passed --min_markers / --min_len.", call. = FALSE)

  # --- Plot ----------------------------------------------------------------
  title <- opt$title %||% paste("Introgression segments:", paste(lines, collapse = ", "))
  subtitle <- sprintf("%s | parent: %s%s | method: %s | %s diagnostic markers",
                      if (gen_auto) paste0("design auto (", paste(unique(inferred_designs), collapse = ", "), ")") else gen$label, opt$parent,
                      if (!is.null(opt$donor)) paste0(", donor: ", opt$donor) else "",
                      opt$method, format(diag$n_diag, big.mark = ","))
  p <- plot_introgression(segments, chr_tab, lines, opt, preset, title, subtitle)
  plot_h <- opt$height %||% min(40, max(3.2, nrow(chr_tab) * 0.42 * length(lines) +
                                          0.5 * (length(lines) - 1L) + 1.4))
  msg("Saving plot: ", opt$output)
  ggsave(opt$output, p, width = opt$width, height = plot_h, dpi = opt$dpi,
         limitsize = FALSE, device = if (output_ext == "svg") grDevices::svg else NULL)

  # --- Tables --------------------------------------------------------------
  old_opts <- options(scipen = 999)
  on.exit(options(old_opts), add = TRUE)
  if (!is.null(opt$output_table)) {
    out <- segments[, {
      start_i <- round(START)
      end_i <- round(END)
      .(SAMPLE, CHROM, START = start_i, END = end_i, LENGTH = end_i - start_i,
        CLASS_LABEL, N_MARKERS, MEAN_DOSE = round(MEAN_DOSE, 3),
        HET_FRAC = round(HET_FRAC, 3), MAX_POST = round(MAX_POST, 3))
    }]
    fwrite(out, opt$output_table, sep = "\t")
    msg("Segments written: ", opt$output_table, " (", nrow(out), " rows)")
  }
  if (!is.null(opt$marker_table)) {
    fwrite(rbindlist(marker_tbl), opt$marker_table, sep = "\t")
    msg("Marker calls written: ", opt$marker_table)
  }

  # --- Console summary -----------------------------------------------------
  cat("\n=== Introgression summary ===\n")
  if (nrow(segments)) {
    sm <- segments[, .(N = .N, Mb = round(sum(LENGTH) / 1e6, 2)), by = .(SAMPLE, CLASS_LABEL)]
    print(sm[order(SAMPLE, CLASS_LABEL)], row.names = FALSE)
    cat("\nLongest 10 segments:\n")
    print(head(segments[order(-LENGTH),
                        .(SAMPLE, CHROM, START = round(START), END = round(END),
                          Mb = round(LENGTH / 1e6, 2), CLASS_LABEL, N_MARKERS)], 10),
          row.names = FALSE)
  } else {
    cat("No introgression segments called.\n")
  }
  cat("=============================\n")
  invisible(segments)
}
# --- Mode dispatch -----------------------------------------------------------
# A .vcf/.vcf.gz input can feed either mode, so the sample options decide:
# -b/-B/-c/-C asks for the two-sample difference plot, --line/--parent asks for
# the introgression map. --mode overrides the guess.
if (identical(opt$mode, "auto")) {
  looks_vcf <- !is.null(opt$input) && grepl("\\.vcf(\\.gz)?$", opt$input, ignore.case = TRUE)
  asks_diff <- !is.null(opt$basename) || !is.null(opt$basecol) ||
    !is.null(opt$copname) || !is.null(opt$copcol)
  opt$mode <- if (looks_vcf && !asks_diff) "introgression" else "diff"
}
if (!opt$mode %in% c("diff", "introgression"))
  stop("Unknown --mode '", opt$mode, "'. Use diff, introgression or auto.", call. = FALSE)

if (identical(opt$mode, "introgression")) {
  if (isTRUE(opt$interactive))
    stop("--interactive drives the variant-difference plot only; run the introgression mode from the command line",
         call. = FALSE)
  if (isTRUE(opt$density))
    warning("--density belongs to the variant-difference plot and is ignored in the VCF mode.",
            call. = FALSE)
  run_introgression(opt, preset)
  quit(save = "no", status = 0L)
}
# --- Interactive mode --------------------------------------------------------
run_interactive_mode <- function() {
  cat("============================================================\n")
  cat("  VCF Difplot -- Interactive Parameter Setup\n")
  cat("  Press Enter to accept the default value shown in [brackets].\n")
  cat("  Required parameters (*) must receive a non-empty value.\n")
  cat("============================================================\n\n")

  # On Unix with bash+TTY: bash readline for Tab completion / history.
  # Otherwise: readLines(file("stdin")) works reliably under Rscript.
  has_bash <- Sys.which("bash") != "" && .Platform$OS.type != "windows"
  has_tty <- if (has_bash) system("test -t 0", ignore.stdout = TRUE, ignore.stderr = TRUE) == 0L else FALSE
  use_bash <- has_bash && has_tty
  stdin_con <- if (use_bash) NULL else file("stdin")
  if (!is.null(stdin_con)) on.exit(close(stdin_con), add = TRUE)

  read_line <- function(prompt) {
    cat(sub("\\s*> $", "", prompt))
    flush(stdout())

    if (use_bash) {
      tmp <- tempfile(fileext = ".readline")
      on.exit(unlink(tmp), add = TRUE)
      ret <- system(sprintf("bash -c %s", shQuote(paste0(
        "read -e -r -p '    > ' _rl_input 2>/dev/tty",
        " && printf '%s\\n' \"$_rl_input\" > ", shQuote(tmp)))), wait = TRUE)
      if (ret != 0L) { cat("\n[!] Interrupted. Exiting.\n"); quit(save = "no", status = 1L) }
      if (!file.exists(tmp)) return("")
      lines <- readLines(tmp, warn = FALSE)
      if (length(lines) == 0L) return("")
      return(trimws(lines[[1L]]))
    }

    # Reuse one connection. Reopening file("stdin") for every prompt loses
    # buffered input when answers arrive through a pipe.
    val <- tryCatch(readLines(stdin_con, n = 1L, warn = FALSE), error = function(e) character(0L))
    if (length(val) == 0L) {
      cat("\n[!] No more input available on stdin. Exiting.\n")
      cat("    Interactive mode needs a terminal (TTY). When piping answers in,\n")
      cat("    non-interactive use is simpler:\n")
      cat("      Rscript vcf_difplot.R -i FILE -b BASE -c COMP -o OUT\n")
      quit(save = "no", status = 1L)
    }
    trimws(val[[1L]])
  }

  prompt_required <- function(label, desc) {
    repeat {
      val <- read_line(paste0("(*) ", label, "\n    ", desc, "\n    > "))
      if (nchar(val) > 0) return(val)
      cat("    [!] Required. Please enter a value.\n")
    }
  }
  prompt_optional <- function(label, desc, def) {
    disp <- if (is.null(def)) "none" else as.character(def)
    val <- read_line(paste0("( ) ", label, "\n    ", desc, "\n    [default: ", disp, "] > "))
    if (nchar(val) == 0) return(def)
    val
  }
  prompt_yesno <- function(label, desc, def = FALSE) {
    repeat {
      val <- tolower(read_line(paste0("( ) ", label, "\n    ", desc,
                                      "\n    [default: ", if (def) "yes" else "no", "] (y/n) > ")))
      if (nchar(val) == 0) return(def)
      if (val %in% c("y", "yes", "1")) return(TRUE)
      if (val %in% c("n", "no", "0")) return(FALSE)
      cat("    [!] Enter yes or no.\n")
    }
  }
  prompt_positive <- function(label, desc, def) {
    repeat {
      v <- suppressWarnings(as.numeric(prompt_optional(label, desc, as.character(def))))
      if (!is.na(v) && v > 0) return(v)
      cat("    [!] Enter a positive number.\n")
    }
  }
  prompt_unit_interval <- function(label, desc, def) {
    repeat {
      v <- suppressWarnings(as.numeric(prompt_optional(label, desc, as.character(def))))
      if (!is.na(v) && v >= 0 && v <= 1) return(v)
      cat("    [!] Enter a number between 0 and 1.\n")
    }
  }
  prompt_sample <- function(label, flag_n, flag_c, hint) {
    cat("\n  ", label, " sample -- name OR column number.\n")
    nm <- prompt_optional(paste0(label, " name (", flag_n, ")"), hint, NULL)
    if (!is.null(nm) && nchar(nm) > 0) return(list(name = nm, col = NULL))
    repeat {
      raw <- prompt_optional(paste0(label, " GT col index (", flag_c, ")"),
                             "1-based index among GT columns.", NULL)
      if (is.null(raw)) { cat("    [!] Must specify name or index.\n"); next }
      v <- suppressWarnings(as.numeric(raw))
      if (!is.na(v) && v >= 1 && v == floor(v)) return(list(name = NULL, col = as.integer(v)))
      cat("    [!] Enter a positive integer.\n")
    }
  }

  result <- list(interactive = TRUE)
  samples <- character(0)

  repeat {
    result$input <- prompt_required("Input file (-i)  [REQUIRED]",
      "GATK VariantsToTable output (must exist).")
    if (!file.exists(result$input)) { cat("    [!] Not found:", result$input, "\n"); next }
    hdr <- tryCatch(read_header_cols(result$input), error = function(e) character(0L))
    gt_hdr <- grep("\\.GT$", hdr, value = TRUE)
    if (length(gt_hdr) == 0L) { cat("    [!] No .GT columns. Not a VariantsToTable file?\n"); next }
    samples <- sub("\\.GT$", "", gt_hdr)
    cat("    [i]", length(samples), "sample(s):", paste(samples, collapse = ", "), "\n")
    break
  }

  result$output <- prompt_optional("Output file (-o)", "pdf/png/jpg/svg.", "variant_plot.pdf")
  hint <- paste0("Available: ", paste(samples, collapse = ", "), ".")
  bs <- prompt_sample("Baseline", "-b", "-B", hint)
  result$basename <- bs$name; result$basecol <- bs$col
  cs <- prompt_sample("Comparison", "-c", "-C", hint)
  result$copname <- cs$name; result$copcol <- cs$col

  cat("\n")
  result$chrlength <- prompt_optional("Chr length file (-l)", "2+ cols (CHROM LENGTH). Supports .fai.", NULL)
  result$unit <- prompt_positive("Unit (-u)", "1e6=Mb, 1e3=kb, 1=bp.", 1e6)
  cat("\n")
  result$baseHetcheck <- prompt_yesno("Baseline homozygosity (--baseHetcheck)", "Skip het in baseline.", FALSE)
  result$copHetcheck <- prompt_yesno("Comparison homozygosity (--copHetcheck)", "Skip het in comparison.", FALSE)
  cat("\n  Aesthetics:\n")
  preset_names <- paste(names(COLOR_PRESETS), collapse = ", ")
  result$preset <- prompt_optional("Colour preset (--preset)",
    paste0("One of: ", preset_names, ". Leave empty for default."), DEFAULT_PRESET)
  if (!result$preset %in% names(COLOR_PRESETS)) {
    cat("    [!] Unknown preset, using", DEFAULT_PRESET, "\n")
    result$preset <- DEFAULT_PRESET
  }
  preset_sel <- COLOR_PRESETS[[result$preset]]
  result$segmentColor <- prompt_optional("Segment color", "R name or hex. Empty = preset.",
                                         preset_sel$segment)
  result$segmentSize <- prompt_positive("Segment size", "Line width.", 0.05)
  result$segmentAlpha <- prompt_unit_interval("Segment alpha", "0-1.", 0.6)
  result$chrBorderColor <- prompt_optional("Border color", "R name or hex. Empty = preset.",
                                           preset_sel$border)
  result$chrBorderSize <- prompt_positive("Border size", "Line width.", 0.3)
  cat("\n")
  result$output_table <- prompt_optional("Output table (--output_table)", "CHROM/POS/GT file path.", NULL)
  if (!is.null(result$output_table)) {
    result$table_min_len_diff <- prompt_optional(
      "  Min LEN_DIFF (--table_min_len_diff)",
      "Drop rows below this length difference. 1 drops SNPs/equal-length indels. Empty = keep all.",
      NULL)
    if (!is.null(result$table_min_len_diff)) {
      v <- suppressWarnings(as.integer(result$table_min_len_diff))
      result$table_min_len_diff <- if (is.na(v) || v < 0) NULL else v
    }
  }

  # SNP-density plot
  cat("\n")
  result$density <- prompt_yesno("SNP-density plot (--density)",
    "Additionally generate a variant-density plot.", FALSE)
  if (isTRUE(result$density)) {
    result$density_bin_size <- prompt_positive("  Density bin size (--density_bin_size)", "Window in bp.", 1e6)
    result$density_den_col <- prompt_optional("  Density colors (--density_den_col)",
      "Comma-separated. Empty = preset.", paste(preset_sel$density, collapse = ","))
    result$density_dpi <- prompt_positive("  DPI (--density_dpi)", "Output resolution.", 300)
    result$density_main <- prompt_optional("  Title (--density_main)", "Plot title.", NULL)
    result$density_width <- NULL
    result$density_height <- NULL
  }

  # Equivalent command
  sp <- tryCatch({ a <- commandArgs(trailingOnly = FALSE); f <- grep("^--file=", a, value = TRUE)
    if (length(f)) sub("^--file=", "", f[1L]) else "vcf_difplot.R" }, error = function(e) "vcf_difplot.R")
  cmd <- c("Rscript", shQuote(sp), "-i", shQuote(result$input), "-o", shQuote(result$output))
  if (!is.null(result$basename))  cmd <- c(cmd, "-b", shQuote(result$basename))
  if (!is.null(result$basecol))   cmd <- c(cmd, "-B", result$basecol)
  if (!is.null(result$copname))   cmd <- c(cmd, "-c", shQuote(result$copname))
  if (!is.null(result$copcol))    cmd <- c(cmd, "-C", result$copcol)
  if (!is.null(result$chrlength)) cmd <- c(cmd, "-l", shQuote(result$chrlength))
  cmd <- c(cmd, "-u", result$unit)
  if (isTRUE(result$baseHetcheck)) cmd <- c(cmd, "--baseHetcheck")
  if (isTRUE(result$copHetcheck))  cmd <- c(cmd, "--copHetcheck")
  cmd <- c(cmd, "--preset", shQuote(result$preset),
           "--segmentColor", shQuote(result$segmentColor), "--segmentSize", result$segmentSize,
           "--segmentAlpha", result$segmentAlpha, "--chrBorderColor", shQuote(result$chrBorderColor),
           "--chrBorderSize", result$chrBorderSize)
  if (!is.null(result$output_table)) cmd <- c(cmd, "--output_table", shQuote(result$output_table))
  if (!is.null(result$table_min_len_diff))
    cmd <- c(cmd, "--table_min_len_diff", result$table_min_len_diff)
  if (isTRUE(result$density)) {
    cmd <- c(cmd, "--density", "--density_bin_size", result$density_bin_size,
             "--density_den_col", shQuote(result$density_den_col), "--density_dpi", result$density_dpi)
    if (!is.null(result$density_main)) cmd <- c(cmd, "--density_main", shQuote(result$density_main))
  }
  cat("\n============================================================\n")
  cat("  Equivalent command:\n\n    ", paste(cmd, collapse = " "), "\n")
  cat("============================================================\n\n")
  result
}

if (isTRUE(opt$interactive)) {
  if (is.null(opt_defaults)) {
    opt_defaults <- parse_args(opt_parser, args = character(0))
    opt_defaults$interactive <- TRUE
  }
  opt_defaults$mode <- "diff"
  opt <- modifyList(opt_defaults, run_interactive_mode())
  opt$mode <- "diff"

  # Re-resolve everything derived from the preset/colour answers.
  if (is.null(COLOR_PRESETS[[opt$preset]]))
    stop("Unknown --preset '", opt$preset, "'. Available: ",
         paste(names(COLOR_PRESETS), collapse = ", "), call. = FALSE)
  preset <- COLOR_PRESETS[[opt$preset]]
  if (is.null(opt$segmentColor))    opt$segmentColor    <- preset$segment
  if (is.null(opt$chrBorderColor))  opt$chrBorderColor  <- preset$border
  if (is.null(opt$density_den_col)) opt$density_den_col <- paste(preset$density, collapse = ",")
  if (is.null(opt$homDiffColor))    opt$homDiffColor    <- opt$segmentColor
  if (is.null(opt$hetDiffColor))    opt$hetDiffColor    <- preset$palettes[1]
  if (is.null(opt$hetColor))        opt$hetColor        <- preset$segment
  if (is.null(opt$homoColor))       opt$homoColor       <- preset$border
  if (is.null(opt$chrBodyColor))    opt$chrBodyColor    <- "lightgray"
  preset$het  <- opt$hetColor
  preset$homo <- opt$homoColor
  preset$body <- opt$chrBodyColor
  density_den_cols <- trimws(strsplit(opt$density_den_col, ",")[[1]])
}

# --- Parameter validation (shared by CLI and interactive) --------------------
if (is.null(opt$input)) { print_help(opt_parser); stop("Input file required (-i)", call. = FALSE) }
if (!file.exists(opt$input)) stop("Input file not found: ", opt$input, call. = FALSE)
if (is.null(opt$basename) && is.null(opt$basecol))
  stop("Specify baseline sample (-b name or -B index)", call. = FALSE)
if (is.null(opt$copname) && is.null(opt$copcol))
  stop("Specify comparison sample (-c name or -C index)", call. = FALSE)
if (!is.numeric(opt$unit) || opt$unit <= 0) stop("--unit must be positive", call. = FALSE)
if (!is.numeric(opt$segmentSize) || opt$segmentSize <= 0) stop("--segmentSize must be positive", call. = FALSE)
if (!is.numeric(opt$chrBorderSize) || opt$chrBorderSize <= 0) stop("--chrBorderSize must be positive", call. = FALSE)
if (!is.numeric(opt$segmentAlpha) || opt$segmentAlpha < 0 || opt$segmentAlpha > 1)
  stop("--segmentAlpha must be 0-1", call. = FALSE)
validate_color(opt$segmentColor, "--segmentColor")
validate_color(opt$chrBorderColor, "--chrBorderColor")
validate_color(opt$homDiffColor, "--homDiffColor")
validate_color(opt$hetDiffColor, "--hetDiffColor")

if (!is.null(opt$table_min_len_diff)) {
  if (!is.numeric(opt$table_min_len_diff) || opt$table_min_len_diff < 0)
    stop("--table_min_len_diff must be a non-negative integer", call. = FALSE)
  if (is.null(opt$output_table))
    warning("--table_min_len_diff has no effect without --output_table.")
}

# Validate density-plot parameters if enabled
if (isTRUE(opt$density)) {
  if (!is.numeric(opt$density_bin_size) || opt$density_bin_size <= 0)
    stop("--density_bin_size must be a positive number", call. = FALSE)
  if (!is.null(opt$density_dpi) && (!is.numeric(opt$density_dpi) || opt$density_dpi < 1))
    stop("--density_dpi must be a positive integer", call. = FALSE)
  if (!is.null(opt$density_width) && (!is.numeric(opt$density_width) || opt$density_width <= 0))
    stop("--density_width must be a positive number", call. = FALSE)
  if (!is.null(opt$density_height) && (!is.numeric(opt$density_height) || opt$density_height <= 0))
    stop("--density_height must be a positive number", call. = FALSE)
  if (length(density_den_cols) < 2L)
    stop("--density_den_col needs at least two comma-separated colours", call. = FALSE)
  for (cc in density_den_cols) validate_color(cc, "--density_den_col")
}

# Validate output early (before expensive processing)
out_info <- validate_output(opt$output)
opt$output <- out_info$path
output_ext <- out_info$ext
ensure_dir(opt$output, "output")
if (!is.null(opt$output_table)) ensure_dir(opt$output_table, "output table")

# --- Read header, resolve samples --------------------------------------------
# The input is either a VariantsToTable export or a VCF. Both end up as a
# data.frame with CHROM, POS and one "<sample>.GT" column per sample holding
# allele strings ("A/T", "GTTTTT/G"), which is what the comparison below reads.
is_vcf_input <- grepl("\\.vcf(\\.gz)?$", opt$input, ignore.case = TRUE)
if (is_vcf_input && !requireNamespace("vcfR", quietly = TRUE))
  stop("Reading a VCF needs the vcfR package: BiocManager::install('vcfR')", call. = FALSE)

message("Reading header: ", opt$input)
if (is_vcf_input) {
  vcf_hdr <- vcf_header_info(opt$input)
  gt_cols <- paste0(vcf_hdr$samples, ".GT")
  sample_names <- vcf_hdr$samples
} else {
  all_cols <- tryCatch(read_header_cols(opt$input), error = function(e)
    stop("Error reading input: ", e$message, call. = FALSE))
  gt_cols <- grep("\\.GT$", all_cols, value = TRUE)
  if (length(gt_cols) == 0)
    stop("No GT columns found. Need a VariantsToTable export with 'sample.GT' columns, or a VCF.",
         call. = FALSE)
  sample_names <- sub("\\.GT$", "", gt_cols)
}
message("Found ", length(gt_cols), " sample(s): ", paste(sample_names, collapse = ", "))

base_col <- resolve_sample(opt$basename, opt$basecol, gt_cols, sample_names, "baseline")
comp_col <- resolve_sample(opt$copname, opt$copcol, gt_cols, sample_names, "comparison")
if (base_col == comp_col)
  stop("Baseline and comparison are the SAME sample (", base_col, ").", call. = FALSE)

base_name <- sub("\\.GT$", "", base_col)
comp_name <- sub("\\.GT$", "", comp_col)

# --- Read data (only needed columns) -----------------------------------------
message("Reading data...")
if (is_vcf_input) {
  suppressPackageStartupMessages(library(vcfR))
  rd <- read_vcf_data(opt$input, c(base_name, comp_name), engine = opt$engine)
  dv <- rd$data
  if (isTRUE(opt$pass_only))
    dv <- dv[is.na(dv$FILTER) | dv$FILTER %in% c("PASS", ".", "")]
  if (!is.null(opt$min_qual) && opt$min_qual > 0)
    dv <- dv[!is.na(dv$QUAL) & dv$QUAL >= opt$min_qual]

  # Genotype-level quality masks, the same ones the introgression mode uses:
  # a call below the depth floor, above the high-depth ceiling or under the GQ
  # floor becomes missing and is dropped by the comparison below. Depth limits
  # are estimated from the file unless given.
  if (is.null(opt$min_dp) || is.null(opt$max_dp)) {
    dep <- estimate_depth(dv, c(base_name, comp_name))
    if (is.null(opt$min_dp)) opt$min_dp <- dep$min_dp
    if (is.null(opt$max_dp)) opt$max_dp <- dep$max_dp
    message(sprintf("  auto depth: median %sx -> --min_dp %s, --max_dp %s",
                    format(round(dep$median), big.mark = ","), opt$min_dp, opt$max_dp))
  }
  if (!is.numeric(opt$min_dp) || opt$min_dp < 0 ||
      !is.numeric(opt$max_dp) || opt$max_dp < 0)
    stop("--min_dp and --max_dp must be non-negative", call. = FALSE)
  if (opt$min_dp > opt$max_dp)
    stop("--min_dp must not exceed --max_dp", call. = FALSE)
  for (s in c(base_name, comp_name)) {
    dp <- dv[[paste0(s, "|DP")]]
    gq <- dv[[paste0(s, "|GQ")]]
    bad <- rep(FALSE, nrow(dv))
    if (opt$min_dp > 0 && !all(is.na(dp))) bad <- bad | (!is.na(dp) & dp < opt$min_dp)
    if (opt$max_dp > 0 && !all(is.na(dp))) bad <- bad | (!is.na(dp) & dp > opt$max_dp)
    if (opt$min_gq > 0 && !all(is.na(gq))) bad <- bad | (!is.na(gq) & gq < opt$min_gq)
    if (any(bad)) set(dv, which(bad), paste0(s, "|GT"), NA_character_)
  }
  message("  genotype masks: --min_dp ", opt$min_dp, ", --max_dp ", opt$max_dp,
          ", --min_gq ", opt$min_gq)

  data <- data.frame(CHROM = dv$CHROM, POS = suppressWarnings(as.numeric(dv$POS)),
                     stringsAsFactors = FALSE, check.names = FALSE)
  data[[base_col]] <- gt_index_to_allele(dv[[paste0(base_name, "|GT")]], dv$REF, dv$ALT)
  data[[comp_col]] <- gt_index_to_allele(dv[[paste0(comp_name, "|GT")]], dv$REF, dv$ALT)
  message("  VCF records kept: ", format(nrow(data), big.mark = ","))
} else {
  data <- tryCatch(
    as.data.frame(fread(opt$input, sep = "\t", header = TRUE,
                        select = unique(c("CHROM", "POS", base_col, comp_col)),
                        colClasses = list(character = "CHROM"))),
    error = function(e) stop("Error reading input: ", e$message, call. = FALSE))
}

if (!all(c("CHROM", "POS") %in% colnames(data)))
  stop("Missing CHROM or POS column.", call. = FALSE)

# POS must be a finite non-negative integer. Validate before any arithmetic so
# a bad value fails here with a clear message instead of deep inside plotting.
data$POS <- suppressWarnings(as.numeric(data$POS))
finite_pos <- is.finite(data$POS)
if (any(!finite_pos)) {
  warning(sum(!finite_pos), " row(s) with non-finite/non-numeric POS removed.")
  data <- data[finite_pos, , drop = FALSE]
}
if (any(data$POS < 0)) {
  warning(sum(data$POS < 0), " row(s) with negative POS removed.")
  data <- data[data$POS >= 0, , drop = FALSE]
}
frac <- data$POS != floor(data$POS)
if (any(frac)) {
  warning(sum(frac), " row(s) with non-integer POS rounded down.")
  data$POS[frac] <- floor(data$POS[frac])
}
message("Read ", nrow(data), " positions")

# Remember the chromosomes present in the raw input so an all-filtered run can
# still draw an empty frame instead of aborting.
raw_chromosomes <- unique(data$CHROM)

# --- Parse and compare genotypes ---------------------------------------------
message("Comparing genotypes...")
b <- parse_gt(data[[base_col]])
cmp <- parse_gt(data[[comp_col]])

valid_ploidy <- unique(c(b$ploidy[!is.na(b$ploidy)], cmp$ploidy[!is.na(cmp$ploidy)]))
if (any(valid_ploidy == 1L)) {
  n <- sum(b$ploidy == 1L | cmp$ploidy == 1L, na.rm = TRUE)
  warning(n, " position(s) with haploid genotype(s). Expanded to diploid (A -> A/A).")
}
if (any(valid_ploidy > 2L)) {
  n <- sum(b$ploidy > 2L | cmp$ploidy > 2L, na.rm = TRUE)
  warning(n, " position(s) with polyploid genotype(s). Compared as sorted allele set.")
}

keep <- !b$missing & !cmp$missing
message("After removing missing/malformed: ", sum(keep))
if (opt$baseHetcheck) { keep <- keep & !is.na(b$homo) & b$homo; message("After base hom filter: ", sum(keep)) }
if (opt$copHetcheck)  { keep <- keep & !is.na(cmp$homo) & cmp$homo; message("After comp hom filter: ", sum(keep)) }

data <- data[keep, ]
is_variant <- b$norm[keep] != cmp$norm[keep]

# A difference is homozygous when both samples are homozygous at that position
# and still carry different alleles; anything involving a heterozygote goes to
# the heterozygous class.
both_hom <- !is.na(b$homo[keep]) & !is.na(cmp$homo[keep]) & b$homo[keep] & cmp$homo[keep]
diff_class <- ifelse(both_hom, "HOM", "HET")

# Collapse duplicate CHROM/POS rows. The same position can appear on several
# rows (e.g. multi-allelic records split by VariantsToTable); without this the
# plot draws identical segments on top of each other and --output_table gets
# duplicate rows.
n_before <- nrow(data)
if (n_before > 0L) {
  dup <- duplicated(paste(data$CHROM, data$POS, sep = "\r"))
  if (any(dup)) {
    message("Collapsing ", sum(dup), " duplicate CHROM/POS row(s) (",
            n_before, " -> ", sum(!dup), ").")
    data <- data[!dup, , drop = FALSE]
    is_variant <- is_variant[!dup]
    diff_class <- diff_class[!dup]
  }
}

n_total <- nrow(data)
n_var <- sum(is_variant)
n_hom <- sum(is_variant & diff_class == "HOM")
n_het <- n_var - n_hom
message("Total: ", n_total, " | Variants: ", n_var,
        " (homozygous ", n_hom, ", heterozygous ", n_het, ") | Non-variants: ", n_total - n_var)

# Preview
cat("\n=== First", MAX_DISPLAY_ROWS, "variants (", base_name, "!=", comp_name, ") ===\n")
if (n_var > 0) {
  vi <- which(is_variant)[seq_len(min(MAX_DISPLAY_ROWS, n_var))]
  print(data.frame(CHROM = data$CHROM[vi], POS = data$POS[vi],
                   Baseline_GT = data[[base_col]][vi], Comparison_GT = data[[comp_col]][vi]),
        row.names = FALSE)
  if (n_var > MAX_DISPLAY_ROWS) cat("... (", n_var, "total )\n")
} else cat("No variants found.\n")
cat("========================================================\n\n")

# --- Chromosome lengths ------------------------------------------------------
chromosomes <- unique(data$CHROM)

if (!is.null(opt$chrlength)) {  if (!file.exists(opt$chrlength)) stop("Length file not found: ", opt$chrlength, call. = FALSE)
  message("Reading length file: ", opt$chrlength)
  # select=1:2 handles .fai (5 cols) and any multi-column format; sep="auto"
  # covers tab, comma and whitespace-delimited files advertised in the README.
  chr_lengths <- tryCatch(
    as.data.frame(fread(opt$chrlength, header = FALSE, select = 1:2, sep = "auto",
                        col.names = c("CHROM", "LENGTH"), colClasses = list(character = 1))),
    error = function(e) stop("Error reading length file: ", e$message, call. = FALSE))

  chr_lengths$LENGTH <- suppressWarnings(as.numeric(chr_lengths$LENGTH))
  bad_len <- !is.finite(chr_lengths$LENGTH) | chr_lengths$LENGTH <= 0
  if (any(bad_len)) {
    warning("Ignoring ", sum(bad_len), " non-positive/unparseable LENGTH entr",
            if (sum(bad_len) == 1L) "y" else "ies", " in length file: ",
            paste(chr_lengths$CHROM[bad_len], collapse = ", "))
    chr_lengths <- chr_lengths[!bad_len, ]
  }
  dups <- duplicated(chr_lengths$CHROM)
  if (any(dups)) { warning("Removing ", sum(dups), " duplicate CHROM from length file."); chr_lengths <- chr_lengths[!dups, ] }
  if (nrow(chr_lengths) == 0) stop("No valid entries in length file.", call. = FALSE)

  # Length-file chromosomes are the authoritative set; data chromosomes missing
  # from it fall back to their max observed position.
  all_chrs <- unique(c(chr_lengths$CHROM, chromosomes))
  miss <- setdiff(chromosomes, chr_lengths$CHROM)
  if (length(miss) > 0)
    warning("Chromosome(s) absent from length file, using max observed POS: ",
            paste(miss, collapse = ", "))
  chr_info <- merge(data.frame(CHROM = all_chrs, stringsAsFactors = FALSE), chr_lengths, by = "CHROM", all.x = TRUE)
} else {
  if (nrow(data) == 0) {
    # Nothing survived filtering. Draw an empty frame using the chromosomes
    # seen in the raw input (or the length file) instead of aborting, so the
    # user still gets a plot showing the genomic axes.
    warning("No positions survived filtering; drawing an empty frame. ",
            "Supply -l to control the chromosome set.")
    chromosomes <- if (length(raw_chromosomes) > 0) raw_chromosomes else character(0)
    if (length(chromosomes) == 0)
      stop("No usable positions and no chromosome information available; ",
           "supply -l to draw an empty frame.", call. = FALSE)
  } else {
    warning("No length file. Using max observed position per chromosome.")
  }
  chr_info <- data.frame(CHROM = chromosomes, LENGTH = NA_real_, stringsAsFactors = FALSE)
}

# Fill NA lengths from data (vectorized)
if (nrow(data) > 0 && any(is.na(chr_info$LENGTH))) {
  obs_max <- tapply(data$POS, data$CHROM, max)
  na_i <- is.na(chr_info$LENGTH)
  chr_info$LENGTH[na_i] <- as.numeric(obs_max[chr_info$CHROM[na_i]])
}
chr_info$LENGTH[is.na(chr_info$LENGTH)] <- 0

# Sort genomically
chr_info <- chr_info[order(chr_sort_key(chr_info$CHROM), chr_info$CHROM), ]
chr_info$chr_order <- seq_len(nrow(chr_info))
chr_info$LENGTH_scaled <- chr_info$LENGTH / opt$unit

cat("\nChromosomes (", nrow(chr_info), "):\n")
print(chr_info[, c("CHROM", "LENGTH_scaled")], row.names = FALSE)

# --- Plot data ---------------------------------------------------------------
if (nrow(data) > 0) {
  # match() instead of merge(): merge() re-sorts rows and is ~17x slower on
  # multi-million-row inputs (measured 17.6s vs 1.0s at 8M rows).
  idx <- match(data$CHROM, chr_info$CHROM)
  plot_data <- data
  plot_data$is_variant <- is_variant
  plot_data$diff_class <- diff_class
  plot_data$chr_order <- chr_info$chr_order[idx]
  plot_data$LENGTH <- chr_info$LENGTH[idx]
  plot_data$POS_scaled <- plot_data$POS / opt$unit
  plot_data <- plot_data[order(plot_data$chr_order, plot_data$POS), ]

  # Overflow check against the raw LENGTH, avoiding the divide-then-multiply
  # round trip through LENGTH_scaled.
  over <- plot_data$POS > plot_data$LENGTH
  if (any(over)) warning(sum(over), " variant(s) beyond chromosome length. Check assembly version.")

  # Keep the genotype columns alongside the plot coordinates so --output_table
  # can report what each sample actually carried at every variant position.
  plot_variants <- plot_data[plot_data$is_variant,
                             c("CHROM", "POS", "POS_scaled", "chr_order",
                               "diff_class", base_col, comp_col)]
  # --diffZygosity narrows the picture (and the table) to one class.
  if (!identical(opt$diffZygosity, "both")) {
    want <- if (identical(opt$diffZygosity, "hom")) "HOM" else "HET"
    plot_variants <- plot_variants[plot_variants$diff_class == want, , drop = FALSE]
  }
} else {
  plot_variants <- data.frame(CHROM = character(0), POS = numeric(0), POS_scaled = numeric(0),
                              chr_order = numeric(0), diff_class = character(0),
                              stringsAsFactors = FALSE)
  plot_variants[[base_col]] <- character(0)
  plot_variants[[comp_col]] <- character(0)
}
n_pv <- nrow(plot_variants)

# --- Merge overlapping segments ----------------------------------------------
# Every variant is drawn as a vertical segment of width `segmentSize` at
# (chr_order, POS_scaled). Each segment costs a full path in the PDF content
# stream, so a plot with millions of variants produces a huge file that takes
# ages to open. Segments that overlap horizontally, however, cover the same
# pixels as one wider rectangle: three 0.05-wide segments spanning
# (1.00,1.05) (1.02,1.07) (1.06,1.11) look the same as a single (1.00,1.11)
# rectangle. Overlapping neighbours are therefore coalesced into one rectangle
# per contiguous run, which cuts the path count dramatically while keeping the
# painted area identical.
#
# The segments are drawn with alpha, so where they overlap the colour stacks up
# and gets darker. Instead of pre-compositing one opaque colour, every merged
# slice carries the effective alpha of the n segments it replaces,
#   a_eff = 1 - (1-a)^n
# so it paints like the stack it replaced while each class keeps its own fill
# colour. A run of length 1 keeps the plain alpha and reproduces the original
# single segment exactly.
#
# HET and HOM are coalesced separately so a sparse HOM band stays visible on a
# dense HET background. --diffZygosity has already narrowed plot_variants, and
# --output_table is written from the same rows that are drawn here.
# Figure size comes from --width/--dpi (defaults 12 in, 300 dpi), the same
# options the introgression map uses. Vector formats are sliced at a fixed high
# resolution so their geometry does not change with the raster --dpi setting.
PLOT_WIDTH_IN   <- opt$width
PLOT_DPI        <- opt$dpi
MERGE_DPI       <- if (output_ext %in% c("pdf", "svg")) max(PLOT_DPI, 600) else PLOT_DPI
# Fraction of the figure width occupied by the panel: the rest is the left axis
# labels, tick marks and margins.
PANEL_FRACTION  <- 0.80

# Colour of the chromosome body, i.e. what the segments are painted onto.
CHR_FILL <- "lightgray"

# Segment half-width in x-axis units. `segmentSize` is a ggplot linewidth in
# millimetres; the panel spans PANEL_FRACTION of PLOT_WIDTH_IN inches and covers
# max_len x-units, so the conversion is a plain ratio.
max_len <- max(chr_info$LENGTH_scaled, na.rm = TRUE)
if (!is.finite(max_len) || max_len <= 0) max_len <- 1
half_w <- (opt$segmentSize / 25.4) / 2 / (PLOT_WIDTH_IN * PANEL_FRACTION) * max_len

# One class of variants -> rectangles. Overlapping neighbours are coalesced into
# pixel-wide slices; each slice records the effective alpha of the n segments
# stacked on it, 1-(1-a)^n, so it paints exactly like the stack it replaces
# while the path count drops from one-per-variant to a few hundred per
# chromosome. A run of length 1 keeps the original single segment.
build_segments <- function(pv, half_w, alpha, max_len, merge_dpi) {
  n <- nrow(pv)
  if (n == 0L)
    return(data.frame(chr_order = numeric(0), xmin = numeric(0), xmax = numeric(0),
                      alpha_eff = numeric(0)))
  if (n == 1L)
    return(data.frame(chr_order = pv$chr_order, xmin = pv$POS_scaled - half_w,
                      xmax = pv$POS_scaled + half_w, alpha_eff = alpha))
  same_chr <- c(FALSE, diff(pv$chr_order) == 0L)
  prev_pos <- c(NA_real_, pv$POS_scaled[-n])
  touches <- same_chr & ((pv$POS_scaled - half_w) <= (prev_pos + half_w))
  touches[is.na(touches)] <- FALSE
  run_id <- cumsum(!touches)
  if (run_id[n] == n)
    return(data.frame(chr_order = pv$chr_order, xmin = pv$POS_scaled - half_w,
                      xmax = pv$POS_scaled + half_w, alpha_eff = alpha))

  x_per_px <- max_len / (PLOT_WIDTH_IN * merge_dpi * PANEL_FRACTION)
  first <- !duplicated(run_id)
  last  <- !duplicated(run_id, fromLast = TRUE)
  run_xmin <- pv$POS_scaled[first] - half_w
  run_xmax <- pv$POS_scaled[last] + half_w
  run_start <- run_xmin[run_id]
  slice_of <- floor((pv$POS_scaled - run_start) / x_per_px)
  slice_key <- paste(run_id, slice_of, sep = "\r")

  s_first <- !duplicated(slice_key)
  s_last  <- !duplicated(slice_key, fromLast = TRUE)
  out <- data.frame(
    chr_order = pv$chr_order[s_first],
    # Slice edges are the bin boundaries, clamped to the run's real extent so
    # the band never grows beyond the segments it replaces.
    xmin = run_start[s_first] + slice_of[s_first] * x_per_px,
    xmax = pmin(run_xmax[run_id][s_last],
                run_start[s_first] + (slice_of[s_last] + 1) * x_per_px),
    stringsAsFactors = FALSE)
  # The first marker may sit more than one pixel to the right of the run's left
  # edge. Extend the first slice back to the true edge instead of clipping it.
  first_slice <- !duplicated(run_id[s_first])
  out$xmin[first_slice] <- run_xmin[run_id[s_first]][first_slice]

  # Average number of segments covering a point of each slice: group by slice
  # once, then sweep each slice's edge events.
  groups <- split(pv$POS_scaled, factor(slice_key, levels = unique(slice_key)))
  out$n_eff <- vapply(groups, function(gx) {
    lo <- gx - half_w
    hi <- gx + half_w
    ev_x <- c(lo, hi)
    ev_d <- c(rep(1, length(lo)), rep(-1, length(hi)))
    ord <- order(ev_x)
    ev_x <- ev_x[ord]; ev_d <- ev_d[ord]
    depth <- cumsum(ev_d)
    widths <- diff(ev_x)
    depth <- depth[-length(depth)]
    keep <- widths > 0
    if (!any(keep)) return(1)
    sum(widths[keep] * depth[keep]) / sum(widths[keep])
  }, numeric(1L), USE.NAMES = FALSE)
  out$alpha_eff <- if (alpha >= 1) 1 else 1 - exp(out$n_eff * log1p(-alpha))
  out$n_eff <- NULL
  out
}

# Draw the two classes separately: homozygous differences in one colour,
# heterozygous differences in another. HET is drawn first so the sparser HOM
# segments stay visible on top of a dense heterozygous background.
seg_parts <- lapply(c("HET", "HOM"), function(cl) {
  pv <- plot_variants[plot_variants$diff_class == cl, , drop = FALSE]
  if (nrow(pv) == 0L) return(NULL)
  s <- build_segments(pv, half_w, opt$segmentAlpha, max_len, MERGE_DPI)
  s$CLASS <- cl
  s
})
plot_segments <- rbindlist(Filter(Negate(is.null), seg_parts), use.names = TRUE)
# rbindlist() on an empty list gives a zero-column table, which the layer below
# cannot draw: fall back to an empty table with the expected columns.
if (is.null(plot_segments) || !"xmin" %in% names(plot_segments))
  plot_segments <- data.frame(chr_order = numeric(0), xmin = numeric(0), xmax = numeric(0),
                              alpha_eff = numeric(0), CLASS = character(0))
if (n_pv > 1L)
  message("  Merged overlapping segments (", n_pv, " -> ", nrow(plot_segments), " drawn).")
# --- Plot --------------------------------------------------------------------
message("\nGenerating plot...")
if (n_pv == 0) message("  (empty frame - no variants)")

unit_label <- if (opt$unit == 1e6) "Mb" else if (opt$unit == 1e3) "kb" else if (opt$unit == 1) "bp" else
  paste0("\u00d7", format(opt$unit, scientific = FALSE), " bp")

# Segment appearance: each class keeps its own colour, and `alpha_eff` carries
# the stacking of the segments the slice replaced.
sub_hom <- sum(plot_variants$diff_class == "HOM")
sub_het <- sum(plot_variants$diff_class == "HET")

p <- ggplot() +
  geom_rect(data = chr_info,
            aes(xmin = 0, xmax = LENGTH_scaled, ymin = chr_order - 0.4, ymax = chr_order + 0.4),
            fill = CHR_FILL, color = opt$chrBorderColor, linewidth = opt$chrBorderSize) +
  # One rectangle per coalesced slice; a slice of one segment is exactly as wide
  # as the original line.
  geom_rect(data = plot_segments,
            aes(xmin = xmin, xmax = xmax, ymin = chr_order - 0.4, ymax = chr_order + 0.4,
                fill = CLASS, alpha = alpha_eff),
            colour = NA, linewidth = 0) +
  scale_fill_manual(values = c(HOM = opt$homDiffColor, HET = opt$hetDiffColor),
                    labels = c(HOM = "Homozygous difference",
                               HET = "Heterozygous difference"),
                    limits = c("HOM", "HET"),
                    name = NULL, drop = FALSE) +
  scale_alpha_identity() +
  scale_y_reverse(breaks = chr_info$chr_order, labels = chr_info$CHROM) +
  labs(x = paste0("Position (", unit_label, ")"), y = "Chromosome",
       title = "Variant Position Plot",
       subtitle = paste0("Comparing ", base_name, " vs ", comp_name,
                         " | ", format(sub_hom, big.mark = ","), " homozygous, ",
                         format(sub_het, big.mark = ","), " heterozygous")) +
  theme_bw() +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        axis.text.y = element_text(size = 10),
        legend.position = "bottom")

# ggsave: auto-detects device from extension, handles open/close
plot_h <- opt$height %||% min(50, max(4, nrow(chr_info) * 0.5))
message("Saving: ", opt$output)
ggsave(opt$output, p, width = PLOT_WIDTH_IN, height = plot_h, dpi = PLOT_DPI, limitsize = FALSE,
       device = if (output_ext == "svg") grDevices::svg else NULL)

message("\nDone! ", n_pv, " variants plotted -> ", opt$output)

# Output table (genomic order). Written only after the plot succeeded so a
# failed run does not leave a half-finished deliverable behind.
if (!is.null(opt$output_table)) {
  message("Writing table: ", opt$output_table)

  base_gt <- plot_variants[[base_col]]
  comp_gt <- plot_variants[[comp_col]]

  # Homozygous genotypes are reported as a single allele ("A/A" -> "A"), which
  # is what the homozygosity-filtered workflow always produces.
  out_tbl <- data.frame(
    CHROM = plot_variants$CHROM,
    POS = format(plot_variants$POS, scientific = FALSE, trim = TRUE),
    base = collapse_homo_gt(base_gt),
    comp = collapse_homo_gt(comp_gt),
    stringsAsFactors = FALSE
  )
  names(out_tbl)[3:4] <- c(base_col, comp_col)

  # Absolute allele-length difference between the two samples.
  len_base <- gt_allele_len(base_gt)
  len_comp <- gt_allele_len(comp_gt)
  out_tbl$LEN_DIFF <- abs(len_base - len_comp)
  out_tbl$DIFF_CLASS <- plot_variants$diff_class

  # Optional length-difference filter. LEN_DIFF == 0 covers SNPs and
  # equal-length substitutions, which carry no length change at all.
  n_before_filter <- nrow(out_tbl)
  if (!is.null(opt$table_min_len_diff)) {
    out_tbl <- out_tbl[!is.na(out_tbl$LEN_DIFF) &
                       out_tbl$LEN_DIFF >= opt$table_min_len_diff, , drop = FALSE]
    message("  LEN_DIFF >= ", opt$table_min_len_diff, ": ",
            nrow(out_tbl), " of ", n_before_filter, " positions kept (",
            n_before_filter - nrow(out_tbl), " removed)")
    if (n_before_filter > 0L && nrow(out_tbl) == 0L)
      warning("--table_min_len_diff ", opt$table_min_len_diff,
              " removed every position. SNPs and equal-length indels all have ",
              "LEN_DIFF = 0; use 0 to keep them.", call. = FALSE)
  }

  fwrite(out_tbl, opt$output_table, sep = "\t", quote = FALSE, na = "NA")
  message("  ", nrow(out_tbl), " positions written (columns: CHROM, POS, ",
          base_col, ", ", comp_col, ", LEN_DIFF, DIFF_CLASS)")
}

# --- SNP-density plot (optional, self-contained) -----------------------------
if (isTRUE(opt$density)) {
  if (n_pv == 0) {
    warning("--density skipped: no variant positions to plot density for.")
  } else {
    message("\nGenerating SNP-density plot...")

    dens <- compute_density(plot_variants, chr_info, opt$density_bin_size)
    dens <- dens[!is.na(dens$chr_order), ]

    # Same directory as the main plot, "_density" suffix, same format.
    out_dir  <- dirname(opt$output)
    out_base <- tools::file_path_sans_ext(basename(opt$output))
    dens_ext <- output_ext
    dens_out <- file.path(out_dir, paste0(out_base, "_density.", dens_ext))

    dens_title <- if (!is.null(opt$density_main)) opt$density_main else
      paste("SNP Density:", base_name, "vs", comp_name)
    dens_sub <- paste0("Window: ",
                       format(opt$density_bin_size, big.mark = ",", scientific = FALSE),
                       " bp  |  max ", max(dens$count), " variants/window")

    # Only label chromosomes that actually carry variants, otherwise the y axis
    # shows length-file chromosomes that have no data.
    chr_sub <- chr_info[chr_info$CHROM %in% unique(dens$CHROM), ]
    chr_sub$chr_order <- seq_len(nrow(chr_sub))
    dens$chr_order <- chr_sub$chr_order[match(dens$CHROM, chr_sub$CHROM)]

    pd <- plot_density(dens, chr_sub, opt$unit, unit_label, density_den_cols,
                       dens_title, dens_sub, opt$chrBorderColor)

    dens_h <- if (!is.null(opt$density_height)) opt$density_height else
      min(50, max(3, nrow(chr_sub) * 0.45))
    dens_w <- if (!is.null(opt$density_width)) opt$density_width else 12

    message("Saving: ", dens_out)
    ggsave(dens_out, pd, width = dens_w, height = dens_h,
           dpi = opt$density_dpi, limitsize = FALSE,
           device = if (dens_ext == "svg") grDevices::svg else NULL)
    message("SNP-density plot saved: ", dens_out)
  }
}
