
###############################################################################
# Hi-C structural analysis in R: compartments and TAD boundaries
# Genome: mm10
#
# Input: two hic files
# Resolution: 50 kb
#
# Packages:
#   HiCExperiment, HiContacts, ggplot2, rtracklayer
#
###############################################################################

suppressPackageStartupMessages({
  library(HiCExperiment)
  library(HiContacts)
  library(ggplot2)
  library(rtracklayer)
  library(GenomicRanges)
})
BiocParallel::register(BiocParallel::SerialParam())

# ----------------------------- CONFIGURATION ---------------------------------

cool_files <- c(
  siNeg_Unst_A  = "hihics/GSM9574806_OV_siNeg_Unst_A.prejuicer.hic",
  siCTCF_Unst_A = "hihics/GSM9574810_OV_siCTCF_Unst_A.prejuicer.hic"
)

outdir <- "HiContacts_A_20kb"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

RESOLUTION <- 20000L

# Use chromosome names exactly as they appear in the .cool files.
regions <- list(
  Gsdmd    = "chr15:74866383-76866383",
  Tmem106a = "chr11:100581943-102581943"
)

# Insulation window in bp; adjust and assess sensitivity.
INSULATION_WINDOW <- 50000L

# ------------------------------ PRE-RUN -----------------------------------

if (any(!file.exists(cool_files))) {
  stop(
    "Missing input .cool file(s):\n",
    paste(cool_files[!file.exists(cool_files)], collapse = "\n")
  )
}

# ------------------------------ MAIN RUN ------------------------------------

for (sample in names(cool_files)) {

  message("\nProcessing sample: ", sample)
  cool_file <- unname(cool_files[[sample]])
  prefix <- substr(sample, 1, 5)

  sample_dir <- file.path(outdir, sample)
  dir.create(sample_dir, recursive = TRUE, showWarnings = FALSE)

  # -------------------------------------------------------------------------
  # 1. COMPARTMENTS
  #
  # Using one chromosome at a time to limit memory usage.
  # Replace chr1 with a chromosome of interest if desired.
  # -------------------------------------------------------------------------

  compartment_chr <- "chr15"

  message("Importing chromosome for compartment analysis: ",
          compartment_chr)

  hic_chr <- import(
    cool_file,
    format = "hic",
    focus = compartment_chr,
    resolution = RESOLUTION
  )

  # Infer A/B compartments using eigenvector-based analysis.
  hic_chr <- getCompartments(
    hic_chr,
    chromosomes = compartment_chr
  )

  p_saddle <- plotSaddle(hic_chr)

  ggsave(
    filename = file.path(sample_dir, paste0(prefix, "_compartment_saddle.png")),
    plot = p_saddle,
    width = 7,
    height = 6,
    dpi = 200
  )

  # Export A and B compartment intervals.
  compartments <- topologicalFeatures(hic_chr, "compartments")

  if (length(compartments) > 0) {

    export(
      compartments[compartments$compartment == "A"],
      file.path(sample_dir, paste0(prefix, "_compartments_A.bed"))
    )

    export(
      compartments[compartments$compartment == "B"],
      file.path(sample_dir, paste0(prefix, "_compartments_B.bed"))
    )
  }

  # -------------------------------------------------------------------------
  # 2. CONTACT MAP, INSULATION SCORE AND TAD BOUNDARIES
  #
  # Each locus should be analysed separately.
  # For robust boundary calling, use a region extending beyond the locus of interest.
  # -------------------------------------------------------------------------

  for (gene in names(regions)) {

    region <- regions[[gene]]
    message("Analyzing locus: ", gene, " (", region, ")")

    hic_locus <- import(
      cool_file,
      format = "hic",
      focus = region,
      resolution = RESOLUTION
    )

    p_matrix <- plotMatrix(
      hic_locus,
      use.scores = "balanced",
      maxDistance = 2000000,
      scale = "log10"
    )

    ggsave(
      filename = file.path(
        sample_dir,
        paste0(prefix, "_", gene, "_contact_map.png")
      ),
      plot = p_matrix,
      width = 8,
      height = 7,
      dpi = 200
    )

    # Calculate diamond insulation and infer boundaries.
    hic_insulation <- getDiamondInsulation(
      hic_locus,
      window_size = INSULATION_WINDOW
    )

    hic_insulation <- getBorders(hic_insulation)

    # Save the boundary intervals.
    borders <- topologicalFeatures(hic_insulation, "borders")

    if (length(borders) > 0) {
      export(
        borders,
        file.path(
          sample_dir,
          paste0(prefix, "_", gene, "_TAD_boundaries.bed")
        )
      )
    }

    # Plot the contact matrix with boundaries overlaid.
    p_borders <- plotMatrix(
      hic_insulation,
      use.scores = "balanced",
      borders = borders,
      maxDistance = 2000000,
      scale = "log10"
    )

    ggsave(
      filename = file.path(
        sample_dir,
        paste0(prefix, "_", gene, "_contact_map_TAD_boundaries.png")
      ),
      plot = p_borders,
      width = 8,
      height = 7,
      dpi = 200
    )

    # Export the insulation score as a bedGraph-like track.
    insulation <- metadata(hic_insulation)$insulation

    if (!is.null(insulation)) {
      export(
        coverage(insulation, weight = "insulation"),
        file.path(
          sample_dir,
          paste0(prefix, "_", gene, "_insulation.bw")
        )
      )
    }
  }

  message("Finished sample: ", sample)
}

message("\nAll analyses completed. Results in: ", outdir)
