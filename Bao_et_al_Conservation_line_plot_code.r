# Libraries   --------------------------------------------------------------------------------------------------------------------------------------------
library(ggplot2)
library(seqinr)
library(glue)
library(Biostrings)
library(patchwork)

#Section 1 - Calculate conservation  ---------------------------------------------------------------------------------------------------------------------
#Conservation is calculated at each alignment position as:
  #C_i = max(n_i,a) / N_i
  #C_i = conservation at alignment position i
  #n_i,a = number of occurrences of character a at position i
  #N_i = total number of characters at position i
#In other words, conservation is the frequency of the most common
#character at each alignment position. Values range from 0 to 1,
#with 1 indicating complete conservation.
#Gaps are treated as characters when include_gaps = TRUE.
#When include_gaps = FALSE, gaps are excluded from the calculation.

calculate_conservation <- function(aligned_fasta, include_gaps = TRUE) {
  aln <- read.alignment(aligned_fasta, format = "fasta")
  aln_mat <- do.call(rbind, strsplit(as.character(aln$seq), ""))
  conservation <- apply(aln_mat, 2,
                        function(col) {
                          if (!include_gaps) {col <- col[col != "-"]}
                          if (length(col) == 0) {return(0)}
                          max(table(col)) / length(col)})
  data.frame(position = seq_along(conservation), conservation = conservation)}


#Section 2 - Plot conservation -------------------------------------------------------------------------------------------------------------------------------
#Peaks: regions of higher conservation.
#Troughs: regions of lower conservation.
#Red dashed line: reference threshold of 90% conservation.
#Conservation = 1: all characters are identical.
#Conservation >= 0.90: at least 90% of characters are identical.

plot_conservation <- function(conservation, title, conservation_color = "#4472C4") {
  xmax <- max(conservation$position)
  
  ggplot(conservation, aes(x = position, y = conservation)) +
    geom_line(colour = conservation_color, linewidth = 1) +
    geom_hline(yintercept = 0.90, linetype = "dashed", colour = "red") +
    scale_x_continuous(expand = expansion(mult = c(0, 0))) +
    scale_y_continuous(breaks = seq(0, 1, 0.2),
                       expand = expansion(mult = c(0, 0.02))) +
    coord_cartesian(xlim = c(1, xmax), ylim = c(0, 1), clip = "off") +
    labs(title = title, x = "Alignment position", y = "Conservation") +
    theme_classic() +
    theme(
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
      plot.title = element_text(face = "bold", size = 14))}


# Section 3 - Wrapper ---------------------------------------------------------------------------------------------------------------------------------------
# - Checks that the aligned FASTA file exists.
# - Calculates conservation and generates the plot.
# - Saves the figure with specified dimensions and resolution.

make_conservation_plot <- function(aligned_fasta, conservation_color = "#4472C4",
                                   output_file = NULL, include_gaps = TRUE,
                                   width = 12, height = 5, dpi = 600) {
  if (!file.exists(aligned_fasta)) {stop("Aligned FASTA file not found.")}
  family_name <- tools::file_path_sans_ext(basename(aligned_fasta))
  sequences <- readAAStringSet(aligned_fasta)
  n_sequences <- length(sequences)
  alignment_length <- max(width(sequences))
  message(glue("\nProcessing: {family_name}"))
  message(glue("Number of protein sequences: {n_sequences}"))
  message(glue("Alignment length: {alignment_length} positions"))
  conservation <- calculate_conservation(aligned_fasta = aligned_fasta, include_gaps = include_gaps)
  p <- plot_conservation(conservation = conservation, title = family_name,
                         conservation_color = conservation_color)
  p <- p + labs(subtitle = glue("Sequences: {n_sequences} | Alignment length: {alignment_length} positions"))
  if (!is.null(output_file)) {
    ggsave(filename = output_file, plot = p, width = width, height = height, dpi = dpi)
    message(glue("Figure saved: {output_file}"))}
  list(plot = p, conservation = conservation)}

# Plotting --------------------------------------------------------------------------------------------------------------------------------------------

data_dir <- paste0("~/Desktop/Cox_lab_manuscript_2026/Data/focus_prot/") # Defines the directory where all the aligned protein FASTAs are located

setwd("~/Desktop/Cox_lab_manuscript_2026/Plots/") #location for saving images

# IsdA
IsdA <- make_conservation_plot(
  aligned_fasta = file.path(data_dir, "IsdA/OG0000834_IsdA_aligned.fa"),
  conservation_color = "#D7662E",        # Colour of  line
  output_file = "IsdA_conservation.png", # Output filename and format
  include_gaps = TRUE,                   # Include gaps in conservation calculation
  width = 12,                            # Width
  height = 5,                            # Height
  dpi = 600)                             # Resolution

IsdA$plot
IsdA$conservation

# ClfB
clfB <- make_conservation_plot(
  aligned_fasta = file.path(data_dir, "ClfB/OG0002220_ClfB_aligned.fa"),
  conservation_color = "#D7662E",
  output_file = "ClfB_conservation.png")
clfB$plot

# FnbpA
FnbpA <- make_conservation_plot(
  aligned_fasta = file.path(data_dir, "FnbpA/OG0002158_FnbpA_aligned.fa"),
  conservation_color = "#D7662E",
  output_file = "FnbpA_conservation.png")
FnbpA$plot

# Spa
Spa <- make_conservation_plot(
  aligned_fasta = file.path(data_dir, "Spa/OG0002124_Spa_aligned.fa"),
  conservation_color = "#D7662E",
  output_file = "Spa_conservation.png")
Spa$plot


data_dir <- paste0("~/Desktop/Cox_lab_manuscript_2026/Data/")

# IsdB
IsdB <- make_conservation_plot(
  aligned_fasta = file.path(data_dir, "IsdB/OG0001073_IsdB_aligned.fa"),
  conservation_color = "#D7662E",
  output_file = "IsdB_conservation.png")
IsdB$plot


Isd_plots <- (IsdA$plot/IsdB$plot)
Isd_plots
