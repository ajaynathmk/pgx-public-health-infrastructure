# R dependencies — stages 3a, 5 and 6b.  Developed on R >= 4.2.
#   Rscript install_r_packages.R

pkgs <- c(
  # core
  "tidyverse", "data.table", "purrr", "broom", "MASS",
  # plotting
  "ggplot2", "ggalluvial", "ggcorrplot", "ggpubr", "ggrepel",
  "patchwork", "scales", "viridis", "gt",
  # health economics
  "hesim",
  # diagram export
  "DiagrammeR", "DiagrammeRsvg", "rsvg"
)

missing <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(missing)) {
  message("Installing: ", paste(missing, collapse = ", "))
  install.packages(missing, repos = "https://cloud.r-project.org")
} else {
  message("All R dependencies already installed.")
}

invisible(lapply(pkgs, function(p)
  if (!requireNamespace(p, quietly = TRUE)) warning("FAILED to install: ", p)))
