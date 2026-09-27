library(dplyr)
library(purrr)
library(ggplot2)
library(ggalluvial)

df <- read.csv("/Users/nishantthalwal/Desktop/DV/ENRICHED/Enriched.csv")

# 1. Calculate Standardized Residuals per Gene
residual_data <- df %>%
  group_by(Gene) %>%
  group_modify(~ {
    # Create a contingency table for this specific gene
    tbl <- table(.x$Superpopulation.code, .x$CPIC_Feature)
    
    # Run chi-square (suppressing warnings for genes with very small counts)
    suppressWarnings(test <- chisq.test(tbl))
    
    # Extract the residuals into a clean dataframe
    res <- as.data.frame(as.table(test$residuals))
    colnames(res) <- c("Superpopulation", "CPIC_Feature", "Residual")
    return(res)
  }) %>%
  ungroup()

# 2. Generate the Bubble Plot
ggplot(residual_data, aes(x = Superpopulation, y = CPIC_Feature)) +
  # Draw the bubbles: size based on absolute value, fill based on positive/negative
  geom_point(aes(size = abs(Residual), fill = Residual), shape = 21, color = "grey30", alpha = 0.85) +
  
  # Create the Red/Blue diverging color scale centered exactly at 0
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, 
                       name = "Residual\n(Red=Enriched,\nBlue=Depleted)") +
  
  # Scale the bubble sizes
  scale_size_continuous(range = c(2, 12), name = "Magnitude\nof Change") +
  
  # Create the grid, one panel per gene
  facet_wrap(~ Gene, ncol = 3) +
  
  theme_bw() +
  theme(
    plot.title = element_text(size = 16, face = "bold"),
    strip.background = element_rect(fill = "grey90"),
    strip.text = element_text(face = "bold", size = 10),
    panel.grid.major = element_line(color = "grey85", linewidth = 0.5),
    legend.position = "right"
  ) +
  labs(
    title = "CPIC GENE PANEL",
    x = "1000 Genomes Superpopulation",
    y = "CPIC Phenotype Category" ,
  )