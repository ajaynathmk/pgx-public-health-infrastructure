# This uses your EXACT existing 'polyphen_residuals_df' from the previous step!
bubble_plot <- ggplot(polyphen_residuals_df, aes(x = Superpopulation, y = PolyPhen_Type)) +
  
  # Use points instead of tiles. Size maps to absolute residual, color maps to raw residual
  geom_point(aes(size = abs(Residual), color = Residual)) +
  
  scale_color_gradient2(
    low = "blue", mid = "grey90", high = "red", midpoint = 0,
    limits = c(-10, 10), oob = scales::squish
  ) +
  
  # Scale the bubbles so they are easy to see
  scale_size_continuous(range = c(1, 8), guide = "none") + 
  
  facet_wrap(~ Gene, scales = "free_y", ncol = 3) + 
  theme_minimal(base_size = 12) +
  theme(
    strip.background = element_rect(fill = "grey90", color = NA),
    strip.text = element_text(face = "bold"),
    panel.border = element_rect(color = "grey80", fill = NA),
    panel.grid.minor = element_blank()
  ) +
  labs(
    title = "PolyPhen Predicted Impact Enrichment (Bubble Plot)",
    subtitle = "Size = Magnitude of change, Color = Direction (Red=Enriched, Blue=Depleted)",
    x = "Superpopulation",
    y = "PolyPhen Category",
    color = "Residual"
  )

print(bubble_plot)




# Calculate raw percentages instead of Chi-Square residuals
proportion_df <- df_clean %>%
  filter(!is.na(PolyPhen_clean)) %>%
  count(Gene, `Superpopulation code`, PolyPhen_clean) %>%
  group_by(Gene, `Superpopulation code`) %>%
  mutate(Percentage = n / sum(n))

# Plot the 100% Stacked Bar Chart
stacked_bar_plot <- ggplot(proportion_df, aes(x = `Superpopulation code`, y = Percentage, fill = PolyPhen_clean)) +
  geom_col(position = "fill", color = "white", linewidth = 0.2) +
  facet_wrap(~ Gene, scales = "free_x", ncol = 3) +
  scale_y_continuous(labels = scales::percent_format()) +
  
  # Use a colorblind-friendly palette that makes logical sense 
  # (e.g., grey for benign, warm colors for damaging)
  scale_fill_viridis_d(option = "plasma", direction = -1) + 
  
  theme_minimal(base_size = 12) +
  theme(
    strip.background = element_rect(fill = "grey90", color = NA),
    strip.text = element_text(face = "bold"),
    panel.grid.major.x = element_blank(),
    legend.position = "bottom"
  ) +
  labs(
    title = "PolyPhen Impact Proportions Across Populations",
    subtitle = "Relative percentage of variant impacts per gene",
    x = "Superpopulation",
    y = "Percentage of Variants",
    fill = "PolyPhen Prediction"
  )

print(stacked_bar_plot)