coverage_comparison_eir10 <- rbind(
  data.frame(
    coverage = "40%",
    selection = as.numeric(eir10_ft40_selection)
  ),
  data.frame(
    coverage = "60%",
    selection = as.numeric(eir10_ft60_selection)
  )
)

ggplot(coverage_comparison_eir10, aes(x = coverage, y = selection)) +
  geom_jitter(width = 0.06, height = 0, size = 2, alpha = 0.7) +
  stat_summary(fun = mean, geom = "point", shape = 18,
               size = 5, colour = "blue") +
  labs(
    title = "Kelch13 selection by treatment coverage",
    subtitle = "EIR 10, default DHA–piperaquine slow clearance",
    x = "Treatment coverage",
    y = "Selection coefficient (log-odds per year)",
    caption = "Each dot is one replicate. Blue diamonds show the means."
  ) +
  theme_classic()
