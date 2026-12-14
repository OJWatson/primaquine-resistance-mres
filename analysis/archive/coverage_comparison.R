coverage_comparison <- rbind(
  data.frame(
    seed = names(eir5_ft40_selection),
    coverage = "40%",
    selection = as.numeric(eir5_ft40_selection)
  ),
  data.frame(
    seed = names(eir5_ft60_selection),
    coverage = "60%",
    selection = as.numeric(eir5_ft60_selection)
  )
)

ggplot(coverage_comparison, aes(x = coverage, y = selection)) +
  geom_jitter(width = 0.06, height = 0, size = 2, alpha = 0.7) +
  stat_summary(fun = mean, geom = "point", shape = 18,
               size = 5, colour = "blue") +
  labs(
    title = "Kelch13 selection by treatment coverage",
    subtitle = "EIR 5, default DHA–piperaquine slow clearance",
    x = "Treatment coverage",
    y = "Selection coefficient (log-odds per year)",
    caption = "Each dot is one replicate. Blue diamonds show the means."
  ) +
  theme_classic()

