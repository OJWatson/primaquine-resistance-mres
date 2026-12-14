library(ggplot2)

selection_comparison <- rbind(
  data.frame(EIR = 5,  coverage = "40%", selection = as.numeric(eir5_ft40_selection)),
  data.frame(EIR = 5,  coverage = "60%", selection = as.numeric(eir5_ft60_selection)),
  data.frame(EIR = 10, coverage = "40%", selection = as.numeric(eir10_ft40_selection)),
  data.frame(EIR = 10, coverage = "60%", selection = as.numeric(eir10_ft60_selection))
)

ggplot(selection_comparison, aes(x = coverage, y = selection)) +
  geom_jitter(width = 0.06, height = 0, size = 2, alpha = 0.7) +
  stat_summary(
    fun = mean, geom = "point", shape = 18, size = 5, colour = "blue"
  ) +
  facet_wrap(~ EIR, labeller = label_both) +
  labs(
    title = "Kelch13 selection by treatment coverage and EIR",
    subtitle = "DHA–piperaquine with default slow clearance",
    x = "Treatment coverage",
    y = "Selection coefficient (log-odds per year)",
    caption = "Each grey dot is one replicate. Blue diamonds show the means."
  ) +
  theme_classic()
