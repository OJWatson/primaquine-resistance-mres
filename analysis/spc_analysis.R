# SPC 10 vs 20 days: EIR 5/10 and treatment coverage 40%/60%

library(ggplot2)

# Folder containing the saved hipercow results
setwd("/Volumes/rhs26/hipercow-test")

# 1. Load results from all four experiments

# The first experiment may still be saved as spc_frequency.rds
file_10_60 <- if (file.exists("spc_EIR10_ft60_frequency.rds")) {
  "spc_EIR10_ft60_frequency.rds"
} else {
  "spc_frequency.rds"
}

spc_5_40  <- readRDS("spc_EIR5_ft40_frequency.rds")
spc_5_60  <- readRDS("spc_EIR5_ft60_frequency.rds")
spc_10_40 <- readRDS("spc_EIR10_ft40_frequency.rds")
spc_10_60 <- readRDS(file_10_60)

# Combine and label the experiments
all_frequency <- rbind(
  transform(spc_5_40,  EIR = 5,  coverage = "40%"),
  transform(spc_5_60,  EIR = 5,  coverage = "60%"),
  transform(spc_10_40, EIR = 10, coverage = "40%"),
  transform(spc_10_60, EIR = 10, coverage = "60%")
)

# Check the number of observations per experiment
with(all_frequency, table(EIR, coverage, SPC))


# 2. Calculate selection coefficients

# Annual change in log-odds of kelch13 frequency
estimate_selection <- function(day, frequency) {
  if (any(!is.finite(frequency) |
          frequency <= 0 | frequency >= 1)) {
    return(NA_real_)
  }

  fit <- lm(qlogis(frequency) ~ I(day / 365))
  unname(coef(fit)[2])
}

all_selection <- do.call(rbind, lapply(
  split(all_frequency,
        interaction(all_frequency$EIR,
                    all_frequency$coverage,
                    all_frequency$seed,
                    all_frequency$SPC)),
  function(run) {
    data.frame(
      EIR = run$EIR[1],
      coverage = run$coverage[1],
      seed = run$seed[1],
      SPC = run$SPC[1],
      selection = estimate_selection(run$day, run$kelch13)
    )
  }
))

rownames(all_selection) <- NULL

# Check we have all 80 coefficients
stopifnot(nrow(all_selection) == 80)
stopifnot(!anyNA(all_selection$selection))

print(all_selection)


# 3. Calculate means and paired t-tests

# Compare the same seeds under SPC 10 and SPC 20
paired <- merge(
  subset(all_selection, SPC == 10,
         select = c(EIR, coverage, seed, selection)),
  subset(all_selection, SPC == 20,
         select = c(EIR, coverage, seed, selection)),
  by = c("EIR", "coverage", "seed"),
  suffixes = c("_10", "_20")
)

paired$difference <- paired$selection_20 -
  paired$selection_10

# Summarise each EIR and treatment coverage combination
groups <- split(paired,
                interaction(paired$EIR, paired$coverage))

spc_summary <- do.call(rbind, lapply(groups, function(x) {
  test <- t.test(x$selection_20, x$selection_10,
                 paired = TRUE)

  data.frame(
    EIR = x$EIR[1],
    coverage = x$coverage[1],
    mean_SPC10 = mean(x$selection_10),
    mean_SPC20 = mean(x$selection_20),
    difference = mean(x$difference),
    seeds_higher = sum(x$difference > 0),
    p_value = test$p.value,
    CI_lower = test$conf.int[1],
    CI_upper = test$conf.int[2]
  )
}))

spc_summary <- spc_summary[
  order(spc_summary$EIR, spc_summary$coverage),
]

rownames(spc_summary) <- NULL
print(spc_summary)


# 4. Create folders for saved outputs

dir.create("figures", showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE,
           showWarnings = FALSE)

# Save the numerical results
write.csv(all_selection,
          "data/processed/spc_selection.csv",
          row.names = FALSE)

write.csv(spc_summary,
          "data/processed/spc_summary.csv",
          row.names = FALSE)


# 5. Plot kelch13 frequency over time

frequency_plot <- ggplot(
  all_frequency,
  aes(x = day / 365, y = 100 * kelch13,
      colour = factor(seed))
) +
  geom_line() +
  facet_grid(EIR + coverage ~ SPC, labeller = label_both) +
  labs(
    title = "Kelch13 frequency across SPC experiments",
    subtitle = "10 replicates per scenario, SPC 10 vs 20 days",
    x = "Years after burn-in (approximate)",
    y = "Kelch13 resistance marker frequency (%)",
    colour = "Seed"
  ) +
  theme_classic()

print(frequency_plot)

ggsave("figures/spc_frequency_comparison.png",
       frequency_plot, width = 12, height = 12, dpi = 300)


# 6. Plot selection coefficients

selection_plot <- ggplot(
  all_selection,
  aes(x = SPC, y = selection, group = factor(seed))
) +
  geom_line(colour = "grey65") +
  geom_point(size = 1.5) +
  stat_summary(
    aes(group = 1),
    fun = mean, geom = "line",
    colour = "red", linewidth = 1
  ) +
  stat_summary(
    aes(group = 1),
    fun = mean, geom = "point",
    colour = "red", size = 3
  ) +
  facet_grid(EIR ~ coverage, labeller = label_both) +
  scale_x_continuous(breaks = c(10, 20)) +
  labs(
    title = "Effect of SPC duration on kelch13 selection",
    subtitle = "10 paired replicates per scenario",
    x = "SPC duration (days)",
    y = "Selection coefficient (log-odds per year)"
  ) +
  theme_classic()

print(selection_plot)

ggsave("figures/spc_selection_comparison.png",
       selection_plot, width = 10, height = 7, dpi = 300)

# Analysis complete
