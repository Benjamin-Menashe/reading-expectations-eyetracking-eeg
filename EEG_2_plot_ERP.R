rm(list = ls())
library(readr)
library(dplyr)
library(tidyr)
library(ggpubr)
library(ggplot2)
library(tidyverse)
library(mmand)

plot_erp_advanced <- function(df,
                              value_col = "C3C4",
                              baseline_window = c(-100, 0),
                              se_type = "CM", # "trial" / "subject" / "CM"
                              smooth_ms = 10,
                              colors = c("#1A434E", "#4DBBD5", "#801111", "#E64B35"),
                              linetypes = c("solid", "solid", "solid", "solid")) {
  # 1. Setup
  df <- df %>% rename(val = !!sym(value_col))
  srate <- 500
  ms_per_sample <- 1000 / srate
  sigma_samples <- (smooth_ms / 2) / ms_per_sample

  # 2. Baseline Correction (Per-Trial)
  df <- df %>%
    group_by(trial_ID) %>%
    mutate(val = val - mean(val[time_ms >= baseline_window[1] & time_ms <= baseline_window[2]], na.rm = TRUE)) %>%
    ungroup()

  # 3. Aggregation
  if (se_type == "trial") {
    res <- df %>%
      group_by(type, time_ms) %>%
      summarise(
        mean_val = mean(val, na.rm = TRUE),
        se_val = sd(val, na.rm = TRUE) / sqrt(sum(!is.na(val))),
        .groups = "drop"
      )
  } else if (se_type %in% c("subject", "CM")) {
    subj_means <- df %>%
      group_by(PID, type, time_ms) %>%
      summarise(m = mean(val, na.rm = TRUE), .groups = "drop")

    if (se_type == "CM") {
      n_cond <- length(unique(subj_means$type))
      correction_factor <- sqrt(n_cond / (n_cond - 1))

      subj_means <- subj_means %>%
        group_by(PID, time_ms) %>%
        mutate(subj_avg = mean(m, na.rm = TRUE)) %>%
        group_by(time_ms) %>%
        mutate(
          grand_avg = mean(m, na.rm = TRUE),
          m = (m - subj_avg + grand_avg)
        ) %>%
        ungroup()
    }

    res <- subj_means %>%
      group_by(type, time_ms) %>%
      summarise(
        mean_val = mean(m, na.rm = TRUE),
        se_val = sd(m, na.rm = TRUE) / sqrt(n()),
        .groups = "drop"
      )

    if (se_type == "CM") res$se_val <- res$se_val * correction_factor
  }

  # 4. Gaussian Smoothing
  if (smooth_ms > 0) {
    res <- res %>%
      group_by(type) %>%
      mutate(
        mean_val = mmand::gaussianSmooth(mean_val, sigma_samples),
        se_val = mmand::gaussianSmooth(se_val, sigma_samples)
      ) %>%
      ungroup()
  }

  # 5. Plotting
  ggplot(res, aes(x = time_ms, y = mean_val, color = type, linetype = type)) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_hline(yintercept = 0) +
    geom_ribbon(aes(ymin = mean_val - se_val, ymax = mean_val + se_val), alpha = 0.2, fill = "grey", color = NA) +
    geom_line(linewidth = 1) +
    scale_color_manual(values = colors) +
    scale_fill_manual(values = colors) +
    scale_linetype_manual(values = linetypes) +
    labs(
      y = expression(paste("Amplitude (", mu, "V)")),
      x = "Time (ms)"
    ) +
    theme_pubr(base_size = 14) +
    theme(
      legend.position = "top",
      legend.title = element_blank(),
      legend.text = element_text(size = 10),
      axis.title.x = element_text(size = 10),
      axis.text.x = element_text(size = 10),
      plot.margin = margin(b = 0, t = 5, r = 5, l = 5)
    )
}


### Execute

# setwd("path/to/repo") # Run from repository root
df_raw <- read_csv("Sent_EEG/eeg_epochs_processed.zip")

# Load the bad subjects dynamically
bad_subjects <- readRDS("bad_subjects_C3C4.rds")

df <- df_raw %>% filter(!PID %in% bad_subjects)

df$type <- factor(df$type,
  levels = c("no_exp", "no_unexp", "mir_exp", "mir_unexp"),
  labels = c("Neutral\nexpected", "Neutral\nunexpected", "Mirative\nexpected", "Mirative\nunexpected")
)


# target plots C3C4
df_6 <- df %>% filter(word_n_in_sentence == 6)

plt_6norm <- plot_erp_advanced(df_6,
  value_col = "C3C4",
  se_type = "CM",
  smooth_ms = 10,
  baseline_window = c(200, 250),
  linetypes = c("solid", "solid", "solid", "solid")
) +
  coord_cartesian(xlim = c(-10, 600), ylim = c(-4, 2.5)) +
  scale_x_continuous(breaks = c(0, 100, 200, 300, 400, 500, 600))

plt_6norm

ggsave(
  "figs/ERP_target_C3C4_p2norm_new.png",
  plot = plt_6norm,
  height = 15, width = 24, units = "cm"
)

# Save the ggplot object
saveRDS(plt_6norm, file = "figs/ERP_target_C3C4_p2norm_new.rds")


# target +1  plots C3C4
df_7 <- df %>% filter(word_n_in_sentence == 7)

plt_7 <- plot_erp_advanced(df_7,
  value_col = "C3C4",
  se_type = "CM",
  smooth_ms = 10,
  baseline_window = c(-100, 0),
  linetypes = c("solid", "solid", "solid", "solid")
) +
  coord_cartesian(xlim = c(-10, 600), ylim = c(-4, 2.5)) +
  scale_x_continuous(breaks = c(0, 100, 200, 300, 400, 500, 600))
plt_7

ggsave(
  "figs/ERP_target+1_C3C4_new.png",
  plot = plt_7,
  height = 15, width = 24, units = "cm"
)


# Fz
plt_6 <- plot_erp_advanced(df_6,
  value_col = "Fz",
  se_type = "CM",
  smooth_ms = 10,
  baseline_window = c(-100, 0),
  linetypes = c("solid", "solid", "solid", "solid")
) +
  coord_cartesian(xlim = c(-10, 800), ylim = c(-4, 2.5)) +
  scale_x_continuous(breaks = c(0, 100, 200, 300, 400, 500, 600))
plt_6

ggsave(
  "figs/ERP_target_Fz_new.png",
  plot = plt_6,
  height = 15, width = 24, units = "cm"
)


# Fp1
plt_6 <- plot_erp_advanced(df_6,
  value_col = "Fp1",
  se_type = "CM",
  smooth_ms = 10,
  baseline_window = c(-100, 0),
  linetypes = c("solid", "solid", "solid", "solid")
) +
  coord_cartesian(xlim = c(-10, 800), ylim = c(-4, 2.5)) +
  scale_x_continuous(breaks = c(0, 100, 200, 300, 400, 500, 600))
plt_6

ggsave(
  "figs/ERP_target_Fp1_new.png",
  plot = plt_6,
  height = 15, width = 24, units = "cm"
)

# sentence finals
df_8 <- df %>% filter(word_n_in_sentence == 8)

plt_8 <- plot_erp_advanced(df_8,
  value_col = "C3C4",
  se_type = "CM",
  smooth_ms = 10,
  baseline_window = c(-100, 0),
  linetypes = c("solid", "solid", "solid", "solid")
) +
  coord_cartesian(xlim = c(-10, 800), ylim = c(-4, 2.5)) +
  scale_x_continuous(breaks = c(0, 100, 200, 300, 400, 500, 600))
plt_8

ggsave(
  "figs/ERP_target+2_C3C4_new.png",
  plot = plt_8,
  height = 15, width = 24, units = "cm"
)


# Fz
plt_8 <- plot_erp_advanced(df_8,
  value_col = "Fz",
  se_type = "CM",
  smooth_ms = 10,
  baseline_window = c(-100, 0),
  linetypes = c("solid", "solid", "solid", "solid")
) +
  coord_cartesian(xlim = c(-10, 800), ylim = c(-4, 2.5)) +
  scale_x_continuous(breaks = c(0, 100, 200, 300, 400, 500, 600))
plt_8

ggsave(
  "figs/ERP_target+2_Fz_new.png",
  plot = plt_8,
  height = 15, width = 24, units = "cm"
)


# Fp1
plt_8 <- plot_erp_advanced(df_8,
  value_col = "Fp1",
  se_type = "CM",
  smooth_ms = 10,
  baseline_window = c(-100, 0),
  linetypes = c("solid", "solid", "solid", "solid")
) +
  coord_cartesian(xlim = c(-10, 800), ylim = c(-4, 2.5)) +
  scale_x_continuous(breaks = c(0, 100, 200, 300, 400, 500, 600))
plt_8

ggsave(
  "figs/ERP_target+2_Fp1_new.png",
  plot = plt_8,
  height = 15, width = 24, units = "cm"
)
