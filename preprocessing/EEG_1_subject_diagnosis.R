rm(list = ls())
library(tidyverse)
library(mmand)

# Set working directory and load data
# setwd("path/to/repo") # Run from repository root
df_raw <- read_csv("Sent_EEG/eeg_epochs_processed.zip")

diagnose_subjects <- function(df, 
                              value_col = "C3C4", 
                              baseline_window = c(-100, 0), 
                              smooth_ms = 10,
                              colors = c("#1A434E", "#4DBBD5", "#801111", "#E64B35")) {
  
  srate <- 500
  ms_per_sample <- 1000 / srate
  sigma_samples <- (smooth_ms / 2) / ms_per_sample 
  
  # 1. Baseline Correction (Per-Trial)
  df_proc <- df %>% 
    rename(val = !!sym(value_col)) %>%
    group_by(PID, trial_ID) %>%
    mutate(val = val - mean(val[time_ms >= baseline_window[1] & time_ms <= baseline_window[2]], na.rm = TRUE)) %>%
    ungroup()
  
  # 2. Quantitative Diagnosis: Identify globally noisy subjects
  noise_stats <- df_proc %>%
    group_by(PID) %>%
    summarise(
      mean_variance = var(val, na.rm = TRUE),
      missing_data_pct = round(mean(is.na(val)) * 100, 2)
    ) %>%
    arrange(desc(mean_variance)) # Highest variance at the top
  
  # 3. Aggregate per Subject 
  res <- df_proc %>%
    group_by(PID, type, time_ms) %>%
    summarise(m = mean(val, na.rm = TRUE), .groups = "drop")
  
  # 4. Gaussian Smoothing
  if (smooth_ms > 0) {
    res <- res %>%
      group_by(PID, type) %>%
      mutate(m = mmand::gaussianSmooth(m, sigma_samples)) %>%
      ungroup()
  }
  
  # 5. Diagnostic Plotting
  p <- ggplot(res, aes(x = time_ms, y = m, color = type)) +
    geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.5) +
    geom_hline(yintercept = 0, alpha = 0.5) +
    geom_line(linewidth = 0.6) +
    facet_wrap(~PID, scales = "free_y") + 
    scale_color_manual(values = colors) +
    labs(title = paste("Subject Diagnostic Plot:", value_col),
         subtitle = paste("Baseline:", baseline_window[1], "to", baseline_window[2], "ms"),
         y = "Amplitude (µV)", 
         x = "Time (ms)") + 
    theme_minimal(base_size = 12) +
    theme(legend.position = "top",
          strip.text = element_text(face = "bold"),
          panel.grid.minor = element_blank())
  
  # Return both the plot and the noise statistics table
  return(list(plot = p, stats = noise_stats, clean_data = df_proc))
}

df_6 <- df_raw %>%
  filter(word_n_in_sentence == 6)

# Run diagnosis on word 6
diagnostic_results <- diagnose_subjects(df_6, 
                                        value_col = "C3C4", 
                                        baseline_window = c(-100, 0))

# View the plot
print(diagnostic_results$plot)

# View the quantitative noise stats (look for outliers at the top)
print(diagnostic_results$stats, n = 24)

# 1. Define and save the bad subjects list
bad_subjects_C3C4 <- c("07_Y", "08_N", "15_M", "19_L", "21_R", "22_T", "24_A", "31_A")
saveRDS(bad_subjects_C3C4, file = "bad_subjects_C3C4.rds")

# 2. Save the diagnostic plot
ggsave(filename = "figs/diagnostic_plot_C3C4.png", 
       plot = diagnostic_results$plot, 
       width = 12, 
       height = 8,
       dpi = 300, 
       bg = "white")
