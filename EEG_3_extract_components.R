rm(list = ls())
library(readr)
library(dplyr)
library(tidyr)
library(tidyverse)

# setwd("path/to/repo") # Run from repository root

# 1. Load Data and Filter
df_raw <- read_csv("Sent_EEG/eeg_epochs_processed.zip")

bad_subjects <- readRDS("bad_subjects_C3C4.rds")
df <- df_raw %>% filter(!PID %in% bad_subjects)

# 2. Global Baseline Correction
baseline_range <- c(-100, 0)

df_proc <- df %>%
  rename(val = C3C4) %>%
  group_by(PID, trial_ID) %>%
  mutate(
    bl_val = mean(val[time_ms >= baseline_range[1] & time_ms <= baseline_range[2]], na.rm = TRUE),
    val_fixed = val - bl_val
  ) %>%
  ungroup()

# 3. Extraction Function (No point-wise rejection)
extract_fixed_window_mean <- function(data, window, min_density = 0.75) { 
  data %>%
    filter(time_ms >= window[1] & time_ms <= window[2]) %>%
    group_by(trial_ID) %>%
    summarise(
      mean_amp = mean(val_fixed, na.rm = TRUE),
      density = sum(!is.na(val_fixed)) / n(),
      .groups = "drop"
    ) %>%
    filter(density >= min_density) %>%
    select(trial_ID, mean_amp)
}

# 4. Extract Components
p2_fixed <- extract_fixed_window_mean(df_proc, window = c(200, 250)) %>% rename(p2_C3C4 = mean_amp)
n400_fixed <- extract_fixed_window_mean(df_proc, window = c(350, 450)) %>% rename(n400_C3C4 = mean_amp)
late_fixed <- extract_fixed_window_mean(df_proc, window = c(500, 800)) %>% rename(late_C3C4 = mean_amp)

# 5. Merge with Trial Data
df_trials <- read_csv("Sent_ET/msbk_leye_trials_processed.csv") %>%
  filter(!type %in% c("filler", "question")) %>%
  filter(!is.na(word_n_in_sentence))

df_trials <- df_trials %>%
  left_join(p2_fixed, by = "trial_ID") %>%
  left_join(n400_fixed, by = "trial_ID") %>%
  left_join(late_fixed, by = "trial_ID")

# 6. Calculate PtP and Z-Score (per PID AND type, for outlier removal)
df_trials <- df_trials %>%
  mutate(
    n400_ptp_p2_C3C4 = n400_C3C4 - p2_C3C4,
    late_ptp_p2_C3C4 = late_C3C4 - p2_C3C4,
    late_ptp_n400_C3C4 = late_C3C4 - n400_C3C4
  ) %>%
  group_by(PID, type) %>%
  mutate(
    p2_z_C3C4 = as.numeric(scale(p2_C3C4)),
    n400_z_C3C4 = as.numeric(scale(n400_C3C4)),
    late_z_C3C4 = as.numeric(scale(late_C3C4)),
    n400_ptp_p2_z_C3C4 = as.numeric(scale(n400_ptp_p2_C3C4)),
    late_ptp_p2_z_C3C4 = as.numeric(scale(late_ptp_p2_C3C4)),
    late_ptp_n400_z_C3C4 = as.numeric(scale(late_ptp_n400_C3C4))
  ) %>%
  ungroup()

# 7. Save Dataset
write_excel_csv(df_trials, "Sent_EEG/eeg_trials_processed.csv")

### Fz

df_proc <- df %>%
  rename(val = Fz) %>%
  group_by(PID, trial_ID) %>%
  mutate(
    bl_val = mean(val[time_ms >= baseline_range[1] & time_ms <= baseline_range[2]], na.rm = TRUE),
    val_fixed = val - bl_val
  ) %>%
  ungroup()

# 3. Extraction Function (No point-wise rejection)
extract_fixed_window_mean <- function(data, window, min_density = 0.75) { 
  data %>%
    filter(time_ms >= window[1] & time_ms <= window[2]) %>%
    group_by(trial_ID) %>%
    summarise(
      mean_amp = mean(val_fixed, na.rm = TRUE),
      density = sum(!is.na(val_fixed)) / n(),
      .groups = "drop"
    ) %>%
    filter(density >= min_density) %>%
    select(trial_ID, mean_amp)
}

# 4. Extract Components
late_fixed <- extract_fixed_window_mean(df_proc, window = c(500, 800)) %>% rename(late_Fz = mean_amp)

df_trials <- df_trials %>%
  left_join(late_fixed, by = "trial_ID")

# 6. Calculate PtP and Z-Score (per PID AND type, for outlier removal)
df_trials <- df_trials %>%
  group_by(PID, type) %>%
  mutate(
    late_z_Fz = as.numeric(scale(late_Fz))
  ) %>%
  ungroup()

### Fp1

df_proc <- df %>%
  rename(val = Fp1) %>%
  group_by(PID, trial_ID) %>%
  mutate(
    bl_val = mean(val[time_ms >= baseline_range[1] & time_ms <= baseline_range[2]], na.rm = TRUE),
    val_fixed = val - bl_val
  ) %>%
  ungroup()

# 3. Extraction Function (No point-wise rejection)
extract_fixed_window_mean <- function(data, window, min_density = 0.75) { 
  data %>%
    filter(time_ms >= window[1] & time_ms <= window[2]) %>%
    group_by(trial_ID) %>%
    summarise(
      mean_amp = mean(val_fixed, na.rm = TRUE),
      density = sum(!is.na(val_fixed)) / n(),
      .groups = "drop"
    ) %>%
    filter(density >= min_density) %>%
    select(trial_ID, mean_amp)
}

# 4. Extract Components
late_fixed <- extract_fixed_window_mean(df_proc, window = c(500, 800)) %>% rename(late_Fp1 = mean_amp)

df_trials <- df_trials %>%
  left_join(late_fixed, by = "trial_ID")

# 6. Calculate PtP and Z-Score (per PID AND type, for outlier removal)
df_trials <- df_trials %>%
  group_by(PID, type) %>%
  mutate(
    late_z_Fp1 = as.numeric(scale(late_Fp1))
  ) %>%
  ungroup()

# 7. Save Dataset
write_excel_csv(df_trials, "Sent_EEG/eeg_trials_processed.csv")

