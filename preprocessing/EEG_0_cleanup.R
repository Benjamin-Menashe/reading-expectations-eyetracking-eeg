rm(list = ls())
library(readr)
library(dplyr)
library(tidyr)

# setwd("path/to/repo") # Run from repository root

df <- read_csv("Sent_EEG/Sent_EEG_Epoch_0to800ms_raw.csv") %>%
  filter(!type %in% c("filler", "question"))

df$PID <- substr(df$obs, 1, 4)
df <- df %>%
  mutate(
    PID = factor(
      case_when(
        PID == "A_03" ~ "03_A",
        PID == "M_04" ~ "04_M",
        PID == "Y_07" ~ "07_Y",
        PID == "N_08" ~ "08_N",
        PID == "G_09" ~ "09_G",
        PID == "T_10" ~ "10_T",
        PID == "L_11" ~ "11_L",
        TRUE ~ PID
      )
    )
  )


df$exp <- df$sn
df <- df %>%
  mutate(
    block_ID = factor(
      case_when(
        exp == "benji_exp_listA_block1" ~ "1",
        exp == "benji_exp_listA_block2" ~ "2",
        exp == "benji_exp_listA_block3" ~ "3",
        exp == "benji_exp_listA_block4" ~ "4",
        exp == "benji_exp_listA_block5" ~ "5",
        exp == "benji_exp_listA_block6" ~ "6",
      )
    )
  )

df$trial_n <- df$eind

df <- df %>%
  mutate(trial_ID = paste(PID, "t", block_ID, trial_n, sep = "_"))

df_map <- read.csv("Sent_ET/msbk_leye_trials_processed.csv") %>%
  select(trial_ID, word_n_in_sentence, CID)
df <- df %>%
  left_join(df_map, by = "trial_ID")

df_clean <- df %>%
  select(
    PID, trial_ID, word_n_in_sentence, type, CID, time_ms, Fp1, Fz, C3, Cz, C4, Pz, O1, O2 
  )

df_clean <- df_clean %>%
  mutate(C3C4 = rowMeans(across(c(C3, C4)), na.rm = TRUE))

write_csv(df_clean, "Sent_EEG/eeg_epochs_processed.zip")
