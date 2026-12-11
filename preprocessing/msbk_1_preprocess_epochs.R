rm(list = ls())
library(readr)
library(dplyr)
library(tidyr)

# setwd("path/to/repo") # Run from repository root

### ms

df_raw <- read_csv("Sent_ET/Sent_reye_msbkEpoch_raw.csv") %>%
  filter(!type %in% c("filler", "question"))

df<- df_raw

df$PID <- substr(df$PID, 1, 4)
df$exp <- df$sn_n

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

df <- df %>%
  mutate(trial_ID = paste(PID, "t", block_ID, trial_n, sep = "_"))

df$ms_imp <- df$ms
df$ms_imp[is.na(df$ms_imp)] <- 0
df$bk_imp <- df$bk
df$bk_imp[is.na(df$bk_imp)] <- 0


df_map <- read.csv("Sent_ET/msbk_leye_trials_processed.csv") %>%
  select(trial_ID, word_n_in_sentence)
df <- df %>%
  left_join(df_map, by = "trial_ID")


df <- df %>%
  select(
    PID, trial_ID, word_n_in_sentence, type, time_ms, ms, ms_imp, bk, bk_imp
  )


write.csv(df, "Sent_ET/Sent_reye_msbkEpoch_clean.csv", row.names=FALSE)
