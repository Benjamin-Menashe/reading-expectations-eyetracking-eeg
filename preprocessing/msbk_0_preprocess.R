rm(list = ls())
library(readr)
library(dplyr)
library(tidyr)

# setwd("path/to/repo") # Run from repository root


### msRT (200 to 600ms window)

trials_df <- read_csv("sent_ET/Sent_reye_msbk200to600_raw.csv")
trials_df$PID <- trials_df$obs

subj_df <- read_csv("resources/Sent_participant_book.csv")
subj_df <- subj_df %>%
  select(
    date, start_time, PID, list, gender, yob
  )

merged_df <- trials_df %>%
  left_join(subj_df, by = "PID")

merged_df <- merged_df %>%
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

merged_df$block_n <- merged_df$sn
merged_df <- merged_df %>%
  mutate(tnum_block_ID = paste("t_", block_ID, "_", tnum, sep = ""))

words_df <- read.csv("resources/stimuli.csv")

words_df <- words_df %>%
  select(word_ID, word, word_n_in_sentence, word_n_in_block,
         tnum_in_block, tnum_block_ID,
         sentence_ID, sentence, CID, type,
         followUp, question, corrAns, lbl)

full_df <- merged_df %>%
  left_join(words_df, by = "tnum_block_ID")

full_df <- full_df %>%
  mutate(trial_ID = paste(PID, "_", tnum_block_ID, sep = ""))

full_df <- full_df %>%
  mutate(sentence_PID = paste(PID, "_s_", sentence_ID, sep = ""))

full_df$msbkRT <- pmin(full_df$msRT, full_df$bkRT, na.rm = TRUE)
full_df$is_msbk <- ifelse(
  !is.na(full_df$msRT) & full_df$msbkRT == full_df$msRT, "ms",
  ifelse(!is.na(full_df$bkRT) & full_df$msbkRT == full_df$bkRT, "bk", NA)
)
full_df$bkhit <- ifelse(is.na(full_df$bkRT), 0, 1)
full_df$msbkhit <- ifelse(is.na(full_df$msbkRT), 0, 1)

full_df <- full_df %>%
  mutate(
    mir = case_when(
      type %in% c("mir_exp", "mir_unexp") ~ "mirative",
      type %in% c("no_exp", "no_unexp") ~ "neutral"
    ),
    exp = case_when(
      type %in% c("mir_exp", "no_exp") ~ "expected",
      type %in% c("mir_unexp", "no_unexp") ~ "unexpected"
    )
  )

final_df <- full_df %>%
  select(
    date, start_time, time, obsi, PID, gender, yob, list,
    trial_ID, block_ID, block_n, tnum_in_block,
    type, mir, exp, 
    sentence_PID, sentence_ID, sentence, CID, followUp, 
    word_ID, word, word_n_in_block, word_n_in_sentence, gx, pgoodet, 
    msRT, msRTlast, mshit, bkRT, bkhit, msbkRT, msbkhit, is_msbk,
    sacamp, sacvel, sacvig, sacang
  )

final_df <- final_df %>%
  filter(gx != 50) %>%
  arrange(obsi, block_ID, tnum_in_block)

write_excel_csv(final_df, "Sent_ET/Sent_reye_msbk200to600_clean.csv")

## take care of question_df
question_df <- full_df %>%
  filter(gx == 50) %>%
  select(
    date, start_time, time, obsi, PID, gender, yob, list,
    trial_ID, block_ID, block_n, tnum_in_block,
    type, mir, exp, 
    sentence_PID, sentence_ID,
    result, RT
  )

write_excel_csv(
  question_df,
  "Sent_ET/Sent_questions_clean.csv"
)

