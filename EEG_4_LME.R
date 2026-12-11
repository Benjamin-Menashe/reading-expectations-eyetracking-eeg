rm(list = ls())
library(readr)
library(dplyr)
library(lme4)
library(lmerTest)
library(emmeans)
library(ggplot2)
library(ggpubr)
library(car)

# 1. Point Plot with Cousineau-Morey SEs
plot_point_cm <- function(df,
                          dv = "n400_ptp_p2_C3C4", # Updated default DV
                          id = "PID",
                          point_colors = c("#1A434E", "#4DBBD5", "#801111", "#E64B35")) {
  
  k <- length(unique(interaction(df$mir, df$exp)))
  morey <- sqrt(k/(k-1))
  
  subj_means <- df %>%
    group_by(.data[[id]]) %>%
    summarise(subj_mean = mean(.data[[dv]], na.rm = TRUE), .groups = "drop")
  
  grand_mean <- mean(df[[dv]], na.rm = TRUE)
  
  sum_df <- df %>%
    left_join(subj_means, by = id) %>%
    mutate(norm = .data[[dv]] - subj_mean + grand_mean) %>%
    group_by(mir, exp) %>%
    summarise(
      mean = mean(.data[[dv]], na.rm = TRUE),
      se = sd(norm, na.rm = TRUE) / sqrt(n()),
      cm = se * morey,
      .groups = "drop"
    ) %>%
    arrange(mir, exp) %>%
    mutate(x_pos = c(1, 2, 3.5, 4.5))
  
  ggplot(sum_df, aes(x = x_pos, y = mean, fill = factor(x_pos))) +
    geom_errorbar(aes(ymin = mean - cm, ymax = mean + cm), width = 0, linewidth = 1) +
    geom_point(size = 5, shape = 21, color = "black", stroke = 1) +
    scale_fill_manual(values = point_colors) +
    scale_x_continuous(
      expand = 0.1,
      breaks = c(1, 2, 3.5, 4.5),
      labels = c("Neutral\nexpected", "Neutral\nunexpected", "Mirative\nexpected", "Mirative\nunexpected") 
    ) +
    labs(x = NULL, y = expression(paste("N400 amplitude (", mu, "V)"))) +
    theme_pubr(base_size = 14) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(size = 10)
    )
}

# 2. Load Data and Clean Workspace
# setwd("path/to/repo") # Run from repository root
df <- read_csv("Sent_EEG/eeg_trials_processed.csv")

bad_subjects <- readRDS("bad_subjects_C3C4.rds")
df <- df %>% filter(!PID %in% bad_subjects)

# Factor setups and contrasts
df$type <- factor(df$type,
                  levels = c("no_exp", "no_unexp", "mir_exp", "mir_unexp"),
                  labels = c("Neutral\nexpected", "Neutral\nunexpected", "Mirative\nexpected", "Mirative\nunexpected"))

df$mir <- factor(df$mir, levels = c("neutral", "mirative"), labels = c("Neutral", "Mirative"))
df$exp <- factor(df$exp, levels = c("expected", "unexpected"), labels = c("Expected", "Unexpected"))

# Sum coding for main effects analysis
contrasts(df$mir) <- contr.sum(2) / -2
contrasts(df$exp) <- contr.sum(2) / -2
df$PID <- factor(df$PID)

# 3. LME - C3C4

# Target - P2 -----------------------------------------------------------
df_6 <- df %>% 
  filter(word_n_in_sentence == 6) %>%
  filter(!is.na(p2_C3C4)) %>%
  filter(abs(p2_z_C3C4) <= 3.5)

n_trials_6 <- df_6 %>% group_by(type) %>% summarize(n = n())
print(n_trials_6)
print(chisq.test(n_trials_6$n))

mdl_int <- lmer(p2_C3C4 ~ type + scale(block_n) + scale(zipf_frequency) + scale(word_length) + 
                  (1|PID) + (1|CID),                                          
                data = df_6) 
summary(mdl_int)

Anova(mdl_int)

plt_6_point <- plot_point_cm(df_6, dv = "p2_C3C4") + 
  coord_cartesian(ylim = c(-4, 2.5)) + 
  geom_hline(yintercept = 0, color = "black", linetype = "solid") 
print(plt_6_point)

capture.output(
  list(
    "LME Summary" = summary(mdl_int),
    "ANOVA" = Anova(mdl_int)
  ),
  file = "stats/LME_Target_P2_C3C4_Summary.txt"
)

# Target - N400_ptp_P2 -----------------------------------------------------------
df_6 <- df %>% 
  filter(word_n_in_sentence == 6) %>%
  filter(!is.na(n400_ptp_p2_C3C4)) %>%
  filter(abs(n400_ptp_p2_z_C3C4) <= 3.5)

n_trials_6 <- df_6 %>% group_by(type) %>% summarize(n = n())
print(n_trials_6)
print(chisq.test(n_trials_6$n))

mdl_6 <- lmer(n400_ptp_p2_C3C4 ~ mir * exp + scale(block_n) + scale(zipf_frequency) + scale(word_length) + 
                  (1|PID) + (1|CID),                                          
                data = df_6) 
summary(mdl_6)

emm_int_6 <- emmeans(mdl_6, ~ mir * exp)
emm_df_6 <- as.data.frame(emm_int_6) %>% arrange(mir)

plt_6_point <- plot_point_cm(df_6, dv = "n400_ptp_p2_C3C4") + 
  coord_cartesian(ylim = c(-4, 2.5)) + 
  geom_hline(yintercept = 0, color = "black", linetype = "solid") + 
  annotate("text", x = 2.75, y = 1.5, label = "**", size = 6) # Adjusted size for visibility
print(plt_6_point)

ggsave("figs/n400_ptp_P2_point_target_C3C4.png", plot = plt_6_point,
       height = 12, width = 12, units = "cm")

# Save the ggplot object
saveRDS(plt_6_point, file = "figs/N400_ptp_P2_point_target_C3C4.rds")

capture.output(
  list(
    "LME Summary" = summary(mdl_6),
    "EMMeans" = emm_df_6
  ),
  file = "stats/LME_Target_N400_ptp_P2_C3C4_Summary.txt"
)

# Target - N400 -----------------------------------------------------------
df_6 <- df %>% 
  filter(word_n_in_sentence == 6) %>%
  filter(!is.na(n400_C3C4)) %>%
  filter(abs(n400_z_C3C4) <= 3.5)

n_trials_6 <- df_6 %>% group_by(type) %>% summarize(n = n())
print(n_trials_6)
print(chisq.test(n_trials_6$n))

mdl_int <- lmer(n400_C3C4 ~ mir * exp + block_n + 
                  (1|PID) + (1|CID),                                          
                data = df_6) 
summary(mdl_int)

emm_int_6 <- emmeans(mdl_int, ~ mir * exp)
emm_df_6 <- as.data.frame(emm_int_6) %>% arrange(mir)

capture.output(
  list(
    "LME Summary" = summary(mdl_int),
    "EMMeans" = emm_df_6
  ),
  file = "stats/LME_Target_N400_C3C4_Summary.txt"
)

# Target - late -----------------------------------------------------------
df_6 <- df %>% 
  filter(word_n_in_sentence == 6) %>%
  filter(!is.na(late_C3C4)) %>%
  filter(abs(late_z_C3C4) <= 3.5)

n_trials_6 <- df_6 %>% group_by(type) %>% summarize(n = n())
print(n_trials_6)
print(chisq.test(n_trials_6$n))

mdl_int <- lmer(late_C3C4 ~ mir * exp + scale(block_n) + scale(zipf_frequency) + scale(word_length) + 
                  (1|PID) + (1|CID),                                          
                data = df_6,
                control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))) 
summary(mdl_int)

emm_int_6 <- emmeans(mdl_int, ~ mir * exp)
emm_df_6 <- as.data.frame(emm_int_6) %>% arrange(mir)

plt_6_point <- plot_point_cm(df_6, dv = "late_C3C4") + 
  coord_cartesian(ylim = c(-4, 2.5)) + 
  geom_hline(yintercept = 0, color = "black", linetype = "solid") + 
  annotate("text", x = 2.75, y = 1.5, label = "**", size = 6) # Adjusted size for visibility
print(plt_6_point)

ggsave("figs/late_point_target_C3C4.png", plot = plt_6_point,
       height = 12, width = 12, units = "cm")

capture.output(
  list(
    "LME Summary" = summary(mdl_int),
    "EMMeans" = emm_df_6
  ),
  file = "stats/LME_Target_late_C3C4_Summary.txt"
)


# Target + 1 - P2 -----------------------------------------------------------
df_7 <- df %>% 
  filter(word_n_in_sentence == 7) %>%
  filter(!is.na(p2_C3C4)) %>%
  filter(abs(p2_z_C3C4) <= 3.5)

n_trials_7 <- df_7 %>% group_by(type) %>% summarize(n = n())
print(n_trials_7)
print(chisq.test(n_trials_7$n))

mdl_int <- lmer(p2_C3C4 ~ type + scale(block_n) + scale(zipf_frequency) + scale(word_length) + 
                  (1|PID) + (1|CID),                                          
                data = df_7) 
summary(mdl_int)

Anova(mdl_int)

plt_7_point <- plot_point_cm(df_7, dv = "p2_C3C4") + 
  coord_cartesian(ylim = c(-4, 2.5)) + 
  geom_hline(yintercept = 0, color = "black", linetype = "solid") 
print(plt_6_point)

capture.output(
  list(
    "LME Summary" = summary(mdl_int),
    "ANOVA" = Anova(mdl_int)
  ),
  file = "stats/LME_Target+1_P2_C3C4_Summary.txt"
)
 
# Target + 1 - N400_ptp_P2 -----------------------------------------------------------
df_7 <- df %>% 
  filter(word_n_in_sentence == 7) %>%
  filter(!is.na(n400_ptp_p2_C3C4)) %>%
  filter(abs(n400_ptp_p2_z_C3C4) <= 3.5)

n_trials_7 <- df_7 %>% group_by(type) %>% summarize(n = n())
print(n_trials_7)
print(chisq.test(n_trials_7$n))

mdl_7 <- lmer(n400_ptp_p2_C3C4 ~ mir * exp + scale(block_n) + scale(zipf_frequency) + scale(word_length) + 
                  (1|PID) + (1|CID),                                          
                data = df_7) 
summary(mdl_7)

emm_int_7 <- emmeans(mdl_7, ~ mir * exp)
emm_df_7 <- as.data.frame(emm_int_7) %>% arrange(mir)

plt_7_point <- plot_point_cm(df_7, dv = "n400_ptp_p2_C3C4") + 
  coord_cartesian(ylim = c(-4, 2.5)) + 
  geom_hline(yintercept = 0, color = "black", linetype = "solid") 
print(plt_7_point)

ggsave("figs/n400_ptp_P2_point_target+1_C3C4.png", plot = plt_7_point,
       height = 12, width = 12, units = "cm")

# Save the ggplot object
saveRDS(plt_7_point, file = "figs/N400_ptp_P2_point_target+1_C3C4.rds")

capture.output(
  list(
    "LME Summary" = summary(mdl_7),
    "EMMeans" = emm_df_7
  ),
  file = "stats/LME_Target+1_N400_ptp_P2_C3C4_Summary.txt"
)

# Target + 1 - late -----------------------------------------------------------
df_7 <- df %>% 
  filter(word_n_in_sentence == 7) %>%
  filter(!is.na(late_C3C4)) %>%
  filter(abs(late_z_C3C4) <= 3.5)

n_trials_7 <- df_7 %>% group_by(type) %>% summarize(n = n())
print(n_trials_7)
print(chisq.test(n_trials_6$n))

mdl_int <- lmer(late_C3C4 ~ mir * exp + scale(block_n) + scale(zipf_frequency) + scale(word_length) +  
                  (1|PID) + (1|CID),                                          
                data = df_7,
                control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))) 
summary(mdl_int)

emm_int_7 <- emmeans(mdl_int, ~ mir * exp)
emm_df_7 <- as.data.frame(emm_int_7) %>% arrange(mir)

plt_7_point <- plot_point_cm(df_7, dv = "late_C3C4") + 
  coord_cartesian(ylim = c(-4, 2.5)) + 
  geom_hline(yintercept = 0, color = "black", linetype = "solid")
print(plt_7_point)

ggsave("figs/late_point_target+1_C3C4.png", plot = plt_7_point,
       height = 12, width = 12, units = "cm")

capture.output(
  list(
    "LME Summary" = summary(mdl_int),
    "EMMeans" = emm_df_7
  ),
  file = "stats/LME_Target+1_late_C3C4_Summary.txt"
)


# Target + 2 - P2 -----------------------------------------------------------
df_8 <- df %>% 
  filter(word_n_in_sentence == 8) %>%
  filter(!is.na(p2_C3C4)) %>%
  filter(abs(p2_z_C3C4) <= 3.5)

n_trials_8 <- df_8 %>% group_by(type) %>% summarize(n = n())
print(n_trials_8)
print(chisq.test(n_trials_8$n))

mdl_8 <- lmer(p2_C3C4 ~ type + scale(block_n) + scale(zipf_frequency) + scale(word_length) + 
                  (1|PID) + (1|CID),                                          
                data = df_8) 
summary(mdl_8)

Anova(mdl_8)

plt_8_point <- plot_point_cm(df_8, dv = "p2_C3C4") + 
  coord_cartesian(ylim = c(-4, 2.5)) + 
  geom_hline(yintercept = 0, color = "black", linetype = "solid") 
print(plt_8_point)

capture.output(
  list(
    "LME Summary" = summary(mdl_8),
    "ANOVA" = Anova(mdl_8)
  ),
  file = "stats/LME_Target+2_P2_C3C4_Summary.txt"
)

# Target + 2 - N400_ptp_P2 -----------------------------------------------------------
df_8 <- df %>% 
  filter(word_n_in_sentence == 8) %>%
  filter(!is.na(n400_ptp_p2_C3C4)) %>%
  filter(abs(n400_ptp_p2_z_C3C4) <= 3.5)

n_trials_8 <- df_8 %>% group_by(type) %>% summarize(n = n())
print(n_trials_8)
print(chisq.test(n_trials_8$n))

mdl_8 <- lmer(n400_ptp_p2_C3C4 ~ mir * exp + scale(block_n) + scale(zipf_frequency) + scale(word_length) + 
                (1|PID) + (1|CID),                                          
              data = df_8) 
summary(mdl_8)

emm_int_8 <- emmeans(mdl_8, ~ mir * exp)
emm_df_8 <- as.data.frame(emm_int_8) %>% arrange(mir)

plt_8_point <- plot_point_cm(df_8, dv = "n400_ptp_p2_C3C4") + 
  coord_cartesian(ylim = c(-4, 2.5)) + 
  geom_hline(yintercept = 0, color = "black", linetype = "solid") 
print(plt_8_point)

ggsave("figs/n400_ptp_P2_point_target+2_C3C4.png", plot = plt_8_point,
       height = 12, width = 12, units = "cm")

# Save the ggplot object
saveRDS(plt_8_point, file = "figs/N400_ptp_P2_point_target+2_C3C4.rds")

capture.output(
  list(
    "LME Summary" = summary(mdl_8),
    "EMMeans" = emm_df_8
  ),
  file = "stats/LME_Target+2_N400_ptp_P2_C3C4_Summary.txt"
)

# Target + 2 - late -----------------------------------------------------------
df_8 <- df %>% 
  filter(word_n_in_sentence == 8) %>%
  filter(!is.na(late_C3C4)) %>%
  filter(abs(late_z_C3C4) <= 3.5)

n_trials_8 <- df_8 %>% group_by(type) %>% summarize(n = n())
print(n_trials_8)
print(chisq.test(n_trials_6$n))

mdl_int <- lmer(late_C3C4 ~ mir * exp + scale(block_n) + scale(zipf_frequency) + scale(word_length) + 
                  (1|PID) + (1|CID),                                          
                data = df_8,
                control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))) 
summary(mdl_int)

emm_int_8 <- emmeans(mdl_int, ~ mir * exp)
emm_df_8 <- as.data.frame(emm_int_8) %>% arrange(mir)

plt_8_point <- plot_point_cm(df_8, dv = "late_C3C4") + 
  coord_cartesian(ylim = c(-4, 2.5)) + 
  geom_hline(yintercept = 0, color = "black", linetype = "solid")
print(plt_8_point)

ggsave("figs/late_point_target+2_C3C4.png", plot = plt_8_point,
       height = 12, width = 12, units = "cm")

capture.output(
  list(
    "LME Summary" = summary(mdl_int),
    "EMMeans" = emm_df_8
  ),
  file = "stats/LME_Target+2_late_C3C4_Summary.txt"
)


### Fz

# Target - late -----------------------------------------------------------
df_6 <- df %>% 
  filter(word_n_in_sentence == 6) %>%
  filter(!is.na(late_Fz)) %>%
  filter(abs(late_z_Fz) <= 3.5)

n_trials_6 <- df_6 %>% group_by(type) %>% summarize(n = n())
print(n_trials_6)
print(chisq.test(n_trials_6$n))

mdl_int <- lmer(late_Fz ~ mir * exp + scale(block_n) + scale(zipf_frequency) + scale(word_length) +  
                  (1|PID) + (1|CID),                                          
                data = df_6,
                control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))) 
summary(mdl_int)

emm_int_6 <- emmeans(mdl_int, ~ mir * exp)
emm_df_6 <- as.data.frame(emm_int_6) %>% arrange(mir)

plt_6_point <- plot_point_cm(df_6, dv = "late_Fz") + 
  coord_cartesian(ylim = c(-4, 2.5)) + 
  geom_hline(yintercept = 0, color = "black", linetype = "solid")
print(plt_6_point)

ggsave("figs/late_point_target_Fz.png", plot = plt_6_point,
       height = 12, width = 12, units = "cm")

capture.output(
  list(
    "LME Summary" = summary(mdl_int),
    "EMMeans" = emm_df_6
  ),
  file = "stats/LME_Target_late_Fz_Summary.txt"
)


# Target + 1 - late -----------------------------------------------------------
df_7 <- df %>% 
  filter(word_n_in_sentence == 7) %>%
  filter(!is.na(late_Fz)) %>%
  filter(abs(late_z_Fz) <= 3.5)

n_trials_7 <- df_7 %>% group_by(type) %>% summarize(n = n())
print(n_trials_7)
print(chisq.test(n_trials_7$n))

mdl_int <- lmer(late_Fz ~ mir * exp + scale(block_n) + scale(zipf_frequency) + scale(word_length) + 
                  (1|PID) + (1|CID),                                          
                data = df_7,
                control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))) 
summary(mdl_int)

emm_int_6 <- emmeans(mdl_int, ~ mir * exp)
emm_df_6 <- as.data.frame(emm_int_6) %>% arrange(mir)

plt_7_point <- plot_point_cm(df_7, dv = "late_Fz") + 
  coord_cartesian(ylim = c(-4, 2.5)) + 
  geom_hline(yintercept = 0, color = "black", linetype = "solid") 
print(plt_7_point)

ggsave("figs/late_point_target+1_Fz.png", plot = plt_7_point,
       height = 12, width = 12, units = "cm")

capture.output(
  list(
    "LME Summary" = summary(mdl_int),
    "EMMeans" = emm_df_6
  ),
  file = "stats/LME_Target+1_late_Fz_Summary.txt"
)


# Target + 2  - late -----------------------------------------------------------
df_8 <- df %>% 
  filter(word_n_in_sentence == 8) %>%
  filter(!is.na(late_Fz)) %>%
  filter(abs(late_z_Fz) <= 3.5)

n_trials_8 <- df_8 %>% group_by(type) %>% summarize(n = n())
print(n_trials_8)
print(chisq.test(n_trials_8$n))

mdl_int <- lmer(late_Fz ~ mir * exp + scale(block_n) + scale(zipf_frequency) + scale(word_length) + 
                  (1|PID) + (1|CID),                                          
                data = df_8,
                control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))) 
summary(mdl_int)

emm_int_6 <- emmeans(mdl_int, ~ mir * exp)
emm_df_6 <- as.data.frame(emm_int_6) %>% arrange(mir)

plt_8_point <- plot_point_cm(df_8, dv = "late_Fz") + 
  coord_cartesian(ylim = c(-4, 2.5)) + 
  geom_hline(yintercept = 0, color = "black", linetype = "solid") 
print(plt_8_point)

ggsave("figs/late_point_target+2_Fz.png", plot = plt_8_point,
       height = 12, width = 12, units = "cm")

capture.output(
  list(
    "LME Summary" = summary(mdl_int),
    "EMMeans" = emm_df_6
  ),
  file = "stats/LME_Target+2_late_Fz_Summary.txt"
)

### Fp1

# Target - late -----------------------------------------------------------
df_6 <- df %>% 
  filter(word_n_in_sentence == 6) %>%
  filter(!is.na(late_Fp1)) %>%
  filter(abs(late_z_Fp1) <= 3.5)

n_trials_6 <- df_6 %>% group_by(type) %>% summarize(n = n())
print(n_trials_6)
print(chisq.test(n_trials_6$n))

mdl_int <- lmer(late_Fp1 ~ mir * exp + scale(block_n) + scale(zipf_frequency) + scale(word_length) +  
                  (1|PID) + (1|CID),                                          
                data = df_6,
                control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))) 
summary(mdl_int)

emm_int_6 <- emmeans(mdl_int, ~ mir * exp)
emm_df_6 <- as.data.frame(emm_int_6) %>% arrange(mir)

plt_6_point <- plot_point_cm(df_6, dv = "late_Fp1") + 
  coord_cartesian(ylim = c(-4, 2.5)) + 
  geom_hline(yintercept = 0, color = "black", linetype = "solid")
print(plt_6_point)

ggsave("figs/late_point_target_Fp1.png", plot = plt_6_point,
       height = 12, width = 12, units = "cm")

capture.output(
  list(
    "LME Summary" = summary(mdl_int),
    "EMMeans" = emm_df_6
  ),
  file = "stats/LME_Target_late_Fp1_Summary.txt"
)


# Target + 1 - late -----------------------------------------------------------
df_7 <- df %>% 
  filter(word_n_in_sentence == 7) %>%
  filter(!is.na(late_Fp1)) %>%
  filter(abs(late_z_Fp1) <= 3.5)

n_trials_7 <- df_7 %>% group_by(type) %>% summarize(n = n())
print(n_trials_7)
print(chisq.test(n_trials_7$n))

mdl_int <- lmer(late_Fp1 ~ mir * exp + scale(block_n) + scale(zipf_frequency) + scale(word_length) +  
                  (1|PID) + (1|CID),                                          
                data = df_7,
                control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))) 
summary(mdl_int)

emm_int_6 <- emmeans(mdl_int, ~ mir * exp)
emm_df_6 <- as.data.frame(emm_int_6) %>% arrange(mir)

plt_7_point <- plot_point_cm(df_7, dv = "late_Fp1") + 
  coord_cartesian(ylim = c(-4, 2.5)) + 
  geom_hline(yintercept = 0, color = "black", linetype = "solid") 
print(plt_7_point)

ggsave("figs/late_point_target+1_Fp1.png", plot = plt_7_point,
       height = 12, width = 12, units = "cm")

capture.output(
  list(
    "LME Summary" = summary(mdl_int),
    "EMMeans" = emm_df_6
  ),
  file = "stats/LME_Target+1_late_Fp1_Summary.txt"
)


# Target + 2  - late -----------------------------------------------------------
df_8 <- df %>% 
  filter(word_n_in_sentence == 8) %>%
  filter(!is.na(late_Fp1)) %>%
  filter(abs(late_z_Fp1) <= 3.5)

n_trials_8 <- df_8 %>% group_by(type) %>% summarize(n = n())
print(n_trials_8)
print(chisq.test(n_trials_8$n))

mdl_int <- lmer(late_Fp1 ~ mir * exp + scale(block_n) + scale(zipf_frequency) + scale(word_length) + 
                  (1|PID) + (1|CID),                                          
                data = df_8,
                control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))) 
summary(mdl_int)

emm_int_6 <- emmeans(mdl_int, ~ mir * exp)
emm_df_6 <- as.data.frame(emm_int_6) %>% arrange(mir)

plt_8_point <- plot_point_cm(df_8, dv = "late_Fp1") + 
  coord_cartesian(ylim = c(-4, 2.5)) + 
  geom_hline(yintercept = 0, color = "black", linetype = "solid") 
print(plt_6_point)

ggsave("figs/late_point_target+2_Fp1.png", plot = plt_8_point,
       height = 12, width = 12, units = "cm")

capture.output(
  list(
    "LME Summary" = summary(mdl_int),
    "EMMeans" = emm_df_6
  ),
  file = "stats/LME_Target+2_late_Fp1_Summary.txt"
)

