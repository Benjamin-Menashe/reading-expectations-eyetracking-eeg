rm(list = ls())
library(readr)
library(dplyr)
library(lme4)
library(lmerTest)
library(emmeans)
library(ggplot2)
library(ggpubr)
library(car)
library(glue)

plot_interaction_cm <- function(df,
                                dv = "msbkRT",
                                id = "PID",
                                point_colors = c("#1A434E", "#4DBBD5", "#801111", "#E64B35"),
                                linetypes = c("solid", "solid")) {
  
  # number of within conditions
  k <- length(unique(interaction(df$mir, df$exp)))
  morey <- sqrt(k/(k-1))
  
  # subject means
  subj_means <- df %>%
    group_by(.data[[id]]) %>%
    summarise(subj_mean = mean(.data[[dv]], na.rm = TRUE))
  
  grand_mean <- mean(df[[dv]], na.rm = TRUE)
  
  df_norm <- df %>%
    left_join(subj_means, by = id) %>%
    mutate(norm = .data[[dv]] - subj_mean + grand_mean)
  
  # CM summary
  sum_df <- df_norm %>%
    group_by(mir, exp) %>%
    summarise(
      mean = mean(.data[[dv]], na.rm = TRUE),
      se = sd(norm, na.rm = TRUE) / sqrt(n()),
      cm = se * morey,
      .groups = "drop"
    )
  
  ggplot(sum_df,
         aes(x = mir,
             y = mean,
             group = exp,
             linetype = exp)) +
    geom_line(linewidth = 1, position = position_dodge(width = 0.2)) +
    geom_errorbar(aes(ymin = mean - cm, ymax = mean + cm),
                  width = 0,
                  linewidth = 1,
                  linetype = "solid",
                  position = position_dodge(width = 0.2)) +
    geom_point(fill = point_colors,
               size = 5,
               shape = 21,
               color = "black",
               stroke = 1,
               position = position_dodge(width = 0.2)) +
    scale_linetype_manual(values = linetypes) +
    scale_fill_manual(values = point_colors) +
    labs(x = NULL,
         y = "OMI duration (ms)",
         linetype = NULL) +
    theme_pubr(base_size = 14)
}


plot_bar_cm <- function(df,
                        dv = "msbkRT",
                        id = "PID",
                        point_colors = c("#1A434E", "#4DBBD5", "#801111", "#E64B35")) {
  
  # 1. Normalization & Summary Statistics
  k <- length(unique(interaction(df$mir, df$exp)))
  morey <- sqrt(k/(k-1))
  
  subj_means <- df %>%
    group_by(.data[[id]]) %>%
    summarise(subj_mean = mean(.data[[dv]], na.rm = TRUE), .groups = "drop")
  
  grand_mean <- mean(df[[dv]], na.rm = TRUE)
  
  sum_df <- df %>%
    left_join(subj_means, by = id) %>%
    mutate(norm = .data[[dv]] - subj_mean + grand_mean) %>%
    group_by(mir, exp) %>% # Group by your 2x2 factors
    summarise(
      mean = mean(.data[[dv]], na.rm = TRUE),
      se = sd(norm, na.rm = TRUE) / sqrt(n()),
      cm = se * morey,
      .groups = "drop"
    ) %>%
    # 2. Assign the specific continuous positions
    arrange(mir, exp) %>%
    mutate(x_pos = c(1, 2, 3.5, 4.5))
  
  # 3. Plotting
  ggplot(sum_df, aes(x = x_pos, y = mean, fill = factor(x_pos))) +
    geom_col(width = 0.8, color = "black", linewidth = 1) +
    geom_errorbar(aes(ymin = mean - cm, ymax = mean + cm),
                  width = 0, linewidth = 1) +
    scale_fill_manual(values = point_colors) +
    # 4. Customizing the Axis
    scale_x_continuous(
      expand = 0.1,
      breaks = c(1, 2, 3.5, 4.5),
      labels = c("Neutral\nExpected", "Neutral\nUnexpected", "Mirative\nExpected", "Mirative\nUnexpected") 
    ) +
    labs(x = NULL, y = "OMI duration (ms)") +
    theme_pubr(base_size = 14) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(size = 10)
    )
}


# load data ---------------------------------------------------------------

# setwd("path/to/repo") # Run from repository root

df_raw <- read_csv("Sent_ET/msbk_leye_trials_processed.csv")
df_raw <- df_raw %>%
  filter(type != "filler")

df <- df_raw %>%
  mutate(type = factor(df_raw$type,
                       levels = c("no_exp", "no_unexp", "mir_exp", "mir_unexp"),
                       labels = c("Neutral\nexpected", "Neutral\nunexpected", "Mirative\nexpected", "Mirative\nunexpected")))

df$mir <- factor(df$mir, levels = c("neutral", "mirative"), labels = c("Neutral", "Mirative"))
df$exp <- factor(df$exp, levels = c("expected", "unexpected"), labels = c("Expected", "Unexpected"))

contrasts(df$mir) <- contr.sum(2) / -2
contrasts(df$exp) <- contr.sum(2) / -2

df <- df %>% filter(!is.na(msbkRT))



# Target ------------------------------------------------------------------

df_6 <- df %>% filter(word_n_in_sentence == 6)
subj <- df_6 %>% group_by(PID, type) %>% summarize(n = sum(msbkhit))

df_6 <- df_6 %>% filter(!PID %in% c("04_M", "32_L"))

n_trials_6 <- df_6 %>% group_by(type) %>% summarize(n = n())
chisq.test(n_trials_6$n)

mdl_6 <- lmer(msbkRT ~ mir*exp + scale(block_n) + scale(word_length) + scale(zipf_frequency) +
                (1|PID) + (1|CID),
              data = df_6, REML = FALSE)
summary(mdl_6)

emm_6 <- emmeans(mdl_6, ~ exp | mir, lmer.df = "satterthwaite")
pairs(emm_6, adjust = "none")

emm_int_6 <- emmeans(mdl_6, ~ mir * exp)
emm_df_6 <- as.data.frame(emm_int_6) %>% arrange(mir)

plt_6 <- plot_bar_cm(df_6) + coord_cartesian(ylim = c(330, 380)) # + 
  # annotate("text", x = 2.75, y = 376, label = "**", size = 6)
plt_6

ggsave("figs/msbkRT_bar_target_clean.png", plot = plt_6,
       height = 12, width = 12, units = "cm")

capture.output(
  list(
    "LME Summary" = summary(mdl_6),
    "EMMeans" = emm_df_6
  ),
  file = "stats/LME_Target_msbk_Summary.txt"
)

# Target + 1 ------------------------------------------------------------------

df_7 <- df %>% filter(word_n_in_sentence == 7) %>%
  filter(!PID %in% c("04_M", "32_L"))

n_trials_7 <- df_7 %>% group_by(type) %>% summarize(n = n())
chisq.test(n_trials_7$n)

mdl_7 <- lmer(msbkRT ~ mir*exp + scale(block_n) + scale(word_length) + scale(zipf_frequency) +
                (1|PID) + (1|CID),
              data = df_7, REML = FALSE)
summary(mdl_7)

emm_7 <- emmeans(mdl_7, ~ exp | mir, lmer.df = "satterthwaite")
pairs(emm_7, adjust = "none")

emm_int_7 <- emmeans(mdl_7, ~ mir * exp)
emm_df_7 <- as.data.frame(emm_int_7) %>% arrange(mir)

plt_7 <- plot_bar_cm(df_7) + coord_cartesian(ylim = c(330, 380)) # + 
  # annotate("text", x = 2.75, y = 376, label = "* interaction", size = 6)
plt_7

ggsave("figs/msbkRT_bar_t+1_clean.png", plot = plt_7,
       height = 12, width = 12, units = "cm")

capture.output(
  list(
    "LME Summary" = summary(mdl_7),
    "EMMeans" = emm_df_7
  ),
  file = "stats/LME_Target+1_msbk_Summary.txt"
)


# Time ------------------------------------------------------------------

df_67 <- df_6 %>% rbind(df_7)

mdl_67 <- lmer(msbkRT ~ word_n_in_sentence*type + block_n +
                 (1|PID) + (1|CID) + (1|sentence_PID),
               data = df_67, REML = TRUE)
summary(mdl_67)

slopes <- emtrends(mdl_67, ~ type, var = "word_n_in_sentence",
                   pbkrtest.limit = 323, mode = "satterthwaite")
slopes
pairs(slopes, adjust = "none")
con_slopes <- contrast(slopes, method = "del.eff", adjust = "none")
con_slopes

capture.output(
  list(
    "LME Summary" = summary(mdl_67),
    "EMMeans" = slopes,
    "Contrasts" = con_slopes
  ),
  file = "stats/LME_combined_msbk_Summary.txt"
)

## plot
means_df <- as.data.frame(emmeans(mdl_67, ~ word_n_in_sentence * type, 
                                  at = list(time = c(min(df_67$word_n_in_sentence),
                                                     max(df_67$word_n_in_sentence))))) # %>%
# subset(type != "Mirative\nexpected")

n_conditions <- length(unique(df_67$word_n_in_sentence)) * length(unique(df_67$word_n_in_sentence))

cm_df <- df_67 %>%
  # Step 1: Normalize by participant
  group_by(PID) %>%
  mutate(y_mean_PID = mean(msbkRT, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(y_norm = msbkRT - y_mean_PID + mean(msbkRT, na.rm = TRUE)) %>%
  
  # Step 2: Calculate Mean and SE per cell on normalized data
  group_by(word_n_in_sentence, type) %>%
  summarise(
    mean_y = mean(msbkRT), # Plot the actual raw mean
    sd_norm = sd(y_norm),
    n = n(),
    .groups = 'drop'
  ) %>%
  
  # Step 3: Apply the Morey correction factor
  mutate(
    se_cm = (sd_norm / sqrt(n)) * sqrt(n_conditions / (n_conditions - 1))
  )

time_plt <- ggplot(cm_df,
                   aes(x = word_n_in_sentence, y = mean_y, color = type, fill = type)) +
  #geom_errorbar(aes(ymin = mean_y - se_cm, ymax = mean_y + se_cm),
  #              width = 0, linewidth = 1) + 
  geom_ribbon(aes(ymin = mean_y - se_cm, ymax = mean_y + se_cm),
              alpha = 0.2, color = NA) + 
  scale_fill_manual(values = c("grey", "grey", "grey", "grey"),
                    labels = c("Neutral\nExpected", "Neutral\nUnexpected", "Mirative\nExpected", "Mirative\nUnexpected")) + 
  geom_line(linewidth = 1) +   geom_point(shape = 16, size = 3) + 
  scale_color_manual(values = c("#1A434E", "#4DBBD5","#801111", "#E64B35"),
                     labels = c("Neutral\nExpected", "Neutral\nUnexpected", "Mirative\nExpected", "Mirative\nUnexpected")) + 
  scale_x_continuous(breaks = c(6,7), labels = c("Target", "T + 1"), limits = c(5.7, 7.3)) + 
  labs(color = NULL, fill = NULL, x = NULL, y = "OMI duration (ms)") + 
  theme_pubr(base_size = 14) + 
  theme(
    legend.text = element_text(size = 10),
    legend.position = "top",
    legend.justification = "left",
    legend.location = "plot"
  ) + 
  coord_cartesian(ylim = c(330, 380)) # + 
  # annotate("text", x = 6.5, y = 376, label = "*", size = 6)
time_plt

ggsave("figs/msbkRT_time2_clean.png", plot = time_plt,
       height = 14, width = 12, units = "cm")


### combine plots
plt_6 <- plt_6 + ggtitle("At Target")
plt_7 <- plt_7 + ggtitle("At T + 1")

plot_6_7_67 <- ggarrange(plt_6, plt_7, time_plt,
                         align = "h", ncol = 3, labels = c("A","B","C"))
plot_6_7_67
ggsave("figs/msbkRT_fig1_clean.png", plot = plot_6_7_67,
       height = 13.6, width = 34, units = "cm")


# Target - 1 ------------------------------------------------------------------

df_5 <- df %>% filter(word_n_in_sentence == 5) %>% filter(!PID %in% c("04_M", "32_L"))

mdl_5 <- lmer(msbkRT ~ mir*exp + (1|PID) + (1|CID),
              data = df_5, REML = TRUE)
summary(mdl_5)

emm_5 <- emmeans(mdl_5, ~ exp | mir, lmer.df = "satterthwaite")
pairs(emm_5, adjust = "none")

# get estimated marginal means
emm_int_5 <- emmeans(mdl_5, ~ mir * exp)
emm_df_5 <- as.data.frame(emm_int_5) %>% arrange(mir)

plt_5 <- plot_bar_cm(df_5) + coord_cartesian(ylim = c(330, 380))
plt_5

ggsave("figs/msbkRT_bar_t-1.png", plot = plt_5,
       height = 12, width = 12, units = "cm")

capture.output(
  list(
    "LME Summary" = summary(mdl_5),
    "EMMeans" = emm_int_5
  ),
  file = "stats/LME_Target-1_msbk_Summary.txt"
)


# Target + 2 ------------------------------------------------------------------

df_8 <- df %>% filter(word_n_in_sentence == 8) %>%
  filter(!PID %in% c("04_M", "32_L"))

n_trials_8 <- df_8 %>% group_by(type) %>% summarize(n = n())
chisq.test(n_trials_8$n)

mdl_8 <- lmer(msbkRT ~ mir*exp + scale(block_n) + scale(word_length) + scale(zipf_frequency) +
                (1|PID) + (1|CID),
              data = df_8, REML = FALSE)
summary(mdl_8)

emm_8 <- emmeans(mdl_8, ~ exp | mir, lmer.df = "satterthwaite")
pairs(emm_8, adjust = "none")

emm_int_8 <- emmeans(mdl_8, ~ mir * exp)
emm_df_8 <- as.data.frame(emm_int_8) %>% arrange(mir)

plt_8 <- plot_bar_cm(df_8) + coord_cartesian(ylim = c(330, 380))
plt_8

ggsave("figs/msbkRT_bar_t+2.png", plot = plt_8,
       height = 12, width = 12, units = "cm")

capture.output(
  list(
    "LME Summary" = summary(mdl_8),
    "EMMeans" = emm_df_8
  ),
  file = "stats/LME_Target+2_msbk_Summary.txt"
)

