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

plot_raster <- function(df, value_col, type_colors) {
  ggplot(df, aes(y = type,
                 x = {{ value_col }},
                 fill = type,
                 shape = is_msbk)) +
    geom_point(size = 3, color = "white") +
    labs(y = NULL, x = "Time (ms)", shape = NULL, fill = NULL) + 
    scale_fill_manual(values = type_colors) + 
    scale_shape_manual(values = c(22, 23)) +
    scale_x_continuous(breaks = seq(200,600,by=100)) + 
    scale_y_discrete(limits = rev(levels(df$type))) + 
    guides(fill = "none",
           shape = guide_legend(
      override.aes = list(fill = "black", color = "black"))) +
    theme_pubr(base_size = 14) +
    theme(
      legend.position = "bottom",
      axis.text.y = element_text(size = 10),
      legend.text = element_text(size = 10),
      legend.margin = margin(t = 0),
      plot.margin = margin(r = 2, l = 2, b = 2)
    )
}

# colors
type_colors <- c("#1A434E", "#4DBBD5", "#801111", "#E64B35")

# load data ---------------------------------------------------------------

# setwd("path/to/repo") # Run from repository root

df_raw <- read_csv("Sent_ET/msbk_leye_epochs_processed.zip")
df_raw <- df_raw %>%
  filter(type != "filler")

df <- df_raw %>%
  mutate(type = factor(df_raw$type,
                       levels = c("no_exp", "no_unexp", "mir_exp", "mir_unexp"),
                       labels = c("Neutral\nexpected", "Neutral\nunexpected", "Mirative\nexpected", "Mirative\nunexpected"))) %>%
  mutate(is_msbk = factor(is_msbk, levels = c("ms", "bk"), labels = c("Microsaccade", "Blink")))

df <- df %>% filter(!is.na(msbkRT)) %>%
  filter(word_n_in_sentence == 6)

subjs <- df %>% group_by(PID) %>% summarize(n = sum(msbkhit))

df_1 <- df %>% filter(PID == "21_R")

plt_r <- plot_raster(df_1, msbkRT, type_colors)
plt_r

ggsave("figs/msbkRT_raster_example.png",
       height = 7.5, width = 10, units = "cm")

# best raster -----------------------

df_raw <- read_csv("Sent_ET/msbk_leye_epochs_processed.zip")
df_raw <- df_raw %>%
  filter(PID == "21_R") %>%
  filter(word_n_in_sentence == 6)

df <- df_raw %>%
  mutate(type = factor(df_raw$type,
                       levels = c("no_exp", "no_unexp", "mir_exp", "mir_unexp"),
                       labels = c("Neutral\nexpected", "Neutral\nunexpected", "Mirative\nexpected", "Mirative\nunexpected")))

df <- df %>%
  arrange(type, trial_ID) %>%
  mutate(trial_factor = factor(trial_ID, levels = unique(trial_ID)))

df_events <- df %>%
  pivot_longer(cols = c(ms_imp, bk_imp),
               names_to = "event",
               values_to = "value") %>%
  filter(value == 1) %>%
  mutate(event = case_when(
    event == "ms_imp" ~ "Microsaccade",
    event == "bk_imp" ~ "Blink"
  ))

raster <- ggplot(df, aes(x = time_ms, y = trial_factor)) +
  geom_vline(xintercept = 0, color = "black", linetype = "dashed") + 
  geom_blank() +
  geom_point(data = df_events,
             aes(color = type, shape = event),
             size = 2.5) +
  scale_shape_manual(values = c(
    Microsaccade = 16,  # circle
    Blink = 18          # diamond
  )) +
  labs(y = NULL, x = "Time (ms)", shape = NULL, fill = NULL, color = NULL) + 
  scale_color_manual(values = type_colors) + 
  scale_x_continuous(breaks = seq(-100,600,by=100)) + 
  scale_y_discrete(expand = expansion(add = 3)) + 
  guides(color = "none") + 
  theme_pubr(base_size = 14) +
  theme(
    legend.position = "bottom",
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    legend.text = element_text(size = 10)
  )+ facet_grid(type ~ ., scales = "free_y", space = "free_y", switch = "y") +
  theme(
    strip.placement = "outside",
    strip.text.y.left = element_text(angle = 0),
    strip.background = element_blank()
  )
raster

ggsave("figs/msbk_21_R_raster.png", plot = raster,
       height = 12, width = 12, units = "cm")
