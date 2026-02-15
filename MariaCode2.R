# STREAM Emotion: Mixed models + RM-ANOVA + post-hoc contrasts
# Project layout (RStudio Project: Analysis):
#   Analysis/
#     ├── data/      (place retrieval_trials_ALL.csv here)
#     ├── results/   (outputs will be written here)
#     └── scripts/   (this script)

# -------------------- PACKAGES --------------------
base_pkgs <- c("tidyverse","here","lme4","lmerTest","afex","emmeans")
to_install <- base_pkgs[!base_pkgs %in% rownames(installed.packages())]
if (length(to_install)) install.packages(to_install)

library(tidyverse)
library(here)       # robust project-relative paths
library(lme4)       # mixed models: lmer / glmer
library(lmerTest)   # p-values & df for lmer models (Satterthwaite/KR)
library(afex)       # aov_ez for RM-ANOVA in long format
library(emmeans)    # EMMs & pairwise contrasts

# -------------------- PATHS --------------------
in_csv <- here("data2", "retrieval_trials_ALL.csv")
here()
results_root <- here::here("results")
dir.create(results_root, showWarnings = FALSE, recursive = TRUE)

# subfolders for tidy outputs
mm_dir  <- file.path(results_root, "mixed_models")
aov_dir <- file.path(results_root, "anova")
dir.create(mm_dir,  showWarnings = FALSE)
dir.create(aov_dir, showWarnings = FALSE)

# -------------------- READ & PREP MEMORY DATA --------------------
in_csv <- here("retrieval_trials_ALL.csv")

if (!file.exists(in_csv)) {
  stop("Could not find: ", in_csv,
       "\nCheck that the file is inside Data Collection/data2/")
}
list.files("C:/Users/minis/OneDrive - University of Glasgow/University files/Neuro 4/Honours Project/Data Collection/data2")



dat <- readr::read_csv(in_csv, show_col_types = FALSE)


dat <- readr::read_csv(in_csv, show_col_types = FALSE) %>%
  mutate(
    participant  = factor(participant),
    emotion      = factor(emotion,      levels = c("Neutral", "Negative","Positive")),
    questionType = factor(questionType, levels = c("semantic","perceptual")),
    log_rt       = log(rt_sec)
  )

# Quick sanity checks
message("Trials: ", nrow(dat))
message("Participants: ", length(unique(dat$participant)))
message("Condition counts:\n", capture.output(table(dat$emotion, dat$questionType)) %>% paste(collapse = "\n"))

# -------------------- LOAD & PREP AFFECT GRID (after `dat` exists) --------------------
aff <- readr::read_csv(here::here("affectgrid_summary_ALL1.csv"),
                       show_col_types = FALSE) %>%
  mutate(
    participant = factor(participant),
    emotion     = factor(emotion, levels = c("Neutral","Negative", "Positive"))
  )

# Keep only "after" values (delta already computed relative to "before")
aff_after <- aff %>%
  filter(when == "after") %>%
  select(participant, emotion,
         mean_arousal, mean_pleasure,
         mean_delta_arousal, mean_delta_pleasure)


# Merge with trial-level data
dat <- dat %>%
  left_join(aff_after, by = c("participant", "emotion"))

# Sanity check
message("AffectGrid merged. Example rows:")
print(head(dat %>% select(participant, emotion,
                          mean_delta_arousal, mean_delta_pleasure)))


# -------------------- Remove outlier RTs from memory data ---------------------------
# 1) Remove physiologically implausible fast RTs (<200ms)
dat <- dat %>%
  mutate(rt_flag_fast = rt_sec < 0.200)


# 2) Compute participant-specific mean and SD on ALL remaining RTs
rt_summary <- dat %>%
  group_by(participant) %>%
  summarise(
    rt_mean = mean(rt_sec, na.rm = TRUE),
    rt_sd   = sd(rt_sec,  na.rm = TRUE),
    .groups = "drop"
  )

# 3) Merge summary back into data
dat <- dat %>%
  left_join(rt_summary, by = "participant") %>%
  mutate(
    rt_flag_high = rt_sec > (rt_mean + 3 * rt_sd)
  )

# 4) Remove flagged outliers
dat <- dat %>%
  filter(!rt_flag_fast, !rt_flag_high) %>%
  select(-rt_flag_fast, -rt_flag_high, -rt_mean, -rt_sd)

message("Outlier removal complete. Remaining trials: ", nrow(dat))



#=======================descriptive statistics=============#

#overall reaction times:

overall_rt <- dat %>%
  summarise(
    mean_rt = mean(rt_sec, na.rm = TRUE),
    sd_rt   = sd(rt_sec, na.rm = TRUE),
    n_trials = n()
  )

overall_rt

#by emotion
dat %>%
  group_by(emotion) %>%
  summarise(
    mean_rt = mean(rt_sec, na.rm = TRUE),
    sd_rt   = sd(rt_sec, na.rm = TRUE),
    n_trials = n(),
    .groups = "drop"
  )

#by question type
dat %>%
  group_by(questionType) %>%
  summarise(
    mean_rt = mean(rt_sec, na.rm = TRUE),
    sd_rt   = sd(rt_sec, na.rm = TRUE),
    n_trials = n(),
    .groups = "drop"
  )

dat %>%
  group_by(emotion, questionType) %>%
  summarise(
    mean_rt = mean(rt_sec, na.rm = TRUE),
    sd_rt   = sd(rt_sec, na.rm = TRUE),
    n_trials = n(),
    .groups = "drop"
  )




#====================boxplots of affect grid============#

#boxplot by emotion
aff_long <- aff %>%
  filter(when == "after") %>%
  pivot_longer(
    cols = c(mean_delta_arousal, mean_delta_pleasure),
    names_to = "measure",
    values_to = "value"
  ) %>%
  mutate(
    measure = recode(measure,
                     mean_delta_arousal  = "Arousal change",
                     mean_delta_pleasure = "Valence change")
  )

# Get global min/max but force 0 inside range
y_min <- min(aff_long$value, na.rm = TRUE)
y_max <- max(aff_long$value, na.rm = TRUE)

ggplot(aff_long, aes(x = emotion, y = value, fill = emotion)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey67") +
  geom_boxplot(outlier.alpha = 0.5) +
  geom_jitter(width = 0.1, alpha = 0.4, colour = "black") +
  facet_wrap(~measure, scales = "free_y") +
  scale_fill_brewer(palette = "Set1") +
  coord_cartesian(ylim = c(min(y_min, 0), max(y_max, 0))) +
  labs(
    x = "Emotion",
    y = "Change score",
    title = "Affect Grid Change Scores by Emotion"
  ) +
  theme_minimal() +
  theme(legend.position = "none")


#slope lines plot and lmer
library(ggeffects)

aff_clean <- aff %>%
  filter(when == "after") %>%
  group_by(participant, emotion) %>%
  summarise(
    mean_delta_pleasure = mean(mean_delta_pleasure, na.rm = TRUE),
    mean_delta_arousal  = mean(mean_delta_arousal,  na.rm = TRUE),
    .groups = "drop"
  )
nrow(aff_clean)
any(duplicated(aff_clean[c("participant","emotion")]))

dat <- dat %>%
  left_join(aff_clean, by = c("participant", "emotion"))


dat2 <- dat %>%
  select(-contains("mean_delta")) %>%
  left_join(aff_clean, by = c("participant", "emotion"))
colSums(is.na(dat2[, c("rt_sec","emotion","mean_delta_pleasure")]))

dat2 <- dat2 %>%
  mutate(
    mean_delta_pleasure_c =
      scale(mean_delta_pleasure, center = TRUE, scale = FALSE)[,1]
  )

m_valence_rt <- lmer(
  rt_sec ~ emotion * mean_delta_pleasure_c +
    (1 | participant),
  data = dat2,
  REML = FALSE
)

anova(m_valence_rt, type = 3)
summary(m_valence_rt)


pred <- ggpredict(m_valence_rt,
                  terms = c("mean_delta_pleasure_c [all]", "emotion"))

ggplot(pred, aes(x = x, y = predicted, colour = group)) +
  geom_line(size = 1.2) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high, fill = group),
              alpha = 0.15, colour = NA) +
  labs(
    x = "Change in Valence (centred)",
    y = "Predicted Reaction Time (s)",
    colour = "Emotion",
    fill = "Emotion",
    title = "Effect of Valence Change on Reaction Time by Emotion"
  ) +
  theme_classic(base_size = 14)



#doing lmm of emotion and valence change effect on rt
aff_after_clean <- aff %>%
  filter(when == "after") %>%
  group_by(participant, emotion) %>%
  summarise(
    mean_delta_pleasure = mean(mean_delta_pleasure, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(emotion = factor(emotion, levels = levels(dat$emotion)))

dat4 <- dat %>%
  left_join(aff_after_clean, by = c("participant", "emotion")) %>%
  mutate(
    mean_delta_pleasure_c = scale(mean_delta_pleasure, center = TRUE, scale = FALSE)
  )

colSums(is.na(dat4[, c("rt_sec","emotion","mean_delta_pleasure_c")]))

library(lme4)
library(lmerTest)

m_affect_rt <- lmer(
  rt_sec ~ emotion * mean_delta_pleasure_c +
    (1 | participant),
  data = dat4,
  REML = FALSE
)

anova(m_affect_rt, type = 3)
summary(m_affect_rt)


library(emmeans)
library(ggplot2)

emm <- as.data.frame(
  emmeans(m_affect_rt,
          ~ mean_delta_pleasure_c | emotion,
          at = list(mean_delta_pleasure_c = seq(-2, 2, 0.25)))
)

#goofy plot of lines
ggplot(emm, aes(x = mean_delta_pleasure_c, y = emmean)) +
  geom_line(size = 1.2) +
  facet_wrap(~ emotion) +
  labs(
    x = "Centered Valence Change",
    y = "Predicted RT (s)",
    title = "Effect of Valence Change on Reaction Time by Emotion"
  ) +
  theme_minimal()



#pretty plot of lines
pred <- ggpredict(m_affect_rt,
                  terms = c("mean_delta_pleasure_c [all]", "emotion"))

ggplot(pred, aes(x = x, y = predicted, colour = group)) +
  geom_line(size = 1.2) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high, fill = group),
              alpha = 0.15, colour = NA) +
  labs(
    x = "Change in Valence (centred)",
    y = "Predicted Reaction Time (s)",
    colour = "Emotion",
    fill = "Emotion",
    title = "Effect of Valence Change on Reaction Time by Emotion"
  ) +
  theme_classic(base_size = 14)


library(ggplot2)
library(ggeffects)

# Get predictions
pred <- ggpredict(m_affect_rt,
                  terms = c("mean_delta_pleasure_c [all]", "emotion"))

# Pretty plot coloured by emotion
ggplot(pred, aes(x = x, y = predicted, colour = group, fill = group)) +
  geom_line(size = 1.2) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high),
              alpha = 0.15, colour = NA) +
  labs(
    x = "Centred Valence Change",
    y = "Predicted Reaction Time (s)",
    colour = "Emotion",
    fill = "Emotion",
    title = "Effect of Valence Change on Reaction Time by Emotion"
  ) +
  scale_colour_brewer(palette = "Set1") +  # optional: nice distinct colours
  scale_fill_brewer(palette = "Set1") +    # match ribbon fills
  theme_classic(base_size = 14)



# -----------------------------
# 1. Load libraries
# -----------------------------
library(dplyr)
library(lme4)
library(lmerTest)
library(emmeans)
library(ggplot2)
library(ggdist)  # for raincloud/violin plots

# -----------------------------
# 2. Prepare data
# -----------------------------
# Average affect after induction per participant/emotion
aff_after_clean <- aff %>%
  filter(when == "after") %>%
  group_by(participant, emotion) %>%
  summarise(
    mean_delta_pleasure = mean(mean_delta_pleasure, na.rm = TRUE),
    .groups = "drop"
  )

# Merge with main RT dataset
dat2 <- dat %>%
  left_join(aff_after_clean, by = c("participant", "emotion")) %>%
  mutate(
    mean_delta_pleasure_c = scale(mean_delta_pleasure, center = TRUE, scale = FALSE),
    emotion = factor(emotion, levels = c("negative", "neutral", "positive")),
    questionType = factor(questionType, levels = c("semantic", "perceptual"))
  )


# -----------------------------
# 3. Fit Linear Mixed Model
# -----------------------------
m_valence_rt <- lmer(
  rt_sec ~ emotion * questionType * mean_delta_pleasure_c +
    (1 | participant),
  data = dat2,
  REML = FALSE
)

# -----------------------------
# 4. Type III ANOVA
# -----------------------------
anova_results <- anova(m_valence_rt, type = 3)
print(anova_results)

# -----------------------------
# 5. Post-hoc comparisons
# -----------------------------
emm <- emmeans(m_valence_rt, ~ questionType | emotion, 
               cov.reduce = mean, 
               at = list(mean_delta_pleasure_c = 0))  # mean-centered

pairwise_results <- pairs(emm, adjust = "holm")
print(pairwise_results)

# -----------------------------
# 6. Violin plot of RT by emotion and questionType
# -----------------------------
ggplot(dat2, aes(x = questionType, y = rt_sec, fill = questionType)) +
  geom_violin(width = 1.2, alpha = 0.5, color = NA) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.8) +  # median + IQR
  stat_summary(fun = mean, geom = "point", shape = 21, size = 3, fill = "white") +
  facet_wrap(~ emotion) +
  labs(
    x = "Question Type",
    y = "Reaction Time (s)",
    title = "Reaction Time by Question Type and Emotion",
    subtitle = "Violin plot shows RT distribution; points indicate mean"
  ) +
  theme_minimal() +
  theme(legend.position = "none")

# -----------------------------
# 7. Optional: Plot effect of valence change on RT
# -----------------------------
# Predicted RT across valence change
emm_valence <- as.data.frame(
  emmeans(m_valence_rt, ~ questionType | emotion,
          cov.reduce = mean,
          at = list(mean_delta_pleasure_c = seq(-2, 2, 0.5)))
)

ggplot(emm_valence, aes(x = mean_delta_pleasure_c, y = emmean, color = questionType)) +
  geom_line(size = 1.2) +
  geom_point(size = 2) +
  facet_wrap(~ emotion) +
  labs(
    x = "Centered Valence Change",
    y = "Predicted RT (s)",
    color = "Question Type",
    title = "Predicted RT across Valence Change by Emotion and Question Type"
  ) +
  theme_minimal()




###newtest====
# Keep only post-induction change scores
aff_after <- aff %>%
  filter(when == "after") %>%
  select(participant, emotion, mean_delta_arousal)

# Fit LMM
m_arousal <- lmer(mean_delta_arousal ~ emotion + (1|participant),
                  data = aff_after)

# Omnibus test for emotion
anova(m_arousal)

# Model summary (estimates)
summary(m_arousal)

# Pairwise comparisons between emotions
emmeans(m_arousal, pairwise ~ emotion, adjust = "holm")


##lovely new test<3
# Keep only post-induction change scores
aff_after <- aff %>%
  filter(when == "after") %>%
  select(participant, emotion, mean_delta_pleasure)

# Fit LMM
m_valence <- lmer(mean_delta_pleasure ~ emotion + (1|participant),
                  data = aff_after)

# Omnibus test for emotion
anova(m_valence)

# Model summary (estimates)
summary(m_valence)

# Pairwise comparisons between emotions
emmeans(m_valence, pairwise ~ emotion, adjust = "holm")


#TESTING affect against rt by emotion and question type

aff_after_clean <- aff %>%
  filter(when == "after") %>%
  group_by(participant, emotion) %>%
  summarise(
    mean_delta_pleasure = mean(mean_delta_pleasure, na.rm = TRUE),
    .groups = "drop"
  )
# Make sure valence is merged in
dat2 <- dat %>%
  left_join(aff_after_clean, by = c("participant", "emotion"))



dat2 <- dat_clean %>%
  left_join(aff_after_clean, by = c("participant", "emotion"))
colnames(dat2)




m_valence_rt2 <- lmer(
  rt_sec ~ emotion * questionType +
    mean_delta_pleasure * questionType +
    (1 | participant),
  data = dat2
)

anova(m_valence_rt2)
summary(m_valence_rt2)


#ahniia method of doing valence
# Median RT per participant × emotion × question type
data_median <- dat %>%
  group_by(participant, emotion, questionType) %>%
  summarise(
    rt_ms  = median(rt_sec * 1000, na.rm = TRUE),
    log_rt = median(log_rt, na.rm = TRUE),
    .groups = "drop"
  )
difference_rt <- data_median %>%
  pivot_wider(
    id_cols = c(participant, emotion),
    names_from = questionType,
    values_from = c(rt_ms, log_rt)
  ) %>%
  mutate(
    diff_ms  = log_rt_semantic - log_rt_perceptual,
    diff_log = log_rt_semantic - log_rt_perceptual
  )

difference_rt <- difference_rt %>%
  mutate(
    participant = as.character(participant),
    emotion     = as.character(emotion)
  )

aff_after_clean <- aff_after_clean %>%
  mutate(
    participant = as.character(participant),
    emotion     = as.character(emotion)
  )
diff_rt_aff <- difference_rt %>%
  left_join(aff_after_clean, by = c("participant", "emotion"))
sum(is.na(diff_rt_aff$mean_delta_pleasure))



str(difference_rt$participant)
str(aff_after_clean$participant)

str(difference_rt$emotion)
str(aff_after_clean$emotion)



# -----------------------------
# 1. Testing affect valence change effect on rt by emotion
# -----------------------------

aff_after_clean <- aff %>%
  filter(when == "after") %>%
  group_by(participant, emotion) %>%
  summarise(
    mean_delta_pleasure = mean(mean_delta_pleasure, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(emotion = factor(emotion, levels = levels(dat$emotion)))

dat4 <- dat %>%
  left_join(aff_after_clean, by = c("participant", "emotion")) %>%
  mutate(
    mean_delta_pleasure_c = scale(mean_delta_pleasure, center = TRUE, scale = FALSE)
  )

colSums(is.na(dat4[, c("rt_sec","emotion","mean_delta_pleasure_c")]))




m_affect_rt <- lmer(
  rt_sec ~ emotion * mean_delta_pleasure_c +
    (1 | participant),
  data = dat4,
  REML = FALSE
)

anova(m_affect_rt, type = 3)
summary(m_affect_rt)


emtrends(m_affect_rt, ~ emotion, var = "mean_delta_pleasure_c")

library(parameters)

model_parameters(m_affect_rt, standardize = "refit")


library(performance)
r2(m_affect_rt)

emm <- as.data.frame(
  emmeans(m_affect_rt,
          ~ mean_delta_pleasure_c | emotion,
          at = list(mean_delta_pleasure_c = seq(-2, 2, 0.25)))
)



# Get model predictions across valence change
emm <- as.data.frame(
  emmeans(m_affect_rt,
          ~ mean_delta_pleasure_c | emotion,
          at = list(mean_delta_pleasure_c = seq(-2, 2, 0.25)))
)

# Violin plot + model line
ggplot(dat4, aes(x = emotion, y = rt_sec, fill = emotion)) +
  
  # Violin showing RT distribution
  geom_violin(alpha = 0.4, width = 0.9, color = NA) +
  
  # Median and IQR
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.7) +
  
  # Mean point
  stat_summary(fun = mean, geom = "point", shape = 21, size = 3, fill = "white") +
  
  # Model prediction lines (valence change effect)
  geom_line(
    data = emm,
    aes(x = emotion, y = emmean, group = emotion),
    linewidth = 1.3,
    color = "black"
  ) +
  geom_point(
    data = dat4 %>%
      group_by(participant, emotion) %>%
      summarise(med_rt = median(rt_sec), .groups = "drop"),
    aes(x = emotion, y = med_rt),
    position = position_jitter(width = 0.08),
    alpha = 0.4,
    size = 1.8
  )+
  
  labs(
    x = "Emotion Condition",
    y = "Reaction Time (s)",
    title = "Reaction Time Distribution with Effect of Valence Change",
    subtitle = "Violins show RT distribution; black line shows modelled effect of valence change"
  ) +
  
  theme_minimal() +
  theme(legend.position = "none")





#old
#overall accuracy
acc_table <- dat %>%
  group_by(emotion, questionType) %>%
  summarise(
    mean_accuracy = mean(correct, na.rm = TRUE),
    n_trials = n(),
    .groups = "drop"
  )

acc_table

acc_table_pp <- dat %>%
  group_by(participant, emotion, questionType) %>%
  summarise(
    mean_accuracy = mean(correct, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(emotion, questionType) %>%
  summarise(
    mean_accuracy = mean(mean_accuracy),
    sd_accuracy   = sd(mean_accuracy),
    .groups = "drop"
  )

acc_table_pp



# -------------------- 1) Mixed-effects: RT (LMM) --------------------
# Analyze correct trials only (typical) and log-transform RT for skew.
rt_dat <- dat %>% filter(correct == 1, is.finite(log_rt))

# Random intercepts by participant; add random slopes later if needed.
m_rt <- lmer(log_rt ~ emotion * questionType + (1 | participant), data = rt_dat)

# Omnibus tests (ANOVA-like) for RT LMM 
jt_rt <- emmeans::joint_tests(m_rt)      # omnibus F-tests per term (Type-III-like)
capture.output(jt_rt, file = file.path(mm_dir, "rt_lmm_joint_tests.txt"))
print(jt_rt)

# Save model summary
capture.output(summary(m_rt), file = file.path(mm_dir, "rt_lmm_summary.txt"))

# EMMs & Tukey pairwise contrasts
emm_rt   <- emmeans(m_rt, ~ emotion * questionType)
pairs_rt <- pairs(emm_rt, adjust = "tukey")

readr::write_csv(as.data.frame(emm_rt),   file.path(mm_dir, "rt_lmm_emmeans.csv"))
readr::write_csv(as.data.frame(pairs_rt), file.path(mm_dir, "rt_lmm_pairs.csv"))




# -------------------- 2) Mixed-effects: Accuracy (GLMM, binomial) --------------------
m_acc <- glmer(correct ~ emotion * questionType + (1 | participant),
               data = dat, family = binomial)

# Omnibus tests (ANOVA-like) for Accuracy GLMM 
jt_acc <- emmeans::joint_tests(m_acc)    # omnibus Wald χ^2 tests per term
capture.output(jt_acc, file = file.path(mm_dir, "acc_glmm_joint_tests.txt"))
print(jt_acc)

capture.output(summary(m_acc), file = file.path(mm_dir, "acc_glmm_summary.txt"))

# EMMs on response (probability) scale + pairwise
emm_acc   <- emmeans(m_acc, ~ emotion * questionType, type = "response")
pairs_acc <- pairs(emm_acc, adjust = "tukey")

readr::write_csv(as.data.frame(emm_acc),   file.path(mm_dir, "acc_glmm_emmeans.csv"))
readr::write_csv(as.data.frame(pairs_acc), file.path(mm_dir, "acc_glmm_pairs.csv"))


#EMM holm test 
emm_acc1<-emmeans(m_acc, ~questionType | emotion)
planned_acc<-contrast(emm_acc1, method = "pairwise", adjust = "holm")
planned_acc

emm_acc1 <- emmeans(m_acc, ~questionType | emotion, type = "response")
contrast(emm_acc1, method = "pairwise", adjust = "holm")
emm_acc1

readr::write_csv(as.data.frame(planned_acc),   file.path(mm_dir, "planned_acc.csv"))




# -------------------- 3) RM-ANOVA on participant-level medians (RT) --------------------
# Aggregate to participant-level medians (correct trials only)
library(dat)

agg <- dat %>%
  filter(is.finite(rt_sec)) %>%  # keep all trials with finite RTs
  group_by(participant, emotion, questionType) %>%
  summarise(
    rt_median = median(rt_sec[correct == 1], na.rm = TRUE),  # correct-only for RT
    acc_mean  = mean(as.numeric(correct), na.rm = TRUE),     # ALL trials for accuracy
    # optional: carry mood covariates to participant × emotion × task level
    delta_arousal  = mean(mean_delta_arousal, na.rm = TRUE),
    delta_pleasure = mean(mean_delta_pleasure, na.rm = TRUE),
    .groups = "drop"
  )


# Sanity check (should not be all 1s)
message("Accuracy range in agg: ",
        round(min(agg$acc_mean, na.rm = TRUE), 3), " – ",
        round(max(agg$acc_mean, na.rm = TRUE), 3))


# RT ANOVA: within-participant emotion × questionType
a_rt <- afex::aov_ez(
  id     = "participant",
  dv     = "rt_median",
  within = c("emotion","questionType"),
  data   = agg
)

# Save ANOVA table with labeled 'Effect' column
rt_anova_tidy <- afex::nice(a_rt, es = "ges")          # pretty, labeled table
readr::write_csv(rt_anova_tidy, file.path(aov_dir, "rt_anova_table.csv"))

# Post-hoc via emmeans (also save labeled tables)
emm_rt_aov   <- emmeans(a_rt, ~ emotion * questionType)
pairs_rt_aov <- pairs(emm_rt_aov, adjust = "tukey")

readr::write_csv(as.data.frame(emm_rt_aov),   file.path(aov_dir, "rt_anova_emmeans.csv"))
readr::write_csv(as.data.frame(pairs_rt_aov), file.path(aov_dir, "rt_anova_pairs.csv"))

# -------------------- 4) Optional: ANOVA-style for accuracy (bounded outcome) --------------------
a_acc <- afex::aov_ez(
  id     = "participant",
  dv     = "acc_mean",
  within = c("emotion","questionType"),
  data   = agg
)

acc_anova_tidy <- afex::nice(a_acc, es = "ges")
readr::write_csv(acc_anova_tidy, file.path(aov_dir, "acc_anova_table.csv"))

emm_acc_aov   <- emmeans(a_acc, ~ emotion * questionType)
pairs_acc_aov <- pairs(emm_acc_aov, adjust = "tukey")

readr::write_csv(as.data.frame(emm_acc_aov),   file.path(aov_dir, "acc_anova_emmeans.csv"))
readr::write_csv(as.data.frame(pairs_acc_aov), file.path(aov_dir, "acc_anova_pairs.csv"))


# -------------------- 5) Session info for reproducibility --------------------
capture.output(sessionInfo(), file = file.path(results_root, "R_sessionInfo.txt"))

message("Done. Results written to:\n- ", mm_dir, "\n- ", aov_dir)


# -------------------- 6) Raincloud visualisations --------------------
# References:
# - ggrain (geom_rain: ggplot2 extension for rainclouds with longitudinal connections) 
#   https://github.com/njudd/ggrain
# - raincloudplots tutorial & repeated-measures functions (for 2x2 layouts)
#   https://github.com/jorvlan/raincloudplots

# Install/Load plotting packages
if (!requireNamespace("ggrain", quietly = TRUE)) install.packages("ggrain")
suppressPackageStartupMessages({
  library(ggrain)
  library(ggplot2)
})

# Ensure factor levels consistent with earlier sections
dat <- dat %>% 
  mutate(
    participant  = factor(participant),
    emotion      = factor(emotion,      levels = c("Negative","Neutral","Positive")),
    questionType = factor(questionType, levels = c("semantic","perceptual"))
  )

# Aggregate participant-level values for plotting:
# RT: use medians on correct trials (typical for skewed RTs)
agg_rt <- dat %>%
  filter(correct == 1, is.finite(rt_sec)) %>%
  group_by(participant, emotion, questionType) %>%
  summarise(rt_median = median(rt_sec), .groups = "drop") %>%
  mutate(
    emotion      = factor(emotion,      levels = c("Negative","Neutral","Positive")),
    questionType = factor(questionType, levels = c("semantic","perceptual"))
  )

# Accuracy: mean correctness per participant × emotion × questionType
agg_acc <- dat %>%
  filter(is.finite(rt_sec)) %>%
  group_by(participant, emotion, questionType) %>%
  summarise(acc_mean = mean(correct), .groups = "drop") %>%
  mutate(
    emotion      = factor(emotion,      levels = c("Negative","Neutral","Positive")),
    questionType = factor(questionType, levels = c("semantic","perceptual"))
  )

# Create results/figs folder if not already present
fig_dir <- file.path(results_root, "figs")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# ----- RT raincloud: connect same participant between feature types; facet by emotion -----


p_rt <- ggplot(
  agg_rt,
  aes(x = questionType, y = rt_median, fill = questionType)  # <-- no group here
) +
  geom_rain(
    rain.side   = "l",                  # left-side cloud
    id.long.var = "participant",        # connect within-participant values
    # style via component lists:
    point.args       = list(alpha = 0.6),
    line.args        = list(color = "gray60", alpha = 0.4),
    boxplot.args     = list(outlier.shape = NA),
    boxplot.args.pos = list(width = 0.12, position = ggplot2::position_nudge(x = 0.10)),
    violin.args      = list(trim = FALSE, color = "transparent"),  # transparent outline
    violin.args.pos  = list(side = "l", width = 0.7, position = ggplot2::position_nudge(x = 0.15))
  ) +
  facet_wrap(~ emotion, nrow = 1) +
  scale_fill_manual(values = c(semantic = "#F4A7B9", perceptual = "#8EC5FF")) +
  labs(
    title    = "RT rainclouds by Emotion × Feature type",
    subtitle = "Participant trajectories connect semantic ↔ perceptual within each emotion",
    x = "Feature type", y = "Reaction time (s)"
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none",
        strip.background = element_rect(fill = "grey95", colour = NA),
        strip.text = element_text(face = "bold"))

ggsave(file.path(fig_dir, "raincloud2_RT_ggrain_3x2.png"),
       p_rt, width = 10, height = 4, dpi = 300)



#same with a line showing average change
mean_rt_line <- agg_rt %>%
  group_by(emotion, questionType) %>%
  summarise(mean_rt = mean(rt_median), .groups = "drop") %>%
  mutate(
    x = as.numeric(questionType)  # same shift as violin.args.pos
  )


p_rt2 <- ggplot(
  agg_rt,
  aes(x = questionType, y = rt_median, fill = questionType)  # <-- no group here
) +
  geom_rain(
    rain.side   = "l",                  # left-side cloud
    id.long.var = "participant",        # connect within-participant values
    # style via component lists:
    point.args       = list(alpha = 0.6),
    line.args        = list(color = "gray60", alpha = 0.4),
    boxplot.args     = list(outlier.shape = NA),
    boxplot.args.pos = list(width = 0.12, position = ggplot2::position_nudge(x = 0.10)),
    violin.args      = list(trim = FALSE, color = "transparent"),  # transparent outline
    violin.args.pos  = list(side = "l", width = 0.7, position = ggplot2::position_nudge(x = 0.15))
  ) +
  geom_line(
    data = mean_rt_line,
    aes(x = x, y = mean_rt, group = emotion),
    inherit.aes = FALSE,
    colour = "black",
    linewidth = 1.0
  ) +
  geom_point(
    data = mean_rt_line,
    aes(x = x, y = mean_rt),
    inherit.aes = FALSE,
    colour = "black",
    size = 3
  ) +
  facet_wrap(~ emotion, nrow = 1) +
  scale_fill_manual(values = c(semantic = "#ee2c2c", perceptual = "#8370ff")) +
  labs(
    title    = "RT rainclouds by Emotion × Feature type",
    subtitle = "Participant trajectories connect semantic ↔ perceptual within each emotion",
    x = "Feature type", y = "Reaction time (s)"
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none",
        strip.background = element_rect(fill = "grey95", colour = NA),
        strip.text = element_text(face = "bold"))

print(p_rt2)

ggsave(file.path(fig_dir, "1raincloud_RT_ggrain_3x2.png"),
       p_rt2, width = 10, height = 4, dpi = 300)


# ----- Accuracy raincloud (optional): same design -----


p_acc <- ggplot(
  agg_acc,
  aes(x = questionType, y = acc_mean, fill = questionType)  # <-- no group here
) +
  geom_rain(
    rain.side   = "l",
    id.long.var = "participant",
    point.args       = list(alpha = 0.6),
    line.args        = list(color = "gray60", alpha = 0.4),
    boxplot.args     = list(outlier.shape = NA),
    boxplot.args.pos = list(width = 0.12, position = ggplot2::position_nudge(x = 0.10)),
    violin.args      = list(trim = FALSE, color = "transparent"),
    violin.args.pos  = list(side = "l", width = 0.7, position = ggplot2::position_nudge(x = 0.15))
  ) +
  facet_wrap(~ emotion, nrow = 1) +
  scale_fill_manual(values = c(semantic = "#F4A7B9", perceptual = "#8EC5FF")) +
  labs(
    title    = "Accuracy rainclouds by Emotion × Feature type",
    subtitle = "Participant trajectories connect semantic ↔ perceptual within each emotion",
    x = "Feature type", y = "Accuracy (proportion correct)"
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none",
        strip.background = element_rect(fill = "grey95", colour = NA),
        strip.text = element_text(face = "bold"))

ggsave(file.path(fig_dir, "raincloud_ACC_ggrain_3x2.png"),
       p_acc, width = 10, height = 4, dpi = 300)



#same with a line showing average change
mean_acc_line <- agg_acc %>%
  group_by(emotion, questionType) %>%
  summarise(mean_acc = mean(acc_mean), .groups = "drop") %>%
  mutate(
    x = as.numeric(questionType)  # same shift as violin.args.pos
  )


p_acc2 <- ggplot(
  agg_acc,
  aes(x = questionType, y = acc_mean, fill = questionType)  # <-- no group here
) +
  geom_rain(
    rain.side   = "l",                  # left-side cloud
    id.long.var = "participant",        # connect within-participant values
    # style via component lists:
    point.args       = list(alpha = 0.6),
    line.args        = list(color = "gray60", alpha = 0.4),
    boxplot.args     = list(outlier.shape = NA),
    boxplot.args.pos = list(width = 0.12, position = ggplot2::position_nudge(x = 0.10)),
    violin.args      = list(trim = FALSE, color = "transparent"),  # transparent outline
    violin.args.pos  = list(side = "l", width = 0.7, position = ggplot2::position_nudge(x = 0.15))
  ) +
  geom_line(
    data = mean_acc_line,
    aes(x = x, y = mean_acc, group = emotion),
    inherit.aes = FALSE,
    colour = "black",
    linewidth = 1.0
  ) +
  geom_point(
    data = mean_acc_line,
    aes(x = x, y = mean_acc),
    inherit.aes = FALSE,
    colour = "black",
    size = 3
  ) +
  facet_wrap(~ emotion, nrow = 1) +
  scale_fill_manual(values = c(semantic = "#ee2c2c", perceptual = "#8370ff")) +
  labs(
    title    = "Accuracy rainclouds by Emotion × Feature type",
    subtitle = "Participant trajectories connect semantic ↔ perceptual within each emotion",
    x = "Feature type", y = "Accuracy (Proportion Correct)"
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none",
        strip.background = element_rect(fill = "grey95", colour = NA),
        strip.text = element_text(face = "bold"))

print(p_acc2)

ggsave(file.path(fig_dir, "1raincloud_acc_ggrain_3x2.png"),
       p_acc2, width = 10, height = 4, dpi = 300)
