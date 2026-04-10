# =============================================================================
# WASP VISUAL ATTENTION ANALYSIS - FIGURES 2-4 (UPDATED)
# =============================================================================

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(janitor)
library(scales)
library(patchwork)

# Updated theme - base_size 10, title 11, axis text 9
theme_pub <- theme_classic(base_size = 10) +
  theme(
    text = element_text(color = "black"),
    plot.title = element_text(size = 11, face = "bold", hjust = 0, margin = margin(0,0,2,0), color = "black"),
    plot.tag = element_text(size = 13, face = "bold", color = "black"),
    axis.title = element_text(size = 10, color = "black"),
    axis.text = element_text(size = 9, color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    plot.margin = margin(4, 4, 4, 4, "pt"),
    legend.text = element_text(size = 8, color = "black"),
    legend.key.size = unit(0.4, "cm"),
    legend.margin = margin(0,0,0,0),
    legend.box.margin = margin(0,0,0,0)
  )

# Brood stage colors
brood_colors <- c("Egg" = "#E69F00", "Early Larval" = "#56B4E9", 
                  "Late Larval" = "#009E73", "Pupa" = "#CC79A7")

dir.create("outputs", showWarnings = FALSE)

# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

get_sig_label <- function(p) {
  if(p < 0.001) return("***")
  if(p < 0.01) return("**")
  if(p < 0.05) return(sprintf("p = %.2f", p))
  return(sprintf("p = %.2f", p))
}

convert_to_visual_angle <- function(x) {
  theta_rad <- atan((12.5 + 29*x)/28) - atan((12.5 - 29*x)/28)
  return(theta_rad * 180 / pi)
}

# =============================================================================
# LOAD DATA
# =============================================================================

cat("=== LOADING DATA ===\n")

prelim_data <- read_excel("Prelim Wasp Trials No Sound.xlsx", 
                          sheet = "Overview by Stimulus") %>%
  clean_names() %>%
  filter(!is.na(response)) %>%
  mutate(
    response = as.numeric(response),
    wing_angle = as.numeric(wing_angle),
    turned = if_else(response > 0, 1, 0),
    cells = as.numeric(cells),
    building = as.character(building),
    brood = case_when(
      brood %in% c("1 Pupa", "Pupa") ~ "Pupa",
      TRUE ~ brood
    ),
    brood = factor(brood, levels = c("Egg", "Early Larval", "Late Larval", "Pupa")),
    wasp_id = factor(wasp_id),
    stim_type = as.factor(stim)
  )

measurements <- tryCatch({
  read.csv("measurements.csv") %>%
    rename(wasp_id = WaspID) %>%
    mutate(wasp_id = as.factor(wasp_id))
}, error = function(e) {
  cat("Could not load measurements.csv:", e$message, "\n")
  return(NULL)
})

cat("Preliminary data loaded:", nrow(prelim_data), "rows\n\n")

# =============================================================================
# FIGURE 2: SETUP VALIDATION (unchanged structure, updated fonts)
# =============================================================================
cat("=== FIGURE 2 ===\n")

prelim_with_order <- prelim_data %>%
  group_by(wasp_id) %>%
  mutate(trial_number = row_number(),
         date = as.Date(date)) %>%
  ungroup()

# 2A: Response distribution
response_counts <- prelim_data %>%
  count(response) %>%
  mutate(response_label = factor(response, levels = 0:3,
                                 labels = c("None\n(0)", "Startle\n(1)", "Turn\n(2)", "Orient\n(3)")))

p2a <- ggplot(response_counts, aes(x = response_label, y = n)) +
  geom_col(fill = "grey50", color = "black", width = 0.5, linewidth = 0.3) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_discrete(expand = expansion(add = c(0.7, 0.7))) +
  labs(title = "Response Distribution", x = "", y = "Count", tag = "A") +
  theme_pub

# 2B: Stimulus type vs P(Turn)
stim_data <- prelim_data %>%
  mutate(stim_label = factor(stim_type, 
                             levels = c("1", "2", "3", "4"),
                             labels = c("Static", "Looming", "Moving", "Oscillating"))) %>%
  group_by(stim_label) %>%
  summarise(p_turn = mean(turned), n = n(),
            se = sqrt(p_turn * (1 - p_turn) / n), .groups = "drop")

static <- prelim_data %>% filter(stim_type == "1") %>% pull(turned)
looming <- prelim_data %>% filter(stim_type == "2") %>% pull(turned)
p_static_looming <- t.test(static, looming)$p.value

p2b <- ggplot(stim_data, aes(x = stim_label, y = p_turn)) +
  geom_col(fill = "grey50", color = "black", width = 0.6, linewidth = 0.3) +
  geom_errorbar(aes(ymin = p_turn - se, ymax = p_turn + se),
                width = 0.2, linewidth = 0.4, color = "black") +
  annotate("segment", x = 1, xend = 2, y = 0.99, yend = 0.99, color = "black", linewidth = 0.3) +
  annotate("segment", x = 1, xend = 1, y = 0.99, yend = 0.97, color = "black", linewidth = 0.3) +
  annotate("segment", x = 2, xend = 2, y = 0.99, yend = 0.97, color = "black", linewidth = 0.3) +
  annotate("text", x = 1.5, y = 1.02, label = get_sig_label(p_static_looming), size = 3.5, color = "black") +
  scale_y_continuous(limits = c(0, 1.1), breaks = seq(0, 1, 0.5),
                     labels = percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(title = "Stimulus Type Effects", x = "", y = "P(Turn)", tag = "B") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8, color = "black"))

# 2C: Trial number vs response (habituation check)
habit_data <- prelim_with_order %>%
  group_by(trial_number) %>%
  summarise(mean_resp = mean(response), 
            se = sd(response) / sqrt(n()), .groups = "drop")

p2c <- ggplot(habit_data, aes(x = trial_number, y = mean_resp)) +
  geom_point(size = 1.5, color = "black") +
  geom_line(linewidth = 0.5, color = "black") +
  geom_errorbar(aes(ymin = mean_resp - se, ymax = mean_resp + se),
                width = 0.5, linewidth = 0.3, color = "black") +
  scale_x_continuous(breaks = seq(0, 20, 5), limits = c(0, 21),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_y_continuous(limits = c(0, 3.2), breaks = 0:3,
                     expand = expansion(mult = c(0, 0.05))) +
  labs(title = "Trial Number vs Response", x = "Trial Number", y = "Mean Response", tag = "C") +
  theme_pub

# 2D: Day-to-day consistency
day_data <- prelim_with_order %>%
  group_by(wasp_id) %>%
  arrange(date) %>%
  mutate(day_num = dense_rank(date)) %>%
  filter(day_num <= 2) %>%
  mutate(day_label = ifelse(day_num == 1, "First Day", "Second Day")) %>%
  group_by(wasp_id, day_label) %>%
  summarise(mean_response = mean(response), .groups = "drop") %>%
  pivot_wider(names_from = day_label, values_from = mean_response) %>%
  filter(!is.na(`First Day`) & !is.na(`Second Day`))

if(nrow(day_data) >= 3) {
  day_cor <- cor.test(day_data$`First Day`, day_data$`Second Day`)
  p2d <- ggplot(day_data, aes(x = `First Day`, y = `Second Day`)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", 
                color = "grey50", linewidth = 0.4) +
    geom_point(size = 2.5, color = "black") +
    geom_smooth(method = "lm", se = TRUE, color = "black", fill = "grey70",
                linewidth = 0.5, alpha = 0.3) +
    scale_x_continuous(limits = c(0, 3), breaks = 0:3,
                       expand = expansion(mult = c(0, 0.02))) +
    scale_y_continuous(limits = c(0, 3), breaks = 0:3,
                       expand = expansion(mult = c(0, 0.02))) +
    annotate("text", x = 0.2, y = 2.8, hjust = 0,
             label = sprintf("r = %.2f, p = %.3f", day_cor$estimate, day_cor$p.value), 
             size = 3.5) +
    labs(title = "Day-to-Day Consistency", x = "Day 1 Mean Response", y = "Day 2 Mean Response", tag = "D") +
    theme_pub
} else {
  p2d <- ggplot() + labs(title = "Day-to-Day Consistency", tag = "D") + theme_pub
}

figure2 <- (p2a | p2b) / (p2c | p2d)

ggsave("outputs/figure2.png", figure2, width = 7, height = 6, dpi = 600, bg = "white")
cat("Figure 2 saved\n\n")

# =============================================================================
# FIGURE 3: COLONY CHARACTERISTICS & BASELINE VIGILANCE (A, B, C only)
#   A = Brood Stage vs Vigilance (same as before)
#   B = Building Status vs Vigilance (was E)
#   C = Cell Count vs Vigilance (was D)
# =============================================================================
cat("=== FIGURE 3 ===\n")

wasp_pturn <- prelim_data %>%
  group_by(wasp_id) %>%
  summarise(p_turn = mean(turned), .groups = "drop")

# 3A: Brood stage vs P(Turn)
brood_data <- prelim_data %>%
  group_by(brood) %>%
  summarise(p_turn = mean(turned), n = n(),
            se = sqrt(p_turn * (1 - p_turn) / n), .groups = "drop")

egg <- prelim_data %>% filter(brood == "Egg") %>% pull(turned)
pupa <- prelim_data %>% filter(brood == "Pupa") %>% pull(turned)
p_egg_pupa <- t.test(egg, pupa)$p.value

p3a <- ggplot(brood_data, aes(x = brood, y = p_turn)) +
  geom_col(fill = "grey50", color = "black", width = 0.6, linewidth = 0.3) +
  geom_errorbar(aes(ymin = p_turn - se, ymax = p_turn + se),
                width = 0.2, linewidth = 0.4, color = "black") +
  annotate("segment", x = 1, xend = 4, y = 0.95, yend = 0.95, color = "black", linewidth = 0.3) +
  annotate("segment", x = 1, xend = 1, y = 0.95, yend = 0.93, color = "black", linewidth = 0.3) +
  annotate("segment", x = 4, xend = 4, y = 0.95, yend = 0.93, color = "black", linewidth = 0.3) +
  annotate("text", x = 2.5, y = 0.98, label = get_sig_label(p_egg_pupa), size = 3.5, color = "black") +
  scale_y_continuous(limits = c(0, 1.05), breaks = seq(0, 1, 0.5),
                     labels = percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0))) +
  labs(title = "Brood Stage vs Vigilance", x = "", y = "P(Turn)", tag = "A") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8, color = "black"))

# 3B: Building status (was 3E)
building_data <- prelim_data %>%
  filter(building %in% c("Y", "N")) %>%
  group_by(building) %>%
  summarise(p_turn = mean(turned), n = n(),
            se = sqrt(p_turn * (1 - p_turn) / n), .groups = "drop") %>%
  mutate(building_label = factor(building, levels = c("N", "Y"), 
                                 labels = c("Not Building", "Building")))

if(nrow(building_data) == 2) {
  build_test <- t.test(
    prelim_data %>% filter(building == "Y") %>% pull(turned),
    prelim_data %>% filter(building == "N") %>% pull(turned)
  )
  
  p3b <- ggplot(building_data, aes(x = building_label, y = p_turn)) +
    geom_col(fill = "grey50", color = "black", width = 0.5, linewidth = 0.3) +
    geom_errorbar(aes(ymin = p_turn - se, ymax = p_turn + se),
                  width = 0.2, linewidth = 0.4, color = "black") +
    annotate("segment", x = 1, xend = 2, y = 0.92, yend = 0.92, 
             color = "black", linewidth = 0.3) +
    annotate("segment", x = 1, xend = 1, y = 0.92, yend = 0.90, 
             color = "black", linewidth = 0.3) +
    annotate("segment", x = 2, xend = 2, y = 0.92, yend = 0.90, 
             color = "black", linewidth = 0.3) +
    annotate("text", x = 1.5, y = 0.95, 
             label = get_sig_label(build_test$p.value), size = 3.5, color = "black") +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.5),
                       labels = percent_format(accuracy = 1),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(title = "Building Status vs Vigilance", x = "", y = "P(Turn)", tag = "B") +
    theme_pub
} else {
  p3b <- ggplot() + labs(title = "Building Status vs Vigilance", tag = "B") + theme_pub
}

# 3C: Cell count vs P(Turn) (was 3D)
cell_data <- prelim_data %>%
  filter(!is.na(cells)) %>%
  group_by(wasp_id) %>%
  summarise(p_turn = mean(turned), cells = first(cells), .groups = "drop")

if(nrow(cell_data) >= 3) {
  cell_cor <- cor.test(cell_data$cells, cell_data$p_turn)
  p3c <- ggplot(cell_data, aes(x = cells, y = p_turn)) +
    geom_point(size = 2.5, color = "black") +
    geom_smooth(method = "lm", se = TRUE, color = "black", fill = "grey70",
                linewidth = 0.5, alpha = 0.3) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.5),
                       labels = percent_format(accuracy = 1),
                       expand = expansion(mult = c(0, 0.05))) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.05))) +
    annotate("text", x = Inf, y = 0.05, hjust = 1.1,
             label = sprintf("r = %.2f, p = %.3f", cell_cor$estimate, cell_cor$p.value),
             size = 3.5) +
    labs(title = "Cell Count vs Vigilance", x = "Number of Cells", y = "P(Turn)", tag = "C") +
    theme_pub
} else {
  p3c <- ggplot() + labs(title = "Cell Count vs Vigilance", tag = "C") + theme_pub
}

# 3-panel layout: single row
figure3 <- p3a | p3b | p3c

ggsave("outputs/figure3.png", figure3, width = 9, height = 3.5, dpi = 600, bg = "white")
cat("Figure 3 saved\n\n")

# =============================================================================
# FIGURE 4: WING ANGLE AS AROUSAL INDEX (unchanged structure, updated fonts)
# =============================================================================
cat("=== FIGURE 4 ===\n")

wing_data <- prelim_data %>% 
  filter(!is.na(wing_angle)) %>%
  mutate(brood = if_else(is.na(brood), factor("Pupa", levels = levels(brood)), brood))

# 4A: Wing angle density
wing_mean <- mean(wing_data$wing_angle)

p4a <- ggplot(wing_data, aes(x = wing_angle)) +
  geom_density(fill = "grey70", color = "black", linewidth = 0.4, alpha = 0.7) +
  geom_vline(xintercept = wing_mean, linetype = "dashed", color = "black", linewidth = 0.5) +
  annotate("text", x = wing_mean + 5, y = Inf, vjust = 2, hjust = 0,
           label = sprintf("Mean = %.1f°", wing_mean), size = 3.5) +
  scale_x_continuous(limits = c(0, 150), breaks = seq(0, 150, 25)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(title = "Wing Angle Distribution", x = "Wing Angle (°)", y = "Density", tag = "A") +
  theme_pub

# 4B: Individual profiles colored by brood stage
wasp_order <- wing_data %>%
  group_by(wasp_id) %>%
  summarise(med = median(wing_angle), brood_stage = first(.data$brood), .groups = "drop") %>%
  arrange(med)

wing_ordered <- wing_data %>%
  mutate(wasp_id = factor(wasp_id, levels = wasp_order$wasp_id))

overall_mean <- mean(wing_data$wing_angle, na.rm = TRUE)

p4b <- ggplot(wing_ordered, aes(x = wasp_id, y = wing_angle, fill = brood)) +
  geom_hline(yintercept = overall_mean, linetype = "dotted", 
             color = "black", linewidth = 0.3) +
  geom_violin(color = "black", linewidth = 0.3, scale = "width", trim = TRUE) +
  geom_jitter(width = 0.15, alpha = 0.3, size = 0.7, color = "black") +
  scale_fill_manual(values = brood_colors, name = "Brood Stage") +
  scale_y_continuous(limits = c(0, 150), 
                     breaks = seq(0, 150, 50),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(title = "Individual Profiles by Brood Stage", x = "Individual (ordered by median)", 
       y = "Wing Angle (°)", tag = "B") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6, color = "black"),
        legend.position = "right",
        legend.key.size = unit(0.3, "cm"),
        legend.text = element_text(size = 7),
        legend.title = element_text(size = 8))

# 4C: Response category vs wing angle
wing_resp <- wing_data %>%
  mutate(resp_label = factor(response, levels = 0:3,
                             labels = c("None (0)", "Startle (1)", "Turn (2)", "Orient (3)")))

resp0_wing <- wing_data %>% filter(response == 0) %>% pull(wing_angle)
resp3_wing <- wing_data %>% filter(response == 3) %>% pull(wing_angle)
wing_ttest <- t.test(resp0_wing, resp3_wing)

p4c <- ggplot(wing_resp, aes(x = resp_label, y = wing_angle)) +
  geom_violin(fill = "grey70", color = "black", linewidth = 0.3, 
              scale = "width", trim = TRUE) +
  geom_boxplot(width = 0.15, fill = "white", outlier.size = 0.5, linewidth = 0.3) +
  annotate("segment", x = 1, xend = 4, y = 140, yend = 140, 
           color = "black", linewidth = 0.3) +
  annotate("segment", x = 1, xend = 1, y = 140, yend = 135, 
           color = "black", linewidth = 0.3) +
  annotate("segment", x = 4, xend = 4, y = 140, yend = 135, 
           color = "black", linewidth = 0.3) +
  annotate("text", x = 2.5, y = 145, label = get_sig_label(wing_ttest$p.value), 
           size = 3.5, color = "black") +
  scale_y_continuous(limits = c(0, 150), breaks = seq(0, 150, 50),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(title = "Response Category vs Wing Angle", x = "Response", 
       y = "Wing Angle (°)", tag = "C") +
  theme_pub +
  theme(axis.text.x = element_text(size = 8, color = "black"))

# 4D: Binomial regression
wing_glm <- glm(turned ~ wing_angle, data = wing_data, family = binomial)
glm_summary <- summary(wing_glm)
glm_p <- coef(glm_summary)[2, 4]

pred_data <- data.frame(wing_angle = seq(min(wing_data$wing_angle), 
                                         max(wing_data$wing_angle), 
                                         length.out = 200))
pred_data$prob <- predict(wing_glm, newdata = pred_data, type = "response")

pred_se <- predict(wing_glm, newdata = pred_data, type = "link", se.fit = TRUE)
pred_data$lower <- plogis(pred_se$fit - 1.96 * pred_se$se.fit)
pred_data$upper <- plogis(pred_se$fit + 1.96 * pred_se$se.fit)

p4d <- ggplot() +
  geom_ribbon(data = pred_data, aes(x = wing_angle, ymin = lower, ymax = upper),
              fill = "grey70", alpha = 0.4) +
  geom_line(data = pred_data, aes(x = wing_angle, y = prob),
            color = "black", linewidth = 0.7) +
  geom_point(data = wing_data %>% filter(turned == 1), 
             aes(x = wing_angle, y = 1),
             position = position_jitter(height = 0.03, width = 0),
             alpha = 0.2, size = 0.7, color = "black") +
  geom_point(data = wing_data %>% filter(turned == 0), 
             aes(x = wing_angle, y = 0),
             position = position_jitter(height = 0.03, width = 0),
             alpha = 0.2, size = 0.7, color = "black") +
  geom_rug(data = wing_data %>% filter(turned == 1), 
           aes(x = wing_angle), sides = "t", alpha = 0.3, length = unit(0.03, "npc")) +
  geom_rug(data = wing_data %>% filter(turned == 0), 
           aes(x = wing_angle), sides = "b", alpha = 0.3, length = unit(0.03, "npc")) +
  scale_y_continuous(limits = c(-0.05, 1.05), breaks = seq(0, 1, 0.25),
                     labels = percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0))) +
  scale_x_continuous(limits = c(0, max(wing_data$wing_angle) * 1.05),
                     expand = expansion(mult = c(0.02, 0.02))) +
  labs(title = "Wing Angle vs P(Turn)", 
       x = "Wing Angle (°)", y = "P(Turn)", tag = "D") +
  theme_pub

figure4 <- (p4a | p4b) / (p4c | p4d)

ggsave("outputs/figure4.png", figure4, width = 8, height = 6, dpi = 600, bg = "white")
cat("Figure 4 saved\n\n")

# =============================================================================
# SUMMARY STATISTICS
# =============================================================================
cat("=== SUMMARY STATISTICS ===\n\n")

wing_cor <- cor.test(wing_data$wing_angle, wing_data$turned)

cat("FIGURE 2:\n")
cat("  Total trials:", nrow(prelim_data), "\n")
cat("  Response distribution:", table(prelim_data$response), "\n")
cat("  Static vs Looming p-value:", round(p_static_looming, 4), "\n")
if(exists("day_cor")) cat("  Day-to-day correlation: r =", round(day_cor$estimate, 2), 
                          ", p =", round(day_cor$p.value, 4), "\n")

cat("\nFIGURE 3:\n")
cat("  Egg vs Pupa vigilance p-value:", round(p_egg_pupa, 4), "\n")
if(exists("cell_cor")) cat("  Cell count correlation: r =", round(cell_cor$estimate, 2), 
                           ", p =", round(cell_cor$p.value, 4), "\n")
if(exists("build_test")) cat("  Building status p-value:", round(build_test$p.value, 4), "\n")

cat("\nFIGURE 4:\n")
cat("  Mean wing angle:", round(mean(wing_data$wing_angle), 1), "°\n")
cat("  Wing angle range:", round(min(wing_data$wing_angle), 1), "° to", 
    round(max(wing_data$wing_angle), 1), "°\n")
cat("  None vs Orient wing angle p-value:", round(wing_ttest$p.value, 4), "\n")
cat("  Wing angle vs P(Turn) correlation: r =", round(wing_cor$estimate, 3), 
    ", p =", round(wing_cor$p.value, 6), "\n")
cat("  Binomial GLM p-value:", format(glm_p, scientific = TRUE), "\n")

cat("\n=== ALL FIGURES COMPLETE ===\n")
cat("Check outputs/ folder for PNGs\n")
cat("Now run: node build_pptx.js\n")