# ============================================================================
# FIGURES 5 & 6: SOUND EFFECTS ON VISUAL THRESHOLD
# Using Lorenz's 4-parameter logistic: φ(x) = γ + (λ - γ) / (1 + exp(-(x - α)/β))
# Author: Weelo
# ============================================================================

library(tidyverse)
library(readxl)
library(janitor)
library(patchwork)
library(scales)

# Theme - updated: base 10, title 11, axis text 9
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

color_nosound <- "#2C3E50"
color_sound <- "#E74C3C"
dir.create("outputs", showWarnings = FALSE)

# Visual angle conversion
convert_to_visual_angle <- function(x) {
  theta_rad <- atan((12.5 + 29*x)/28) - atan((12.5 - 29*x)/28)
  return(theta_rad * 180 / pi)
}

# Helper function for significance labels - exact p for p >= 0.01
get_sig_label <- function(p) {
  if(p < 0.001) return("***")
  if(p < 0.01) return("**")
  if(p < 0.05) return(sprintf("p = %.2f", p))
  return(sprintf("p = %.2f", p))
}

# ============================================================================
# Psychometric 4-PARAMETER LOGISTIC FUNCTION
# Minimum slope (beta) constrained to 0.15 for smooth curves
# ============================================================================

fit_psychometric_lorenz <- function(data, x_col = "visual_angle", response_col = "turned") {
  
  obs <- data %>%
    group_by(across(all_of(x_col))) %>%
    summarise(
      k = sum(.data[[response_col]]),
      n = n(),
      p = mean(.data[[response_col]]),
      .groups = "drop"
    ) %>%
    rename(x = all_of(x_col))
  
  gamma_start <- min(obs$p)
  lambda_start <- max(obs$p)
  alpha_start <- median(obs$x)
  beta_start <- (max(obs$x) - min(obs$x)) / 4
  
  fit <- tryCatch({
    nls(
      p ~ gamma + (lambda - gamma) / (1 + exp(-(x - alpha) / beta)),
      data = obs,
      start = list(gamma = gamma_start, lambda = lambda_start,
                   alpha = alpha_start, beta = beta_start),
      algorithm = "port",
      lower = c(gamma = 0, lambda = 0.5, alpha = 0, beta = 0.15),
      upper = c(gamma = 0.5, lambda = 1, alpha = max(obs$x) * 2, beta = max(obs$x)),
      control = nls.control(maxiter = 500, warnOnly = TRUE)
    )
  }, error = function(e) {
    cat("  Fitting error:", e$message, "\n")
    return(NULL)
  })
  
  if(is.null(fit)) return(NULL)
  
  params <- coef(fit)
  
  x_seq <- seq(0, max(obs$x) + 0.5, length.out = 200)
  y_seq <- params["gamma"] + (params["lambda"] - params["gamma"]) / 
    (1 + exp(-(x_seq - params["alpha"]) / params["beta"]))
  
  list(
    params = params,
    threshold = params["alpha"],
    gamma = params["gamma"],
    lambda = params["lambda"],
    beta = params["beta"],
    curve = data.frame(x = x_seq, y = y_seq),
    observed = obs
  )
}

# ============================================================================
# LOAD & CLEAN DATA
# ============================================================================

cat("=== LOADING DATA ===\n")

size_raw <- read_excel("Size Trials.xlsx", sheet = "Sheet1") %>% clean_names()

size_data <- size_raw %>%
  mutate(
    sound = factor(sound),
    actual_size = as.numeric(actual_size),
    visual_angle = convert_to_visual_angle(actual_size),
    response = as.numeric(response),
    turned = if_else(response > 0, 1, 0),
    wasp_id = as.factor(wasp_id)
  ) %>%
  drop_na(actual_size, turned, sound)

cat("Loaded:", nrow(size_data), "rows\n")
cat("Trials per condition:\n")
print(table(size_data$sound))

# ============================================================================
# FIT PSYCHOMETRIC CURVES
# ============================================================================

cat("\n=== FITTING PSYCHOMETRIC CURVES ===\n")

cat("Fitting No Vibration (N)...\n")
fit_N <- suppressWarnings(fit_psychometric_lorenz(size_data %>% filter(sound == "N")))

cat("Fitting Vibration (Y)...\n")
fit_Y <- suppressWarnings(fit_psychometric_lorenz(size_data %>% filter(sound == "Y")))

if(!is.null(fit_N) && !is.null(fit_Y)) {
  thresh_N <- fit_N$threshold
  thresh_Y <- fit_Y$threshold
  
  cat("\nResults:\n")
  cat("  No Vibration: threshold =", round(thresh_N, 2), "°\n")
  cat("    γ =", round(fit_N$gamma, 3), ", λ =", round(fit_N$lambda, 3), 
      ", β =", round(fit_N$beta, 3), "\n")
  cat("  Vibration: threshold =", round(thresh_Y, 2), "°\n")
  cat("    γ =", round(fit_Y$gamma, 3), ", λ =", round(fit_Y$lambda, 3),
      ", β =", round(fit_Y$beta, 3), "\n")
  cat("  Threshold reduction:", round((thresh_N - thresh_Y) / thresh_N * 100, 1), "%\n")
} else {
  stop("Psychometric fitting failed!")
}

# ============================================================================
# FIGURE 5A: WING ANGLE DISTRIBUTIONS
# ============================================================================

cat("\n=== CREATING FIGURE 5 ===\n")

wing_data <- size_data %>% 
  filter(!is.na(wing_angle)) %>%
  mutate(sound_label = factor(ifelse(sound == "N", "No Vibration", "Vibration"),
                              levels = c("No Vibration", "Vibration")))

wing_means <- wing_data %>%
  group_by(sound_label) %>%
  summarise(mean_wing = mean(wing_angle), .groups = "drop")

wing_test <- t.test(wing_angle ~ sound, data = wing_data)

mean_ns <- wing_means$mean_wing[wing_means$sound_label == "No Vibration"]
mean_s <- wing_means$mean_wing[wing_means$sound_label == "Vibration"]

p5a <- ggplot(wing_data, aes(x = wing_angle, fill = sound_label, color = sound_label)) +
  geom_density(alpha = 0.3, linewidth = 0.6) +
  geom_vline(data = wing_means, aes(xintercept = mean_wing, color = sound_label),
             linetype = "dashed", linewidth = 0.5) +
  annotate("text", x = mean_ns - 5, y = Inf,
           label = sprintf("%.0f°", mean_ns),
           vjust = 2, hjust = 0.5, size = 3, color = color_nosound) +
  annotate("text", x = mean_s + 8, y = Inf,
           label = sprintf("%.0f°", mean_s),
           vjust = 2, hjust = 0.5, size = 3, color = color_sound) +
  annotate("text", x = (mean_ns + mean_s)/2, y = Inf,
           label = get_sig_label(wing_test$p.value),
           vjust = 0.5, size = 3.5, color = "black") +
  scale_fill_manual(values = c("No Vibration" = color_nosound, "Vibration" = color_sound)) +
  scale_color_manual(values = c("No Vibration" = color_nosound, "Vibration" = color_sound)) +
  scale_x_continuous(limits = c(0, 160), breaks = seq(0, 150, 25)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "Effect of Vibration on Wing Angle", x = "Wing Angle (°)", y = "Density", tag = "A") +
  theme_pub +
  theme(legend.position = c(0.85, 0.85),
        legend.title = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank())

# ============================================================================
# FIGURE 5B: PSYCHOMETRIC CURVES
# ============================================================================

curves_df <- rbind(
  data.frame(fit_N$curve, sound_label = "No Vibration"),
  data.frame(fit_Y$curve, sound_label = "Vibration")
) %>%
  mutate(sound_label = factor(sound_label, levels = c("No Vibration", "Vibration")))

obs_df <- rbind(
  data.frame(fit_N$observed, sound_label = "No Vibration"),
  data.frame(fit_Y$observed, sound_label = "Vibration")
) %>%
  mutate(sound_label = factor(sound_label, levels = c("No Vibration", "Vibration")))

p5b <- ggplot() +
  geom_line(data = curves_df, 
            aes(x = x, y = y, color = sound_label), 
            linewidth = 0.7) +
  geom_point(data = obs_df, 
             aes(x = x, y = p, color = sound_label, shape = sound_label),
             size = 2) +
  geom_hline(yintercept = 0.5, linetype = "dotted", color = "grey50", linewidth = 0.4) +
  geom_vline(xintercept = thresh_N, linetype = "dashed",
             color = color_nosound, linewidth = 0.5, alpha = 0.7) +
  geom_vline(xintercept = thresh_Y, linetype = "dashed",
             color = color_sound, linewidth = 0.5, alpha = 0.7) +
  annotate("label", x = max(obs_df$x) * 0.95, y = 0.35,
           label = sprintf("No Vibration: %.2f°", thresh_N),
           size = 3, color = color_nosound, hjust = 1,
           fill = "white", label.size = 0) +
  annotate("label", x = max(obs_df$x) * 0.95, y = 0.25,
           label = sprintf("Vibration: %.2f°", thresh_Y),
           size = 3, color = color_sound, hjust = 1,
           fill = "white", label.size = 0) +
  scale_color_manual(values = c("No Vibration" = color_nosound, "Vibration" = color_sound)) +
  scale_shape_manual(values = c("No Vibration" = 16, "Vibration" = 17)) +
  scale_x_continuous(limits = c(0, max(obs_df$x) + 0.3),
                     expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(title = "Vibration Lowers Visual Threshold",
       x = "Visual Angle (°)", y = "P(Turn)", tag = "B",
       color = NULL, shape = NULL) +
  theme_pub +
  theme(legend.position = "none")

# ============================================================================
# FIGURE 5C: AROUSAL-THRESHOLD COUPLING
# ============================================================================

wasps_both <- size_data %>%
  group_by(wasp_id, sound) %>%
  summarise(n = n(), .groups = "drop") %>%
  filter(n >= 5) %>%
  group_by(wasp_id) %>%
  filter(n() == 2) %>%
  pull(wasp_id) %>%
  unique()

cat("Wasps with both conditions (n>=5 each):", length(wasps_both), "\n")

individual_fits <- data.frame()

for(w in wasps_both) {
  wasp_data <- size_data %>% filter(wasp_id == w)
  
  fit_N_ind <- suppressWarnings(tryCatch(
    fit_psychometric_lorenz(wasp_data %>% filter(sound == "N")),
    error = function(e) NULL
  ))
  fit_Y_ind <- suppressWarnings(tryCatch(
    fit_psychometric_lorenz(wasp_data %>% filter(sound == "Y")),
    error = function(e) NULL
  ))
  
  if(!is.null(fit_N_ind) && !is.null(fit_Y_ind)) {
    individual_fits <- rbind(individual_fits, data.frame(
      wasp_id = w,
      thresh_N = fit_N_ind$threshold,
      thresh_Y = fit_Y_ind$threshold
    ))
  }
}

wing_by_wasp <- size_data %>%
  filter(!is.na(wing_angle), wasp_id %in% wasps_both) %>%
  group_by(wasp_id, sound) %>%
  summarise(mean_wing = mean(wing_angle), .groups = "drop") %>%
  pivot_wider(names_from = sound, values_from = mean_wing, 
              names_prefix = "wing_")

combined <- wing_by_wasp %>%
  inner_join(individual_fits, by = "wasp_id")

cat("Wasps with complete data for coupling plot:", nrow(combined), "\n")

if(nrow(combined) >= 3) {
  y_max <- max(c(combined$thresh_N, combined$thresh_Y)) * 1.1
  
  p5c <- ggplot(combined) +
    geom_segment(aes(x = wing_N, y = thresh_N,
                     xend = wing_Y, yend = thresh_Y),
                 arrow = arrow(length = unit(0.08, "cm"), type = "closed"),
                 color = "grey50", linewidth = 0.4, alpha = 0.7) +
    geom_point(aes(x = wing_N, y = thresh_N),
               color = color_nosound, size = 2, shape = 16) +
    geom_point(aes(x = wing_Y, y = thresh_Y),
               color = color_sound, size = 2, shape = 17) +
    geom_text(aes(x = (wing_N + wing_Y)/2, 
                  y = (thresh_N + thresh_Y)/2,
                  label = wasp_id),
              size = 2.5, color = "black", 
              hjust = -0.3, vjust = -0.3) +
    scale_y_continuous(limits = c(0, y_max),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(title = "Wing Angle vs Threshold by Individual",
         x = "Average Wing Angle (°)", y = "Threshold (°)", tag = "C") +
    theme_pub
} else {
  p5c <- ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = "Insufficient data", size = 4) +
    labs(title = "Wing Angle vs Threshold by Individual", tag = "C") +
    theme_pub + theme(axis.text = element_blank(), axis.ticks = element_blank())
}

# Empty 5D placeholder
p5d <- ggplot() + theme_void()

# Combine Figure 5
figure5 <- (p5a | p5b) / (p5c | p5d) +
  plot_annotation(title = "Figure 5: Vibration Effects on Visual Perception",
                  theme = theme(plot.title = element_text(size = 13, face = "bold")))

ggsave("outputs/figure5.png", figure5, width = 8, height = 6, dpi = 600, bg = "white")
cat("Figure 5 saved\n")

# ============================================================================
# FIGURE 6: INDIVIDUAL PSYCHOMETRIC CURVES (now in Supplementary as Fig S3)
# ============================================================================

cat("\n=== CREATING FIGURE 6 ===\n")

individual_plots <- list()
plot_wasps <- head(wasps_both, 6)

for(i in seq_along(plot_wasps)) {
  w <- plot_wasps[i]
  wasp_data <- size_data %>% filter(wasp_id == w)
  
  fit_N_ind <- suppressWarnings(tryCatch(
    fit_psychometric_lorenz(wasp_data %>% filter(sound == "N")),
    error = function(e) NULL
  ))
  fit_Y_ind <- suppressWarnings(tryCatch(
    fit_psychometric_lorenz(wasp_data %>% filter(sound == "Y")),
    error = function(e) NULL
  ))
  
  obs_wasp <- wasp_data %>%
    group_by(visual_angle, sound) %>%
    summarise(p = mean(turned), .groups = "drop") %>%
    mutate(sound_label = factor(ifelse(sound == "N", "No Vibration", "Vibration"),
                                levels = c("No Vibration", "Vibration")))
  
  p <- ggplot(obs_wasp, aes(x = visual_angle, y = p, 
                            color = sound_label, shape = sound_label)) +
    geom_point(size = 2) +
    scale_color_manual(values = c("No Vibration" = color_nosound, "Vibration" = color_sound)) +
    scale_shape_manual(values = c(16, 17)) +
    scale_y_continuous(limits = c(0, 1), labels = percent_format(accuracy = 1),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(title = paste("Wasp", w), x = "Visual Angle (°)", y = "P(Turn)") +
    theme_pub +
    theme(legend.position = "none")
  
  if(!is.null(fit_N_ind)) {
    p <- p + geom_line(data = fit_N_ind$curve, aes(x = x, y = y),
                       color = color_nosound, linewidth = 0.5, inherit.aes = FALSE)
  }
  if(!is.null(fit_Y_ind)) {
    p <- p + geom_line(data = fit_Y_ind$curve, aes(x = x, y = y),
                       color = color_sound, linewidth = 0.5, inherit.aes = FALSE)
  }
  
  individual_plots[[i]] <- p
}

while(length(individual_plots) < 6) {
  individual_plots[[length(individual_plots) + 1]] <- ggplot() + theme_void()
}

figure6 <- (individual_plots[[1]] | individual_plots[[2]] | individual_plots[[3]]) /
  (individual_plots[[4]] | individual_plots[[5]] | individual_plots[[6]]) +
  plot_annotation(title = "Figure 6: Individual Psychometric Curves",
                  theme = theme(plot.title = element_text(size = 13, face = "bold")))

ggsave("outputs/figure6.png", figure6, width = 8, height = 6, dpi = 600, bg = "white")
cat("Figure 6 saved\n")

# ============================================================================
# SUMMARY STATISTICS
# ============================================================================

cat("\n=== SUMMARY STATISTICS ===\n\n")

cat("FIGURE 5:\n")
cat("  Wing angle (No Vibration): mean =", round(mean_ns, 1), "°\n")
cat("  Wing angle (Vibration): mean =", round(mean_s, 1), "°\n")
cat("  Wing angle t-test p-value:", round(wing_test$p.value, 4), "\n")
cat("  Threshold (No Vibration):", round(thresh_N, 2), "°\n")
cat("  Threshold (Vibration):", round(thresh_Y, 2), "°\n")
cat("  Threshold reduction:", round((thresh_N - thresh_Y) / thresh_N * 100, 1), "%\n")
cat("  No Vibration parameters: γ =", round(fit_N$gamma, 3), ", λ =", round(fit_N$lambda, 3), 
    ", β =", round(fit_N$beta, 3), "\n")
cat("  Vibration parameters: γ =", round(fit_Y$gamma, 3), ", λ =", round(fit_Y$lambda, 3),
    ", β =", round(fit_Y$beta, 3), "\n")

cat("\n=== ANALYSIS COMPLETE ===\n")
cat("Files saved to outputs/\n")