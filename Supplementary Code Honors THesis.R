# =============================================================================
# SUPPLEMENTARY FIGURES AND TABLES
# =============================================================================

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(janitor)
library(scales)
library(patchwork)

# Theme - updated: base 10, title 11, axis text 9
theme_pub <- theme_classic(base_size = 10) +
  theme(
    text = element_text(color = "black"),
    plot.title = element_text(size = 11, face = "bold", hjust = 0, margin = margin(0,0,2,0), color = "black"),
    plot.tag = element_text(size = 13, face = "bold", color = "black"),
    axis.title = element_text(size = 10, color = "black"),
    axis.text = element_text(size = 9, color = "black"),
    plot.margin = margin(4, 4, 4, 4, "pt"),
    legend.text = element_text(size = 8, color = "black"),
    legend.key.size = unit(0.4, "cm")
  )

dir.create("outputs/supps", showWarnings = FALSE)

# Helper function - exact p for p >= 0.01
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

# Psychometric function with minimum slope constraint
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
  }, error = function(e) NULL)
  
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

# =============================================================================
# LOAD DATA
# =============================================================================

cat("=== LOADING DATA ===\n")

# Preliminary data (trial-level)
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
    stim_type = as.factor(stim),
    date = as.Date(date)
  )

# Overview data (session-level, for time of day)
overview_data <- read_excel("Prelim Wasp Trials No Sound.xlsx", 
                            sheet = "Overview") %>%
  clean_names()

# Size trials data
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

# Measurements
measurements <- tryCatch({
  read.csv("measurements.csv") %>%
    rename(wasp_id = WaspID) %>%
    mutate(wasp_id = as.factor(wasp_id))
}, error = function(e) {
  cat("Could not load measurements.csv\n")
  return(NULL)
})

cat("Prelim data:", nrow(prelim_data), "rows\n")
cat("Overview data:", nrow(overview_data), "rows\n")
cat("Size data:", nrow(size_data), "rows\n")

# =============================================================================
# FIG S1: TIME OF DAY EFFECTS
# =============================================================================

cat("\n=== FIG S1: TIME OF DAY ===\n")

# Find the morning/afternoon column
if("morning_afternoon" %in% names(overview_data)) {
  time_col <- "morning_afternoon"
} else if("am_pm" %in% names(overview_data)) {
  time_col <- "am_pm"
} else {
  time_col <- names(overview_data)[grepl("morning|afternoon|am|pm|time", names(overview_data), ignore.case = TRUE)][1]
}

cat("Using time column:", time_col, "\n")

if(!is.na(time_col) && time_col %in% names(overview_data)) {
  
  overview_data <- overview_data %>%
    rename(time_of_day = all_of(time_col)) %>%
    mutate(
      time_label = factor(ifelse(time_of_day == 0, "Morning", "Afternoon"),
                          levels = c("Morning", "Afternoon"))
    )
  
  # Find the response column
  resp_col <- names(overview_data)[grepl("response|avg|average|mean", names(overview_data), ignore.case = TRUE)][1]
  cat("Using response column:", resp_col, "\n")
  
  if(!is.na(resp_col)) {
    overview_data <- overview_data %>%
      rename(avg_response = all_of(resp_col)) %>%
      filter(!is.na(time_label) & !is.na(avg_response))
    
    # Summary stats
    time_summary <- overview_data %>%
      group_by(time_label) %>%
      summarise(
        mean_resp = mean(avg_response, na.rm = TRUE),
        se = sd(avg_response, na.rm = TRUE) / sqrt(n()),
        n = n(),
        .groups = "drop"
      )
    
    # T-test
    morning_resp <- overview_data %>% filter(time_label == "Morning") %>% pull(avg_response)
    afternoon_resp <- overview_data %>% filter(time_label == "Afternoon") %>% pull(avg_response)
    time_test <- t.test(morning_resp, afternoon_resp)
    
    cat("Time of day t-test: p =", round(time_test$p.value, 3), "\n")
    cat("Morning mean:", round(mean(morning_resp), 3), "\n")
    cat("Afternoon mean:", round(mean(afternoon_resp), 3), "\n")
    
    bracket_y <- max(time_summary$mean_resp + time_summary$se) * 1.1
    
    fig_s1 <- ggplot(time_summary, aes(x = time_label, y = mean_resp)) +
      geom_col(fill = "grey50", color = "black", width = 0.5, linewidth = 0.3) +
      geom_errorbar(aes(ymin = mean_resp - se, ymax = mean_resp + se),
                    width = 0.2, linewidth = 0.4) +
      annotate("segment", x = 1, xend = 2, y = bracket_y, yend = bracket_y, linewidth = 0.3) +
      annotate("segment", x = 1, xend = 1, y = bracket_y, yend = bracket_y * 0.97, linewidth = 0.3) +
      annotate("segment", x = 2, xend = 2, y = bracket_y, yend = bracket_y * 0.97, linewidth = 0.3) +
      annotate("text", x = 1.5, y = bracket_y * 1.05, 
               label = get_sig_label(time_test$p.value), size = 3.5) +
      scale_y_continuous(limits = c(0, bracket_y * 1.15),
                         expand = expansion(mult = c(0, 0.05))) +
      labs(title = "Figure S1: Time of Day vs Response",
           x = "", y = "Mean Response") +
      theme_pub
    
    ggsave("outputs/supps/fig_s1_time_of_day.png", fig_s1, width = 4, height = 3.5, dpi = 600, bg = "white")
    cat("Fig S1 saved\n")
  }
} else {
  cat("Could not find time of day column\n")
}

# =============================================================================
# FIG S2: MONITOR POSITION EFFECTS
# =============================================================================

cat("\n=== FIG S2: MONITOR POSITION ===\n")

if("monitor" %in% names(prelim_data)) {
  monitor_data <- prelim_data %>%
    filter(!is.na(monitor)) %>%
    group_by(monitor) %>%
    summarise(
      p_turn = mean(turned),
      n = n(),
      se = sqrt(p_turn * (1 - p_turn) / n),
      .groups = "drop"
    ) %>%
    mutate(monitor = factor(monitor))
  
  # ANOVA for monitor effect
  monitor_aov <- aov(turned ~ monitor, data = prelim_data %>% filter(!is.na(monitor)))
  monitor_p <- summary(monitor_aov)[[1]][["Pr(>F)"]][1]
  
  cat("Monitor ANOVA: p =", round(monitor_p, 3), "\n")
  print(monitor_data)
  
  fig_s2 <- ggplot(monitor_data, aes(x = monitor, y = p_turn)) +
    geom_col(fill = "grey50", color = "black", width = 0.6, linewidth = 0.3) +
    geom_errorbar(aes(ymin = p_turn - se, ymax = p_turn + se),
                  width = 0.2, linewidth = 0.4) +
    annotate("text", x = 2.5, y = 0.95, 
             label = paste0("ANOVA: ", get_sig_label(monitor_p)), size = 3.5) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                       labels = percent_format(accuracy = 1),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(title = "Figure S2: Monitor Position vs Response Probability",
         x = "Monitor", y = "P(Turn)") +
    theme_pub
  
  ggsave("outputs/supps/fig_s2_monitor_position.png", fig_s2, width = 4.5, height = 3.5, dpi = 600, bg = "white")
  cat("Fig S2 saved\n")
} else {
  cat("Monitor column not found in data\n")
}

# =============================================================================
# TABLE S1: INDIVIDUAL WASP SUMMARY (EXPERIMENT 1)
# =============================================================================

cat("\n=== TABLE S1: INDIVIDUAL WASP SUMMARY ===\n")

wasp_summary <- prelim_data %>%
  group_by(wasp_id) %>%
  summarise(
    brood_stage = first(brood),
    cell_count = first(cells),
    building = first(building),
    n_trials = n(),
    mean_response = round(mean(response), 2),
    p_turn = round(mean(turned), 2),
    mean_wing_angle = round(mean(wing_angle, na.rm = TRUE), 1),
    .groups = "drop"
  )

# Add weight if available
if(!is.null(measurements)) {
  wasp_summary <- wasp_summary %>%
    left_join(measurements %>% select(wasp_id, weight), by = "wasp_id") %>%
    mutate(weight = round(weight, 1)) %>%
    relocate(weight, .after = cell_count)
}

# Sort by brood stage then wasp_id
wasp_summary <- wasp_summary %>%
  arrange(brood_stage, wasp_id)

print(wasp_summary)

write.csv(wasp_summary, "outputs/supps/table_s1_wasp_summary.csv", row.names = FALSE)
cat("Table S1 saved\n")

# =============================================================================
# FIG S3: INDIVIDUAL PSYCHOMETRIC CURVES
# =============================================================================

cat("\n=== FIG S3: INDIVIDUAL PSYCHOMETRIC CURVES ===\n")

color_nosound <- "#2C3E50"
color_sound <- "#E74C3C"

# Get wasps with both conditions
wasps_both <- size_data %>%
  group_by(wasp_id, sound) %>%
  summarise(n = n(), .groups = "drop") %>%
  filter(n >= 5) %>%
  group_by(wasp_id) %>%
  filter(n() == 2) %>%
  pull(wasp_id) %>%
  unique()

cat("Wasps with both conditions:", length(wasps_both), "\n")

individual_plots <- list()
plot_wasps <- wasps_both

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
    mutate(sound_label = factor(ifelse(sound == "N", "No Sound", "Sound"),
                                levels = c("No Sound", "Sound")))
  
  p <- ggplot(obs_wasp, aes(x = visual_angle, y = p, 
                            color = sound_label, shape = sound_label)) +
    geom_point(size = 2) +
    scale_color_manual(values = c("No Sound" = color_nosound, "Sound" = color_sound)) +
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

# Arrange based on number of wasps
n_wasps <- length(individual_plots)
cat("Creating figure with", n_wasps, "panels\n")

if(n_wasps >= 6) {
  fig_s3 <- (individual_plots[[1]] | individual_plots[[2]] | individual_plots[[3]]) /
    (individual_plots[[4]] | individual_plots[[5]] | 
       if(n_wasps >= 6) individual_plots[[6]] else plot_spacer()) +
    plot_annotation(title = "Figure S3: Individual Psychometric Curves",
                    theme = theme(plot.title = element_text(size = 13, face = "bold")))
} else if(n_wasps == 5) {
  fig_s3 <- (individual_plots[[1]] | individual_plots[[2]] | individual_plots[[3]]) /
    (individual_plots[[4]] | individual_plots[[5]] | plot_spacer()) +
    plot_annotation(title = "Figure S3: Individual Psychometric Curves",
                    theme = theme(plot.title = element_text(size = 13, face = "bold")))
} else if(n_wasps >= 3) {
  fig_s3 <- wrap_plots(individual_plots, ncol = 3) +
    plot_annotation(title = "Figure S3: Individual Psychometric Curves",
                    theme = theme(plot.title = element_text(size = 13, face = "bold")))
} else {
  fig_s3 <- wrap_plots(individual_plots, ncol = n_wasps) +
    plot_annotation(title = "Figure S3: Individual Psychometric Curves",
                    theme = theme(plot.title = element_text(size = 13, face = "bold")))
}

ggsave("outputs/supps/fig_s3_individual_psychometric.png", fig_s3, width = 8, height = 6, dpi = 600, bg = "white")
cat("Fig S3 saved\n")

# =============================================================================
# TABLE S2: INDIVIDUAL PSYCHOMETRIC PARAMETERS
# =============================================================================

cat("\n=== TABLE S2: INDIVIDUAL PSYCHOMETRIC PARAMETERS ===\n")

param_table <- data.frame()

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
    param_table <- rbind(param_table, data.frame(
      wasp_id = w,
      condition = "No Sound",
      threshold_alpha = round(fit_N_ind$threshold, 3),
      slope_beta = round(fit_N_ind$beta, 3),
      lower_gamma = round(fit_N_ind$gamma, 3),
      upper_lambda = round(fit_N_ind$lambda, 3)
    ))
    param_table <- rbind(param_table, data.frame(
      wasp_id = w,
      condition = "Sound",
      threshold_alpha = round(fit_Y_ind$threshold, 3),
      slope_beta = round(fit_Y_ind$beta, 3),
      lower_gamma = round(fit_Y_ind$gamma, 3),
      upper_lambda = round(fit_Y_ind$lambda, 3)
    ))
  }
}

print(param_table)

write.csv(param_table, "outputs/supps/table_s2_psychometric_params.csv", row.names = FALSE)
cat("Table S2 saved\n")

# =============================================================================
# FIG S4: PSYCHOMETRIC FIT RESIDUALS
# =============================================================================

cat("\n=== FIG S4: PSYCHOMETRIC FIT RESIDUALS ===\n")

# Fit pooled data
fit_N <- suppressWarnings(fit_psychometric_lorenz(size_data %>% filter(sound == "N")))
fit_Y <- suppressWarnings(fit_psychometric_lorenz(size_data %>% filter(sound == "Y")))

if(!is.null(fit_N) && !is.null(fit_Y)) {
  # Calculate predicted values
  obs_N <- fit_N$observed %>%
    mutate(
      predicted = fit_N$gamma + (fit_N$lambda - fit_N$gamma) / 
        (1 + exp(-(x - fit_N$threshold) / fit_N$beta)),
      residual = p - predicted,
      condition = "No Sound"
    )
  
  obs_Y <- fit_Y$observed %>%
    mutate(
      predicted = fit_Y$gamma + (fit_Y$lambda - fit_Y$gamma) / 
        (1 + exp(-(x - fit_Y$threshold) / fit_Y$beta)),
      residual = p - predicted,
      condition = "Sound"
    )
  
  residuals_df <- rbind(obs_N, obs_Y) %>%
    mutate(condition = factor(condition, levels = c("No Sound", "Sound")))
  
  # Predicted vs observed (goodness of fit)
  fig_s4 <- ggplot(residuals_df, aes(x = predicted, y = p, color = condition, shape = condition)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.4) +
    geom_point(size = 2.5) +
    scale_color_manual(values = c("No Sound" = color_nosound, "Sound" = color_sound)) +
    scale_shape_manual(values = c(16, 17)) +
    scale_x_continuous(limits = c(0, 1), labels = percent_format(accuracy = 1)) +
    scale_y_continuous(limits = c(0, 1), labels = percent_format(accuracy = 1)) +
    labs(title = "Figure S4: Psychometric Function Goodness of Fit",
         x = "Predicted P(Turn)", y = "Observed P(Turn)") +
    theme_pub +
    theme(legend.position = c(0.2, 0.85),
          legend.title = element_blank(),
          legend.background = element_blank())
  
  # Calculate R-squared
  ss_res_N <- sum(obs_N$residual^2)
  ss_tot_N <- sum((obs_N$p - mean(obs_N$p))^2)
  r2_N <- 1 - ss_res_N / ss_tot_N
  
  ss_res_Y <- sum(obs_Y$residual^2)
  ss_tot_Y <- sum((obs_Y$p - mean(obs_Y$p))^2)
  r2_Y <- 1 - ss_res_Y / ss_tot_Y
  
  cat("R-squared (No Sound):", round(r2_N, 3), "\n")
  cat("R-squared (Sound):", round(r2_Y, 3), "\n")
  
  ggsave("outputs/supps/fig_s4_goodness_of_fit.png", fig_s4, width = 4.5, height = 4, dpi = 600, bg = "white")
  cat("Fig S4 saved\n")
}

# =============================================================================
# SUMMARY
# =============================================================================

cat("\n=== SUPPLEMENTARY MATERIALS COMPLETE ===\n")
cat("Files saved to outputs/supps/\n")
cat("\nSupplementary figures:\n")
cat("  Fig S1: Time of day effects\n")
cat("  Fig S2: Monitor position effects\n")
cat("  Fig S3: Individual psychometric curves\n")
cat("  Fig S4: Psychometric goodness of fit\n")
cat("\nSupplementary tables:\n")
cat("  Table S1: Individual wasp summary (Experiment 1)\n")
cat("  Table S2: Individual psychometric parameters (Experiment 2)\n")