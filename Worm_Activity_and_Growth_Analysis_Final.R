# Worm Activity and Growth Analysis
#
# Analysis and figures for "Impacts of a Simulated Green Ammonia Leak on the
# Physiology and Activity of a Common Tubeworm". Spirorbis spirorbis exposed to
# a 24 h ammonia pulse (0, 0.25, 0.5, 1, 2.5 or 5 mM), then followed for five
# weeks in clean seawater.
#
# Outputs:
#   output/figures                  Figures 2, 3 (PNG and PDF) and S2-S5 (PNG)
#   output/figures/separate_panels  Panels 2a-3c as PDF
#   output/tables                   Tables 1, S2 and S3
#   output/statistics               Unrounded statistics behind figures and tables
#   output/session_info.txt         R and package versions
#
# Figures use the Inter font; PDFs need cairo (XQuartz on macOS).

library(tidyverse)
library(car)           # Type II ANOVA, Levene's test
library(emmeans)       # adjusted means and contrasts
library(FSA)           # Dunn's test
library(rcompanion)    # Scheirer-Ray-Hare test
library(multcompView)  # compact letter displays
library(patchwork)     # multi-panel figures
library(scales)        # percentage axes

# ---- Set-up ------------------------------------------------------------------

fig_dir   <- "output/figures"
panel_dir <- file.path(fig_dir, "separate_panels")
tab_dir   <- "output/tables"
stat_dir  <- "output/statistics"
for (d in c(fig_dir, panel_dir, tab_dir, stat_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), "output/session_info.txt")

figure_file <- function(number, type = "png", dir = fig_dir) {
  file.path(dir, paste0("Figure_", number, ".", type))
}
table_file  <- function(number) file.path(tab_dir, paste0("Table_", number, ".csv"))
stat_file   <- function(item, what) file.path(stat_dir, paste0(item, "_", what, ".csv"))

fig_font <- "Inter"
if (!fig_font %in% systemfonts::system_fonts()$family) {
  message("Font '", fig_font, "' not installed; using default sans-serif.")
}

base_size <- 15
theme_thesis <- function() {
  theme_classic(base_size = base_size, base_family = fig_font) +
    theme(axis.title       = element_text(size = base_size),
          axis.text        = element_text(size = base_size - 2, colour = "black"),
          legend.title     = element_text(size = base_size - 1),
          legend.text      = element_text(size = base_size - 2),
          strip.text       = element_text(size = base_size - 2),
          strip.background = element_rect(fill = "grey92", colour = NA),
          plot.title       = element_text(size = base_size - 1),
          plot.tag         = element_text(size = base_size + 2, face = "bold"))
}
theme_set(theme_thesis())

conc_levels  <- c("0", "0.25", "0.5", "1", "2.5", "5")
conc_colours <- setNames(viridisLite::viridis(6, end = 0.92), conc_levels)
conc_shapes  <- setNames(c(16, 17, 15, 18, 8, 4), conc_levels)
x_lab        <- "Ammonia concentration (mM)"
letter_size  <- 6

# Fixed jitter seeds so points are placed identically across runs
jitter_seed <- c(S3a = 1235143119, `3a` = 1756553742, `3b` = 1891765162,
                 `3c` = 120710262, `2a` = 220886245, `2b` = 1962112014)
jitter_x <- function(panel) position_jitter(width = 0.15, height = 0, seed = jitter_seed[[panel]])

conc_factor <- function(x) {
  factor(as.numeric(as.character(x)), levels = as.numeric(conc_levels), labels = conc_levels)
}

save_fig <- function(plot, number, width, height) {
  ggsave(figure_file(number), plot, width = width, height = height,
         dpi = 300, bg = "white", device = ragg::agg_png)
}

# Vector PDF, laid out on the PNG device so it matches the PNG
save_pdf <- function(plot, number, width, height, dir = fig_dir) {
  if (!capabilities("cairo")) {
    message("Figure_", number, ".pdf not written: cairo unavailable.")
    return(invisible(NULL))
  }
  ragg::agg_png(tempfile(fileext = ".png"), width = width, height = height, units = "in", res = 300)
  layout <- if (inherits(plot, "patchwork")) patchwork::patchworkGrob(plot) else ggplotGrob(plot)
  fixed_w <- grid::unitType(layout$widths)  != "null"
  fixed_h <- grid::unitType(layout$heights) != "null"
  layout$widths[fixed_w]  <- grid::convertWidth(layout$widths[fixed_w],   "mm")
  layout$heights[fixed_h] <- grid::convertHeight(layout$heights[fixed_h], "mm")
  dev.off()
  whole_points <- function(inches) (round(inches * 72) + 0.5) / 72
  grDevices::cairo_pdf(figure_file(number, "pdf", dir), width = whole_points(width),
                       height = whole_points(height), bg = "white")
  grid::grid.draw(layout)
  invisible(dev.off())
}

tagged <- function(plot, letter) plot + labs(tag = paste0("(", letter, ")"))

# Dunn's test, Holm-corrected
dunn_holm <- function(x, g) {
  res <- dunnTest(x ~ g, data = data.frame(x = x, g = factor(g)), method = "holm")$res
  tibble(comparison = gsub(" ", "", res$Comparison),
         z = res$Z,
         p_unadj = res$P.unadj,
         p_adj = pmin(res$P.adj, 1),
         group1 = sub("-.*", "", comparison),
         group2 = sub(".*-", "", comparison))
}

# Compact letter display (alpha = 0.05), letters relabelled to run from the control
compact_letters <- function(pairwise, levels_order) {
  p <- setNames(pairwise$p_adj, paste(pairwise$group1, pairwise$group2, sep = "-"))
  lets <- multcompLetters(p, threshold = 0.05)$Letters[levels_order]
  old_order <- unique(unlist(strsplit(lets, "")))
  new_names <- setNames(letters[seq_along(old_order)], old_order)
  lets <- sapply(strsplit(lets, ""), function(ch) paste(sort(new_names[ch]), collapse = ""))
  tibble(concentration = factor(levels_order, levels = levels_order), letters = unname(lets))
}

# ---- Tube growth: data and initial size --------------------------------------

dat <- read_csv("Worm Data - Worm Growth.csv", show_col_types = FALSE)
names(dat) <- tolower(make.names(names(dat)))

# 3 x IQR outlier fence for tube width
width_q   <- quantile(dat$width, c(0.25, 0.75), na.rm = TRUE)
width_iqr <- unname(diff(width_q))
fence_lo  <- max(0, width_q[1] - 3 * width_iqr)
fence_hi  <- width_q[2] + 3 * width_iqr

dat <- dat %>%
  mutate(width_clean   = if_else(width < fence_lo | width > fence_hi, NA_real_, width),
         replicate     = factor(replicate),
         concentration = conc_factor(concentration))
cat("Width values excluded by the 3 x IQR fence:", sum(is.na(dat$width_clean)), "\n")

# Initial size balance among treatments
initial_summary <- dat %>%
  group_by(concentration) %>%
  summarise(n_worms = n(),
            median_initial = median(initial), mean_initial = mean(initial),
            sd_initial = sd(initial), min_initial = min(initial), max_initial = max(initial),
            .groups = "drop")
worms_by_rep <- dat %>% count(concentration, replicate, name = "n_worms")
write_csv(initial_summary, stat_file("Figure_S3", "initial_diameter_summary"))
write_csv(worms_by_rep,    stat_file("Figure_3", "worms_per_replicate"))

aov_initial <- aov(initial ~ concentration, data = dat)
aov_table   <- summary(aov_initial)[[1]]
kw_initial  <- kruskal.test(initial ~ concentration, data = dat)
initial_omnibus <- tibble(
  test      = c("One-way ANOVA", "Kruskal-Wallis"),
  statistic = c(aov_table["concentration", "F value"], unname(kw_initial$statistic)),
  df1       = c(aov_table["concentration", "Df"], unname(kw_initial$parameter)),
  df2       = c(aov_table["Residuals", "Df"], NA),
  p_value   = c(aov_table["concentration", "Pr(>F)"], kw_initial$p.value)
)
write_csv(initial_omnibus, stat_file("Figure_S3", "anova_and_kruskal_wallis"))

dunn_initial <- dunn_holm(dat$initial, dat$concentration)
cld_initial  <- compact_letters(dunn_initial, conc_levels)
write_csv(dunn_initial, stat_file("Figure_S3", "dunn_holm"))
write_csv(cld_initial,  stat_file("Figure_S3", "letters"))

# ---- Tube growth: ANCOVA on replicate medians --------------------------------

# Replicate beaker is the experimental unit: one median per beaker
rep_meds <- dat %>%
  group_by(concentration, replicate) %>%
  summarise(n_worms     = n(),
            initial_med = median(initial),
            final_med   = median(final),
            growth_med  = median(growth),
            width_med   = median(width_clean, na.rm = TRUE),
            .groups = "drop")
write_csv(rep_meds, stat_file("Figure_3", "replicate_medians"))

grand_mean_init <- mean(rep_meds$initial_med)
cat("Grand-mean initial diameter of the replicate medians:", round(grand_mean_init, 1), "um\n")

endpoints <- tribble(
  ~response,    ~raw,          ~label,                              ~table_name,
  "growth_med", "growth",      "Tube growth (µm)",                  "Tube growth",
  "final_med",  "final",       "Final tube diameter (µm)",          "Final tube diameter",
  "width_med",  "width_clean", "Tube width at final aperture (µm)", "Tube width"
)

# ANCOVA (Type II), adjusted means, Tukey pairwise and linear-trend contrasts
fit_endpoint <- function(resp, label) {
  d   <- rep_meds %>% mutate(value = .data[[resp]])
  fit <- aov(value ~ concentration + initial_med, data = d)
  tab <- as.data.frame(Anova(fit, type = "II"))
  omnibus <- tibble(response = resp, label = label,
                    conc_F   = tab["concentration", "F value"],
                    conc_df1 = tab["concentration", "Df"],
                    res_df   = tab["Residuals", "Df"],
                    conc_p   = tab["concentration", "Pr(>F)"],
                    init_F   = tab["initial_med", "F value"],
                    init_p   = tab["initial_med", "Pr(>F)"])

  emm <- emmeans(fit, ~ concentration, at = list(initial_med = grand_mean_init))
  pw  <- contrast(emm, method = "revpairwise", adjust = "tukey")
  pairwise <- as.data.frame(summary(pw)) %>%
    inner_join(as.data.frame(confint(pw)) %>% select(contrast, lower.CL, upper.CL), by = "contrast") %>%
    transmute(response = resp, label = label,
              comparison = gsub("concentration|\\s+", "", contrast),
              group1 = sub("-.*", "", comparison),
              group2 = sub(".*-", "", comparison),
              diff = estimate, lwr = lower.CL, upr = upper.CL, p_adj = p.value)
  adj_means <- as.data.frame(emm) %>%
    transmute(response = resp,
              concentration = factor(concentration, levels = conc_levels),
              adj_mean = emmean, adj_se = SE, adj_lcl = lower.CL, adj_ucl = upper.CL)

  poly_contrasts <- as.data.frame(summary(contrast(emm, method = "poly")))
  linear <- poly_contrasts[poly_contrasts$contrast == "linear", ]
  trend  <- tibble(response = resp, label = label,
                   estimate = linear$estimate, SE = linear$SE, df = linear$df,
                   t_ratio = linear$t.ratio, p_value = linear$p.value)

  list(fit = fit, omnibus = omnibus, pairwise = pairwise,
       letters = compact_letters(pairwise, conc_levels) %>% mutate(response = resp),
       adj_means = adj_means, trend = trend)
}

growth_fits <- map2(endpoints$response, endpoints$label, fit_endpoint) %>%
  set_names(endpoints$response)

omnibus <- map(growth_fits, "omnibus") %>% bind_rows() %>%
  mutate(conc_p_bh = p.adjust(conc_p, method = "BH"))
tukey_all <- map(growth_fits, "pairwise")  %>% bind_rows()
cld_all   <- map(growth_fits, "letters")   %>% bind_rows()
emm_all   <- map(growth_fits, "adj_means") %>% bind_rows()
trend_all <- map(growth_fits, "trend")     %>% bind_rows()

write_csv(omnibus,   stat_file("Figure_3", "ancova"))
write_csv(tukey_all, stat_file("Table_S3", "tukey_pairwise"))
write_csv(cld_all,   stat_file("Figure_3", "letters"))
write_csv(emm_all,   stat_file("Table_1", "adjusted_means"))
write_csv(trend_all, stat_file("Figure_3", "linear_trend"))

pct <- emm_all %>%
  group_by(response) %>%
  mutate(pct_of_control = 100 * adj_mean / adj_mean[concentration == "0"]) %>%
  ungroup()
write_csv(pct, stat_file("Table_1", "adjusted_means_pct_of_control"))

raw_desc <- dat %>%
  group_by(concentration) %>%
  summarise(n = n(),
            growth_mean = mean(growth), growth_median = median(growth),
            final_mean = mean(final), width_mean = mean(width_clean, na.rm = TRUE),
            growth_over_initial_median = median(growth / initial),
            non_growers = sum(growth == 0),
            .groups = "drop")
write_csv(raw_desc, stat_file("Table_1", "worm_descriptives"))

cov_slopes <- dat %>%
  group_by(concentration) %>%
  summarise(r = cor(initial, growth), slope = coef(lm(growth ~ initial))[2], .groups = "drop")
write_csv(cov_slopes, stat_file("Figure_S5", "correlation_and_slope"))

# ---- Figure S3: initial diameter by treatment --------------------------------

letter_pos <- cld_initial %>% mutate(letter_y = max(dat$initial) * 1.04)

pS3a <- ggplot(dat, aes(concentration, initial, fill = concentration)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.75, width = 0.6, linewidth = 0.5) +
  geom_point(position = jitter_x("S3a"), size = 0.9, colour = "black", alpha = 0.35) +
  geom_text(data = letter_pos, aes(concentration, letter_y, label = letters),
            inherit.aes = FALSE, size = letter_size, fontface = "bold", family = fig_font) +
  scale_fill_manual(values = conc_colours, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.06))) +
  labs(x = x_lab, y = "Initial tube diameter (µm)")

pS3b <- ggplot(dat, aes(initial, fill = concentration)) +
  geom_histogram(bins = 25, alpha = 0.85, colour = "grey30", linewidth = 0.2) +
  facet_wrap(~ concentration, ncol = 2,
             labeller = labeller(concentration = function(x) paste0(x, " mM"))) +
  scale_fill_manual(values = conc_colours, guide = "none") +
  scale_x_continuous(breaks = c(0, 1000, 2000), labels = c("0", "1000", "2000")) +
  labs(x = "Initial tube diameter (µm)", y = "Number of worms")

figS3 <- (pS3a | pS3b) + plot_layout(widths = c(1.15, 1)) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
save_fig(figS3, "S3", width = 10.5, height = 5.6)

# ---- Figure 3: growth endpoints ----------------------------------------------

# Individual worms as box plots; replicate medians as white diamonds
growth_panel <- function(raw_col, resp, ylab, panel) {
  letter_pos <- cld_all %>%
    filter(response == resp) %>%
    mutate(letter_y = max(dat[[raw_col]], na.rm = TRUE) * 1.04)
  ggplot(dat, aes(concentration, .data[[raw_col]], fill = concentration)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.75, width = 0.6, linewidth = 0.5, na.rm = TRUE) +
    geom_point(position = jitter_x(panel), size = 0.7, colour = "black", alpha = 0.2, na.rm = TRUE) +
    geom_point(data = rep_meds, aes(concentration, .data[[resp]]), inherit.aes = FALSE,
               shape = 23, size = 3.2, fill = "white", colour = "black", stroke = 1.1) +
    geom_text(data = letter_pos, aes(concentration, letter_y, label = letters),
              inherit.aes = FALSE, size = letter_size, fontface = "bold", family = fig_font) +
    scale_fill_manual(values = conc_colours, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
    labs(x = x_lab, y = ylab)
}

p3a <- growth_panel("growth",      "growth_med", "Tube growth (µm)",                  "3a")
p3b <- growth_panel("final",       "final_med",  "Final tube diameter (µm)",          "3b")
p3c <- growth_panel("width_clean", "width_med",  "Tube width at final aperture (µm)", "3c")

narrow_x_title <- theme(axis.title.x = element_text(size = base_size - 1))
fig3 <- (p3a | p3b | p3c) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  narrow_x_title
save_fig(fig3, "3", width = 13, height = 4.9)
save_pdf(fig3, "3", width = 13, height = 4.9)
save_pdf(tagged(p3a, "a") + narrow_x_title, "3a", width = 13 / 3, height = 4.9, dir = panel_dir)
save_pdf(tagged(p3b, "b") + narrow_x_title, "3b", width = 13 / 3, height = 4.9, dir = panel_dir)
save_pdf(tagged(p3c, "c") + narrow_x_title, "3c", width = 13 / 3, height = 4.9, dir = panel_dir)

# ---- Figure S5: growth against initial size ----------------------------------

figS5 <- ggplot(dat, aes(initial, growth, colour = concentration)) +
  geom_point(alpha = 0.35, size = 1.2) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 1.1) +
  scale_colour_manual(values = conc_colours, name = "Ammonia\n(mM)") +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 3))) +
  theme(legend.position = "right", legend.key.size = unit(0.5, "cm")) +
  labs(x = "Initial tube diameter (µm)", y = "Tube growth (µm)")
save_fig(figS5, "S5", width = 7.5, height = 5.2)

# ---- Figure S4: growth model diagnostics -------------------------------------

ragg::agg_png(figure_file("S4"), width = 2400, height = 3000, res = 220)
par(mfrow = c(3, 2), mar = c(4.5, 4.5, 3, 1), cex.lab = 1.3, cex.axis = 1.15, cex.main = 1.3,
    family = fig_font)
for (i in seq_len(nrow(endpoints))) {
  fit <- growth_fits[[endpoints$response[i]]]$fit
  plot(fitted(fit), residuals(fit), xlab = "Fitted values", ylab = "Residuals",
       main = paste0(endpoints$label[i], ": residuals vs fitted"), pch = 16)
  abline(h = 0, lty = 2, col = "grey50")
  qqnorm(residuals(fit), main = paste0(endpoints$label[i], ": normal Q-Q"), pch = 16)
  qqline(residuals(fit), col = "steelblue", lwd = 2)
}
dev.off()

shapiro_growth <- map(growth_fits, function(f) {
  s <- shapiro.test(residuals(f$fit))
  tibble(W = s$statistic, p = s$p.value)
}) %>% bind_rows(.id = "response")
write_csv(shapiro_growth, stat_file("Figure_S4", "shapiro_wilk"))

# ---- Activity: five-week recovery --------------------------------------------

act1 <- read_csv("Worm Data - Worm Activity I.csv", show_col_types = FALSE) %>%
  mutate(prop_out      = out / total,
         concentration = conc_factor(concentration),
         week          = factor(week, levels = sort(unique(week))))
cat("Five-week activity: N =", nrow(act1), "\n")

sum1_cell <- act1 %>%
  group_by(concentration, week) %>%
  summarise(n = n(), mean_prop = mean(prop_out), median_prop = median(prop_out),
            sd_prop = sd(prop_out), se_prop = sd_prop / sqrt(n), .groups = "drop")
sum1_conc <- act1 %>%
  group_by(concentration) %>%
  summarise(n = n(), mean_prop = mean(prop_out), median_prop = median(prop_out),
            sd_prop = sd(prop_out), se_prop = sd_prop / sqrt(n), .groups = "drop")
sum1_week <- act1 %>%
  group_by(week) %>%
  summarise(n = n(), mean_prop = mean(prop_out), se_prop = sd(prop_out) / sqrt(n), .groups = "drop")
write_csv(sum1_cell, stat_file("Figure_2c", "summary_by_concentration_and_week"))
write_csv(sum1_conc, stat_file("Figure_2b", "summary_by_concentration"))
write_csv(sum1_week, stat_file("Figure_2c", "summary_by_week"))
write_csv(act1 %>% count(concentration, week), stat_file("Figure_2c", "n_per_concentration_and_week"))

# Parametric assumptions not met, so Scheirer-Ray-Hare followed by Dunn's tests
fit1_full <- lm(prop_out ~ concentration * week, data = act1)
shap1 <- shapiro.test(residuals(fit1_full))
lev1  <- leveneTest(prop_out ~ interaction(concentration, week), data = act1)
write_csv(tibble(shapiro_W = shap1$statistic, shapiro_p = shap1$p.value,
                 levene_F = lev1[1, "F value"], levene_p = lev1[1, "Pr(>F)"]),
          stat_file("Figure_S2", "assumption_checks_five_week"))

srh1_raw <- scheirerRayHare(prop_out ~ concentration + week, data = act1, type = 2, verbose = FALSE)
srh1_raw <- as.data.frame(srh1_raw)[1:3, ]
srh1 <- tibble(term    = c("concentration", "week", "concentration:week"),
               df      = srh1_raw$Df,
               H       = srh1_raw$H,
               p_value = srh1_raw$p.value)
write_csv(srh1, stat_file("Figure_2b", "scheirer_ray_hare"))

dunn1      <- dunn_holm(act1$prop_out, act1$concentration)
cld1       <- compact_letters(dunn1, conc_levels)
dunn1_week <- dunn_holm(act1$prop_out, act1$week)
write_csv(dunn1,      stat_file("Table_S2", "dunn_holm_five_week"))
write_csv(cld1,       stat_file("Figure_2b", "letters"))
write_csv(dunn1_week, stat_file("Figure_2c", "dunn_holm_between_weeks"))

# ---- Figure 2c: weekly activity ----------------------------------------------

pd <- position_dodge(width = 0.35)
p2c <- ggplot(sum1_cell, aes(week, mean_prop, colour = concentration,
                              group = concentration, shape = concentration)) +
  geom_errorbar(aes(ymin = pmax(mean_prop - se_prop, 0), ymax = mean_prop + se_prop),
                width = 0.25, linewidth = 0.7, position = pd) +
  geom_line(linewidth = 1.1, position = pd) +
  geom_point(size = 3.8, position = pd) +
  scale_colour_manual(values = conc_colours, name = "Ammonia\n(mM)") +
  scale_shape_manual(values = conc_shapes, name = "Ammonia\n(mM)") +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 0.8),
                     breaks = seq(0, 0.8, 0.2), expand = expansion(mult = c(0, 0.03))) +
  scale_x_discrete(labels = function(x) paste("Week", x)) +
  theme(legend.position = "right") +
  labs(x = "Week after exposure", y = "Time outside tube (%)",
       title = "Five-week experiment, by week (mean ± SE)")

# ---- Activity: end of 24 h exposure ------------------------------------------

act2 <- read_csv("Worm Data - Worm Activity II.csv", show_col_types = FALSE) %>%
  mutate(prop_out      = out / total,
         concentration = conc_factor(concentration))
cat("Acute activity: N =", nrow(act2), "\n")

sum2 <- act2 %>%
  group_by(concentration) %>%
  summarise(n = n(), mean_prop = mean(prop_out), median_prop = median(prop_out),
            sd_prop = sd(prop_out), se_prop = sd_prop / sqrt(n), .groups = "drop")
write_csv(sum2, stat_file("Figure_2a", "summary_by_concentration"))

fit2_lm <- lm(prop_out ~ concentration, data = act2)
shap2 <- shapiro.test(residuals(fit2_lm))
lev2  <- leveneTest(prop_out ~ concentration, data = act2)
kw2   <- kruskal.test(prop_out ~ concentration, data = act2)
write_csv(tibble(test = "Kruskal-Wallis",
                 chi2 = unname(kw2$statistic), df = unname(kw2$parameter), p_value = kw2$p.value),
          stat_file("Figure_2a", "kruskal_wallis"))
write_csv(tibble(shapiro_W = shap2$statistic, shapiro_p = shap2$p.value,
                 levene_F = lev2[1, "F value"], levene_p = lev2[1, "Pr(>F)"]),
          stat_file("Figure_S2", "assumption_checks_acute"))

dunn2 <- dunn_holm(act2$prop_out, act2$concentration)
cld2  <- compact_letters(dunn2, conc_levels)
write_csv(dunn2, stat_file("Table_S2", "dunn_holm_acute"))
write_csv(cld2,  stat_file("Figure_2a", "letters"))

# ---- Figure 2: activity ------------------------------------------------------

activity_panel <- function(d, cld, title, panel) {
  letter_pos <- cld %>% mutate(letter_y = 1.06)
  ggplot(d, aes(concentration, prop_out, fill = concentration)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.75, width = 0.6, linewidth = 0.5) +
    geom_point(position = jitter_x(panel), size = 1.6, colour = "black", alpha = 0.5) +
    geom_text(data = letter_pos, aes(concentration, letter_y, label = letters),
              inherit.aes = FALSE, size = letter_size, fontface = "bold", family = fig_font) +
    scale_fill_manual(values = conc_colours, guide = "none") +
    scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1.12),
                       breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0))) +
    labs(x = x_lab, y = "Time outside tube (%)", title = title)
}

p2a <- activity_panel(act2, cld2, "End of the 24 h exposure",               "2a")
p2b <- activity_panel(act1, cld1, "Five-week experiment, weeks 1–5 pooled", "2b")

fig2 <- (p2a | p2b) / p2c +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
save_fig(fig2, "2", width = 10.5, height = 9.6)
save_pdf(fig2, "2", width = 10.5, height = 9.6)
save_pdf(tagged(p2a, "a"), "2a", width = 5.25, height = 4.8, dir = panel_dir)
save_pdf(tagged(p2b, "b"), "2b", width = 5.25, height = 4.8, dir = panel_dir)
save_pdf(tagged(p2c, "c"), "2c", width = 10.5, height = 4.8, dir = panel_dir)

# ---- Figure S2: activity model diagnostics -----------------------------------

ragg::agg_png(figure_file("S2"), width = 2400, height = 2000, res = 220)
par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 1), cex.lab = 1.3, cex.axis = 1.15, cex.main = 1.3,
    family = fig_font)
plot(fitted(fit1_full), residuals(fit1_full), xlab = "Fitted values", ylab = "Residuals",
     main = "Five-week activity: residuals vs fitted", pch = 16)
abline(h = 0, lty = 2, col = "grey50")
qqnorm(residuals(fit1_full), main = "Five-week activity: normal Q-Q", pch = 16)
qqline(residuals(fit1_full), col = "steelblue", lwd = 2)
plot(fitted(fit2_lm), residuals(fit2_lm), xlab = "Fitted values", ylab = "Residuals",
     main = "24 h activity: residuals vs fitted", pch = 16)
abline(h = 0, lty = 2, col = "grey50")
qqnorm(residuals(fit2_lm), main = "24 h activity: normal Q-Q", pch = 16)
qqline(residuals(fit2_lm), col = "steelblue", lwd = 2)
dev.off()

# ---- Tables 1, S2 and S3 -----------------------------------------------------

fmt_number <- function(x, digits = 0) {
  x <- round(x, digits)
  x[x == 0] <- 0  # avoid "-0"
  sub("-", "\u2212", formatC(x, format = "f", digits = digits, big.mark = ","), fixed = TRUE)
}
fmt_p <- function(p) if_else(p < 0.001, "< 0.001", formatC(p, format = "f", digits = 3))

# Table 1: adjusted means ± SE with letters, and worms with no new tube
table_1 <- emm_all %>%
  left_join(cld_all, by = c("response", "concentration")) %>%
  mutate(cell = paste0(fmt_number(adj_mean), " ± ", fmt_number(adj_se), " ", letters)) %>%
  select(concentration, response, cell) %>%
  pivot_wider(names_from = response, values_from = cell) %>%
  left_join(raw_desc %>% transmute(concentration, no_new_tube = paste(non_growers, "of", n)),
            by = "concentration") %>%
  transmute(`Nominal concentration (mM)`      = concentration,
            `Tube growth (µm)`                = growth_med,
            `Final tube diameter (µm)`        = final_med,
            `Tube width (µm)`                 = width_med,
            `Worms with no new tube (n of N)` = no_new_tube)

# Table S2: Dunn's comparisons for activity
dunn_rows <- function(d, dataset) {
  d %>%
    arrange(match(group2, conc_levels), match(group1, conc_levels)) %>%
    transmute(Dataset           = dataset,
              `Comparison (mM)` = paste(group1, "vs", group2),
              z                 = fmt_number(z, 2),
              `p (unadjusted)`  = fmt_p(p_unadj),
              `p (Holm)`        = fmt_p(p_adj))
}
table_S2 <- bind_rows(dunn_rows(dunn1, "Five-week (weeks 1–5 pooled)"),
                      dunn_rows(dunn2, "End of 24 h exposure"))

# Table S3: Tukey comparisons of adjusted means for growth endpoints
table_S3 <- tukey_all %>%
  mutate(endpoint = endpoints$table_name[match(response, endpoints$response)]) %>%
  arrange(match(response, endpoints$response),
          match(group1, conc_levels), match(group2, conc_levels)) %>%
  transmute(Endpoint          = endpoint,
            `Comparison (mM)` = paste(group1, "vs", group2),
            `Difference (µm)` = fmt_number(diff),
            `95% CI (µm)`     = paste(fmt_number(lwr), "to", fmt_number(upr)),
            `p (Tukey)`       = fmt_p(p_adj))

write_excel_csv(table_1,  table_file("1"))
write_excel_csv(table_S2, table_file("S2"))
write_excel_csv(table_S3, table_file("S3"))

# ---- Console summary ---------------------------------------------------------

cat("\n--- Initial size ---\n")
print(initial_omnibus)
print(cld_initial)

cat("\n--- Growth ANCOVA ---\n")
print(omnibus %>% select(response, conc_F, conc_df1, res_df, conc_p, conc_p_bh, init_F, init_p))
print(cld_all %>% pivot_wider(names_from = response, values_from = letters))

cat("\n--- Linear trend ---\n")
print(trend_all)
print(pct %>% select(response, concentration, adj_mean, adj_se, pct_of_control), n = 30)

cat("\n--- Five-week activity ---\n")
print(srh1)
print(cld1)
print(sum1_conc)
print(sum1_cell, n = 40)

cat("\n--- Acute activity ---\n")
print(kw2)
print(cld2)
print(sum2)

cat("\n--- Files in the output folder ---\n")
cat(list.files("output", recursive = TRUE), sep = "\n")
