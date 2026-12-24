## Figures from the tables written by 05_collect.R.
source("config.R"); suppressPackageStartupMessages(library(ggplot2))
tab <- function(f) file.path(run_dir, "tables", f)
fig <- function(p, name, w, h) {
  ggsave(file.path(run_dir, "figures", paste0(name, ".png")), p, width = w, height = h, dpi = 400, bg = "white")
  say("wrote %s", name)
}
theme_set(theme_classic(base_size = 8) + theme(strip.background = element_blank(),
  strip.text = element_text(size = 8), axis.text = element_text(size = 7, colour = "black"),
  legend.position = "bottom", legend.key.width = grid::unit(9, "mm")))
label <- c(A_const = "A, log(y + 0.5)", A_floor = "A, zeros at minimum", A_missing = "A, zeros missing",
           B = "B, threshold", C = "C, hurdle", D = "D, Tobit", complete = "Complete records")
col <- c(A_const = "#0072B2", A_floor = "#56B4E9", A_missing = "#6B6B6B", B = "#E69F00", C = "#D55E00",
         D = "#009E73", complete = "black")
lty <- c(A_const = "solid", A_floor = "22", A_missing = "12", B = "solid", C = "solid", D = "42", complete = "11")
shp <- c(A_const = 16, A_floor = 1, A_missing = 4, B = 17, C = 15, D = 18, complete = NA)
sc <- function() list(
  scale_colour_manual(values = col, labels = label, name = NULL),
  scale_linetype_manual(values = lty, labels = label, name = NULL),
  scale_shape_manual(values = shp, labels = label, name = NULL, na.translate = TRUE),
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)))
mech <- function(m, rg) factor(ifelse(m == "separate", sprintf("Separate, rg = %.1f", rg),
  ifelse(m == "tail", "Lower tail, by chance", "Hard threshold")),
  c(sprintf("Separate, rg = %.1f", sort(unique(cfg$mechanisms$rg))), "Lower tail, by chance", "Hard threshold"))
pct <- function(x) paste0(100 * x, "%")
model_factor <- function(d) { d <- d[d$model %in% names(label), ]; d$model <- factor(d$model, names(label)); d }

if (file.exists(tab("simulation_summary.csv"))) {
  s <- model_factor(read.csv(tab("simulation_summary.csv"))); s$panel <- mech(s$mechanism, s$rg)
  s$h <- factor(sprintf("h2 = %.2f", s$h2))
  ## accuracy: correlation with the true value; bars are standard errors over replicates
  lines <- function(v, ylab, name) {
    s$v <- s[[v]]; s$se <- s[[paste0(v, "_se")]]
    fig(ggplot(s, aes(zero, v, colour = model, linetype = model, shape = model)) +
      geom_errorbar(aes(ymin = v - se, ymax = v + se), width = 0, linetype = "solid", linewidth = 0.3, na.rm = TRUE) +
      geom_line(linewidth = 0.4) + geom_point(size = 1.1, na.rm = TRUE) + facet_grid(h ~ panel) + sc() +
      scale_x_continuous(labels = pct, breaks = c(.2, .5, .8)) + labs(x = "Records equal to zero", y = ylab), name, 7.2, 1.2 + 1.15 * nlevels(s$h))
  }
  lines("r_expected", "Accuracy, expected phenotype", "sim_accuracy_expected")
  lines("r_occurrence", "Accuracy, breeding value for occurrence", "sim_accuracy_occurrence")
  lines("r_intensity", "Accuracy, breeding value for intensity", "sim_accuracy_intensity")

  cmp <- read.csv(tab("simulation_comparisons.csv"))
  d <- cmp[cmp$measure == "r_expected" & cmp$minus == "A_const" & cmp$model %in% c("B", "C", "D"), ]
  d$panel <- mech(d$mechanism, d$rg); L <- max(abs(d$difference))
  d$mark <- ifelse(d$verdict %in% c("higher", "lower"), "*", "")
  fig(ggplot(d, aes(factor(pct(zero), pct(sort(unique(zero)))), factor(sprintf("%.2f", h2)), fill = difference)) +
    geom_tile(colour = "white") + geom_text(aes(label = mark), size = 2.8, vjust = 0.75) +
    facet_grid(paste(model, "minus A") ~ panel) +
    scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", limits = c(-L, L),
                         name = "Difference in accuracy\n(* interval excludes 0, at least 0.02)") +
    labs(x = "Records equal to zero", y = "Heritability") +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5)), "sim_differences_heatmap", 7.2, 4.2)

  w <- read.csv(tab("simulation_waic.csv")); w$panel <- mech(w$mechanism, w$rg)
  fig(ggplot(w, aes(factor(pct(zero), pct(sort(unique(zero)))), factor(sprintf("%.2f", h2)), fill = hurdle_preferred)) +
    geom_tile(colour = "white") + facet_wrap(~panel) +
    scale_fill_gradient2(low = "#009E73", mid = "#F7F7F7", high = "#D55E00", midpoint = 0.5, limits = 0:1, labels = pct,
                         name = "Replicates in which WAIC\nprefers hurdle to Tobit") +
    labs(x = "Records equal to zero", y = "Heritability") +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5)), "sim_waic_choice", 7.2, 3.8)
}

if (file.exists(tab("chicken_summary.csv"))) {
  s <- model_factor(read.csv(tab("chicken_summary.csv"))); s <- s[s$beta == cfg$beta, ]
  s$trait <- factor(s$trait, cfg$traits)
  s$mechanism <- factor(s$mechanism, c("separate", "tail", "threshold"),
                        c("Separate occurrence trait", "Lower tail, by chance", "Hard threshold"))
  for (g in intersect(c("BW", "SC", "SL"), substr(cfg$traits, 1, 2))) {
    q <- s[startsWith(as.character(s$trait), g), ]
    fig(ggplot(q, aes(zero, r_within, colour = model, linetype = model, shape = model)) + geom_line(linewidth = 0.4) +
      geom_point(size = 1.1, na.rm = TRUE) + facet_grid(droplevels(trait) ~ mechanism) + sc() +
      scale_x_continuous(labels = pct, breaks = cfg$zeros_chicken) +
      labs(x = "Records set to zero", y = "Predictive ability within sex"),
      paste0("chicken_", g), 7.2, 1.3 + 1.1 * length(unique(q$trait)))
  }
}
say("DONE figures")
