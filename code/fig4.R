library(StratPal)
library(ggplot2)
library(patchwork)
library(ggnewscale)
library(ggpattern)

source("code/plot_settings.R")

set.seed(904003)

col_ext <- "#0072B2"
col_orig <- "#E69F00"
col_sampling <- "#009E73"

avg_rate <- 2
n_taxa <- 40 # taxa per panel
t_min <- 0
t_max <- 3.2

f_ext <- function(x) {
  y <- rep(0.3, length(x))
  y[x > 2.5 & x < 3] <- 10
  y[x > 1.5 & x < 2] <- 2
  return(y)
}

f_orig <- function(x) {
  y <- rep(0.3, length(x))
  y[x > 0 & x < 0.5] <- 10
  return(y)
}

prob1temp <- function(x) {
  return(rep(1, length(x)))
}

prob2temp <- function(x) {
  return(1 * x + 0.1)
}

prob3temp <- function(x) {
  return(pmax(c(-0.3 * x + 1), 0.1))
}

prob4temp <- function(x) {
  y <- rep(1, length(x))
  y[x > 1 & x < 2] <- 10
  return(y)
}

prob5temp <- function(x) {
  y <- rep(1, length(x))
  y[x > 1 & x < 2.5] <- 0.1
  return(y)
}

rescale_function <- function(f, from, to, avg_rate) {
  total <- integrate(f, lower = t_min, upper = t_max, subdivisions = 100000)[[
    1
  ]]
  f_scaled <- function(x) {
    return(f(x) / total * (t_max - t_min) * avg_rate)
  }
  return(f_scaled)
}

prob1 <- rescale_function(
  f = prob1temp,
  from = t_min,
  to = t_max,
  avg_rate = avg_rate
)
prob2 <- rescale_function(
  f = prob2temp,
  from = t_min,
  to = t_max,
  avg_rate = avg_rate
)
prob3 <- rescale_function(
  f = prob3temp,
  from = t_min,
  to = t_max,
  avg_rate = avg_rate
)
prob4 <- rescale_function(
  f = prob4temp,
  from = t_min,
  to = t_max,
  avg_rate = avg_rate
)
prob5 <- rescale_function(
  f = prob5temp,
  from = t_min,
  to = t_max,
  avg_rate = avg_rate
)

line_plot_sampling <- function(
  f_sampling,
  f_origin,
  f_ext,
  n_taxa,
  t_range,
  names_tax = seq_len(n_taxa),
  sort_by = "observed extinction",
  allow_singletons = TRUE,
  tag = NULL,
  binwidth = 0.1, # histogram bin width [Myr]
  hist_max = 10 # histogram count axis maximum, same in all panels
) {
  ifelse(allow_singletons, min_occ <- 1, min_occ <- 2)
  t <- t_range
  stopifnot(n_taxa == length(names_tax))
  ext <- c()
  orig <- c()
  li <- list()
  i <- 1
  while (length(li) < n_taxa) {
    # simulate origination and extinction
    origin <- StratPal::p3_var_rate(
      x = f_orig,
      from = min(t),
      to = max(t),
      n = 1,
      f_max = 50
    )
    e <- StratPal::p3_var_rate(
      f_ext,
      from = origin,
      to = max(t),
      n = 1,
      f_max = 50
    )
    # simulate fossil samples
    x <- StratPal::p3_var_rate(
      x = f_sampling, # sampling frequency
      from = origin,
      to = e,
      f_max = 50
    )
    if (length(x) >= min_occ) {
      # enforce at least 2 fossils, excludes singletons
      li[[i]] <- x # fossil occurrences
      ext[i] <- e # extinctions
      orig[i] <- origin # origins
      i <- i + 1
    }
  }
  # default ordering: by true time of extinction
  if (sort_by == "true extinction") {
    li <- li[order(ext)]
    orig <- orig[order(ext)]
    ext <- ext[order(ext)]
  }

  if (sort_by == "observed extinction") {
    ext_order <- sapply(li, max) |> order()
    orig <- orig[ext_order]
    ext <- ext[ext_order]
    li <- li[ext_order]
  }

  if (sort_by == "true origination") {
    li <- li[order(orig)]
    ext <- ext[order(orig)]
    orig <- orig[order(orig)]
  }

  if (sort_by == "observed origination") {
    orig_order <- sapply(li, min) |> order()
    orig <- orig[orig_order]
    ext <- ext[orig_order]
    li <- li[orig_order]
  }

  true_ext <- ext
  true_origin <- orig
  last_occ <- sapply(li, max)
  first_occ <- sapply(li, min)
  other_occ <- lapply(li, function(x) x[x != max(x) & x != min(x)])

  # first & last occ, ranges etc.
  df_ext_true <- data.frame(
    taxon = names_tax,
    t = true_ext,
    type = rep("ext", length(names_tax))
  )
  df_ext_obs <- data.frame(
    taxon = names_tax,
    t = last_occ,
    type = rep("LO", length(names_tax))
  )
  df_orig_true <- data.frame(
    taxon = names_tax,
    t = true_origin,
    type = rep("orig", length(names_tax))
  )
  df_orig_obs <- data.frame(
    taxon = names_tax,
    t = first_occ,
    type = rep("FO", length(names_tax))
  )

  df_unobs_range_top <- data.frame(
    taxon = rep(names_tax, 2),
    lim = c(true_ext, last_occ),
    type = rep("uru", length(names_tax) * 2)
  )
  df_unobs_range_bottom <- data.frame(
    taxon = rep(names_tax, 2),
    lim = c(true_origin, first_occ),
    type = rep("lur", length(names_tax) * 2)
  )
  df_obs_range <- data.frame(
    taxon = rep(names_tax, 2),
    lim = c(first_occ, last_occ),
    type = rep("or", length(names_tax) * 2)
  )

  df_ranges <- rbind(df_unobs_range_bottom, df_unobs_range_top, df_obs_range)

  # data frame for occurrences
  names <- c("taxon", "occ")
  df_occ <- data.frame(matrix(nrow = 0, ncol = length(names)))
  names(df_occ) <- names
  for (i in seq_along(li)) {
    df_occ <- rbind(
      df_occ,
      data.frame(
        "taxon" = rep(names_tax[i], length(other_occ[[i]])),
        "t" = other_occ[[i]],
        "type" = rep("occ", length(other_occ[[i]]))
      )
    )
  }
  df_occ_all <- rbind(
    df_ext_obs,
    df_ext_true,
    df_orig_obs,
    df_orig_true,
    df_occ
  )

  # background fill for sampling probability
  bg_fill_sampling <- data.frame(y = seq(min(t), max(t), by = 0.01))
  h <- diff(bg_fill_sampling$y)[1]
  bg_fill_sampling$ymin <- bg_fill_sampling$y - h / 2
  bg_fill_sampling$ymax <- bg_fill_sampling$y + h / 2
  bg_fill_sampling$sampling <- f_sampling(bg_fill_sampling$y) /
    max(f_sampling(bg_fill_sampling$y)) # relative, same colour bar in all panels

  rect_ext_1 <- data.frame(ymin = 1.5, ymax = 2)
  rect_ext_2 <- data.frame(ymin = 2.5, ymax = 3)
  rect_orig_1 <- data.frame(ymin = 0, ymax = 0.5)

  p <- ggplot(df_ext_true, aes(x = taxon, y = t_ext)) +
    geom_rect(
      data = bg_fill_sampling,
      inherit.aes = FALSE, # sampling rate
      aes(ymin = ymin, ymax = ymax, xmin = -Inf, xmax = Inf, fill = sampling)
    ) +
    scale_fill_gradient(
      low = "white",
      high = col_sampling,
      name = "Sampling probability",
      guide = guide_colorbar(order = 1),
      limits = c(0, 1),
      breaks = c(0, 1),
      labels = c("low", "high")
    ) +
    geom_rect_pattern(
      data = rect_ext_2,
      aes(ymin = ymin, ymax = ymax, xmin = -Inf, xmax = Inf),
      pattern = "stripe",
      pattern_angle = 45,
      pattern_density = 0.05,
      pattern_spacing = 0.015,
      pattern_fill = col_ext,
      pattern_colour = NA,
      fill = NA,
      colour = col_ext,
      inherit.aes = FALSE
    ) +
    # geom_rect_pattern(
    #   data = rect_ext_1,
    #   aes(ymin = ymin, ymax = ymax, xmin = -Inf, xmax = Inf),
    #   pattern = "stripe",
    #   pattern_angle = 45,
    #   pattern_density = 0.05,
    #   pattern_spacing = 0.015,
    #   pattern_fill = col_ext,
    #   pattern_colour = NA,
    #   pattern_alpha = 0.7,
    #   fill = NA,
    #   colour = col_ext,
    #   inherit.aes = FALSE
    # ) +
    geom_rect_pattern(
      data = rect_orig_1,
      aes(ymin = ymin, ymax = ymax, xmin = -Inf, xmax = Inf),
      pattern = "stripe",
      pattern_angle = 45,
      pattern_density = 0.05,
      pattern_spacing = 0.015,
      pattern_fill = col_orig,
      pattern_colour = NA,
      fill = NA,
      colour = col_orig,
      inherit.aes = FALSE
    ) +
    geom_line(
      data = df_ranges,
      aes(x = taxon, y = lim, linetype = type, group = interaction(taxon, type)),
      show.legend = FALSE
    ) +
    scale_linetype_manual(
      name = NULL,
      values = c("lur" = "dashed", "uru" = "dashed", "or" = "solid")
    ) +
    geom_point(
      data = df_occ_all,
      aes(x = taxon, y = t, shape = type, color = type),
      show.legend = FALSE
    ) +
    scale_color_manual(
      values = c(
        ext = "black",
        LO = "red",
        occ = "black",
        FO = "red",
        orig = "black"
      )
    ) +
    scale_shape_manual(
      values = c(ext = 4, LO = 19, occ = 19, FO = 19, orig = 4)
    ) +
    scale_x_continuous(breaks = seq(0, n_taxa, 10)) +
    scale_y_continuous(expand = expansion(0)) +
    coord_cartesian(ylim = c(min(t), max(t))) +
    labs(x = "Taxon", y = "Time [Myr]", tag = tag) +
    theme_spec()

  # histogram of true extinction times and last occurrences, same time axis
  df_hist <- rbind(df_ext_true, df_ext_obs)
  df_hist$type <- factor(df_hist$type, levels = c("ext", "LO"))
  bins <- cut(df_hist$t, seq(min(t), max(t) + binwidth, by = binwidth), right = FALSE)
  stopifnot(max(table(bins, df_hist$type)) <= hist_max) # axis must cover all bars
  h <- ggplot(df_hist, aes(y = t, fill = type, colour = type)) +
    geom_histogram(
      binwidth = binwidth,
      boundary = 0,
      position = "identity",
      linewidth = lw_pt(0.5)
    ) +
    scale_fill_manual(
      name = NULL,
      values = c(ext = "grey70", LO = NA),
      labels = c(ext = "True extinction", LO = "Last occurrence")
    ) +
    scale_colour_manual(
      name = NULL,
      values = c(ext = NA, LO = "red"),
      labels = c(ext = "True extinction", LO = "Last occurrence")
    ) +
    scale_x_continuous(breaks = seq(0, hist_max, 5)) +
    scale_y_continuous(expand = expansion(0)) +
    coord_cartesian(xlim = c(0, hist_max), ylim = c(min(t), max(t)), expand = FALSE) +
    labs(x = "Count") +
    theme_spec() +
    theme(
      axis.title.y = element_blank(),
      axis.text.y = element_blank()
    )

  return(p + h + plot_layout(widths = c(4, 1)))
}

p2 <- line_plot_sampling(
  prob2,
  f_origin,
  f_ext,
  n_taxa,
  t_range = c(0, 3.2),
  sort_by = "observed extinction",
  tag = "A"
)
p2

p3 <- line_plot_sampling(
  prob3,
  f_origin,
  f_ext,
  n_taxa,
  t_range = c(0, 3.2),
  sort_by = "observed extinction",
  tag = "B"
)
p3

p4 <- line_plot_sampling(
  prob4,
  f_origin,
  f_ext,
  n_taxa,
  t_range = c(0, 3.2),
  sort_by = "observed extinction",
  tag = "C"
)
p4

p5 <- line_plot_sampling(
  prob5,
  f_origin,
  f_ext,
  n_taxa,
  t_range = c(0, 3.2),
  sort_by = "observed extinction",
  tag = "D"
)
p5

p <- wrap_plots(p2, p3, p4, p5, ncol = 2) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
p
save_fig(p, "fig4", width = 170, height = 170)
