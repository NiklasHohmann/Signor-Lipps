library(ggplot2)
library(ggnewscale)
library(patchwork)

source("code/plot_settings.R")

set.seed(121214)

col_ext <- "#0072B2"
col_orig <- "#E69F00"
col_sampling <- "#009E73"

t_max <- 3.2
lambdas_used <- c(0.25, 1, 2, 8)
times <- seq(0, t_max, by = 0.1)
n_taxa <- 50 # taxa in the range chart (panel A)

f_orig <- function(x) {
  y <- rep(0.3, length(x))
  y[x > 0 & x < 0.5] <- 10
  return(y)
}

df_true_orig_rate <- data.frame(
  x = c(0, 0, 0.5, 0.5, t_max),
  y = c(0.3, 10, 10, 0.3, 0.3)
)

f_ext <- function(x) {
  y <- rep(0.3, length(x))
  y[x > 2.5 & x < 3] <- 10
  y[x > 1.5 & x < 2] <- 2
  return(y)
}

df_true_ext_rate <- data.frame(
  x = c(0, 1.5, 1.5, 2, 2, 2.5, 2.5, 3, 3, t_max),
  y = c(0.3, 0.3, 2, 2, 0.3, 0.3, 10, 10, 0.3, 0.3)
)

origination_blurring_plot <- function(
  t = times,
  lambdas = lambdas_used
) {
  # convolution
  orig_blur_vector <- function(f, lambda, t) {
    orig_blur_scalar <- function(t) {
      lambda *
        exp(-lambda * t) *
        integrate(
          function(x) {
            f(x) * exp(lambda * x)
          },
          lower = -Inf,
          upper = t,
          rel.tol = 10^-9,
          subdivisions = 100000
        )[[1]]
    }
    return(sapply(t, orig_blur_scalar))
  }
  # calculate observed origination rate
  names <- c("ext", "t", "lambda")
  df <- data.frame(matrix(nrow = 0, ncol = length(names)))
  names(df) <- names
  for (lambda in lambdas) {
    df <- rbind(
      df,
      data.frame(
        orig = orig_blur_vector(f_orig, lambda, t),
        t = t,
        lambda = rep(lambda, length(t))
      )
    )
  }
  # add "true" rate for plotting
  df <- rbind(
    df,
    data.frame(
      orig = df_true_orig_rate$y,
      t = df_true_orig_rate$x,
      lambda = rep(Inf, length(df_true_orig_rate$x))
    )
  )
  df$lambda <- factor(df$lambda, levels = c(lambdas, Inf))

  # true rate (black) and rates seen in the first/last occurrences under
  # different sampling probabilities (coloured), each with its own legend
  df_obs <- droplevels(df[df$lambda != "Inf", ])
  df_true <- df[df$lambda == "Inf", ]

  p <- ggplot() +
    geom_path(
      data = df_obs,
      aes(x = t, y = orig, group = lambda, colour = lambda),
      linewidth = lw_pt(2)
    ) +
    geom_path(
      data = df_true,
      aes(x = t, y = orig, linetype = "Origination rate"),
      colour = "black",
      linewidth = lw_pt(2)
    ) +
    scale_colour_manual(
      name = "First occurrences",
      values = scales::hue_pal()(length(lambdas)),
      labels = c(
        "Low sampling",
        "Intermediate sampling",
        "High sampling",
        "Very high sampling"
      )
    ) +
    scale_linetype_manual(name = NULL, values = "solid") +
    guides(
      linetype = guide_legend(order = 1),
      colour = guide_legend(order = 2)
    ) +
    labs(
      x = "Time [Myr]",
      y = "Rate [taxa/Myr]",
      title = "Jaanusson effect"
    ) +
    coord_flip(xlim = c(-0.05, 3.2), ylim = c(0, 11), expand = FALSE) +
    theme_spec() +
    theme(
      legend.position = "inside",
      legend.position.inside = c(0.98, 0.98),
      legend.justification = c(1, 1),
      legend.box.just = "left",
      legend.spacing.y = unit(2, "pt"),
      legend.background = element_blank(),
      legend.key.size = unit(0.35, "cm"),
      legend.margin = margin(0, 0, 0, 0)
    )
  return(p)
}

pC <- origination_blurring_plot()
pC


extinction_blurring_plot <- function(
  t = times,
  lambdas = lambdas_used
) {
  conv <- function(f, lambda, t) {
    convolution_scalar_fun <- function(t) {
      lambda *
        exp(lambda * t) *
        integrate(
          function(x) {
            f(x) * exp(-lambda * x)
          },
          lower = t,
          upper = Inf,
          rel.tol = 10^-9,
          subdivisions = 100000
        )[[1]]
    }
    convolution_vectorized <- sapply(t, convolution_scalar_fun)
    return(convolution_vectorized)
  }

  names <- c("ext", "t", "lambda")
  df <- data.frame(matrix(nrow = 0, ncol = length(names)))
  names(df) <- names
  for (lambda in lambdas) {
    df <- rbind(
      df,
      data.frame(
        ext = conv(f_ext, lambda, t),
        t = t,
        lambda = rep(lambda, length(t))
      )
    )
  }

  df <- rbind(
    df,
    data.frame(
      ext = df_true_ext_rate$y,
      t = df_true_ext_rate$x,
      lambda = rep(Inf, length(df_true_ext_rate$x))
    )
  )
  df$lambda <- factor(df$lambda, levels = c(lambdas, Inf))

  # true rate (black) and rates seen in the first/last occurrences under
  # different sampling probabilities (coloured), each with its own legend
  df_obs <- droplevels(df[df$lambda != "Inf", ])
  df_true <- df[df$lambda == "Inf", ]

  p <- ggplot() +
    geom_path(
      data = df_obs,
      aes(x = t, y = ext, group = lambda, colour = lambda),
      linewidth = lw_pt(2)
    ) +
    geom_path(
      data = df_true,
      aes(x = t, y = ext, linetype = "Extinction rate"),
      colour = "black",
      linewidth = lw_pt(2)
    ) +
    scale_colour_manual(
      name = "Last occurrences",
      values = scales::hue_pal()(length(lambdas)),
      labels = c(
        "Low sampling",
        "Intermediate sampling",
        "High sampling",
        "Very high sampling"
      )
    ) +
    scale_linetype_manual(name = NULL, values = "solid") +
    guides(
      linetype = guide_legend(order = 1),
      colour = guide_legend(order = 2)
    ) +
    labs(
      x = "Time [Myr]",
      y = "Rate [taxa/Myr]",
      title = "Signor-Lipps effect"
    ) +
    coord_flip(xlim = c(-0.05, 3.2), ylim = c(0, 11), expand = FALSE) +
    theme_spec() +
    theme(
      legend.position = "inside",
      legend.position.inside = c(0.98, 0.07),
      legend.justification = c(1, 0),
      legend.box.just = "left",
      legend.spacing.y = unit(2, "pt"),
      legend.background = element_blank(),
      legend.key.size = unit(0.35, "cm"),
      legend.margin = margin(0, 0, 0, 0)
    )
  return(p)
}
p <- extinction_blurring_plot()
p

line_plot_full <- function(
  lambda,
  f_ext,
  f_orig,
  n_taxa,
  t_range,
  names_tax = seq_len(n_taxa),
  sort_by = "observed extinction",
  allow_singletons = TRUE,
  plot_occ_legend = TRUE,
  plot_range_legend = TRUE,
  binwidth = 0.1, # histogram bin width [Myr]
  tag = NULL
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
      f_orig,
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
    x <- StratPal::p3(
      rate = lambda, # sampling frequency
      from = origin,
      to = e
    )
    if (length(x) >= min_occ) {
      li[[i]] <- x # fossil occurrences
      ext[i] <- e # extinctions
      orig[i] <- origin # origins
      i <- i + 1
    }
  }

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
  df_unobs_range_top <- data.frame(
    taxon = rep(names_tax, 2),
    lim = c(true_ext, last_occ),
    rtype = rep("uru", length(names_tax) * 2)
  )
  df_unobs_range_bottom <- data.frame(
    taxon = rep(names_tax, 2),
    lim = c(true_origin, first_occ),
    rtype = rep("lur", length(names_tax) * 2)
  )
  df_obs_range <- data.frame(
    taxon = rep(names_tax, 2),
    lim = c(first_occ, last_occ),
    rtype = rep("or", length(names_tax) * 2)
  )
  df_ranges <- rbind(df_unobs_range_bottom, df_unobs_range_top, df_obs_range)

  # data frame for occurrences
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
  names <- c("taxon", "t", "type")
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
  # drawing order: occurrences, then true events, then first/last occurrences on top
  df_occ_all <- rbind(
    df_occ,
    df_orig_true,
    df_ext_true,
    df_orig_obs,
    df_ext_obs
  )
  occ_types <- c("occ", "FO", "LO", "orig", "ext") # legend order
  df_occ_all$type <- factor(df_occ_all$type, levels = occ_types)
  occ_labels <- c(
    occ = "Fossil occurrences",
    FO = "First occurrences",
    LO = "Last occurrences",
    orig = "Originations",
    ext = "Extinctions"
  )
  occ_shape  <- c(occ = 21, FO = 24, LO = 25, orig = 24, ext = 25)
  occ_fill   <- c(occ = "black", FO = "black", LO = "black", orig = "white", ext = "white")
  occ_colour <- c(occ = "black", FO = "white", LO = "white", orig = "black", ext = "black")
  occ_size   <- c(occ = 0.7, FO = 1.6, LO = 1.6, orig = 1.3, ext = 1.3)
  # one merged legend for all marker scales (identical guides are combined)
  occ_guide <- guide_legend(position = "bottom", nrow = 1, order = 1)

  # background fill for origination and extinciton rate
  bg_fill_orig <- data.frame(y = seq(min(t), 1, by = 0.01))
  h <- diff(bg_fill_orig$y)[1]
  bg_fill_orig$ymin <- bg_fill_orig$y - h / 2
  bg_fill_orig$ymax <- bg_fill_orig$y + h / 2
  bg_fill_orig$orig <- f_orig(bg_fill_orig$y)

  bg_fill_ext <- data.frame(y = seq(1, max(t), by = 0.01))
  h <- diff(bg_fill_ext$y)[1]
  bg_fill_ext$ymin <- bg_fill_ext$y - h / 2
  bg_fill_ext$ymax <- bg_fill_ext$y + h / 2
  bg_fill_ext$ext <- f_ext(bg_fill_ext$y)

  p <- ggplot() +
    theme_spec() +
    geom_rect(
      data = bg_fill_ext,
      inherit.aes = FALSE, # extinction rate background fill
      aes(ymin = ymin, ymax = ymax, xmin = -Inf, xmax = Inf, fill = ext)
    ) +
    scale_fill_gradient(
      low = "white",
      high = col_ext,
      name = "True\next. rate",
      guide = "none",
      limits = range(bg_fill_ext$ext),
      breaks = range(bg_fill_ext$ext),
      labels = c("low", "high")
    ) +
    new_scale_fill() +
    geom_rect(
      data = bg_fill_orig,
      inherit.aes = FALSE, # origination rate background fill
      aes(ymin = ymin, ymax = ymax, xmin = -Inf, xmax = Inf, fill = orig)
    ) +
    scale_fill_gradient(
      low = "white",
      high = col_orig,
      name = "True\norig. rate",
      guide = "none",
      limits = range(bg_fill_orig$orig),
      breaks = range(bg_fill_orig$orig),
      labels = c("low", "high")
    ) +
    geom_line(
      data = df_ranges,
      aes(x = taxon, y = lim, linetype = rtype, group = interaction(taxon, rtype)),
      show.legend = ifelse(plot_range_legend, NA, FALSE)
    ) +
    scale_linetype_manual(
      name = NULL,
      values = c("lur" = "dashed", "uru" = "dashed", "or" = "solid"),
      # upper and lower extensions look the same: one legend entry for both
      breaks = c("or", "lur"),
      labels = c(or = "Observed range", lur = "Lower/upper range extension")
    ) +
    # markers: triangle direction = start (up) / end (down) of a range,
    # fill = observed (black, white rim) / true (white, black outline), so all
    # stay visible on the white, orange and blue backgrounds
    new_scale_fill() +
    geom_point(
      data = df_occ_all,
      aes(x = taxon, y = t, shape = type, fill = type, colour = type, size = type),
      stroke = 0.4,
      show.legend = ifelse(plot_occ_legend, NA, FALSE)
    ) +
    scale_shape_manual(name = NULL, values = occ_shape, labels = occ_labels) +
    scale_fill_manual(name = NULL, values = occ_fill, labels = occ_labels) +
    scale_colour_manual(name = NULL, values = occ_colour, labels = occ_labels) +
    scale_size_manual(name = NULL, values = occ_size, labels = occ_labels) +
    # labels for the rate pulses, inside the panel at the left edge
    annotate(
      "label",
      x = 0.3,
      y = c(0.25, 1.75, 2.75),
      label = c(
        "Origination pulse",
        "Weak extinction pulse",
        "Intense extinction pulse"
      ),
      hjust = 0,
      fill = alpha("white", 0.8),
      border.colour = NA
    ) +
    scale_x_continuous(breaks = seq(0, n_taxa, 10)) +
    scale_y_continuous(expand = expansion(0)) +
    coord_cartesian(
      xlim = c(0, n_taxa + 1),
      ylim = c(min(t), max(t)),
      expand = FALSE,
    ) +
    labs(x = "Taxon", y = "Time [Myr]", title = "True vs. observed ranges", tag = tag) +
    guides(
      shape = occ_guide, fill = occ_guide, colour = occ_guide, size = occ_guide,
      linetype = guide_legend(
        position = "bottom", nrow = 1, order = 2,
        theme = theme(legend.key.width = unit(7, "mm")) # long enough for the dashes
      )
    ) +
    theme(
      legend.margin = margin(0, 0, 0, 0),
      legend.box.spacing = unit(2, "pt"),
      legend.key.spacing.x = unit(4, "pt"),
      legend.box = "vertical", # markers and lines in two rows
      legend.spacing.y = unit(0, "pt"),
      legend.key.height = unit(3, "mm"),
      legend.key.spacing.y = unit(0, "pt")
    )

  # histograms: extinction/last occurrence on the left, origination/first
  # occurrence on the right. Observed times (first/last occurrences) filled,
  # true times outlined, true rate as a dashed line (top axis). Both use the same count and rate axes;
  # each has its own legend inside, in the corner its bars leave empty.
  df_hist <- rbind(df_orig_true, df_orig_obs, df_ext_true, df_ext_obs)
  # filled (observed) bars first, so the outlines of the true times stay visible
  df_hist$type <- factor(df_hist$type, levels = c("FO", "LO", "orig", "ext"))
  counts <- table(
    cut(df_hist$t, seq(min(t), max(t) + binwidth, by = binwidth), right = FALSE),
    df_hist$type
  )
  count_max <- 5 * ceiling(max(counts) / 5)
  t_fine <- seq(min(t), max(t), by = 0.001)
  df_rate <- rbind(
    data.frame(t = t_fine, rate = f_orig(t_fine), process = "Origination rate"),
    data.frame(t = t_fine, rate = f_ext(t_fine), process = "Extinction rate")
  )
  rate_max <- 5 * ceiling(max(df_rate$rate) / 5)
  k <- count_max / rate_max # rate -> count axis
  type_labels <- c(
    orig = "Originations",
    FO = "First occurrences",
    ext = "Extinctions",
    LO = "Last occurrences"
  )
  tint <- function(col) colorRampPalette(c(col, "white"))(3)[2] # 50 % lighter

  hist_panel <- function(types, rate, side) {
    x_scale <- if (side == "left") scale_x_reverse else scale_x_continuous
    ggplot() +
      geom_histogram(
        data = df_hist[df_hist$type %in% types, ],
        aes(y = t, fill = type, colour = type),
        binwidth = binwidth,
        boundary = 0,
        position = "identity",
        linewidth = lw_pt(0.75)
      ) +
      geom_path(
        data = df_rate[df_rate$process == rate, ],
        aes(x = rate * k, y = t, linetype = process),
        linewidth = lw_pt(1)
      ) +
      scale_fill_manual(
        name = NULL,
        limits = types,
        values = c(orig = NA, FO = tint(col_orig), ext = NA, LO = tint(col_ext)),
        labels = type_labels
      ) +
      scale_colour_manual(
        name = NULL,
        limits = types,
        values = c(orig = col_orig, FO = NA, ext = col_ext, LO = NA),
        labels = type_labels
      ) +
      scale_linetype_manual(
        name = NULL,
        limits = rate,
        values = c("Origination rate" = "dashed", "Extinction rate" = "dashed")
      ) +
      x_scale(
        breaks = seq(0, count_max, 5),
        sec.axis = sec_axis(
          ~ . / k,
          name = "Rate",
          breaks = c(0, rate_max),
          labels = c("0", "High")
        )
      ) +
      scale_y_continuous(expand = expansion(0)) +
      coord_cartesian(
        xlim = c(0, 1.1 * count_max), # room beyond the highest rate
        ylim = c(min(t), max(t)),
        expand = FALSE
      ) +
      labs(x = "Count") +
      guides(
        fill = guide_legend(ncol = 1, order = 1),
        colour = guide_legend(ncol = 1, order = 1),
        linetype = guide_legend(ncol = 1, order = 2)
      ) +
      theme_spec() +
      theme(
        legend.position = "inside",
        legend.direction = "vertical",
        legend.box = "vertical",
        legend.box.just = "left",
        legend.spacing.y = unit(0, "pt"),
        legend.margin = margin(0, 0, 0, 0),
        legend.background = element_blank(),
        legend.key.size = unit(3, "mm"),
        legend.key.width = unit(5, "mm") # long enough to show the dashes
      )
  }

  # left histogram carries the time axis and the panel tag
  h_ext <- hist_panel(c("ext", "LO"), "Extinction rate", "left") +
    labs(y = "Time [Myr]", tag = tag) +
    theme(
      legend.position.inside = c(0.03, 0.02), # bottom left: no extinctions there
      legend.justification = c(0, 0)
    )
  h_orig <- hist_panel(c("orig", "FO"), "Origination rate", "right") +
    theme(
      axis.title.y = element_blank(),
      axis.text.y = element_blank(),
      legend.position.inside = c(0.97, 0.98), # top right: no originations there
      legend.justification = c(1, 1)
    )
  p <- p +
    labs(tag = NULL) +
    theme(axis.title.y = element_blank(), axis.text.y = element_blank())

  h_ext + p + h_orig + plot_layout(widths = c(1.3, 4, 1.3))
}

p2 <- line_plot_full(
  lambda = 2,
  f_ext = f_ext,
  f_orig = f_orig,
  n_taxa = n_taxa,
  t_range = c(0, 3.2),
  sort_by = "observed extinction",
  allow_singletons = TRUE
)
p2

p1 <- origination_blurring_plot() + labs(tag = "C")
p2 <- extinction_blurring_plot() + labs(tag = "B")
p3 <- line_plot_full(
  lambda = 2,
  f_ext = f_ext,
  f_orig = f_orig,
  n_taxa = n_taxa,
  t_range = c(0, 3.2),
  sort_by = "observed extinction",
  allow_singletons = TRUE,
  tag = "A"
)
p3

p <- (p3) /
  (p2 | p1) +
  plot_layout(heights = c(1.35, 1)) # panel tags set per plot (A has two subplots)
p
save_fig(p, "fig1", width = 170, height = 150)
