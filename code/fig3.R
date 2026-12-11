library(StratPal)
library(ggplot2)

source("code/plot_settings.R")

set.seed(435821)


col_ext <- "#0072B2"
col_orig <- "#E69F00"
col_sampling <- "#009E73"

avg_rate <- 2
t_min <- 0
t_max <- 3.2
n_ext <- 1000


maximum_sampling <- 10

rescale_function <- function(f, from, to, avg_rate) {
  total <- integrate(f, lower = from, upper = to, subdivisions = 100000)[[1]]
  f_scaled <- function(x) {
    return(f(x) / total * (to - from) * avg_rate)
  }
  return(f_scaled)
}

ext_sudden <- function(x) {
  y <- rep(0.3, length(x))
  y[x > 2.5 & x < 3] <- 10
  return(y)
}

ext_stepwise <- function(x) {
  y <- rep(0.3, length(x))
  y[x > 2.5 & x < 3] <- 10
  y[x > 1.5 & x < 2] <- 10
  return(y)
}

ext_gradual <- approxfun(
  x = c(t_min, 1, 3, 3.05, t_max),
  y = c(1, 1, 10, 1, 1),
  rule = 2
)

ext_constant <- function(x) {
  return(rep(1, length(x)))
}

pres_constant <- function(x) {
  return(rep(1, length(x)))
}
pres_increasing <- approxfun(x = c(t_min, t_max), y = c(1, 5), rule = 2)
pres_decreasing <- approxfun(x = c(t_min, t_max), y = c(5, 1), rule = 2)


# 1. Sudden              Sudden              Perfect record
pres_p1 <- function(x) {
  y <- rep(1, length(x))
  return(y)
}


# 2. Sudden              Stepwise           Nawrot
pres_p2 <- function(x) {
  y <- rep(1, length(x))
  y[x < 2 & x > 1] <- 5
  y[x > 2.8 & x < 3.2] <- 5
  return(y)
}

# 3. Sudden              Gradual             Signor-Lipps
pres_p3 <- function(x) {
  y <- rep(1, length(x))
  return(y)
}

# 4. Stepwise           Sudden      Holland
pres_p4 <- function(x) {
  y <- rep(1, length(x))
  y[x < 1] <- 10
  return(y)
}

#5. Stepwise           Stepwise           Perfect record
pres_p5 <- function(x) {
  y <- rep(1, length(x))
  y[x < 1] <- 5
  y[x > 2.5] <- 5
  return(y)
}

#6. Stepwise           Gradual             Signor-Lipps
pres_p6 <- function(x) {
  y <- rep(1, length(x))
  return(y)
}

# 7 gradual to sudden
pres_p7 <- function(x) {
  y <- rep(1, length(x))
  y[x > 2] <- 5
  return(y)
}

## 8 gradual to stepwise
pres_p8 <- function(x) {
  y <- rep(1, length(x))
  y[x > 2.5] <- 5
  y[x < 2] <- 5
  return(y)
}

## 9 gradual to gradual
pres_p9 <- approxfun(x = c(t_min, t_max), y = c(1, 10), rule = 2)

## 10 constant to sudden
pres_p10 <- function(x) {
  y <- rep(1, length(x))
  y[x > 2.5] <- 10
  return(y)
}

## 11 constant to stepwise
pres_p11 <- function(x) {
  y <- rep(0, length(x))
  y[x < 1] <- 10
  y[x > 2] <- 10
  return(y)
}

# 12 constant to gradual
pres_p12 <- approxfun(x = c(t_min, t_max), y = c(10, 1), rule = 2)

generate_data <- function(
  f_ext, # extinction rate
  f_prob, # sampling probability, unnormalized
  sampling_prob = 2, # normalization of sampling prob, avg. no of fossils per Myr
  t_min = 0,
  t_max = 3.2,
  n_ext = 1000
) {
  # rescale sampling probability
  f_prob_sampling <- rescale_function(
    f = f_prob,
    from = t_min,
    to = t_max,
    avg_rate = sampling_prob
  )
  f_ext2 <- f_ext
  lower_extension <- 10 / f_ext2(t_min)
  upper_extension <- 10 / f_ext2(t_max)

  # get last occurrences
  lo <- c()
  i <- 1
  while (length(lo) < n_ext) {
    # simulate n_ext extinctions
    ext <- StratPal::p3_var_rate(
      x = f_ext2,
      from = t_min - 10 / f_prob_sampling(t_min),
      to = t_max + 10 / f_prob_sampling(t_min),
      f_max = 50,
      n = 1
    )
    occ <- p3_var_rate(
      f_prob_sampling,
      from = t_min - 10 / f_prob_sampling(t_min),
      to = ext,
      f_max = 50
    )
    occ <- occ[occ > t_min & occ < t_max]
    if (length(occ) > 1) {
      # condition on at least one fossil observed
      lo[i] <- max(occ)
      i <- i + 1
    }
  }

  # data for line plots (sampling rate and extinction rate)
  t <- seq(t_min, t_max, by = 0.01)
  df <- data.frame(t = t, ext = f_ext2(t), prob = f_prob_sampling(t))

  return(list("lo" = lo, "lines" = df))
}


li <- list(
  "A" = c("extinction" = ext_sudden, "sampling" = pres_p1),
  "B" = c("extinction" = ext_sudden, "sampling" = pres_p2),
  "C" = c("extinction" = ext_sudden, "sampling" = pres_p3),
  "D" = c("extinction" = ext_stepwise, "sampling" = pres_p4),
  "E" = c("extinction" = ext_stepwise, "sampling" = pres_p5),
  "F" = c("extinction" = ext_stepwise, "sampling" = pres_p6),
  "G" = c("extinction" = ext_gradual, "sampling" = pres_p7),
  "H" = c("extinction" = ext_gradual, "sampling" = pres_p8),
  "I" = c("extinction" = ext_gradual, "sampling" = pres_p9),
  "J" = c("extinction" = ext_constant, "sampling" = pres_p10),
  "K" = c("extinction" = ext_constant, "sampling" = pres_p11),
  "L" = c("extinction" = ext_constant, "sampling" = pres_p12)
)

df_lo <- data.frame()
df_lines <- data.frame()
for (panel in names(li)) {
  sampling_prob <- 2
  if (panel == "A") {
    sampling_prob <- 8
  }
  a <- generate_data(
    f_ext = li[[panel]]$extinction,
    f_prob = li[[panel]]$sampling,
    sampling_prob = sampling_prob
  )
  df_lo <- rbind(df_lo, data.frame(lo = a$lo, panel = rep(panel, length(a$lo))))
  df_lines <- rbind(
    df_lines,
    data.frame(
      t = a$lines$t,
      ext = a$lines$ext,
      sampling_prob = a$lines$prob,
      panel = rep(panel, length(a$lines$t))
    )
  )
}

#### Plot #######################################################################
# 4 x 3 grid: rows = extinction scenario, columns = sampling scenario. In each
# panel: histogram of last occurrences (grey) with the true extinction rate
# (green) on the left, sampling probability (red) on the right. x positions are
# in panel units: histogram and rate within [0, w_hist], sampling probability
# within [x_prob, x_prob + w_prob].
col_true  <- "forestgreen" # true extinction rate
col_true2 <- "green"       # halo around the extinction rate line
col_obs   <- "gray40"      # last occurrences
col_prob  <- "firebrick1"  # sampling probability, fill
col_prob2 <- "firebrick3"  # sampling probability, border

w_hist   <- 2
x_prob   <- 2.3
w_prob   <- 0.9
prob_max <- 8   # sampling probability at full width
breaks   <- seq(t_min, t_max, length.out = 20)
stopifnot(max(df_lines$sampling_prob) <= prob_max)

row_lab <- c("Sudden extinction", "Pulsed extinction",
             "Gradual extinction", "Constant extinction")
panel_info <- data.frame(
  panel = names(li),
  row   = factor(rep(row_lab, each = 3), levels = row_lab),
  col   = rep(1:3, times = 4)
)
in_panel <- function(df) merge(df, panel_info, by = "panel")

# histogram of last occurrences, scaled to the widest bar
df_hist <- do.call(rbind, lapply(split(df_lo, df_lo$panel), function(d) {
  h <- hist(d$lo, breaks = breaks, plot = FALSE)$counts
  data.frame(panel = d$panel[1], ymin = head(breaks, -1), ymax = tail(breaks, -1),
             xmax = w_hist * h / max(h))
}))

# true extinction rate, scaled to the widest bar (constant rates to 20 %)
df_rate <- do.call(rbind, lapply(split(df_lines, df_lines$panel), function(d) {
  s <- if (d$panel[1] %in% c("J", "K", "L")) 0.2 else 1
  data.frame(panel = d$panel[1], t = d$t, x = s * w_hist * d$ext / max(d$ext))
}))

# sampling probability as a polygon against the time axis
df_prob <- do.call(rbind, lapply(split(df_lines, df_lines$panel), function(d) {
  data.frame(panel = d$panel[1],
             x = x_prob + w_prob * c(0, d$sampling_prob, 0) / prob_max,
             y = c(t_min, d$t, t_max))
}))

xlim <- c(-0.1, 3.3)
ylim <- c(-0.55, 3.75) # room above the data for the panel letters
txt  <- fs_text(spec$size_tick)
arr  <- arrow(length = unit(1.2, "mm"), type = "open")

p <- ggplot() +
  geom_rect(data = in_panel(df_hist),
            aes(xmin = 0, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = col_obs, colour = NA) +
  geom_polygon(data = in_panel(df_prob), aes(x, y, group = panel),
               fill = col_prob, colour = col_prob2, linewidth = lw_pt(0.5)) +
  geom_path(data = in_panel(df_rate), aes(x, t, group = panel),
            colour = col_true2, linewidth = lw_pt(3)) +
  geom_path(data = in_panel(df_rate), aes(x, t, group = panel),
            colour = col_true, linewidth = lw_pt(1.5)) +
  # panel letters, top right
  geom_text(data = panel_info, aes(x = xlim[2] - 0.08, y = ylim[2] - 0.05, label = panel),
            hjust = 1, vjust = 1, fontface = "bold",
            size = fs_text(spec$size_title), family = spec$font) +
  # direction of time (panel A)
  geom_segment(data = in_panel(data.frame(panel = "A")),
               aes(x = 1.3, xend = 1.3, y = 1.0, yend = 1.6),
               arrow = arr, linewidth = lw_pt(0.5)) +
  geom_text(data = in_panel(data.frame(panel = "A")),
            aes(x = 1.5, y = 1.3, label = "Time"),
            angle = 90, size = txt, family = spec$font) +
  # direction of the rate and probability axes (panel J)
  geom_segment(data = in_panel(data.frame(panel = "J", x = c(0, x_prob),
                                          clr = c(col_true, col_prob2))),
               aes(x = x, xend = x + 0.6, y = -0.15, yend = -0.15, colour = clr),
               arrow = arr, linewidth = lw_pt(0.5)) +
  geom_text(data = in_panel(data.frame(panel = "J", x = c(0, x_prob),
                                       label = c("Ext. rate", "Prob."),
                                       clr = c(col_true, col_prob2))),
            aes(x = x, y = -0.38, label = label, colour = clr),
            hjust = 0, size = txt, family = spec$font) +
  scale_colour_identity() +
  facet_grid(rows = vars(row), cols = vars(col), switch = "y") +
  coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE) +
  theme_spec() +
  theme(
    axis.line        = element_blank(),
    axis.ticks       = element_blank(),
    axis.text        = element_blank(),
    axis.title       = element_blank(),
    panel.border     = element_rect(fill = NA, colour = "black", linewidth = lw_pt(0.75)),
    panel.spacing    = unit(0, "pt"),
    strip.placement  = "outside",
    strip.background = element_blank(),
    strip.text.x     = element_blank(),
    strip.text.y.left = element_text(angle = 90, colour = col_true, size = spec$size_axis)
  )
p
save_fig(p, "fig3", width = 100, height = 150)
