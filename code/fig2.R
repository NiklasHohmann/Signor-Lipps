# Sketch, variant of fig2.R for core 205-S14:
#   - parasequence column and centennial/millennial flooding surfaces removed
#   - surfaces labelled at the right edge, facies legend in the
#     observed range chart
# Columns: systems tracts | facies | litholog | observed range chart | simulated range chart

library(ggplot2)
library(patchwork)

source("code/plot_settings.R")

set.seed(20261210)

well  <- "205-S14"
units <- read.csv("data/205-S14_units.csv",  stringsAsFactors = FALSE)
fac   <- read.csv("data/205-S14_facies.csv", stringsAsFactors = FALSE)
# litholog (digitised): right-hand edge of the log as (depth, width) vertices,
# horizontal lines (bed boundaries, thin-layer ticks), black-filled intervals,
# and the grain-size scale (m, si, s). Width = grain size.
outl   <- read.csv("data/205-S14_litho_outline.csv", stringsAsFactors = FALSE)
llines <- read.csv("data/205-S14_litho_lines.csv",   stringsAsFactors = FALSE)
lfill  <- read.csv("data/205-S14_litho_fill.csv",    stringsAsFactors = FALSE)
lscale <- read.csv("data/205-S14_litho_scale.csv",   stringsAsFactors = FALSE)
surf  <- read.csv("data/205-S14_surfaces.csv", stringsAsFactors = FALSE)
MFS <- surf$depth_m[surf$surface == "maximum flooding surface"]
TS  <- surf$depth_m[surf$surface == "transgressive surface"]
ylim <- c(-1, 37)

#### 1. Occurrence data ##########################################################
taxa  <- read.csv("data/nawrot_et_al_2018_taxa.csv")
ab    <- read.csv("data/nawrot_et_al_2018_abundances.csv")
keep  <- ab$Well.ID == well
abund <- ab[keep, -(1:4)]
depth <- ab$Depth.Sampling[keep]
abund <- abund[, colSums(abund) > 0, drop = FALSE]
rownames(abund) <- depth
PA <- ifelse(abund > 0, 1, 0)
inPleis <- taxa$Taxon.ID[taxa$Pleistocene.Record == 1]

calcFO <- function(x) setNames(sapply(seq_len(ncol(x)), function(i)
  as.numeric(rownames(x)[max(which(x[, i] > 0))])), colnames(x))
calcLO <- function(x) setNames(sapply(seq_len(ncol(x)), function(i)
  as.numeric(rownames(x)[min(which(x[, i] > 0))])), colnames(x))

# order by FO, then by LO (deepest LO left) - same two-step sort as the paper
sort_ranges <- function(PA) {
  fo <- calcFO(PA); lo <- calcLO(PA)
  o1 <- order(fo, decreasing = TRUE); PA <- PA[, o1]; fo <- fo[o1]; lo <- lo[o1]
  o2 <- order(lo, decreasing = TRUE); PA <- PA[, o2]; fo <- fo[o2]; lo <- lo[o2]
  list(PA = PA, fo = fo, lo = lo)
}

#### 2. Simulated occurrences (null model as in fig2.R) ##########################
# every taxon has the same, constant occurrence probability in every sample;
# taxa with no occurrence are redrawn. The Pleistocene record is assigned after
# sorting (see section 4d): the simulated taxon at position i of the range chart
# gets the record of the observed taxon at position i.
n_taxa  <- ncol(PA)
p_occ   <- sum(PA) / (nrow(PA) * n_taxa)
PA_sim  <- sapply(seq_len(n_taxa), function(i) {
  repeat {
    occ <- rbinom(nrow(PA), size = 1, prob = p_occ)
    if (sum(occ) > 0) return(occ)
  }
})
dimnames(PA_sim) <- list(rownames(PA), paste0("sim.", seq_len(n_taxa)))

#### 3. Plot helpers #############################################################
lw    <- function(lwd) lw_pt(0.75 * lwd)                # base-R lwd (1 = 0.75 pt) -> ggplot linewidth
pad   <- function(lim) lim + c(-1, 1) * 0.04 * diff(lim) # base-R "r" axis style

seq_df <- data.frame(y = c(MFS, TS), col = c("forestgreen", "cornflowerblue"))
seq_lines <- geom_hline(lineend = "round", data = seq_df,
                        aes(yintercept = y, colour = col), linewidth = lw(1.5))

theme_strat <- theme_void(base_family = spec$font, base_size = spec$size_tick) +
  theme(plot.margin = margin(0, 2, 0, 0),
        axis.ticks.length = unit(2.5, "pt"))
y_axis <- theme(axis.text.y  = element_text(margin = margin(r = 2), hjust = 1),
                axis.line.y  = element_line(linewidth = lw(1)),
                axis.ticks.y = element_line(linewidth = lw(1)))

strat_scales <- function(xlim = c(0, 1), clip = "on") list(
  scale_y_reverse(breaks = seq(0, 35, 5), guide = guide_axis(cap = "both")),
  scale_colour_identity(), scale_fill_identity(),
  coord_cartesian(xlim = xlim, ylim = pad(ylim), expand = FALSE, clip = clip),
  theme_strat
)

#### 4. Panels ###################################################################
st <- units[units$column == "systems_tract", ]

# (a) systems tracts
p_st <- ggplot(st) +
  geom_rect(aes(xmin = 0.05, xmax = 0.95, ymin = top_m, ymax = base_m, fill = fill),
            colour = "black", linewidth = lw(0.6)) +
  geom_text(aes(x = 0.5, y = (top_m + base_m) / 2, label = label),
            angle = 90, size = fs_text(spec$size_tick), family = spec$font) +
  seq_lines + strat_scales(clip = "off") + y_axis +
  labs(y = "Stratigraphic position [m]") +
  theme(axis.title.y = element_text(angle = 90, size = spec$size_axis, margin = margin(r = 4)))

# (b) facies associations
p_fac <- ggplot(fac) +
  geom_rect(aes(xmin = 0.1, xmax = 0.9, ymin = top_m, ymax = base_m, fill = col)) +
  seq_lines + strat_scales()

# (c) litholog: outline polygon (width = grain size), black-filled intervals,
# bed boundaries and thin-layer ticks
log_base <- max(outl$depth_m)
log_poly <- data.frame(x = c(0, outl$width, 0),
                       y = c(min(outl$depth_m), outl$depth_m, log_base))
scale_y  <- log_base + 0.5                     # grain-size scale just below the log
p_lith <- ggplot() +
  geom_polygon(data = log_poly, aes(x, y), fill = "white", colour = "black",
               linewidth = lw(0.5), linejoin = "mitre") +
  geom_rect(data = lfill, aes(xmin = 0, xmax = width, ymin = top_m, ymax = base_m,
                              fill = col)) +
  geom_segment(lineend = "butt", data = llines,
               aes(x = 0, xend = width, y = depth_m, yend = depth_m), linewidth = lw(0.5)) +
  seq_lines +
  # grain-size scale: line from 0 to the coarsest class, ticks and labels
  # below (spelled out, vertical to fit the narrow column)
  annotate("segment", x = 0, xend = max(lscale$width), y = scale_y, yend = scale_y,
           linewidth = lw(0.5)) +
  annotate("segment", x = lscale$width, xend = lscale$width,
           y = scale_y, yend = scale_y + 0.5, linewidth = lw(0.5)) +
  annotate("text", x = lscale$width, y = scale_y + 0.8,
           label = c(m = "Mud", si = "Silt", s = "Sand")[lscale$tick],
           angle = 90, hjust = 1, vjust = 0.5,
           size = fs_text(spec$size_tick), family = spec$font) +
  strat_scales(clip = "off")

# (d), (e) range charts: observed and simulated
r_obs <- sort_ranges(PA)
r_sim <- sort_ranges(PA_sim)
# Pleistocene record by position in the sorted observed chart, applied to both
pleis_obs <- colnames(r_obs$PA) %in% inPleis

range_chart <- function(r, label, pleis) {
  x      <- seq_len(ncol(r$PA))
  occ    <- which(r$PA > 0, arr.ind = TRUE)
  ranges <- data.frame(x = x, fo = r$fo, lo = r$lo)
  ggplot() +
    geom_hline(lineend = "round", yintercept = 0, linetype = 2, linewidth = lw(1)) +
    seq_lines +
    geom_segment(lineend = "round", data = ranges[pleis, ],
                 aes(x = x, xend = x, y = fo, yend = 38),
                 colour = "gray60", linewidth = lw(1)) +       # Pleistocene extensions
    geom_segment(lineend = "round", data = ranges,
                 aes(x = x, xend = x, y = fo, yend = lo), linewidth = lw(1)) +
    geom_point(data = data.frame(x = x[occ[, "col"]], y = depth[occ[, "row"]]),
               aes(x, y), shape = 16, stroke = 0, size = 1.6 / .pt) +
    geom_point(data = ranges, aes(x, lo), shape = 16, stroke = 0,
               size = 3.2 / .pt) +                      # last occurrences
    annotate("text", x = 3, y = 1.3, label = label, hjust = 0,
             size = fs_text(spec$size_axis), family = spec$font) +
    # label on top of the grey range extensions (Pleistocene record)
    annotate("label", x = 42, y = 36.3,
             label = "Range extensions based on\nLate Pleistocene occurrences",
             lineheight = 0.9, fill = alpha("white", 0.7), border.colour = NA,
             size = fs_text(spec$size_tick), family = spec$font) +
    strat_scales(xlim = pad(c(0, 80)), clip = "off") +   # labels may sit in the margin
    scale_x_continuous(breaks = seq(0, 80, 20), guide = guide_axis(cap = "both")) +
    labs(x = "Species") +
    y_axis +
    theme(axis.text.x  = element_text(margin = margin(t = 2)),
          axis.line.x  = element_line(linewidth = lw(1)),
          axis.ticks.x = element_line(linewidth = lw(1)),
          axis.title.x = element_text(size = spec$size_axis, margin = margin(t = 4)),
          plot.margin  = margin(0, 2, 0, 8))
}

# legend for the facies column, placed in the empty upper left of the
# observed panel
fac_leg <- unique(fac[, c("facies", "col")])
fac_leg$facies <- paste0(toupper(substr(fac_leg$facies, 1, 1)), substring(fac_leg$facies, 2))  # sentence case
fac_leg$y <- 7 + 1.8 * (seq_len(nrow(fac_leg)) - 1)
leg_txt  <- fs_text(spec$size_tick)
legend_layers <- list(
  annotate("text", x = 3, y = 5.4, label = "Facies", hjust = 0, fontface = "bold",
           size = leg_txt, family = spec$font),
  geom_rect(data = fac_leg, aes(xmin = 3, xmax = 6, ymin = y - 0.6, ymax = y + 0.6,
                                fill = col),
            colour = "black", linewidth = lw(0.4)),
  geom_text(data = fac_leg, aes(x = 7.5, y = y, label = facies), hjust = 0,
            size = leg_txt, family = spec$font),
  # systems tracts (column A), below the facies
  annotate("text", x = 3, y = 16.8, label = "Systems tracts", hjust = 0, fontface = "bold",
           size = leg_txt, family = spec$font),
  annotate("text", x = 3, y = 18.4 + 1.8 * 0:2,
           label = c("HST – Highstand", "TST – Transgressive", "LST – Lowstand"),
           hjust = 0, size = leg_txt, family = spec$font)
)

p_obs <- range_chart(r_obs, paste(well, "observed"), pleis_obs) + legend_layers
p_sim <- range_chart(r_sim, paste(well, "simulated"), pleis_obs)

# (f) histogram of last occurrences, observed and simulated overlaid.
# LOs can only fall on sampled levels, so there is one bar per sampling level,
# giving the number of LOs at that level. Each bar spans halfway to the
# neighbouring samples (top and bottom sample: half the spacing to their
# only neighbour).
lev  <- sort(unique(depth))
mids <- (head(lev, -1) + tail(lev, -1)) / 2
lev_top  <- c(lev[1] - (lev[2] - lev[1]) / 2, mids)
lev_base <- c(mids, lev[length(lev)] + (lev[length(lev)] - lev[length(lev) - 1]) / 2)
lo_hist <- function(lo, data)
  data.frame(data = data, top = lev_top, base = lev_base,
             n = as.vector(table(factor(lo, levels = lev))))
h <- rbind(lo_hist(r_obs$lo, "observed"), lo_hist(r_sim$lo, "simulated"))
h_obs <- h[h$data == "observed", ]
h_sim <- h[h$data == "simulated", ]
h_max <- 10                                     # fixed axis range (occurrences)
stopifnot(max(h$n) <= h_max)                    # axis must cover all bars
xlim_h <- c(0, h_max * 1.03)
col_sim <- "grey70"

# surface labels, outside the right edge of the histogram
surf_lab <- data.frame(y = c(0, MFS, TS),
                       label = c("Modern surface", "Maximum flooding\nsurface",
                                 "Transgressive\nsurface"))

p_hist <- ggplot() +
  geom_hline(lineend = "round", yintercept = 0, linetype = 2, linewidth = lw(1)) +
  geom_rect(data = h_sim, aes(xmin = 0, xmax = n, ymin = top, ymax = base),
            fill = col_sim, colour = NA) +                       # simulated: filled
  geom_rect(data = h_obs[h_obs$n > 0, ], aes(xmin = 0, xmax = n, ymin = top, ymax = base),
            fill = NA, colour = "black", linewidth = lw(0.8)) +  # observed: outline
  seq_lines +
  # key, in the gap between the upper and lower clusters of LOs
  annotate("rect", xmin = 0.45 * h_max, xmax = 0.55 * h_max, ymin = 20, ymax = 21,
           fill = col_sim) +
  annotate("rect", xmin = 0.45 * h_max, xmax = 0.55 * h_max, ymin = 21.8, ymax = 22.8,
           fill = NA, colour = "black", linewidth = lw(0.8)) +
  annotate("text", x = 0.6 * h_max, y = c(20.5, 22.3), label = c("Simulated", "Observed"),
           hjust = 0, size = leg_txt, family = spec$font) +
  geom_text(data = surf_lab, aes(x = xlim_h[2] + 0.04 * h_max, y = y, label = label),
            hjust = 0, lineheight = 0.9, size = leg_txt, family = spec$font) +
  strat_scales(xlim = xlim_h, clip = "off") +
  scale_x_continuous(breaks = seq(0, h_max, 5), minor_breaks = 0:h_max,
                     guide = guide_axis(cap = "both", minor.ticks = TRUE)) +
  labs(x = "Last occurrences\nper sampling level") +
  theme(axis.text.x  = element_text(margin = margin(t = 2)),
        axis.line.x  = element_line(linewidth = lw(1)),
        axis.ticks.x = element_line(linewidth = lw(1)),
        axis.minor.ticks.length.x = rel(0.5),                    # unlabelled 1-steps
        axis.title.x = element_text(size = spec$size_axis, margin = margin(t = 4)),
        plot.margin  = margin(0, 62, 0, 6))                      # room for surface labels

# panel labels, just above the top left corner of each panel group:
# A = stratigraphic columns, B = observed, C = simulated, D = LO histogram
panel_tag <- function(tag, x) annotate("text", x = x, y = pad(ylim)[1], label = tag,
                                       hjust = 0, vjust = -0.4, fontface = "bold",
                                       size = fs_text(spec$size_title), family = spec$font)
p_st   <- p_st   + panel_tag("A", 0)
p_obs  <- p_obs  + panel_tag("B", pad(c(0, 80))[1])
p_sim  <- p_sim  + panel_tag("C", pad(c(0, 80))[1])
p_hist <- p_hist + panel_tag("D", 0)

#### 5. Figure ###################################################################
widths <- c(0.42, 0.38, 0.9, 5, 5, 1.6)
fig <- wrap_plots(p_st, p_fac, p_lith, p_obs, p_sim, p_hist, nrow = 1, widths = widths) +
  plot_annotation(theme = theme(plot.margin = margin(12, 5.5, 5.5, 5.5)))  # room for tags
save_fig(fig, "fig2", width = 170, height = 80)

