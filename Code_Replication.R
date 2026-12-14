# =============================================================================
# Replication code for:
#   "Global population data reveal the fading meaning of the super-aged
#    threshold across 236 countries"
#     Alexis R. Santos-Lozada
#
# Data: United Nations, World Population Prospects 2024 (wpp2024 R package)
#   - Estimates 1950-2023: popAge1dt (single years of age, thousands)
#   - Projections 2024-2100: popprojAge1dt (medium, low and high fertility)
# Unit: 236 countries and areas (UNlocations, location_type == 4)
#
# The script follows the four stages of the analytical approach:
#   Stage 1  Distribution of the share aged 65+ and position of the 20%
#            threshold ............................ Fig. 1a-c, Table 1
#   Stage 2  Countries versus people in super-aged countries;
#            crossing years ...................... Fig. 2
#   Stage 3  Threshold and age that keep the 2005 meaning .... Fig. 3a-b
#   Stage 4  Sensitivity to low and high fertility variants .. Table 2
#
# Every number reported in the text is printed to the console.
# Outputs are written to ./output
# =============================================================================

# ---- 0. Packages -------------------------------------------------------------
# wpp2024 is not on CRAN; install it once from the UN Population Division GitHub
if (!requireNamespace("wpp2024", quietly = TRUE)) {
  if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
  options(timeout = 600)                       # the package is large (~150 MB)
  remotes::install_github("PPgp/wpp2024")
}
for (p in c("data.table", "ggplot2", "ggpubr"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)

library(wpp2024)
library(data.table)
library(ggplot2)
library(ggpubr)

#Include setwd location to know where elements are exported to
#Remove the number sign and insert the link within the parenthesis between quotation marks
#setwd()

out_dir <- "output"
dir.create(out_dir, showWarnings = FALSE)

THRESH   <- 20     # super-aged threshold (% aged 65+)
THRESH21 <- 21     # alternative threshold used by some agencies

# ---- 1. Data -----------------------------------------------------------------
data(UNlocations)
data(popAge1dt)       # estimates 1950-2023
data(popprojAge1dt)   # projections 2024-2100 (medium, low, high)

countries <- as.data.table(UNlocations)[location_type == 4,
                                        .(country_code, name, area_name)]

est  <- as.data.table(popAge1dt)[, .(country_code, year = as.integer(year), age, pop)]
proj <- as.data.table(popprojAge1dt)[, .(country_code, year = as.integer(year), age,
                                         pop = popM + popF)]
pop  <- rbind(est, proj)[year >= 1950 & year <= 2100]

# Share aged 65+ by country and year (age 100 is the open interval 100+)
share65 <- function(p) {
  d <- p[country_code %in% countries$country_code,
         .(tot = sum(pop), p65 = sum(pop[age >= 65])), by = .(country_code, year)]
  d[, s65 := 100 * p65 / tot]
  d
}

cy <- merge(share65(pop), countries, by = "country_code")
stopifnot(uniqueN(cy$country_code) == 236, all(range(cy$year) == c(1950, 2100)))
cat("Population of the 236 countries and areas in 2024 (billions):",
    round(cy[year == 2024, sum(tot)] / 1e6, 2), "\n")

# World share aged 65+ (location code 900), used only as a reference
world <- pop[country_code == 900, .(world = 100 * sum(pop[age >= 65]) / sum(pop)), by = year]

# Summary of the distribution across countries in each year
summarise_year <- function(d) {
  d[, .(
    n            = .N,
    p10          = quantile(s65, 0.10),
    p25          = quantile(s65, 0.25),
    median       = median(s65),
    p75          = quantile(s65, 0.75),
    p90          = quantile(s65, 0.90),
    p97          = quantile(s65, 0.97),
    maximum      = max(s65),
    # percentile position of the threshold = % of countries below it
    pct_below20  = 100 * mean(s65 < THRESH),
    n_super20    = sum(s65 >= THRESH),
    pct_cty20    = 100 * mean(s65 >= THRESH),
    pop_super20_millions = sum(tot[s65 >= THRESH]) / 1e3,
    pct_pop20    = 100 * sum(tot[s65 >= THRESH]) / sum(tot),
    n_super21    = sum(s65 >= THRESH21),
    pct_pop21    = 100 * sum(tot[s65 >= THRESH21]) / sum(tot)
  ), by = year]
}

summ <- merge(summarise_year(cy), world, by = "year")
setorder(summ, year)
fwrite(summ, file.path(out_dir, "distribution_by_year.csv"))

# Crossing years
# Permanent crossing: first year after which the share stays at or above the
# threshold through 2100 (NA if below the threshold in 2100).
perm_cross <- function(year, s, t) {
  above <- s >= t
  if (!above[length(above)]) return(NA_integer_)
  below_years <- year[!above]
  if (length(below_years) == 0) return(min(year))
  as.integer(max(below_years) + 1)
}
first_cross <- function(year, s, t) {
  y <- year[s >= t]
  if (length(y) == 0) NA_integer_ else as.integer(min(y))
}

setorder(cy, country_code, year)
cross <- cy[, .(
  pop2024  = tot[year == 2024] / 1e3,   # millions
  s65_2023 = s65[year == 2023],
  s65_2100 = s65[year == 2100],
  first20  = first_cross(year, s65, THRESH),
  perm20   = perm_cross(year, s65, THRESH),
  perm21   = perm_cross(year, s65, THRESH21)
), by = .(country_code, name, area_name)]
setorder(cross, perm20, na.last = TRUE)
fwrite(cross, file.path(out_dir, "crossing_years.csv"))

cat("\nCountries whose first crossing differs from the permanent crossing:\n")
reversals <- cross[!is.na(first20) & (is.na(perm20) | first20 != perm20)]
print(reversals[, .(name, first20, perm20)])
cat("Their share of world population in 2023 (%):",
    signif(100 * cy[year == 2023 & country_code %in% reversals$country_code, sum(tot)] /
             cy[year == 2023, sum(tot)], 2), "\n")

# ---- 2. Figure style ---------------------------------------------------------
INK <- "#222222"; MUTED <- "#6b6b6b"; ACC <- "#b2182b"
G1 <- "#d9d9d9"; G2 <- "#a6a6a6"

theme_paper <- theme_bw(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 9),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        plot.margin = margin(5, 12, 5, 5))

proj_band  <- annotate("rect", xmin = 2024, xmax = 2100, ymin = -Inf, ymax = Inf,
                       fill = "grey60", alpha = 0.12)
proj_label <- function(y) annotate("text", x = 2026, y = y, label = "Projections",
                                   hjust = 0, vjust = 1, size = 2.6, colour = MUTED)

# =============================================================================
# STAGE 1. Distribution and position of the 20% threshold (Fig. 1, Table 1)
# =============================================================================
median_reaches_20 <- summ[median >= THRESH, min(year)]

cat("\n--- Stage 1 ---\n")
print(summ[year %in% c(1950, 1990, 2005, 2023, 2050, 2055, 2100),
           .(year, p10, median, p90, pct_below20, n_super20)])
cat("Median country reaches 20% in:", median_reaches_20, "\n")
cat("World reaches 20% in:", summ[world >= THRESH, min(year)], "\n")

# Table 1: dispersion across countries
table1 <- summ[year %in% c(1950, 1975, 2000, 2025, 2050, 2075, 2100),
               .(Year = year,
                 Median = round(median, 1),
                 IQR = round(p75 - p25, 1),
                 `P90-P10` = round(p90 - p10, 1),
                 s.d. = round(cy[, .(sd = sd(s65)), by = year][year %in% c(1950, 1975, 2000, 2025, 2050, 2075, 2100), sd], 1),
                 Maximum = round(maximum, 1),
                 `Super-aged countries (n)` = n_super20)]
fwrite(table1, file.path(out_dir, "Table1_dispersion.csv"))
print(table1)
cat("IQR in 1950, 2023, 2050:",
    round(summ[year %in% c(1950, 2023, 2050), p75 - p25], 1), "\n")

# Figure 1a: distribution of countries
f1a <- ggplot(summ, aes(year)) +
  proj_band + proj_label(42) +
  geom_ribbon(aes(ymin = p10, ymax = p90), fill = G1) +
  geom_ribbon(aes(ymin = p25, ymax = p75), fill = G2) +
  geom_line(aes(y = median), colour = INK, linewidth = 0.8) +
  geom_hline(yintercept = THRESH, colour = ACC, linetype = "dashed", linewidth = 0.6) +
  annotate("text", x = 1952, y = 21, label = "20% \"super-aged\" threshold",
           hjust = 0, vjust = 0, size = 2.6, colour = ACC) +
  annotate("text", x = 1952, y = 38, hjust = 0, vjust = 1, size = 2.5, colour = INK,
           label = "Line: median country\nDark band: 25th-75th percentile\nLight band: 10th-90th percentile") +
  scale_x_continuous(breaks = seq(1950, 2100, 25), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 42), expand = c(0, 0)) +
  labs(x = NULL, y = "Population aged 65+ (%)", title = "a  Distribution of countries") +
  theme_paper

# Figure 1b: percentile position of the 20% threshold
pts <- summ[year %in% c(2005, median_reaches_20, 2100)]
f1b <- ggplot(summ, aes(year, pct_below20)) +
  proj_band + proj_label(104) +
  geom_hline(yintercept = 50, colour = MUTED, linetype = "dotted", linewidth = 0.4) +
  geom_line(colour = INK, linewidth = 0.8) +
  geom_point(data = pts, size = 1.6, colour = INK) +
  annotate("text", x = 1955, y = 70, hjust = 0, size = 2.5,
           label = "Japan crosses 20% (2005):\nabove 99% of countries") +
  annotate("text", x = median_reaches_20 - 4, y = 30, hjust = 1, size = 2.5,
           label = paste0("Median country\nreaches 20% (", median_reaches_20, ")")) +
  annotate("text", x = 2098, y = 12, hjust = 1, size = 2.5,
           label = paste0(round(summ[year == 2100, pct_below20]), "th percentile\nin 2100")) +
  scale_x_continuous(breaks = seq(1950, 2100, 25), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 105), expand = c(0, 0)) +
  labs(x = NULL, y = "Percentile of the 20% threshold\namong countries",
       title = "b  Where 20% sits in the distribution") +
  theme_paper

# Figure 1c: distributions in selected years
sel <- cy[year %in% c(1970, 2023, 2050, 2100)]
lab_c <- sel[, .(lab = paste0(sum(s65 >= THRESH), " of ", .N, "\nat 20%+"),
                 med = median(s65)), by = year]
f1c <- ggplot(sel, aes(s65)) +
  geom_histogram(breaks = seq(0, 60, 2), fill = G2, colour = "white", linewidth = 0.3) +
  geom_vline(xintercept = THRESH, colour = ACC, linetype = "dashed", linewidth = 0.5) +
  geom_vline(data = lab_c, aes(xintercept = med), colour = INK, linetype = "dotted", linewidth = 0.5) +
  geom_text(data = lab_c, aes(x = 59, y = Inf, label = lab), hjust = 1, vjust = 1.3, size = 2.5) +
  facet_wrap(~year, nrow = 1) +
  scale_x_continuous(breaks = c(0, 20, 40), expand = c(0, 0)) + coord_cartesian(xlim = c(0, 60)) +
  labs(x = "Population aged 65+ (%)", y = "Countries and areas",
       title = "c  Distribution of countries in selected years") +
  theme_paper + theme(strip.background = element_blank(),
                      strip.text = element_text(face = "bold"),
                      panel.spacing = unit(12, "pt"))

fig1 <- ggarrange(ggarrange(f1a, f1b, ncol = 2, align = "h"), f1c,
                  ncol = 1, heights = c(1, 0.85))
ggsave(file.path(out_dir, "Fig1.png"), fig1, width = 7.2, height = 5.6, dpi = 300)
ggsave(file.path(out_dir, "Fig1.pdf"), fig1, width = 7.2, height = 5.6)

# =============================================================================
# STAGE 2. Countries versus people (Fig. 2)
# =============================================================================
cat("\n--- Stage 2 ---\n")
print(summ[year %in% c(2023, 2030, 2050, 2062, 2100), .(year, n_super20, pct_cty20, pct_pop20)])
print(cross[name %in% c("Japan", "Italy", "Germany", "Republic of Korea",
                        "United States of America", "China", "India", "Brazil", "Nigeria"),
            .(name, perm20, s65_2023, s65_2100)])
cat("Countries and areas not super-aged by 2100:", cross[is.na(perm20), .N], "\n")
print(cross[is.na(perm20), .N, by = area_name])

long2 <- melt(summ[, .(year, Countries = pct_cty20, `World population` = pct_pop20)],
              id.vars = "year")
jumps <- data.table(year = cross[match(c("Japan", "United States of America", "China", "India"), name), perm20],
                    lab  = c("Japan", "United States", "China", "India"))
jumps <- merge(jumps, summ[, .(year, pct_pop20)], by = "year")
ends  <- long2[year == 2100]

fig2 <- ggplot(long2, aes(year, value, linetype = variable)) +
  proj_band + proj_label(79) +
  geom_line(colour = INK, linewidth = 0.8) +
  geom_segment(data = jumps, inherit.aes = FALSE,
               aes(x = year - 4, xend = year, y = pct_pop20 + 8, yend = pct_pop20),
               colour = MUTED, linewidth = 0.3) +
  geom_text(data = jumps, inherit.aes = FALSE,
            aes(x = year - 4, y = pct_pop20 + 9, label = lab),
            hjust = 1, vjust = 0, size = 2.5) +
  geom_text(data = ends, aes(x = 2103, y = value, label = variable), hjust = 0, size = 2.6) +
  scale_linetype_manual(values = c("solid", "22")) +
  scale_x_continuous(breaks = seq(1950, 2100, 25), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 80), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = "Share in countries with 20%+ aged 65+ (%)") +
  theme_paper + theme(plot.margin = margin(5, 65, 5, 5))

ggsave(file.path(out_dir, "Fig2.png"), fig2, width = 4.8, height = 3.2, dpi = 300)
ggsave(file.path(out_dir, "Fig2.pdf"), fig2, width = 4.8, height = 3.2)

# =============================================================================
# STAGE 3. Threshold and age that keep the 2005 meaning (Fig. 3)
# =============================================================================
# In 2005 (Japan's crossing) 2 of 236 countries (0.85%) had 20%+ aged 65+.
# (a) Equivalent threshold: the share aged 65+ reached by the same 0.85% of
#     countries in each year (99.15th percentile across countries).
# (b) Equivalent age: the first age, counting up from 65, at which no more than
#     0.85% of countries have 20%+ of their population at or above that age.
rarity_2005 <- cy[year == 2005, mean(s65 >= THRESH)]

setorder(pop, country_code, year, -age)
cum <- pop[country_code %in% countries$country_code,
           .(age, above = cumsum(pop)), by = .(country_code, year)]
cum <- merge(cum, cy[, .(country_code, year, tot)], by = c("country_code", "year"))
cum[, share_above := 100 * above / tot]

equiv_age <- cum[age >= 50, .(rare = mean(share_above >= THRESH) <= rarity_2005), by = .(year, age)]
equiv_age <- equiv_age[rare == TRUE, .(equiv_age = min(age)), by = year]
equiv <- merge(cy[, .(equiv_share = quantile(s65, 1 - rarity_2005),
                      p10 = quantile(s65, .1), med = median(s65), p90 = quantile(s65, .9)), by = year],
               equiv_age, by = "year")
fwrite(equiv, file.path(out_dir, "threshold_2005_equivalent.csv"))

cat("\n--- Stage 3 ---\n")
cat("Share of countries super-aged in 2005 (%):", round(100 * rarity_2005, 2), "\n")
print(equiv[year %in% c(2005, 2023, 2030, 2040, 2050, 2075, 2100)])

lab_yrs <- c(2005, 2023, 2050, 2100)
eq <- equiv[year >= 2005]
x_2005 <- scale_x_continuous(breaks = c(2005, 2025, 2050, 2075, 2100),
                             limits = c(2005, 2100), expand = c(0, 0))

f3a <- ggplot(eq, aes(year)) +
  proj_band + proj_label(54) +
  geom_ribbon(aes(ymin = p10, ymax = p90), fill = G1) +
  geom_line(aes(y = med), colour = INK, linewidth = 0.6) +
  geom_hline(yintercept = THRESH, colour = ACC, linetype = "dashed", linewidth = 0.6) +
  geom_line(aes(y = equiv_share), colour = ACC, linewidth = 1) +
  geom_point(data = eq[year %in% lab_yrs], aes(y = equiv_share), colour = ACC, size = 1.6) +
  geom_text(data = eq[year %in% c(2023, 2050)], aes(y = equiv_share, label = sprintf("%.0f%%", equiv_share)),
            hjust = 1.25, vjust = -0.2, size = 2.6, colour = ACC) +
  geom_text(data = eq[year == 2100], aes(y = equiv_share, label = sprintf("%.0f%%", equiv_share)),
            hjust = 1.1, vjust = 1.8, size = 2.6, colour = ACC) +
  annotate("text", x = 2098, y = 19, label = "Fixed 20% threshold", hjust = 1, vjust = 1, size = 2.5, colour = ACC) +
  annotate("text", x = 2098, y = 8, label = "Gray: median and\n10th-90th percentile", hjust = 1, vjust = 1, size = 2.4, colour = INK) +
  x_2005 +
  scale_y_continuous(limits = c(0, 55), expand = c(0, 0)) +
  labs(x = NULL, y = "Population aged 65+ (%)", title = "a  Share needed to keep the 2005 meaning") +
  theme_paper

f3b <- ggplot(eq, aes(year, equiv_age)) +
  proj_band + proj_label(89) +
  geom_hline(yintercept = 65, colour = ACC, linetype = "dashed", linewidth = 0.6) +
  geom_step(colour = ACC, linewidth = 1) +
  geom_point(data = eq[year %in% lab_yrs], colour = ACC, size = 1.6) +
  geom_text(data = eq[year %in% lab_yrs[-1]], aes(label = equiv_age), hjust = 1.4, vjust = -0.2, size = 2.6, colour = ACC) +
  annotate("text", x = 2098, y = 64.5, label = "Fixed age 65", hjust = 1, vjust = 1, size = 2.5, colour = ACC) +
  x_2005 +
  scale_y_continuous(limits = c(55, 90), expand = c(0, 0)) +
  labs(x = NULL, y = "Age (years)", title = "b  Age at which 20% keeps the 2005 meaning") +
  theme_paper

fig3 <- ggarrange(f3a, f3b, ncol = 2, align = "h")
ggsave(file.path(out_dir, "Fig3.png"), fig3, width = 7.2, height = 3.2, dpi = 300)
ggsave(file.path(out_dir, "Fig3.pdf"), fig3, width = 7.2, height = 3.2)

# =============================================================================
# STAGE 4. Sensitivity to fertility assumptions (Table 2)
# =============================================================================
# WPP 2024 low and high variants: total fertility 0.5 children per woman
# below or above the medium variant.
projv <- as.data.table(popprojAge1dt)[, .(country_code, year = as.integer(year), age,
                                          low = pop_low, high = pop_high)]
variant_cy <- function(var) share65(rbind(est, projv[, .(country_code, year, age, pop = get(var))]))

variant_stats <- function(d, label) {
  sm <- summarise_year(d)
  cr <- d[order(year), .(perm20 = perm_cross(year, s65, THRESH)), by = country_code]
  data.table(
    Variant                         = label,
    `Median country reaches 20%`    = sm[median >= THRESH, min(year)],
    `Percentile of 20% in 2050`     = round(sm[year == 2050, pct_below20], 1),
    `Percentile of 20% in 2100`     = round(sm[year == 2100, pct_below20], 1),
    `Countries super-aged 2050 (%)` = round(sm[year == 2050, pct_cty20], 1),
    `Population super-aged 2050 (%)`= round(sm[year == 2050, pct_pop20], 1),
    `Countries super-aged 2100 (%)` = round(sm[year == 2100, pct_cty20], 1),
    `Population super-aged 2100 (%)`= round(sm[year == 2100, pct_pop20], 1),
    `Never super-aged by 2100 (n)`  = cr[is.na(perm20), .N]
  )
}

table2 <- rbind(variant_stats(cy, "Medium"),
                variant_stats(variant_cy("low"),  "Low fertility"),
                variant_stats(variant_cy("high"), "High fertility"))
fwrite(table2, file.path(out_dir, "Table2_fertility_variants.csv"))
cat("\n--- Stage 4 ---\n")
print(table2)

fwrite(cy, file.path(out_dir, "country_year.csv"))
message("Done. Files written to: ", normalizePath(out_dir))
