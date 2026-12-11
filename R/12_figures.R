# =============================================================================
# 12_figures.R
# Manuscript figures, each saved as a separate file without a title (titles and
# legends go in the manuscript), following the BMJ editorial office guidance:
# PDF (vector) and, where ragg is installed, 600 dpi TIFF; width between 9.0 cm
# (90 mm, editorial office) and 17.35 cm; height at most 23.35 cm.
#   Figure 1  Participant selection flow chart, main and sensitivity branches (replaces Table 1)
#   Figure 2  Forest plot, adjusted ORs for airflow obstruction
#   Figure 3  Forest plot, adjusted ORs for restrictive spirometric pattern
#   Supplementary Figure S1  Map of the four study sites with analytical Ns
#   Supplementary Figure S2  UpSet plot of co-occurring clinical conditions (from script 08)
# Main analysis: ATS/ERS 150 mL sample (N = 1,060), GLI-Global LLN definitions.
# Replaces epi_manuscript_map_forest_plot.Rmd: estimates and site figures are read
# from the data and model outputs instead of being typed in.
#
# Reviewer comments: R2-06 (map Ns from the analytical sample), R1-04 (selection)
# Inputs : 00_local_data/analysis_cohort.rds (script 01),
#          03_main_models/multivariable_all_terms.csv (script 03)
# Outputs: 12_figures/*.pdf, 12_figures/*.tiff
# Requires ggplot2, sf, rnaturalearth, rnaturalearthdata, forestploter
# =============================================================================

source("R/00_config.R")
needed <- c("ggplot2", "sf", "rnaturalearth", "rnaturalearthdata", "forestploter")
missing_pkgs <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) stop("Install first: ", paste(missing_pkgs, collapse = ", "), call. = FALSE)
suppressPackageStartupMessages({
  library(ggplot2)
  library(sf)
  library(rnaturalearth)
  library(forestploter)
  library(grid)
})
cat("\n>>> 12 FIGURES\n")
fig_font <- "sans"

# BMJ figure limits (cm), converted to inches for the graphics devices
max_w <- 17.35 / 2.54; min_w <- 9.0 / 2.54; max_h <- 23.35 / 2.54
save_both <- function(plot_fun, stem, width, height) {
  if (width > max_w + 1e-6 || width < min_w - 1e-6 || height > max_h + 1e-6)
    stop(stem, ": size outside BMJ limits (width 9.0-17.35 cm, height <= 23.35 cm)", call. = FALSE)
  pdf_f <- out_path("12_figures", paste0(stem, ".pdf"))
  tif_f <- out_path("12_figures", paste0(stem, ".tiff"))
  # Quartz on macOS (built in, renders FEV subscripts); Cairo elsewhere
  if (Sys.info()[["sysname"]] == "Darwin") {
    quartz(type = "pdf", file = pdf_f, width = width, height = height); plot_fun(); dev.off()
    if (requireNamespace("ragg", quietly = TRUE)) {
      ragg::agg_tiff(tif_f, width = width, height = height, units = "in", res = 600,
                     compression = "lzw", background = "white"); plot_fun(); dev.off()
    } else {
      tif_f <- NA
      cat("  ragg not installed: TIFF skipped for", stem, "(the PDF is submission ready)\n")
    }
  } else if (capabilities("cairo")) {
    cairo_pdf(pdf_f, width = width, height = height); plot_fun(); dev.off()
    tiff(tif_f, width = width, height = height, units = "in", res = 600, compression = "lzw", type = "cairo"); plot_fun(); dev.off()
  } else {
    stop("No graphics device that renders FEV subscripts (Quartz or Cairo) is available.", call. = FALSE)
  }
  if (!file.exists(pdf_f) || (!is.na(tif_f) && !file.exists(tif_f))) stop(stem, ": figure files were not written", call. = FALSE)
  cat("  wrote", pdf_f, if (!is.na(tif_f)) paste("and", tif_f), "\n")
}

cohort <- readRDS(file.path(local_dir, "analysis_cohort.rds"))
check_equal(nrow(cohort), 1619, "250 mL sample")
main <- cohort %>% filter(qc_150ml)
check_equal(nrow(main), 1060, "Main analytical sample (ATS/ERS 150 mL)")

site_order <- c("Agincourt", "DIMAMO", "Soweto", "Nanoro")
n_site <- function(d) { x <- table(factor(d$site, levels = site_order)); setNames(as.integer(x), site_order) }
n250 <- n_site(cohort); n150 <- n_site(main)
site_text <- function(n) paste(paste0(names(n), " ", fmt(n)), collapse = "; ")
fmt <- function(x) format(x, big.mark = ",", trim = TRUE)

# ---- Figure 1: participant selection (two branches) ------------------------------
# Counts are rebuilt from the manoeuvre-level file with the steps of the selection
# notebook (awigen_repeatability_assessement_participants_selection_process.Rmd):
# four sites (Navrongo excluded), first test day, at most eight blows. Participants
# with fewer than two blows, then those missing age, height, sex, ethnicity or smoking
# data, are excluded before the two criteria are applied. The order of exclusion does
# not change the analytical samples, which are checked against the model datasets.
qcm <- spirometry_qc_metrics()
need_cols <- c("gene_site_name", "age", "height", "sex", "ethnicity", "tobacco_use")
miss_cols <- setdiff(need_cols, names(qcm$pre_sel))
if (length(miss_cols) > 0) stop("Manoeuvre file lacks: ", paste(miss_cols, collapse = ", "), call. = FALSE)

person <- qcm$pre_sel %>%
  group_by(study_id) %>%
  summarise(site_name = first(as.character(gene_site_name)),
            cov_ok = !is.na(first(age)) & !is.na(first(height)) & !is.na(first(sex)) & !is.na(first(ethnicity)),
            smoke_ok = !is.na(first(tobacco_use)),
            .groups = "drop") %>%
  filter(!toupper(site_name) %in% c("NAVRONGO", "NAIROBI")) %>%
  left_join(qcm$qc %>% select(study_id, n_blows, n_acceptable, fev1_top2_diff, fvc_top2_diff,
                              main_rule_fev1, main_rule_fvc),
            by = "study_id") %>%
  mutate(
    two_blows = n_blows >= 2,
    complete  = cov_ok & smoke_ok,
    # 250 mL criterion (submitted manuscript)
    acc250   = two_blows & n_acceptable >= 1,
    fev1_250 = acc250 & main_rule_fev1 %in% TRUE,
    fvc_250  = acc250 & main_rule_fvc %in% TRUE,
    both250  = fev1_250 & fvc_250,
    # ATS/ERS 150 mL criterion
    acc150   = two_blows & n_acceptable >= 2,
    fev1_150 = acc150 & fev1_top2_diff <= tol_150 + eps,
    fvc_150  = acc150 & fvc_top2_diff <= tol_150 + eps,
    both150  = fev1_150 & fvc_150
  )

raw4 <- read_any(files$cohort_raw) %>%
  mutate(study_id = std_id(study_id), gene_site = as.character(gene_site)) %>%
  filter(gene_site %in% analysis_sites)
id_1619 <- std_id(cohort$study_id); id_1060 <- std_id(main$study_id)
no_smoke_ids <- setdiff(raw4$study_id, id_1619)

# Checks against Table 1 and the model datasets
check_equal(nrow(person), 2137, "Flow: participants with recorded FVC manoeuvres (Table 1)")
# Table 1 labels 1,858 "At least two blows", but the selection notebook counts at least
# two blows AND at least one acceptable blow in one step (has_atleast1_valid_blow)
check_equal(sum(person$acc250), 1858, "Flow: at least two blows with at least one acceptable blow (Table 1, 1,858)")
r1629 <- person$both250 & person$cov_ok
check_equal(sum(r1629), 1629, "Flow: repeatable FEV1 and FVC, 250 mL, complete covariates (Table 1)")
check_equal(sum(person$study_id[r1629] %in% raw4$study_id), 1629, "Flow: the 1,629 match lung_function_data.csv")
check_equal(sum(person$study_id[r1629 & !person$smoke_ok] %in% no_smoke_ids), length(no_smoke_ids),
            "Flow: smoking data in the manoeuvre file reproduce the 10 participants without smoking data")
check_equal(sum(r1629 & !person$smoke_ok), length(no_smoke_ids), "Flow: no other 250 mL participant lacks smoking data")

flow <- list(fvc = nrow(person), lt2 = sum(!person$two_blows), two = sum(person$two_blows),
             missing = sum(person$two_blows & !person$complete), complete = sum(person$two_blows & person$complete))
branch_counts <- function(acc, fev1, fvc, both) {
  keep <- person$two_blows & person$complete
  list(acc = sum(acc & keep), fev1 = sum(fev1 & keep), fvc = sum(fvc & keep), both = sum(both & keep))
}
b150 <- with(person, branch_counts(acc150, fev1_150, fvc_150, both150))
b250 <- with(person, branch_counts(acc250, fev1_250, fvc_250, both250))
check_equal(flow$fvc - flow$lt2 - flow$missing, flow$complete, "Flow: trunk adds up")
check_equal(b250$both, nrow(cohort), "Flow: 250 mL analytical sample")
check_equal(sum(id_1619 %in% person$study_id[person$both250 & person$complete]), nrow(cohort),
            "Flow: the 1,619 are the participants who met the 250 mL criterion with complete data")
check_equal(b150$both, nrow(main), "Flow: 150 mL analytical sample")
check_equal(sum(id_1060 %in% person$study_id[person$both150 & person$complete]), nrow(main),
            "Flow: the 1,060 are the participants who met the 150 mL criterion with complete data")
write_out(bind_rows(tibble(branch = "shared", stage = names(flow), n = unlist(flow)),
                    tibble(branch = "ATS/ERS 150 mL", stage = names(b150), n = unlist(b150)),
                    tibble(branch = "250 mL", stage = names(b250), n = unlist(b250))),
          "12_figures", "flow_chart_counts.csv")

# Layout in the style of a BMJ CONSORT diagram: filled boxes without borders, the number
# in bold above each step; exclusions in side boxes reached by horizontal arrows.
# x runs 0 to 100; y is in text lines from the top.
box_fill <- "#C9D5EB"; line_col <- "#1F6FB2"; txt_size <- 2.9
make_box <- function(id, x0, x1, ytop, lines) {
  # lines: list of c(type, n, text); type is "n" (bold count), "title", "head" or "item"
  k <- length(lines)
  list(id = id, x0 = x0, x1 = x1, ytop = ytop, ybot = ytop - k - 0.8,
       text = bind_rows(lapply(seq_len(k), function(i) {
         l <- lines[[i]]
         tibble(type = l[1], n = l[2], text = l[3], y = ytop - 0.4 - (i - 0.5))
       })) %>% mutate(x0 = x0, x1 = x1))
}
L <- function(type, n = "", text = "") c(type, n, text)
col_l <- c(0, 49); col_r <- c(51, 100); mid_l <- mean(col_l); mid_r <- mean(col_r)
ymid <- function(b) (b$ytop + b$ybot) / 2

bx <- list()
bx$top   <- make_box("top", 0, 100, 0, list(L("n", fmt(flow$fvc)), L("title", text = "Participants with recorded FVC manoeuvres")))
bx$excl1 <- make_box("excl1", 57, 100, bx$top$ybot - 1.2,
                     list(L("n", fmt(flow$lt2)), L("head", text = "Excluded"), L("title", text = "Has fewer than two blows")))
bx$two   <- make_box("two", 0, 100, bx$excl1$ybot - 1.2, list(L("n", fmt(flow$two)), L("title", text = "Has at least two blows")))
bx$excl2 <- make_box("excl2", 57, 100, bx$two$ybot - 1.2,
                     list(L("n", fmt(flow$missing)), L("head", text = "Excluded"),
                          L("title", text = "Missing age, height, sex, ethnicity"), L("title", text = "or smoking data")))
bx$comp  <- make_box("comp", 0, 100, bx$excl2$ybot - 1.2,
                     list(L("n", fmt(flow$complete)), L("title", text = "Has complete age, height, sex, ethnicity and smoking data")))
y_hdr <- bx$comp$ybot - 2.2
bx$h150 <- make_box("h150", col_l[1], col_l[2], y_hdr, list(L("head", text = "The ATS/ERS 150 mL repeatability criterion")))
bx$h250 <- make_box("h250", col_r[1], col_r[2], y_hdr, list(L("head", text = "The 250 mL repeatability criterion")))

branch_boxes <- function(b, col, tag, acc_title, sample_title, n_site) {
  out <- list(); y <- bx$h150$ybot - 1.4
  steps <- list(
    list(L("n", fmt(b$acc)), L("title", text = acc_title)),
    list(L("item", fmt(b$fev1), "Has repeatable FEV₁"),
         L("item", fmt(b$fvc), "Has repeatable FVC"),
         L("item", fmt(b$both), "Has both repeatable FEV₁ and repeatable FVC")),
    c(list(L("n", fmt(b$both)), L("title", text = sample_title), L("head", text = "Study site")),
      lapply(names(n_site), function(nm) L("item", fmt(n_site[[nm]]), nm)))
  )
  for (i in seq_along(steps)) {
    out[[i]] <- make_box(paste0(tag, i), col[1], col[2], y, steps[[i]])
    y <- out[[i]]$ybot - 1.4
  }
  out
}
br150 <- branch_boxes(b150, col_l, "m", "Has at least two acceptable blows", "Main analysis sample", n150)
br250 <- branch_boxes(b250, col_r, "s", "Has at least one acceptable blow", "Sensitivity analysis sample", n250)
all_boxes <- c(bx, br150, br250)

rects <- bind_rows(lapply(all_boxes, function(b) tibble(x0 = b$x0, x1 = b$x1, y0 = b$ybot, y1 = b$ytop)))
txt <- bind_rows(lapply(all_boxes, `[[`, "text"))
centre <- txt %>% filter(type %in% c("n", "title", "head")) %>% mutate(x = (x0 + x1) / 2,
                 face = ifelse(type == "title", "plain", "bold"), lab = ifelse(type == "n", n, text))
items <- txt %>% filter(type == "item")

seg <- function(x, y, xend, yend) tibble(x = x, y = y, xend = xend, yend = yend)
y_split <- bx$comp$ybot - 1.1
arrows_df <- bind_rows(
  seg(50, bx$top$ybot, 50, bx$two$ytop),
  seg(50, ymid(bx$excl1), bx$excl1$x0, ymid(bx$excl1)),
  seg(50, bx$two$ybot, 50, bx$comp$ytop),
  seg(50, ymid(bx$excl2), bx$excl2$x0, ymid(bx$excl2)),
  seg(mid_l, y_split, mid_l, y_hdr), seg(mid_r, y_split, mid_r, y_hdr),
  seg(mid_l, bx$h150$ybot, mid_l, br150[[1]]$ytop), seg(mid_r, bx$h250$ybot, mid_r, br250[[1]]$ytop),
  bind_rows(lapply(1:2, function(i) seg(mid_l, br150[[i]]$ybot, mid_l, br150[[i + 1]]$ytop))),
  bind_rows(lapply(1:2, function(i) seg(mid_r, br250[[i]]$ybot, mid_r, br250[[i + 1]]$ytop)))
)
plain_lines <- bind_rows(seg(50, bx$comp$ybot, 50, y_split), seg(mid_l, y_split, mid_r, y_split))
y_min <- min(rects$y0) - 0.4
# Rounded boxes with a border, drawn with base grid (no extra package)
box_layers <- lapply(seq_len(nrow(rects)), function(i) annotation_custom(
  grid::roundrectGrob(r = unit(1.5, "mm"), gp = grid::gpar(fill = box_fill, col = line_col, lwd = 1.1)),
  xmin = rects$x0[i], xmax = rects$x1[i], ymin = rects$y0[i], ymax = rects$y1[i]))
fig1 <- ggplot() +
  box_layers +
  geom_segment(data = plain_lines, aes(x = x, y = y, xend = xend, yend = yend), colour = line_col, linewidth = 0.5) +
  geom_segment(data = arrows_df, aes(x = x, y = y, xend = xend, yend = yend), colour = line_col, linewidth = 0.5,
               arrow = arrow(length = unit(1.6, "mm"), type = "closed")) +
  geom_text(data = centre, aes(x = x, y = y, label = lab, fontface = face), size = txt_size, family = fig_font) +
  geom_text(data = items, aes(x = x0 + 7.5, y = y, label = n), hjust = 1, fontface = "bold", size = txt_size, family = fig_font) +
  geom_text(data = items, aes(x = x0 + 8.7, y = y, label = text), hjust = 0, size = txt_size, family = fig_font) +
  scale_x_continuous(limits = c(-0.3, 100.3), expand = c(0, 0)) +
  scale_y_continuous(limits = c(y_min, 0.3), expand = c(0, 0)) +
  theme_void() +
  theme(plot.margin = margin(2, 2, 2, 2))
fig1_height <- min(max_h, (0.3 - y_min) * 0.175)   # about 0.175 in per text line
save_both(function() print(fig1), "Figure_1_participant_selection", max_w, fig1_height)

# ---- Figures 2 and 3: forest plots --------------------------------------------------
terms <- fread(file.path(paths$out_dir, "03_main_models", "multivariable_all_terms.csv")) %>%
  filter(sample == "150 mL (main)")

rows <- tribble(
  ~Variable,                                        ~model,                               ~term,
  "Base covariates",                                NA,                                   NA,
  "Age (per year)",                                 "Base model",                         "age",
  "Height (per 10 cm)",                             "Base model",                         "height_dm",
  "Sex (Ref=female)",                               "Base model",                         "sex1",
  "Ever-smoking (Ref=never-smoking)",               "Base model",                         "tobacco_use1",
  "SES (per quintile)",                             "Base model",                         "ses_quintile",
  "Study site (Ref=Soweto)",                        NA,                                   NA,
  "   Agincourt",                                   "Base model",                         "Site Agincourt (vs Soweto)",
  "   DIMAMO",                                      "Base model",                         "Site DIMAMO (vs Soweto)",
  "   Nanoro",                                      "Base model",                         "Site Nanoro (vs Soweto)",
  "Additional exposures",                           NA,                                   NA,
  "Solid fuel exposure (Ref=no solid fuel use)",    NA,                                   NA,
  "   With kitchen ventilation",                    "Base model + solid_fuel_exposure",   "solid_fuel_exposure1",
  "   Without kitchen ventilation",                 "Base model + solid_fuel_exposure",   "solid_fuel_exposure2",
  "Prior TB",                                       "Base model + tb",                    "tb1",
  "Diabetes",                                       "Base model + diabetes",              "diabetes1",
  "CVD",                                            "Base model + cardio_current",        "cardio_current1",
  "Hypertension",                                   "Base model + hypertension",          "hypertension1",
  "CKD",                                            "Base model + ckd",                   "ckd1",
  "HIV infection (South African sites)",            "Base model + hiv_status",            "hiv_status1"
)

forest_fig <- function(outcome, stem) {
  d <- rows %>%
    left_join(terms %>% filter(outcome == !!outcome) %>% select(model, term, n_model, estimate, ci_low, ci_high, p_value),
              by = c("model", "term"))
  miss <- d %>% filter(!is.na(term), is.na(estimate))
  if (nrow(miss) > 0) stop("No estimate for: ", paste(miss$term, collapse = ", "), call. = FALSE)
  d <- d %>% mutate(
    header = is.na(term),
    sig = !header & p_value < 0.05,
    ` ` = strrep(" ", 55),
    N = ifelse(header, "", fmt(n_model)),
    `OR (95% CI)` = ifelse(header, "", sprintf("%.2f (%.2f–%.2f)", estimate, ci_low, ci_high)),
    P = ifelse(header, "", ifelse(p_value < 0.001, "<0.001", sprintf("%.3f", p_value)))
  )
  tm <- forest_theme(
    base_size = 7.5, base_family = fig_font,
    refline_gp = gpar(lwd = 1, lty = "dashed", col = "grey35"),
    ci_pch = 15, ci_col = "black", ci_lwd = 1.2, arrow_type = "closed",
    core = list(padding = unit(c(2.5, 2), "mm"),
                bg_params = list(fill = ifelse(d$header, "#f0f0f0", "white")),
                fg_params = list(fontface = ifelse(d$header | d$sig, "bold", "plain"))),
    colhead = list(fg_params = list(fontface = "bold"))
  )
  p <- forest(d %>% select(Variable, N, ` `, `OR (95% CI)`, P),
              est = d$estimate, lower = d$ci_low, upper = d$ci_high,
              ci_column = 3, ref_line = 1, x_trans = "log",
              xlim = c(0.05, 20), ticks_at = c(0.1, 0.25, 0.5, 1, 2, 4, 8, 16),
              arrow_lab = c("Lower odds", "Higher odds"), theme = tm)
  wh <- get_wh(p, unit = "in")   # natural size of the plot, so no empty margins
  save_both(function() plot(p), stem, min(max_w, wh[1] + 0.2), min(max_h, wh[2] + 0.2))
}
forest_fig("airflow_obstruction", "Figure_2_forest_airflow_obstruction")
forest_fig("lung_restriction", "Figure_3_forest_restrictive_spirometric_pattern")

# ---- Supplementary Figure S1: map --------------------------------------------------
site_stats <- main %>%
  mutate(site = factor(site, levels = site_order)) %>%
  group_by(site) %>%
  summarise(n = n(),
            obstruction = 100 * mean(airflow_obstruction == 1, na.rm = TRUE),
            restriction = 100 * mean(lung_restriction == 1, na.rm = TRUE),
            ever_smoking = 100 * mean(as.character(tobacco_use) == "1", na.rm = TRUE),
            .groups = "drop") %>%
  mutate(site = as.character(site))

site_dat <- tribble(
  ~site,       ~setting,      ~lon,     ~lat,     ~label_x, ~label_y,
  "Soweto",    "Urban",       27.8580, -26.2485, -18.0,    -28.0,
  "Agincourt", "Rural",       31.4960, -24.6667,  48.0,    -32.0,
  "DIMAMO",    "Rural",       29.7167, -23.8833,  46.0,     -5.0,
  "Nanoro",    "Rural",       -1.8920,  12.6690, -26.0,     -4.0
) %>%
  left_join(site_stats, by = "site") %>%
  mutate(label = paste0(site, " (N=", fmt(n), ") - ", setting, "\n",
                        "Airflow obstruction: ", sprintf("%.1f", obstruction), "%\n",
                        "Restrictive spirometric pattern: ", sprintf("%.1f", restriction), "%\n",
                        "Ever-smoking: ", sprintf("%.1f", ever_smoking), "%"))
write_out(site_dat %>% select(site, setting, n, obstruction, restriction, ever_smoking),
          "12_figures", "map_site_values.csv")

africa <- ne_countries(continent = "africa", returnclass = "sf")
name_col <- intersect(c("admin", "name_long", "name"), names(africa))[1]
highlight <- africa[africa[[name_col]] %in% c("South Africa", "Burkina Faso"), ]
sites_sf <- st_as_sf(site_dat, coords = c("lon", "lat"), crs = 4326)
callouts <- tribble(
  ~country,        ~anchor_x, ~anchor_y, ~label_x, ~label_y, ~hjust,
  "Burkina Faso",  -1.5,      12.0,      -18.0,    12.0,     1.0,
  "South Africa",  24.0,     -29.0,       24.0,   -38.0,     0.5
)
r_obs <- range(site_dat$obstruction); r_res <- range(site_dat$restriction)

fig_map <- ggplot() +
  geom_sf(data = africa, fill = "grey96", colour = "black", linewidth = 0.25) +
  geom_sf(data = highlight, fill = "grey82", colour = "black", linewidth = 0.45) +
  geom_segment(data = callouts, aes(x = anchor_x, y = anchor_y, xend = label_x, yend = label_y), linewidth = 0.45) +
  geom_label(data = callouts, aes(x = label_x, y = label_y, label = country, hjust = hjust),
             size = 2.6, fontface = "bold", fill = "white", family = fig_font) +
  geom_segment(data = site_dat, aes(x = lon, y = lat, xend = label_x, yend = label_y), linewidth = 0.45) +
  geom_sf(data = sites_sf, aes(size = restriction, fill = obstruction), shape = 21, colour = "black", stroke = 0.95) +
  geom_label(data = site_dat, aes(x = label_x, y = label_y, label = label), hjust = 0,
             size = 2.1, fontface = "bold", lineheight = 0.95, fill = "white", family = fig_font) +
  coord_sf(xlim = c(-28, 74), ylim = c(-40, 42), expand = FALSE, clip = "off") +
  scale_fill_gradientn(name = "Airflow obstruction prevalence (%)",
                       colours = hcl.colors(10, "YlOrRd", rev = TRUE),
                       limits = c(floor(r_obs[1]), ceiling(r_obs[2]))) +
  scale_size_continuous(name = "Restrictive spirometric pattern prevalence (%)", range = c(2, 5.5),
                        limits = r_res, breaks = r_res, labels = sprintf("%.1f", r_res)) +
  guides(fill = guide_colorbar(order = 1), size = guide_legend(order = 2)) +
  theme_void(base_size = 8, base_family = fig_font) +
  theme(legend.position = "bottom", legend.box = "vertical",
        legend.title = element_text(face = "bold", size = 8), legend.text = element_text(size = 7),
        plot.margin = margin(5, 40, 5, 40))
save_both(function() print(fig_map), "Supplementary_Figure_S1_site_map", max_w, 6.0)

# ---- Supplementary Figure S2: UpSet plot of co-occurring clinical conditions -----
# Patterns of the five clinical conditions (prior TB, diabetes, CVD, hypertension, CKD)
# among participants with airflow obstruction (A) and with restrictive spirometric
# pattern (B) who had all five conditions known (exact patterns need every condition
# known), from the aggregate counts of script 08. Every pattern with at least one
# condition is shown, as a percentage of these participants. Drawn with ggplot2 and grid.
combos_f <- file.path(paths$out_dir, "08_site_exposures", "condition_combinations_five_by_outcome.csv")
if (!file.exists(combos_f)) stop("Run script 08 first: ", combos_f, call. = FALSE)
combos <- data.table::fread(combos_f, encoding = "UTF-8") %>% as.data.frame()
cond_order <- c("Prior TB", "Diabetes", "CVD", "Hypertension", "CKD")
panel_lab <- c(airflow_obstruction = "Airflow obstruction", lung_restriction = "Restrictive spirometric pattern")
upset_dat <- lapply(names(panel_lab), function(o) {
  x <- combos %>% filter(outcome == o, status == "Yes") %>% mutate(pct = 100 * n / n_group) %>%
    filter(combination != "None") %>% arrange(desc(n), combination) %>% mutate(k = row_number())
  list(bars = x,
       dots = expand.grid(k = x$k, condition = cond_order, stringsAsFactors = FALSE) %>%
         left_join(x %>% select(k, combination), by = "k") %>%
         mutate(present = mapply(function(cc, cb) cc %in% strsplit(cb, " + ", fixed = TRUE)[[1]], condition, combination),
                condition = factor(condition, levels = rev(cond_order))))
})
names(upset_dat) <- names(panel_lab)
y_max <- max(sapply(upset_dat, function(u) max(c(u$bars$pct, 0)))) * 1.15
upset_panel <- function(u, tag, ylab) {
  xs <- scale_x_continuous(limits = c(0.4, nrow(u$bars) + 0.6), expand = c(0, 0))
  top <- ggplot(u$bars, aes(x = k, y = pct)) +
    geom_col(width = 0.6, fill = "grey30") +
    geom_text(aes(label = sprintf("%.1f", pct)), vjust = -0.4, size = 2.1, family = fig_font) +
    xs + scale_y_continuous(limits = c(0, y_max), expand = c(0, 0)) +
    labs(x = NULL, y = ylab, title = tag) +
    theme_classic(base_size = 8, base_family = fig_font) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank(),
          plot.title = element_text(size = 8, face = "bold", hjust = 0), plot.title.position = "plot",
          plot.margin = margin(4, 4, 0, 4))
  segs <- u$dots %>% filter(present) %>% group_by(k) %>%
    summarise(lo = min(as.integer(condition)), hi = max(as.integer(condition)), .groups = "drop")
  bottom <- ggplot(u$dots, aes(x = k, y = condition)) +
    geom_point(aes(colour = present), size = 1.8, show.legend = FALSE) +
    geom_segment(data = segs, aes(x = k, xend = k, y = lo, yend = hi), inherit.aes = FALSE, linewidth = 0.5) +
    scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "grey85")) +
    xs + labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 8, base_family = fig_font) +
    theme(axis.text.x = element_blank(), panel.grid = element_blank(), plot.margin = margin(0, 4, 4, 4))
  list(top = top, bottom = bottom)
}
panels <- mapply(function(u, o, i) upset_panel(u, paste0(LETTERS[i], "  ", panel_lab[[o]]),
                                                "Participants (%)"),
                 upset_dat, names(upset_dat), seq_along(upset_dat), SIMPLIFY = FALSE)
# panel widths follow the number of patterns, so every bar has the same width
k_n <- sapply(upset_dat, function(u) nrow(u$bars)) + 3
draw_upset <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(2, 2, heights = unit(c(2, 1), "null"), widths = unit(k_n, "null"))))
  for (i in seq_along(panels)) {
    # same column widths for the bars and the dot matrix, so each bar sits above its dots
    # and the condition names sit to the left of the matrix, outside the bar area
    g_top <- ggplotGrob(panels[[i]]$top); g_bot <- ggplotGrob(panels[[i]]$bottom)
    w <- grid::unit.pmax(g_top$widths, g_bot$widths); g_top$widths <- w; g_bot$widths <- w
    pushViewport(viewport(layout.pos.row = 1, layout.pos.col = i)); grid.draw(g_top); popViewport()
    pushViewport(viewport(layout.pos.row = 2, layout.pos.col = i)); grid.draw(g_bot); popViewport()
  }
  popViewport()
}
save_both(draw_upset, "Supplementary_Figure_S2_condition_patterns", max_w, 3.4)

cat("<<< 12 done\n")
