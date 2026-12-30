## code to prepare `DATASET` dataset goes here
library(dplyr)

# simongomez = read.delim("clipboard")
# simongomez <- simongomez |> mutate(
#   dipdir = Strike + 90,
#   ve = NA, ve = ifelse(sense %in% c("D", "T"), 1, ve), ve = ifelse(sense %in% c("S", "N"), -1, ve))
# fault = Plane(simongomez$dipdir, simongomez$Dip)
# theta = simongomez$Rake
# ve = simongomez$ve
# usethis::use_data(simongomez, overwrite = TRUE)

# simongomez |> select(-dipdir, -ve) |>
#   write.csv("inst/simongomez.csv")

simongomez_df <- read.csv("inst/simongomez.csv") |> mutate(
  dipslip = ifelse(sense %in% c("N", "R", "T"), T, F),
  left = ifelse(!dipslip & sense == "S", TRUE, FALSE)
)
simongomez_df$dipdir <- quadrant2dd(simongomez_df$Strike, simongomez_df$Dip_direction)
sg_planes <- (Plane(simongomez_df$dipdir, simongomez_df$Dip))
sg_f1 <- Fault_from_rake_quadrant(
  sg_planes,
  rake = as.numeric(simongomez_df$Rake),
  quadrant = simongomez_df$Direction,
  type = "rake"
)
sg_f1[, 5] <- 1
strike_slip_ids <- simongomez_df |>
  filter(left) |>
  pull(id)
sg_f1[strike_slip_ids, 5] <- sense_from_strikeslip(sg_f1[strike_slip_ids, ], simongomez_df$left[strike_slip_ids])
simongomez <- sg_f1
usethis::use_data(simongomez, overwrite = TRUE)


# readr::read_csv("Field Work/data_planes.txt") |>
#   dplyr::filter(cluster == "Huronian Lk.") |>
#   select(dipdir, dip, quality, feature_type) |>
#   write_csv("C:/Users/tstephan/Documents/GitHub/structr/inst/example_planes.csv")
#
# lines <- readr::read_csv("Field Work/data_lines.txt") |>
#   dplyr::filter(cluster == "Huronian Lk.") |>
#   select(trend, plunge, quality, feature_type) |>
#   write_csv("C:/Users/tstephan/Documents/GitHub/structr/inst/example_lines.csv")
example_planes_df <- readr::read_csv("inst/example_planes.csv")
usethis::use_data(example_planes_df, overwrite = TRUE)

example_planes <- Plane(example_planes_df$dipdir, example_planes_df$dip)
usethis::use_data(example_planes, overwrite = TRUE)


example_lines_df <- readr::read_csv("inst/example_lines.csv")
usethis::use_data(example_lines_df, overwrite = TRUE)

example_lines <- Line(example_lines_df$trend, example_lines_df$plunge)
usethis::use_data(example_lines, overwrite = TRUE)

strabo_prj <- structr::read_strabo_JSON("G:/My Drive/Moss_Lake/data.json") |>
  subset(feature_type %in% c("foliation", "shear_zone", "plane_of_boudinage", "bedding") &
    linear_feature_type %in% c("stretching", "mineral_align"))
usethis::use_data(strabo_prj, overwrite = TRUE)

# strabo_prj_pair <- Pair(strabo_prj$planar, strabo_prj$linear)
# par(mfrow = c(1, 2))
# plot(strabo_prj_pair, col = assign_col_d(strabo_prj$data$spot_id), pch = 16)
# balebrun_plot(strabo_prj_pair, col = assign_col_d(strabo_prj$data$spot_id), pch = 16)


ramsay <- read.csv("inst/RamsayHuber1983.csv", header = FALSE)
colnames(ramsay) <- c("R", "phi")
ramsay <- as.matrix(ramsay)
usethis::use_data(ramsay, overwrite = TRUE)


holst <- tibble::tribble(
  ~locality, ~e1e2, ~e2e3,
  1, 0.03, 3.43,
  2, 0.07, 3.3,
  3, 0.04, 3.22,
  4, 0.07, 3.33,
  5, 0.14, 3,
  6, 0.75, 2.2,
  7, 0.96, 1.61,
  8, 1.64, 1.25,
  9, 0.56, 2.08,
  10, 1.45, 1.39,
  11, 1.95, 1.1,
  12, 2.03, 0.92,
  13, 2.69, 0.83,
  14, 2.2, 1.38,
  15, 1.76, 1.13,
  16, 0.13, 2.64,
  17, 0.05, 2.89
) |>
  # mutate(locality = as.integer(locality)) |>
  mutate(
    R_XY = exp(e1e2),
    R_YZ = exp(e2e3),
    R_XZ = R_XY * R_YZ,
    K = e1e2 / e2e3, # Hossack 1968
    v = (1 - K) / (1 + K),
    es = 1 / sqrt(3) * sqrt(log(R_XY)^2 + log(R_YZ)^2 + log(1 / R_XZ)^2), # Nadai, 1963
    r = R_XY + R_YZ - 1 # Wattersion 1968
  ) |>
  select(R_XY, R_YZ) |>
  as.matrix()
# holst
usethis::use_data(holst, overwrite = TRUE)

# Compare with Holst and Fossen (1987), Fig. 5:
# plot(log(holst[, 'R_YZ']), log(holst[, 'R_XY']), asp = 1, xlim = c(0, 4), ylim = c(0, 4))
#
#
#
#
gr <- tibble::tribble(
  ~strike, ~dip, ~dipdir_quadrant, ~facing, ~type,
  142, 58, "W", "L", "Cleavage",
  155, 63, "W", "L", "Cleavage",
  166, 82, "W", "L", "Cleavage",
  177 + 180, 83, "E", "U", "Cleavage",
  9, 68, "E", "U", "Cleavage",
  11, 60, "E", "U", "Cleavage",
  17, 48, "E", "U", "Cleavage",
  150, 65, "W", "L", "Cleavage",
  156, 50, "W", "U", "Bedding",
  146, 45, "W", "U", "Bedding",
  138, 34, "W", "U", "Bedding",
  98, 33, "W", "U", "Bedding",
  62, 36, "E", "U", "Bedding",
  43, 48, "E", "U", "Bedding",
  34, 48, "E", "U", "Bedding",
  29, 61, "E", "U", "Bedding"
) |>
  mutate(dipdir = rhr2dd(strike), .after = dip) |>
  # mutate(dipdir_quadrant2 = azimuth_to_cardinal(dipdir), .after = dipdir_quadrant) |>
  mutate(sense = ifelse(facing == "L", 1, -1))

# gray_example <- Ray(gr$dipdir, gr$dip, sense = gr$sense) |> Line() |> as.Plane()
gray_example <- Plane(gr$dipdir, gr$dip)
rownames(gray_example) <- gr$type
usethis::use_data(gray_example, overwrite = TRUE)


# Angelier 1990 fault slip data
angelier1990_df <- readxl::read_xlsx("inst/angelier_data.xlsx", sheet = 1) |>
  # dplyr::filter(site %in% c("TYM", "AVB")) |>
  dplyr::group_by(site) |>
  dplyr::mutate(id = dplyr::row_number(), .before = "sense") |>
  dplyr::mutate( # dipdir = structr::rhr2dd(strike),
    sense = ifelse(sense == "N", 1, -1)
  )
angelier1990 <- angelier1990_df |>
  split(angelier1990_df$site) |>
  lapply(function(x) {
    Fault_from_rake_quadrant(
      Plane(quadrant2dd(x$strike, x$dip_card), x$dip),
      rake = x$pitch,
      quadrant = x$pitch_card,
      type = "rake",
      sense = x$sense
    )
  })
usethis::use_data(angelier1990, overwrite = TRUE)

# Vorticity example
shebandowan <- read.csv("inst/vorticity_example.csv") |>
  dplyr::select(-c(ID, part, pretty, flip, Sample, Area, Section, B, e, Max, Min)) |>
  dplyr::rename_all(tolower) |>
  dplyr::rename(area = area_norm)
usethis::use_data(shebandowan, overwrite = TRUE)


# Osmundsen et al. 2010 / Hansen (2013) fault data
osmundsen2010 <- read.delim("C:/Users/tstephan/Downloads/hanson_ds6.txt", sep = "\t", header = F) |>
  mutate(V1 = rhr2dd(V1)) |>
  as.Pair()
usethis::use_data(osmundsen2010, overwrite = TRUE)


# Fisher

fisher_B1 <- tibble::tribble(
  ~id, ~lat, ~lon,
  1, -26.4, 324,
  2, -32.2, 163.7,
  3, -73.1, 51.9,
  4, -80.2, 140.5,
  5, -71.1, 267.2,
  6, -58.7, 32,
  7, -40.8, 28.1,
  8, -14.9, 266.3,
  9, -66.1, 144.3,
  10, -1.8, 256.2,
  11, -52.1, 83.2,
  12, -77.3, 182.1,
  13, -68.8, 110.4,
  14, -68.4, 142.1,
  15, -29.2, 246.3,
  16, -78.5, 222.6,
  17, -65.4, 247.7,
  18, -49, 65.6,
  19, -67, 282.6,
  20, -56.7, 56.2,
  21, -80.5, 108.4,
  22, -77.7, 266,
  23, -6.9, 19.1,
  24, -59.4, 281.7,
  25, -5.6, 107.4,
  26, -62.6, 105.3,
  27, -74.7, 120.2,
  28, -65.3, 286.6,
  29, -71.6, 106.4,
  30, -23.3, 96.5,
  31, -74.3, 90.2,
  32, -81, 170.9,
  33, -12.7, 199.4,
  34, -75.4, 118.6,
  35, -85.9, 63.7,
  36, -84.8, 74.9,
  37, -7.4, 93.8,
  38, -29.8, 72.8,
  39, -85.2, 113.2,
  40, -53.1, 51.5,
  41, -38.3, 146.8,
  42, -72.7, 103.1,
  43, -60.2, 33.2,
  44, -63.4, 154.8,
  45, -17.2, 89.9,
  46, -81.6, 295.6,
  47, -40.4, 41,
  48, -53.6, 59.1,
  49, -56.2, 35.6,
  50, -75.1, 70.7
) |>
  select(lat, lon) |>
  as.matrix()
usethis::use_data(fisher_B1, overwrite = TRUE)

fisher_B2 <- tibble::tribble(
  ~id, ~dec, ~inc,
  1, 122.5, 55.5,
  2, 130.5, 58,
  3, 132.5, 44, 
  4, 148.5, 56, 
  5, 140, 63,
  6, 133, 64.5, 
  7, 157.5, 53, 
  8, 153, 44.5, 
  9, 140, 61.5, 
  10, 147.5, 54.5,
  11, 142, 51,
  12, 163.5, 56,
  13, 141, 59.5,
  14, 156, 56.5,
  15, 139.5, 54,
  16, 153.5, 47.5, 
  17, 151.5, 61,
  18, 147.5, 58.5,
  19, 141, 57,
  20, 143.5, 67.5, 
  21, 131.5, 62.5,
  22, 147.5, 63.5, 
  23, 147, 55.5, 
  24, 149, 62,
  25, 144, 53.5, 
  26, 139.5, 58
) |>
  select(dec, inc) |>
  as.matrix()
usethis::use_data(fisher_B2, overwrite = TRUE)
