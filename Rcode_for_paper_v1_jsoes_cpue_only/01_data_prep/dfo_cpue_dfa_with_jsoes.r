
library(dplyr)
library(tidyr)
library(ggplot2)
library(MARSS)

# --- Configuration & Paths ---
rootdir   <- "C:/Users/Lisa.Crozier/Documents/Marine survival/SEM-DFO-LisaXP/Rcode_for_paper"
path      <- "C:/Users/Lisa.Crozier/Documents/Marine survival/Doug results/analyzeAKindices"
outputDir <- file.path(rootdir, "metadata")

# --- 1. Load & Prepare Data ---
raw_file <- file.path(outputDir, "datWide_1995_2025_reprocessed_raw.csv")
raw_data <- read.csv(raw_file, stringsAsFactors = FALSE) %>%
  select(Year, SAR_2025, sar_UCsprCh_2025, cpue_IntSprJunHW_2025) %>%
  rename(year = Year) %>%
  filter(year >= 1998, year <= 2021)

summary(raw_data)

# Note: using 'path' (change back to 'path_doug' if defined separately in your environment)
dfo <- read.csv(file.path(path, "LisaDataProcessScripts 2025/raw_data/WCVIraw/dfo_data_out.csv"), row.names = NULL) %>%
  filter(
    metric %in% c("pred_log_abund_juv_intc_sp_w", "pred_log_abund_juv_intc_sp_h"),
    year >= 1998, year <= 2021
  ) %>%
  group_by(year) %>%
  summarize(cpue_dfo = mean(value, na.rm = TRUE), .groups = "drop")



# --- 1. Put BOTH series on the log scale before z-scoring ---
# (If cpue_IntSprJunHW_2025 has any 0s, use log(cpue_IntSprJunHW_2025 + min_nonzero/2))
dat <- left_join(raw_data, dfo, by = "year") %>%
  complete(year = 1998:2021) %>%
  arrange(year) %>%
  mutate(
    log_jsoes    = log(cpue_IntSprJunHW_2025),
    cpue_jsoes_z = as.numeric(zscore(log_jsoes)),
    cpue_dfo_z   = as.numeric(zscore(cpue_dfo))
  ) %>%
  select(year, cpue_jsoes_z, cpue_dfo_z)

# Check the new correlation on the log-log scale!
cor(dat$cpue_jsoes_z, dat$cpue_dfo_z, use = "pairwise.complete.obs")

Y_z <- dat %>%
  select(cpue_jsoes_z, cpue_dfo_z) %>%
  as.matrix() %>%
  t()
colnames(Y_z) <- dat$year

# --- 2. Fit Dynamic Factor Model with AR(1) state (form = "marxss") ---
# Estimating B (autocorrelation of the shared trend) prevents the random-walk flatline
mod_list <- list(
  Z = matrix(c("z1", "z2"), nrow = 2, ncol = 1),
  A = "zero",
  R = "diagonal and equal",
  B = matrix("b"),     # Estimates temporal persistence of the combined index
  U = "zero",
  Q = matrix(1),       # Fixed to 1 for identifiability
  x0 = "zero"          # Centered at 0 since inputs are z-scored
)

dfa_fit <- MARSS(
  Y_z,
  model = mod_list,
  form = "marxss",
  inits = list(Z = matrix(c(0.5, 0.5), 2, 1), B = matrix(0.5)),
  method = "BFGS"
)

dfa_fit <- MARSSparamCIs(dfa_fit)
print(dfa_fit)

# --- 3. Extract Combined Trend & Plot ----
Z_est <- coef(dfa_fit, type = "matrix")$Z
flip  <- ifelse(all(Z_est < 0), -1, 1)

dfa_index <- data.frame(
  year     = as.numeric(colnames(Y_z)),
  dfa_cpue = as.numeric(dfa_fit$states) * flip,
  dfa_se   = as.numeric(dfa_fit$states.se)
) %>%
  mutate(
    lower_95 = dfa_cpue - 1.96 * dfa_se,
    upper_95 = dfa_cpue + 1.96 * dfa_se
  )

#plot------
ggplot() +
  geom_ribbon(data = dfa_index, aes(x = year, ymin = lower_95, ymax = upper_95),
              fill = "steelblue", alpha = 0.25) +
  geom_line(data = dfa_index, aes(x = year, y = dfa_cpue, color = "Combined Index"),
            linewidth = 1.2) +
  geom_point(data = dat, aes(x = year, y = cpue_jsoes_z, color = "JSOES (log z)"), size = 2) +
  geom_line(data = dat, aes(x = year, y = cpue_jsoes_z, color = "JSOES (log z)"), linetype = "dotted") +
  geom_point(data = dat, aes(x = year, y = cpue_dfo_z, color = "DFO (log z)"), size = 2) +
  geom_line(data = dat, aes(x = year, y = cpue_dfo_z, color = "DFO (log z)"), linetype = "dashed") +
  geom_hline(yintercept = 0, color = "gray50", linewidth = 0.3) +
  scale_color_manual(values = c(
    "Combined Index" = "steelblue",
    "JSOES (log z)"  = "#D55E00",
    "DFO (log z)"    = "#009E73"
  )) +
  labs(
    title = "Combined Juvenile Chinook Index (1998-2021)",
    subtitle = "AR(1) Dynamic Factor Model combining log-transformed JSOES and WCVI DFO indices",
    x = "Year",
    y = "Standardized Log-Abundance Index (SD units)",
    color = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

#checks------
# 1. Check residual normality and autocorrelation (ACF should stay within blue dashed bounds)
plot(dfa_fit, plot.type = "residuals")
plot(dfa_fit, plot.type = "acf.residuals")

# 2. Check the estimated persistence (B) and loadings (Z) with 95% CIs
coef(dfa_fit, type = "vector")


#SAVE DFA------------
# --- 1. Save the Standalone Combined DFA Output ---
# Ensure dfa_index has a clean, standardized column name
dfa_export <- dfa_index %>%
  select(year, dfa_cpue, dfa_se, lower_95, upper_95)

write.csv(
  dfa_export,
  file = file.path(outputDir, "jsoes_dfo_combined_dfa_1998_2021.csv"),
  row.names = FALSE
)
