# Build the compact noise-spectrum object used by uncertainty-from-noise-spec.qmd
#
# Reads the mean noise spectra (S_noise) from the output of
# Dolman et al. (2026) and stores, for each proxy, only the frequency axis,
# the mean noise spectrum and a fitted low-frequency power-law slope.
#
# The `spec` column (mean spectrum of the data, as used in Fig S3 and S8) is used,
# not `mean` (the mean over bootstrap replicates).
#
# Run from the docs/ directory. Output: ../data/coral_noise_spec_minimal.rds
#
# The empirical spectra are in degC^2 per cycle/yr; they are rescaled to proxy units
# using the assumed temperature sensitivities (0.06 mmol/mol/degC for Sr/Ca,
# 0.22 permil/degC for d18O), i.e. multiplied by the squared sensitivity.
# The power-law slope `beta` (log-log fit to f <= 0.1 yr⁻¹) is unaffected by
# the scaling.

library(dplyr)

ns <- readRDS("../data/coral_specs_reg_mean_boot_degC.RData") |>
  filter(spec_id == "S_noise", statistic == "spec_mean")

# Sanity check against the published spectrum. An earlier version of the
# bootstrap output had `spec` about 40% too high; stop if the lowest-frequency
# value (degC^2 per cycle/yr) is not close to the corrected values.
expected_f1 <- c(SrCa = 0.956, d18O = 0.549)
actual_f1 <- sapply(names(expected_f1), function(v) {
  d <- ns |> filter(paleoData_variableName == v) |> arrange(freq)
  d$spec[1]
})
if (any(abs(actual_f1 / expected_f1 - 1) > 0.05)) {
  stop("Noise spectrum at the lowest frequency does not match the published ",
       "values (expected ", paste(names(expected_f1), expected_f1, collapse = ", "),
       "; got ", paste(names(actual_f1), signif(actual_f1, 3), collapse = ", "),
       "). Check that coral_specs_reg_mean_boot_degC.RData is the corrected version.")
}

# proxy sensitivity per degC: SrCa [mmol/mol], d18O [permil]
sens <- c(SrCa = 0.06, d18O = 0.22)

coral_noise_spec <- lapply(c(SrCa = "SrCa", d18O = "d18O"), function(v) {
  d <- ns |> filter(paleoData_variableName == v) |> arrange(freq)
  lo <- d |> filter(freq <= 0.1)
  list(freq = d$freq, spec = d$spec * sens[[v]]^2, n_pairs = d$n_pairs[1],
       units = c(SrCa = "mmol/mol", d18O = "permil")[[v]],
       sens_per_degC = sens[[v]],
       beta = unname(-coef(lm(log(spec) ~ log(freq), lo))[2]))
})

saveRDS(coral_noise_spec, "../data/coral_noise_spec_minimal.rds")
