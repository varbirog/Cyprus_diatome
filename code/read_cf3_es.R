cf3_es <- readr::read_csv('data/null_summary_9999.csv', show_col_types = FALSE) |>
  dplyr::filter(Level == 'Library73', Weighting == 'CF3_matched') |>
  dplyr::mutate(ES = dplyr::if_else(
    is.finite(Null_sd) & Null_sd > 0,
    (Observed - Null_mean) / Null_sd, NA_real_
  ))

stopifnot(nrow(cf3_es) == 73 * 42, all(cf3_es$N_random == 9999),
          !anyDuplicated(cf3_es[c('Unit_ID', 'Trait')]),
          all(is.finite(cf3_es$Observed)), all(is.finite(cf3_es$Null_mean)),
          all(is.finite(cf3_es$Null_sd)), all(cf3_es$Null_sd >= 0),
          all(is.finite(cf3_es$ES) == (cf3_es$Null_sd > 0)))
