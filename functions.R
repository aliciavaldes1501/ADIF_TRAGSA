## ----------------------------------------------------------------------------------------------------------
printall <- function(tibble) {
  print(tibble, width = Inf)
}


## ----------------------------------------------------------------------------------------------------------
smooth_ts <- function(df, index_cols) {
  suppressPackageStartupMessages({
    library(mgcv)
    library(nlme)
    library(dplyr)
    library(purrr)
    library(tibble)
    library(zoo)
    library(furrr)
  })

  plan(multisession)

  index_dfs <- lapply(index_cols, function(index_col) {
    list(index_col = index_col, df = df %>%
           select(DOY, year, id, all_of(index_col)))
  })

  process_index <- function(index_data) {
    index_col <- index_data$index_col
    df_index <- index_data$df %>%
      filter(!is.na(.data[[index_col]])) %>%
      arrange(DOY)

    grouped <- df_index %>% group_by(id, year) %>% group_split()

    results_list <- lapply(grouped, function(group) {
      id <- unique(group$id)
      year <- unique(group$year)

      # Case: insufficient data
      if (nrow(group) < 10) {
        message("  Skipped: insufficient data (< 10 rows)")
        return(tibble(
          id = id,
          year = year,
          index = index_col,
          DOY = group$DOY,
          value = NA_real_,
          status = "skipped"
        ))
      }

      # base_value_early <- mean(group %>% filter(DOY <= 50) %>% pull(index_col), na.rm = TRUE)
      # base_value_late  <- mean(group %>% filter(DOY >= 315) %>% pull(index_col), na.rm = TRUE)
      # 
      # group <- group %>%
      #   mutate(!!index_col := case_when(
      #     DOY <= 50 ~ base_value_early,
      #     DOY >= 315 ~ base_value_late,
      #     TRUE ~ .data[[index_col]]
      #   ))

      x <- group$DOY
      y <- group[[index_col]]
      weights <- rep(1, length(y))

      pred <- NULL
      status <- "processed"

      for (i in 1:3) {
        gam_fit <- tryCatch({
          mgcv::bam(y ~ s(x, bs = "tp"), weights = weights)
          }, error = function(e) {
            message("  GAM fitting failed for ", id, " - ", index_col, ": ", 
                    e$message)
            status <<- "failed"
            return(NULL)
            })
        if (is.null(gam_fit)) {
          return(tibble(id = id, year = year, index = index_col, DOY = x, 
                        value = NA_real_, status = status))
          }

  pred <- tryCatch({
    predict(gam_fit, newdata = tibble(x = x))
  }, error = function(e) {
    message("Prediction failed for ", id, " - ", index_col, ": ", e$message)
    status <<- "failed"
    return(rep(NA_real_, length(x)))
  })

  # Compute residuals for ALL points
  resid <- y - pred
  scale <- mad(resid, na.rm = TRUE) # robust scale
  weights <- pmin(1, (scale / abs(resid))^2) # downweight large residuals
}

      tibble(
        id = id,
        year = year,
        index = index_col,
        DOY = x,
        value = pred,
        status = status
      )
    })

    bind_rows(results_list)
  }

  results <- future_map(index_dfs, process_index, .progress = TRUE)
  results <- purrr::compact(results)
  if (length(results) == 0) return(tibble())
  bind_rows(results)
}


## ----------------------------------------------------------------------------------------------------------
smooth_ts_allyears <- function(df, index_cols) {
  suppressPackageStartupMessages({
    library(mgcv)
    library(dplyr)
    library(purrr)
    library(tibble)
    library(furrr)
  })

  plan(multisession)

  index_dfs <- lapply(index_cols, function(index_col) {
    list(index_col = index_col, df = df %>%
           select(DOY, id, all_of(index_col)))
  })

  process_index <- function(index_data) {
    index_col <- index_data$index_col
    df_index <- index_data$df %>%
      filter(!is.na(.data[[index_col]])) %>%
      arrange(DOY)

    # Group by id only (all years together)
    grouped <- df_index %>% group_by(id) %>% group_split()

    results_list <- lapply(grouped, function(group) {
      id <- unique(group$id)

      # Case: insufficient data
      if (nrow(group) < 10) {
        message("  Skipped: insufficient data (< 10 rows)")
        return(tibble(
          id = id,
          index = index_col,
          DOY = group$DOY,
          value = NA_real_,
          status = "skipped"
        ))
      }

      x <- group$DOY
      y <- group[[index_col]]
      weights <- rep(1, length(y))

      pred <- NULL
      status <- "processed"

      # Iterative reweighting: downweight points with large residuals
      for (i in 1:3) {
        gam_fit <- tryCatch({
          mgcv::bam(y ~ s(x, bs = "tp"), weights = weights)
        }, error = function(e) {
          message("  GAM fitting failed for ", id, " - ", index_col, ": ",
                  e$message)
          status <<- "failed"
          return(NULL)
        })

        if (is.null(gam_fit)) {
          return(tibble(id = id, index = index_col, DOY = x, value = NA_real_,
                        status = status))
        }

        pred <- tryCatch({
          predict(gam_fit, newdata = tibble(x = x))
        }, error = function(e) {
          message("Prediction failed for ", id, " - ", index_col, ": ", e$message)
          status <<- "failed"
          return(rep(NA_real_, length(x)))
        })

        # Compute residuals for ALL points and update weights
        resid <- y - pred
        scale <- mad(resid, na.rm = TRUE) # robust scale
        weights <- pmin(1, (scale / abs(resid))^2) # downweight large residuals
      }

      tibble(
        id = id,
        index = index_col,
        DOY = x,
        value = pred,
        status = status
      )
    })

    bind_rows(results_list)
  }

  results <- future_map(index_dfs, process_index, .progress = TRUE)
  results <- purrr::compact(results)
  if (length(results) == 0) return(tibble())
  bind_rows(results) %>% distinct()
}


## ----------------------------------------------------------------------------------------------------------
smooth_ts_Landsat <- function(df, index_cols) {
  suppressPackageStartupMessages({
    library(mgcv)
    library(nlme)
    library(dplyr)
    library(purrr)
    library(tibble)
    library(zoo)
    library(furrr)
  })

  plan(multisession)

  index_dfs <- lapply(index_cols, function(index_col) {
    list(index_col = index_col, df = df %>%
           select(DOY, year, id, all_of(index_col)))
  })

  process_index <- function(index_data) {
    index_col <- index_data$index_col
    df_index <- index_data$df %>%
      filter(!is.na(.data[[index_col]])) %>%
      arrange(DOY)

    grouped <- df_index %>% group_by(id, year) %>% group_split()

    results_list <- lapply(grouped, function(group) {
      id <- unique(group$id)
      year <- unique(group$year)

      # Case: insufficient data
      if (nrow(group) < 5) {
        message("  Skipped: insufficient data (< 5 rows)")
        return(tibble(
          id = id,
          year = year,
          index = index_col,
          DOY = group$DOY,
          value = NA_real_,
          status = "skipped"
        ))
      }

      # base_value_early <- mean(group %>% filter(DOY <= 50) %>% pull(index_col), na.rm = TRUE)
      # base_value_late  <- mean(group %>% filter(DOY >= 315) %>% pull(index_col), na.rm = TRUE)
      # 
      # group <- group %>%
      #   mutate(!!index_col := case_when(
      #     DOY <= 50 ~ base_value_early,
      #     DOY >= 315 ~ base_value_late,
      #     TRUE ~ .data[[index_col]]
      #   ))

      x <- group$DOY
      y <- group[[index_col]]
      weights <- rep(1, length(y))

      pred <- NULL
      status <- "processed"

      for (i in 1:3) {
        gam_fit <- tryCatch({
          mgcv::bam(y ~ s(x, bs = "tp", 
                    # Ensures k (default basis dimension for s)
                    # never exceeds the number of unique DOY values
                    k = min(10, length(unique(x)))), 
                    weights = weights, , method = "REML", 
                    control = list(maxit = 100))
          }, error = function(e) {
            message("  GAM fitting failed for ", id, " - ", index_col, ": ", 
                    e$message)
            status <<- "failed"
            return(NULL)
            })
        if (is.null(gam_fit)) {
          return(tibble(id = id, year = year, index = index_col, DOY = x, 
                        value = NA_real_, status = status))
          }

  pred <- tryCatch({
    predict(gam_fit, newdata = tibble(x = x))
  }, error = function(e) {
    message("Prediction failed for ", id, " - ", index_col, ": ", e$message)
    status <<- "failed"
    return(rep(NA_real_, length(x)))
  })

  # Compute residuals for ALL points
  resid <- y - pred
  scale <- mad(resid, na.rm = TRUE) # robust scale
  weights <- pmin(1, (scale / abs(resid))^2) # downweight large residuals
}

      tibble(
        id = id,
        year = year,
        index = index_col,
        DOY = x,
        value = pred,
        status = status
      )
    })

    bind_rows(results_list)
  }

  results <- future_map(index_dfs, process_index, .progress = TRUE)
  results <- purrr::compact(results)
  if (length(results) == 0) return(tibble())
  bind_rows(results)
}


## ----------------------------------------------------------------------------------------------------------
smooth_ts_allyears_Landsat <- function(df, index_cols) {
  suppressPackageStartupMessages({
    library(mgcv)
    library(dplyr)
    library(purrr)
    library(tibble)
    library(furrr)
  })

  plan(multisession)

  index_dfs <- lapply(index_cols, function(index_col) {
    list(index_col = index_col, df = df %>%
           select(DOY, id, all_of(index_col)))
  })

  process_index <- function(index_data) {
    index_col <- index_data$index_col
    df_index <- index_data$df %>%
      filter(!is.na(.data[[index_col]])) %>%
      arrange(DOY)

    # Group by id only (all years together)
    grouped <- df_index %>% group_by(id) %>% group_split()

    results_list <- lapply(grouped, function(group) {
      id <- unique(group$id)

      # Case: insufficient data
      if (nrow(group) < 5) {
        message("  Skipped: insufficient data (< 5 rows)")
        return(tibble(
          id = id,
          index = index_col,
          DOY = group$DOY,
          value = NA_real_,
          status = "skipped"
        ))
      }

      x <- group$DOY
      y <- group[[index_col]]
      weights <- rep(1, length(y))

      pred <- NULL
      status <- "processed"

      # Iterative reweighting: downweight points with large residuals
      for (i in 1:3) {
        gam_fit <- tryCatch({
          mgcv::bam(y ~ s(x, bs = "tp", 
                          # Ensures k (default basis dimension for s)
                          # never exceeds the number of unique DOY values
                          k = min(10, length(unique(x)))), 
                    weights = weights, , method = "REML", 
                    control = list(maxit = 100))
        }, error = function(e) {
          message("  GAM fitting failed for ", id, " - ", index_col, ": ",
                  e$message)
          status <<- "failed"
          return(NULL)
        })

        if (is.null(gam_fit)) {
          return(tibble(id = id, index = index_col, DOY = x, value = NA_real_,
                        status = status))
        }

        pred <- tryCatch({
          predict(gam_fit, newdata = tibble(x = x))
        }, error = function(e) {
          message("Prediction failed for ", id, " - ", index_col, ": ", e$message)
          status <<- "failed"
          return(rep(NA_real_, length(x)))
        })

        # Compute residuals for ALL points and update weights
        resid <- y - pred
        scale <- mad(resid, na.rm = TRUE) # robust scale
        weights <- pmin(1, (scale / abs(resid))^2) # downweight large residuals
      }

      tibble(
        id = id,
        index = index_col,
        DOY = x,
        value = pred,
        status = status
      )
    })

    bind_rows(results_list)
  }

  results <- future_map(index_dfs, process_index, .progress = TRUE)
  results <- purrr::compact(results)
  if (length(results) == 0) return(tibble())
  bind_rows(results) %>% distinct()
}


## ----------------------------------------------------------------------------------------------------------
plot_histogram <- function(data, x_var, x_label) {
  ggplot(data %>%
         aes(x = !!sym(x_var))) +
    geom_histogram(color = "black", fill = "white") +
    labs(x = x_label, y = "Frequency") +
    theme_bw()
}


## ----------------------------------------------------------------------------------------------------------
# Session info
sessionInfo()

