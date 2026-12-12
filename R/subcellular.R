#' Bar plots of median subcellular statistics.
#'
#' Summarizes localization scores across trend clusters and fractions, selects
#' best compartment score cut-offs, and assigns subcellular locations.
#'
#' @param id Identifier column name (e.g., \code{"gene"}).
#' @param dat_dir Working data directory. Defaults to \code{get_gl_dat_dir()}.
#' @param levels_group Factor or character levels of sample groups.
#' @param col_group Column key in metadata linked to sample groups.
#' @param col_order Column key in metadata linked to sample ordering.
#' @param col_cluster Column key of cluster nodes.
#' @param col_fraction Column key in metadata for subcellular fractions.
#' @param levels_fraction Factor levels of subcellular fractions.
#' @param col_subtype Column key in metadata for sample subtypes or treatment
#'   conditions.
#' @param levels_subtype Factor levels of sample subtypes.
#' @param levels_ref_compartments Factor levels of reference subcellular
#'   compartments.
#' @param tie_method Method used to handle ties.
#' @param label_scheme_sub Metadata data frame describing sample labels and
#'   subtypes.
#' @param n_clust Optional number of clusters used to filter trend files.
#' @param panel_ids Panel IDs for plotting.
#' @param pat Regex pattern matching input trend files.
#' @param ext Extension of input files.
#' @param data_type Type of data (e.g., \code{"Trend"}).
#' @param scale_log2r Logical; whether log2-ratio values are scaled.
#' @param complete_cases Logical; whether to restrict to complete cases.
#' @param impute_na Logical; whether missing values are imputed.
#' @param df2 Optional trend data frame or file specification.
#' @param filepath File path to input and output trend results. Defaults to
#'   \code{file.path(dat_dir, "Protein", "Trend")}.
#' @param filename Optional output filename used to derive prefix and suffix.
#' @param type_supervision Supervision mode passed downstream (e.g.,
#'   \code{"both"}).
#' @param transfer_svm Logical; if \code{TRUE} and \code{type_supervision =
#'   "both"}, an SVM is used to assign proteins that were not classified by
#'   proteoQ top-feature labeling. Defaults to \code{FALSE}.
#' @param qt Quantile of protein localization scores within a leading
#'   subcellular compartment for thresholding subcellular compartment
#'   specificity.
#' @param min_prob_co Default probability cut-off between high and low
#'   probability profiles for use at \code{method_prob_co = "static"} and
#'   \code{type_supervision = "both"} in supervised learning.
#' @param method_prob_co Method to determine \code{min_prob_co} in supervised
#'   learning. With \code{"static"}, \code{min_prob_co} is used directly; with
#'   \code{"dynamic"}, \code{min_prob_co} is obtained dynamically from data.
#' @param threshold Threshold of the left tail of the higher probability profile
#'   in two-logit mixtures at \code{method_prob_co = "dynamic"} and
#'   \code{type_supervision = "both"} in supervised learning.
#' @param make_plot Logical; set to \code{FALSE} to bypass plotting.
#' @param theme Optional \code{ggplot2} theme object; defaults to
#'   \code{ggplot2::theme_bw()}.
#' @param ... Additional arguments passed downstream.
#' @import dplyr purrr ggplot2 RColorBrewer
#' @importFrom tidyr gather
#' @importFrom e1071 cmeans
#' @importFrom magrittr %>% %T>% %$% %<>%
plotSubcellular <- function(
    id = "gene",
    dat_dir = NULL,
    levels_group = NULL,
    col_group = NULL,
    col_order = NULL,
    col_cluster = "cluster",
    col_fraction = NULL,
    levels_fraction = NULL,
    col_subtype = NULL,
    levels_subtype = NULL,
    levels_ref_compartments = NULL,
    tie_method = "none",
    label_scheme_sub = NULL,
    n_clust = NULL,
    panel_ids = NULL,
    pat = "Trend_[ONZ]_.*nclust\\d+\\.txt$",
    ext = "txt",
    data_type = "Trend",
    scale_log2r = TRUE,
    complete_cases = FALSE,
    impute_na = FALSE,
    df2 = NULL,
    filepath = NULL,
    filename = NULL,
    type_supervision = "both",
    transfer_svm = FALSE, 
    qt = 0.5,
    min_prob_co = 0.2,
    method_prob_co = c("dynamic", "static"),
    threshold = 0.05,
    make_plot = TRUE,
    theme = NULL,
    ...) {
  if (is.null(dat_dir)) dat_dir <- get_gl_dat_dir()
  if (is.null(filepath)) filepath <- file.path(dat_dir, "Protein", "Trend")
  
  method_prob_co <- match.arg(method_prob_co)
  
  dots <- rlang::enexprs(...)
  
  # Find input `df2`
  df2 <- find_trend_df2(
    df2 = df2,
    n_clust = n_clust,
    pat = pat,
    ext = ext,
    scale_log2r = scale_log2r,
    impute_na = impute_na,
    filepath = filepath
  )
  
  # Prepare output file name
  custom_prefix <- if (id %in% c("pep_seq", "pep_seq_mod")) {
    purrr::map_chr(
      df2,
      ~ sub(paste0("^(.*?)_?Peptide_", data_type, ".*$"), "\\1", .x)
    )
  } else if (id %in% c("prot_acc", "gene")) {
    purrr::map_chr(
      df2,
      ~ sub(paste0("^(.*?)_?Protein_", data_type, ".*$"), "\\1", .x)
    )
  } else {
    stop("Unknown id = ", id)
  }
  
  fn_prefix <- if (!is.null(filename)) tools::file_path_sans_ext(filename) else NULL
  fn_suffix <- if (!is.null(filename)) tools::file_ext(filename) else NULL
  
  ## Plot data
  if (is.null(theme)) theme <- theme_bw()
  
  ## Obtain quantile-summarized localization scores
  #  for each group at each panel at each 'n_clust'
  tempsub <- mapply(
    plotSubcellular_sub,
    df2 = df2,
    custom_prefix = custom_prefix,
    MoreArgs = list(
      fn_prefix = fn_prefix,
      fn_suffix = fn_suffix,
      id = id,
      qt = qt,
      min_prob_co = min_prob_co,
      levels_group = levels_group,
      col_group = col_group,
      col_order = col_order,
      col_cluster = col_cluster,
      col_fraction = col_fraction,
      levels_fraction = levels_fraction,
      col_subtype = col_subtype,
      levels_subtype = levels_subtype,
      tie_method = tie_method, # no used
      complete_cases = complete_cases,
      panel_ids = panel_ids,
      filepath = filepath,
      label_scheme_sub = label_scheme_sub,
      data_type = data_type,
      pat = pat,
      ext = ext,
      theme = theme,
      make_plot = make_plot,
      dots = dots
    ),
    SIMPLIFY = FALSE,
    USE.NAMES = TRUE
  )
  
  df_meds <- lapply(tempsub, `[[`, "df_med")
  col_fraction <- tempsub[[1]][["col_fraction"]]
  col_subtype <- tempsub[[1]][["col_subtype"]]
  col_x <- tempsub[[1]][["col_x"]]
  col_y <- tempsub[[1]][["col_y"]]
  
  ## Assign the primary compartment for each panel at each 'n_clust'
  tempdata <- lapply(
    df_meds,
    hassign_compartment_to_trend_cluster,
    col_subtype = col_subtype,
    col_fraction = col_fraction,
    levels_ref_compartments = levels_ref_compartments,
    col_group = col_group,
    col_order = col_order,
    col_cluster = col_cluster,
    col_x = col_x,
    col_y = col_y,
    type_supervision = type_supervision, # Not used
    min_prob_co = min_prob_co,
    tie_method = tie_method
  )
  
  res_score_co <- lapply(tempdata, `[[`, "res")
  col_group <- tempdata[[1]][["col_group"]]
  col_order <- tempdata[[1]][["col_order"]]
  col_fraction <- tempdata[[1]][["col_fraction"]]
  col_subtype <- tempdata[[1]][["col_subtype"]]
  col_x <- tempdata[[1]][["col_x"]]
  col_y <- tempdata[[1]][["col_y"]]
  
  ## Obtain the best subcellular score cut-offs
  #  Some compartments/fractions may have no corresponding primary clusters.
  
  # n_clust Type  cluster purity entropy score_co Fraction is_leading_fraction
  #     32  Veh   32       0.344   0.473    0.182 CP       TRUE
  #     35  TG    15       0.352   0.474    0.185 NP       TRUE
  #     16  Veh   10       0.363   0.468    0.191 NP       TRUE
  #     21  TG    14       0.402   0.456    0.218 CP       TRUE
  #     33  Veh   10       0.428   0.455    0.232 ChA      TRUE
  #     33  TG    10       0.433   0.449    0.237 ChA      TRUE
  
  res_score_co <- res_score_co |>
    dplyr::bind_rows(.id = "n_clust") |>
    dplyr::mutate(
      n_clust =
        as.integer(gsub(
          paste0(".*_nclust(\\d+)[^\\d]*\\.", ext, "$"),
          "\\1",
          n_clust
        ))
    ) |>
    dplyr::arrange(!!rlang::sym(col_fraction), !!rlang::sym(col_y))
  
  readr::write_tsv(res_score_co, file.path(filepath, "all_loc_scores.tsv"))
  
  res_score_co <- res_score_co |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(col_fraction, col_subtype)))) |>
    dplyr::slice(1L) |>
    dplyr::rename(score_co = !!rlang::sym(col_y)) |>
    dplyr::ungroup() |>
    dplyr::arrange(score_co)
  
  message(
    "Leading subcellular compartments with corresponding sample fractions:\n"
  )
  
  print(
    res_score_co |>
      dplyr::select(dplyr::all_of(c(col_subtype, col_fraction))) |>
      unique()
  )
  
  ## Assign subcellular locations based on the best cut-offs
  dfs <- make_sub_location(
    df2 = df2,
    res_score_co = res_score_co,
    type_supervision = type_supervision,
    transfer_svm = transfer_svm, 
    id = id,
    dat_dir = dat_dir,
    filepath = filepath,
    data_type = data_type,
    col_fraction = col_fraction,
    col_subtype = col_subtype,
    min_prob_co = min_prob_co,
    method_prob_co = method_prob_co,
    threshold = threshold
  )
  
  invisible(dfs)
}


#' Helper for creating the \code{sub_location} column in trend results.
#'
#' Assigns subcellular \code{sub_location} labels based on compartment score
#' cut-offs (\code{score_co}), optional supervised predictions, intensity
#' thresholding, and purity filtering.
#'
#' @param df2 Character vector of trend result file names.
#' @param res_score_co Data frame of score cut-offs by class (with leading
#'   fractions).
#' @param type_supervision Supervision mode for use with supervised learning:
#'   \code{"sole"} for supervised learning only; \code{"both"} for both
#'   supervised and unsupervised learning.
#' @param transfer_svm Logical; if \code{TRUE} and \code{type_supervision =
#'   "both"}, an SVM is used to assign proteins that were not classified by
#'   proteoQ top-feature labeling. Defaults to \code{FALSE}.
#' @param id Identifier column name (e.g., \code{"gene"}).
#' @param dat_dir Working data directory.
#' @param filepath File path to trend results.
#' @param data_type Type of data, either \code{"Trend"} or \code{"svmProb"}.
#' @param col_fraction Column key in metadata for sample fractions.
#' @param col_subtype Column key in metadata for sample subtypes.
#' @param threshold Threshold of the left tail of the higher probability profile
#'   in two-logit mixtures at \code{method_prob_co = "dynamic"} and
#'   \code{type_supervision = "both"} in supervised learning.
#' @param min_prob_co Default probability cut-off between high and low
#'   probability profiles for use at \code{method_prob_co = "static"} and
#'   \code{type_supervision = "both"} in supervised learning.
#' @param method_prob_co Method to determine \code{min_prob_co} in supervised
#'   learning. With \code{"static"}, \code{min_prob_co} is used directly; with
#'   \code{"dynamic"}, \code{min_prob_co} is obtained dynamically from data.
make_sub_location <- function(
    df2,
    res_score_co,
    type_supervision = "both",
    transfer_svm = FALSE, 
    id = "gene",
    dat_dir = NULL,
    filepath = NULL,
    data_type = "Trend",
    col_fraction = NULL,
    col_subtype = NULL,
    threshold = 0.05,
    min_prob_co = 0.2,
    method_prob_co = c("dynamic", "static")) {
  method_prob_co <- match.arg(method_prob_co)
  
  join_cols <- c(col_fraction, col_subtype)
  names(join_cols) <- c(col_fraction, col_subtype)
  
  is_supervised <- data_type %in% c("svmProb")
  
  dfs <- lapply(df2, function(fn) {
    ## 1. Add unsupervised learning results
    df <- readr::read_tsv(file.path(filepath, fn))
    df[["score_co"]] <- NULL # just in case
    
    df <- df |>
      dplyr::left_join(
        res_score_co |>
          dplyr::select(
            dplyr::all_of(
              c(col_fraction, "score_co", col_subtype, "is_leading_fraction")
            )
          ),
        by = join_cols
      )
    
    # Keep the original data structure; do not filter; 
    # may split by "score_co" if no ties are allowed
    df <- lapply(split(df, df[[col_fraction]]), function(x) {
      frac <- x[[col_fraction]][[1]]
      sco <- if (length(x[["score_co"]])) x[["score_co"]][[1]] else NA_real_
      
      # Initialization
      x[["sub_location"]] <- NA_character_
      
      # e.g. is.na if without a leading organelle being assigned
      if (!isTRUE(sco) && !is.na(sco)) {
        rows <- !is.na(x[["loc_score"]]) & (x[["loc_score"]] >= sco)
        x[which(rows), "sub_location"] <- frac
      }
      
      x
    }) |>
      dplyr::bind_rows() |>
      dplyr::select(-dplyr::all_of("score_co"))
    
    ## 2. Apply SVM results for proteins without a leading compartment being assigned
    if (is_supervised) {
      df_fst <- df |>
        dplyr::ungroup() |>
        dplyr::mutate(index. = dplyr::row_number()) |>
        dplyr::arrange(dplyr::desc(.data[["loc_score"]])) |>
        dplyr::group_by(dplyr::across(dplyr::all_of(id))) |>
        dplyr::mutate(is_first = dplyr::row_number() == 1L) |>
        dplyr::ungroup() |>
        dplyr::arrange(.data[["index."]]) |>
        dplyr::select(-dplyr::all_of("index."))
      df_fst[["svm"]][!df_fst[["is_first"]]] <- NA_character_
      df_fst[["is_first"]] <- NULL
      
      if (type_supervision == "sole") {
        # Add an indicator column of primary subcellular location
        df_pri_loc <- df |> 
          dplyr::select(dplyr::all_of(c(id, col_subtype, "purity", "sub_location"))) |>
          dplyr::group_by(dplyr::across(dplyr::all_of(c(id, col_subtype)))) |>
          dplyr::slice_max(order_by = purity, n = 1, with_ties = FALSE) |>
          dplyr::ungroup() |>
          dplyr::select(dplyr::all_of(c(id, col_subtype, "sub_location"))) |>
          dplyr::mutate(is_pri_loc = TRUE)
        
        df <- df |>
          dplyr::left_join(df_pri_loc, by = c(id, col_subtype, "sub_location")) |>
          dplyr::mutate(is_pri_loc = dplyr::coalesce(.data[["is_pri_loc"]], FALSE))

        # Update subcellular location columns
        col_res <- paste0("sub_location_", type_supervision)
        
        message(
          "SVM resutls -> 'sub_location'.\n", 
          "Semi-supervised results -> '", col_res, "'."
        )
        
        df[[col_res]] <- df[["sub_location"]]
        df[["sub_location"]] <- df_fst[["svm"]]
        readr::write_tsv(df, file.path(filepath, fn))
        
        return(df)
      }
      
      # Suboptimal definition: it is simply NOT "sole"
      if (type_supervision == "both" && transfer_svm) {
        df[["from_svm"]] <- FALSE
        rows <- is.na(df[["sub_location"]]) & !is.na(df_fst[["svm"]])
        df[["sub_location"]][rows] <- df_fst[["svm"]][rows]
        df[["from_svm"]][rows] <- TRUE
        rm(list = c("rows"))
      }
    }
    
    # Not yet for svmProb: need column 'log10Int'
    if (data_type == "Trend") {
      df <- threshold_subcell_by_int(df, id = id, col_fraction = col_fraction)
    }
    
    # Update data; dynamic can be too strict
    # (Also applied to unsupervised learning) 
    if (method_prob_co == "dynamic") {
      prob_co_new <- find_gmm_prob_cutoff(
        df,
        k = 2,
        min_prob_co = min_prob_co,
        threshold = threshold
      )
    } else if (method_prob_co == "static") {
      prob_co_new <- min_prob_co
    }
    
    rows <- df[["purity"]] < prob_co_new & !is.na(df[["sub_location"]])
    df[["sub_location"]][rows] <- NA_character_
    
    # Add an indicator column of primary subcellular location
    df_pri_loc <- df |> 
      dplyr::select(dplyr::all_of(c(id, col_subtype, "purity", "sub_location"))) |>
      dplyr::group_by(dplyr::across(dplyr::all_of(c(id, col_subtype)))) |>
      dplyr::slice_max(order_by = purity, n = 1, with_ties = FALSE) |>
      dplyr::ungroup() |>
      dplyr::select(dplyr::all_of(c(id, col_subtype, "sub_location"))) |>
      dplyr::mutate(is_pri_loc = TRUE)
    
    df <- df |>
      dplyr::left_join(df_pri_loc, by = c(id, col_subtype, "sub_location")) |>
      dplyr::mutate(is_pri_loc = dplyr::coalesce(.data[["is_pri_loc"]], FALSE))
    
    readr::write_tsv(df, file.path(filepath, fn))
    
    df
  })
  
  invisible(dfs)
}


#' Calculate logit mixture.
#'
#' Not used.
#'
#' @param df Data frame containing \code{sub_location} and \code{purity}
#'   columns.
#' @param k Number of Gaussian components.
#' @param eps Small numerical tolerance used for stability or boundary
#'   handling.
#' @param seed Random seed for reproducible mixture estimation.
calc_logit_mix <- function(df, k = 2, eps = 1e-4, seed = 42) {
  dfx <- df[!is.na(df[["sub_location"]]), , drop = FALSE]
  
  set.seed(seed)
  ans <- mixtools::normalmixEM(dfx[["purity"]], k = k)
  
  res <- data.frame(
    lambda = ans$lambda,
    mean = ans$mu,
    sd = ans$sigma
  ) |>
    dplyr::arrange(.data[["mean"]])
  
  res
}


#' Calculate Gaussian mixture cut-off in logit space.
#'
#' Fits a two-component Gaussian mixture model to logit-transformed
#' \code{purity} values and solves for a probability cut-off based on posterior
#' component membership and \code{threshold}.
#'
#' @param df Data frame containing \code{sub_location} and \code{purity}
#'   columns.
#' @param k Number of Gaussian mixture components.
#' @param threshold Threshold of the left tail of the higher probability profile
#'   in two-logit mixtures at \code{method_prob_co = "dynamic"} and
#'   \code{type_supervision = "both"} in supervised learning.
#' @param min_prob_co Default probability cut-off between high and low
#'   probability profiles for use at \code{method_prob_co = "static"} and
#'   \code{type_supervision = "both"} in supervised learning.
#' @param eps Small boundary tolerance used to clamp \code{purity} away from
#'   \code{0} and \code{1} before logit transformation.
#' @param seed Random seed for reproducible mixture estimation.
find_gmm_prob_cutoff <- function(
    df,
    k = 2,
    threshold = 0.05,
    min_prob_co = 0.2,
    eps = 1e-4,
    seed = 42) {
  dfx <- df[!is.na(df[["sub_location"]]), , drop = FALSE]
  
  # 1. Clean purity values to avoid 0/1 infinities in logit space
  purity_clean <- pmin(pmax(dfx[["purity"]], eps, na.rm = TRUE), 1 - eps, na.rm = TRUE)
  purity_clean <- purity_clean[!is.na(purity_clean)]
  
  if (!length(purity_clean)) {
    return(min_prob_co)
  }
  
  # 2. Transform purity to logit space
  # logit_purity <- stats::qlogis(purity_clean)
  logit_purity <- log(purity_clean / (1 - purity_clean))
  
  # 3. Fit Gaussian mixture model in logit space
  set.seed(seed)
  ans_logit <- tryCatch(
    mixtools::normalmixEM(logit_purity, k = k),
    error = function(e) NULL
  )
  
  if (is.null(ans_logit) || length(ans_logit$mu) < 2L) {
    return(min_prob_co)
  }
  
  # 4. Order components: Component 1 = lower mean, Component 2 = higher mean
  if (ans_logit$mu[1] > ans_logit$mu[2]) {
    ans_logit$mu <- rev(ans_logit$mu)
    ans_logit$sigma <- rev(ans_logit$sigma)
    ans_logit$lambda <- rev(ans_logit$lambda)
  }
  
  pi1 <- ans_logit$lambda[1]
  pi2 <- ans_logit$lambda[2]
  mu1 <- ans_logit$mu[1]
  mu2 <- ans_logit$mu[2]
  sd1 <- ans_logit$sigma[1]
  sd2 <- ans_logit$sigma[2]
  
  # 5. Posterior probability of Component 2 given logit value z
  posterior_logit <- function(z) {
    dens1 <- pi1 * stats::dnorm(z, mean = mu1, sd = sd1)
    dens2 <- pi2 * stats::dnorm(z, mean = mu2, sd = sd2)
    dens2 / (dens1 + dens2)
  }
  
  # 6. Solve for z where posterior_logit(z) == threshold; fallback to min_prob_co
  threshold_results <- vapply(threshold, function(co) {
    objective_func <- function(z) posterior_logit(z) - co
    f1 <- objective_func(mu1)
    f2 <- objective_func(mu2)
    
    # uniroot requires opposite signs at interval endpoints
    if (is.na(f1) || is.na(f2) || (f1 * f2 > 0)) {
      return(min_prob_co)
    }
    
    root_res <- tryCatch(
      stats::uniroot(objective_func, interval = c(mu1, mu2)),
      error = function(e) NULL
    )
    
    if (!is.null(root_res)) {
      # pco <- stats::plogis(root_res$root)
      pco <- 1 / (1 + exp(-root_res$root))
    } else {
      pco <- min_prob_co
    }
    
    if (pco < min_prob_co) {
      pco <- min_prob_co
    }
    
    pco <- min(pco, 0.5)
  }, numeric(1L))
  
  threshold_results[[1]]
}


#' Threshold subcellular locations by intensity.
#'
#' For each identifier group, promotes unassigned (\code{NA})
#' \code{sub_location} entries to their corresponding fraction when their
#' \code{log10Int} meets or exceeds the minimum assigned \code{log10Int}
#' adjusted by \code{log10(fct)}.
#'
#' @param df Data frame containing \code{log10Int}, \code{sub_location}, the
#'   identifier column, and the fraction column.
#' @param id Identifier column name (e.g., \code{"gene"}).
#' @param col_fraction Column key indicating subcellular fractions or
#'   locations.
#' @param fct Multiplication factor applied in intensity thresholding.
threshold_subcell_by_int <- function(
    df,
    id = "gene",
    col_fraction = NULL,
    fct = 1.0) {
  if (!"log10Int" %in% names(df)) {
    warning("Column 'log10Int' not found.")
    return(df)
  }
  
  dfs <- split(df, df[[id]])
  
  lapply(dfs, function(dfx) {
    nas <- is.na(dfx[["sub_location"]])
    
    if (all(nas) || !any(nas)) {
      return(dfx)
    }
    
    dfa <- dfx[!nas, , drop = FALSE]
    dfb <- dfx[nas, , drop = FALSE]
    
    min_int <- suppressWarnings(min(dfa[["log10Int"]], na.rm = TRUE))
    if (!is.finite(min_int)) {
      return(dfx)
    }
    
    frs <- dfb[[col_fraction]]
    oks <- !is.na(dfb[["log10Int"]]) & (dfb[["log10Int"]] >= min_int + log10(fct))
    
    dfb[["sub_location"]][oks] <- frs[oks]
    dfx[["sub_location"]][nas] <- dfb[["sub_location"]]
    
    dfx
  }) |>
    dplyr::bind_rows()
}


#' Plot median trends at a given \code{n_clust}.
#'
#' Input data include results from \link{anal_prnTrend} with
#' \code{is_subcellular = TRUE} or probabilities from \link{svmSubcell}.
#'
#' @param custom_prefix Custom filename prefix.
#' @param fn_prefix File name prefix.
#' @param fn_suffix File name suffix.
#' @param filepath Output file path.
#' @param df Data frame placeholder; input data are read from \code{df2}
#'   under \code{filepath}.
#' @param label_scheme_sub Metadata subset describing sample groups, ordering,
#'   fractions, and subtypes.
#' @param qt Quantile of protein localization scores within a leading
#'   subcellular compartment for thresholding subcellular compartment
#'   specificity.
#' @param make_plot Logical; set to \code{FALSE} to bypass plotting.
#' @param dots Captured variable arguments list (from \code{rlang::enexprs(...)}).
#' @inheritParams plotTrend
#' @inheritParams plotSubcellular
#' @importFrom magrittr %>% %T>%
#' @import dplyr ggplot2 RColorBrewer
plotSubcellular_sub <- function(
    df2 = NULL,
    custom_prefix = NULL,
    fn_prefix = NULL,
    fn_suffix = NULL,
    id = "gene",
    col_group = NULL,
    col_order = NULL,
    col_cluster = "cluster",
    levels_group = NULL,
    col_fraction = NULL,
    levels_fraction = NULL,
    col_subtype = NULL,
    levels_subtype = NULL,
    data_type = "Trend",
    pat = "Trend_[ONZ]_.*nclust\\d+\\.txt$",
    ext = "txt",
    tie_method = "none",
    qt = 0.5,
    min_prob_co = 0.2,
    complete_cases = FALSE,
    panel_ids = NULL,
    filepath = NULL,
    label_scheme_sub = NULL,
    theme = NULL,
    make_plot = TRUE,
    dots = NULL) {
  ## (1) Load input data
  col_x <- col_group
  col_y <- "loc_score"
  cl_id <- as.integer(sub(paste0(".*_nclust(\\d+)[^\\d]*\\.", ext), "\\1", df2))
  
  fn_pre <- paste0(custom_prefix, fn_prefix, "_nclust", cl_id)
  out_nm <- paste0(fn_pre, ".", fn_suffix)
  
  # [x] Column format from 'anal_prnTrend':
  #   gene, cluster, group, log2FC, log10Int, purity, entropy, loc_score,
  #   sub_location |
  #   Fraction, Type	species, col_group, col_order, col_fraction, col_subtype
  #
  # [x] Column format from svmSubcell:
  #   gene, cluster, compartment, purity, entropy, loc_score | Type
  
  if (!file.exists(src_path <- file.path(filepath, df2))) {
    stop("File not found: ", src_path)
  }
  
  if (is.null(dim(df <- readr::read_tsv(src_path)))) {
    stop("File contains no data: ", src_path)
  }
  
  message(paste("File loaded:", src_path))
  
  ## (2) Non-Trend data: compile the master X-axis column, 'col_x'
  #  Changed 'col_fraction' to 'svm'!!!
  if (!(data_type == "Trend" || col_x %in% names(df))) {
    levels_fraction <- sort(unique(df[["compartment"]]))
    col_fraction <- "svm"
    
    # Keep the order of 'paste0' consistent: Fraction_Subtype
    if (length(col_subtype)) {
      if (!length(levels_subtype)) {
        levels_subtype <- sort(unique(df[[col_subtype]]))
      }
      
      df <- df |>
        dplyr::mutate(
          !!col_subtype := factor(
            !!rlang::sym(col_subtype),
            levels = levels_subtype
          )
        ) |>
        dplyr::arrange(dplyr::across(dplyr::all_of(c(col_fraction, col_subtype)))) |>
        dplyr::mutate(
          !!col_x := paste0(.data[[col_fraction]], "_", .data[[col_subtype]])
        )
    } else {
      df <- df |>
        dplyr::mutate(!!col_x := .data[[col_fraction]])
    }
  }
  
  ## (3) Define the order of the X-axis
  if (!length(levels_group)) {
    if (data_type == "Trend") {
      levels_group <- local({
        col_group <- df[["col_group"]][1]
        col_order <- df[["col_order"]][1]
        
        label_scheme_sub |>
          dplyr::arrange(!!rlang::sym(col_order)) |>
          dplyr::pull(!!rlang::sym(col_group)) |>
          unique()
      })
    } else {
      if (length(levels_subtype)) {
        grid <- expand.grid(sub = levels_fraction, frac = levels_subtype)
        grid <- grid[with(grid, order(sub, frac)), , drop = FALSE]
        levels_group <- paste0(grid[, 1], "_", grid[, 2])
      } else {
        levels_group <- levels_fraction
      }
    }
  }
  
  df <- df |>
    dplyr::mutate(
      !!col_x := factor(!!rlang::sym(col_x), levels = levels_group),
      !!col_cluster := as.factor(as.integer(!!rlang::sym(col_cluster)))
    )
  
  # (x) 'anal_prnTrend.rda' overwritten with the latest call ->
  #     embedded 'col_group' etc. into the trend analysis output
  # (x) Consider to call from corresponding Protein_Trend_Z_nclust[...].rds ...
  
  if (data_type == "Trend") {
    local({
      levs_df <- levels(df[[col_x]])
      mis_levs <- levs_df[!levs_df %in% levels_group]
      
      if (length(mis_levs)) {
        if (length(mis_levs) > 12L) {
          mis_levs <- c(mis_levs[1:12], "...")
        }
        
        stop(
          "\n--- Mismatches in data levels ---\n\n",
          "Levels in `", df2, "`:\n", paste(mis_levs, collapse = ", "), "\n\n",
          "Levels by `levels_group`:\n", paste(levels_group, collapse = ", "),
          "\n\n",
          "??? Check for consistency in the setting of ",
          "`anal_prnTrend(col_group = ...)` ",
          "and `plot_prnTrend(col_group = ...)` for file `", df2, "`."
        )
      }
    })
    
    # col_fraction: for aesthetics: same col_fraction, same color
    if (!length(col_fraction)) col_fraction <- df[["col_fraction"]][1]
    
    # col_subtype: for separate median statistics
    if (!length(col_subtype)) col_subtype <- df[["col_subtype"]][1]
  }
  
  ## (4) Data preprocessing
  lang_dots <- dots[unlist(lapply(dots, is.language))]
  filter2_dots <- lang_dots[grepl("^filter2_", names(lang_dots))]
  arrange2_dots <- lang_dots[grepl("^arrange2_", names(lang_dots))]
  dots <- dots[!dots %in% c(filter2_dots, arrange2_dots)]
  
  if (length(dots) && any(grepl("^filter_", names(dots)))) {
    stop("Primary `filter_` depreciated; use secondary `filter2_`.")
  }
  
  if (complete_cases) {
    df <- df[stats::complete.cases(df), , drop = FALSE]
  }
  
  if (data_type == "Trend") {
    df <- df |>
      dplyr::filter(!!rlang::sym(col_x) %in% levels_group) |>
      filters_in_call(!!!filter2_dots) |>
      arrangers_in_call(!!!arrange2_dots) |>
      dplyr::mutate(!!col_x := factor(.data[[col_x]], levels = levels_group))
  }
  
  ## (3.2) Calculate median description of localization scores
  # User defined column `group" provides the finest granularity including
  #  subcellular, sample type, etc.
  target_cols <- c("purity", "entropy", col_y)
  
  # By each panel in a n_clust, e.g., 1:16 at n_clust = 16
  df_med <- lapply(split(df, df[[col_cluster]]), function(dfx) {
    dfx <- dfx |>
      dplyr::group_by(.data[[col_x]]) |>
      dplyr::summarise(
        dplyr::across(
          .cols = dplyr::any_of(target_cols),
          .fns = ~ as.numeric(stats::quantile(.x, probs = qt, na.rm = TRUE)),
          .names = "{.col}"
        ),
        .groups = "drop"
      )
  }) |>
    dplyr::bind_rows(.id = col_cluster) |>
    dplyr::mutate(
      !!col_cluster := as.integer(.data[[col_cluster]]),
      !!col_cluster := factor(
        .data[[col_cluster]],
        levels = sort(unique(.data[[col_cluster]]))
      )
    )
  
  df_med <- df_med |>
    dplyr::left_join(
      df |>
        dplyr::select(
          dplyr::all_of(c(col_cluster, col_x, col_fraction, col_subtype))
        ) |>
        unique(),
      by = c(col_cluster, col_x)
    )
  
  readr::write_tsv(
    df_med,
    file.path(filepath, paste0(fn_pre, "_", data_type, "_med.tsv"))
  )
  
  ### (4) Visualization
  # n_clust <- length(unique(df[[col_cluster]]))
  
  if (make_plot) {
    try(
      make_subcell_plot(
        df_med = df_med,
        n_clust = n_clust,
        col_cluster = col_cluster,
        levels_group = levels_group,
        col_x = col_x,
        col_y = col_y,
        col_fraction = col_fraction,
        levels_fraction = levels_fraction,
        color_fractions = NULL,
        theme = NULL,
        panel_ids = panel_ids,
        cl_id = cl_id,
        filepath = filepath,
        out_nm = out_nm,
        !!!dots
      )
    )
  }
  
  list(
    df_med = df_med,
    tie_method = tie_method,
    col_fraction = col_fraction,
    col_subtype = col_subtype,
    col_cluster = col_cluster,
    col_x = col_x,
    col_y = col_y
  )
}


#' Helper for making plots of subcellular scores.
#'
#' Builds and saves faceted bar plots of summarized subcellular localization
#' scores across clusters, groups, and subcellular fractions.
#'
#' @param df_med Data frame of median-summarized subcellular statistics.
#' @param n_clust Total number of clusters in the trend analysis.
#' @param col_cluster Column key for \code{cluster}.
#' @param col_x Column key for the X-axis.
#' @param col_y Column key for the Y-axis.
#' @param levels_group Factor or character levels of sample groups.
#' @param col_fraction Column key for subcellular fractions.
#' @param levels_fraction Factor or character levels of fractions.
#' @param color_fractions Named color vector mapping subcellular fractions to
#'   fill colors.
#' @param panel_ids Optional subset of cluster IDs to include as panels.
#' @param cl_id Cluster ID associated with the plot.
#' @param filepath Output directory path.
#' @param out_nm Output filename.
#' @param theme Optional \code{ggplot2} theme object; defaults to an internal
#'   trend theme.
#' @param ... Additional parameters for aesthetics, layout dimensions, or
#'   \code{ggplot2::ggsave()}.
make_subcell_plot <- function(
    df_med,
    n_clust,
    col_cluster = "cluster",
    col_x = "Group",
    col_y = "loc_score",
    levels_group = NULL,
    col_fraction = "Fraction",
    levels_fraction = NULL,
    color_fractions = NULL,
    panel_ids = NULL,
    cl_id = NULL,
    filepath = NULL,
    out_nm = NULL,
    theme = NULL,
    ...) {
  dots <- rlang::enexprs(...)
  
  ## Subset data by panel_ids and levels_group
  n_panels <- length(panel_ids)
  
  if (!n_panels) {
    panel_ids <- unique(df_med[[col_cluster]])
    n_panels <- length(panel_ids)
  }
  
  df_med <- df_med |>
    dplyr::filter(.data[[col_cluster]] %in% panel_ids) |>
    dplyr::mutate(
      !!col_cluster := factor(!!rlang::sym(col_cluster), levels = panel_ids)
    )
  
  if (length(levels_group)) {
    df_med <- df_med |>
      dplyr::filter(.data[[col_x]] %in% levels_group) |>
      dplyr::mutate(
        !!col_x := factor(!!rlang::sym(col_x), levels = levels_group)
      )
  }
  
  if (length(levels_fraction)) {
    df_med <- df_med |>
      dplyr::mutate(
        !!col_fraction :=
          factor(!!rlang::sym(col_fraction), levels = levels_fraction)
      )
  }
  
  ## Set up plot parameters
  ymin <- if (!is.null(dots$ymin)) rlang::eval_tidy(dots$ymin, env = rlang::caller_env()) else NULL
  ymax <- if (!is.null(dots$ymax)) rlang::eval_tidy(dots$ymax, env = rlang::caller_env()) else NULL
  ybreaks <- if (!is.null(dots$ybreaks)) rlang::eval_tidy(dots$ybreaks, env = rlang::caller_env()) else NULL
  ncol <- dots$ncol
  nrow <- dots$nrow
  width <- dots$width
  height <- dots$height
  color <- dots$color
  alpha <- dots$alpha
  
  if (is.null(ymin)) ymin <- 0
  if (is.null(ymax)) ymax <- 1
  if (is.null(ybreaks)) ybreaks <- 0.2
  if (is.null(ncol)) ncol <- 1
  if (is.null(nrow)) nrow <- 2
  if (is.null(color)) color <- "#2c7fb8"
  if (is.null(alpha)) alpha <- 0.25
  
  if (is.null(ncol)) {
    if (is.null(nrow)) {
      ncol <- 4L
      nrow <- ceiling(n_panels / ncol)
    } else {
      ncol <- ceiling(n_panels / nrow)
    }
  } else {
    nrow <- ceiling(n_panels / ncol)
  }
  
  dots$ymin <- NULL
  dots$ymax <- NULL
  dots$ybreaks <- NULL
  dots$ncol <- NULL
  dots$nrow <- NULL
  dots$color <- NULL
  dots$alpha <- NULL
  
  if (is.null(width)) width <- n_panels * 8 / nrow + 2
  if (is.null(height)) height <- 8 * nrow
  
  dots$width <- NULL
  dots$height <- NULL
  
  # Handle multiple sub_type later...
  # e.g., df[[col_x]]: Veh_CP, TG_CP, df[[col_fraction]]: CP, CP
  # This allow the same fill color for
  # different df[[col_x]] at the same df[[col_fraction]]
  # if (!length(col_fraction)) col_fraction <- col_x
  
  proteoq_trend_theme <- ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 60, vjust = 0.5, size = 24),
      axis.ticks.x = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(angle = 0, vjust = 0.5, size = 24),
      axis.title.x = ggplot2::element_text(colour = "black", size = 24),
      axis.title.y = ggplot2::element_text(colour = "black", size = 24),
      plot.title = ggplot2::element_text(
        face = "bold",
        colour = "black",
        size = 20,
        hjust = 0.5,
        vjust = 0.5
      ),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor.x = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor.y = ggplot2::element_blank(),
      # panel.background = element_rect(fill = '#0868ac', colour = 'red'),
      panel.background = ggplot2::element_rect(fill = "#f5f5f5", colour = NA),
      strip.text.x = ggplot2::element_text(size = 24, colour = "black", angle = 0),
      strip.text.y = ggplot2::element_text(size = 24, colour = "black", angle = 90),
      plot.margin = ggplot2::unit(c(5.5, 55, 5.5, 5.5), "points"),
      legend.key = ggplot2::element_rect(colour = NA, fill = "transparent"),
      legend.background = ggplot2::element_rect(colour = NA, fill = "transparent"),
      legend.position = "none",
      legend.title = ggplot2::element_text(colour = "black", size = 18),
      legend.text = ggplot2::element_text(colour = "black", size = 18),
      legend.text.align = 0,
      legend.box = NULL
    )
  
  if (is.null(theme)) {
    theme <- proteoq_trend_theme
  }
  
  # Pseudo fraction
  is_pseudo_frac <- all(is.na(df_med[[col_fraction]]))
  if (is_pseudo_frac) {
    p <- ggplot2::ggplot(
      df_med,
      ggplot2::aes(
        x = !!rlang::sym(col_x),
        y = !!rlang::sym(col_y),
      ), 
    )
  } else {
    p <- ggplot2::ggplot(
      df_med,
      ggplot2::aes(
        x = !!rlang::sym(col_x),
        y = !!rlang::sym(col_y),
        fill = !!rlang::sym(col_fraction)
      )
    )
  }
  
  p <- p +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.7) +
    ggplot2::facet_wrap(
      ggplot2::vars(!!rlang::sym(col_cluster)),
      ncol = ncol,
      scales = "free_y"
    ) +
    ggplot2::geom_hline(yintercept = 0, color = "grey50", linewidth = 0.4) +
    ggplot2::scale_y_continuous(
      labels = scales::label_number(accuracy = 0.1),
      breaks = scales::breaks_width(0.2)
    ) 
  
  if (is_pseudo_frac) {
    p <- p +
      ggplot2::labs(
        x = NULL,
        y = "Score",
      )
  } else {
    p <- p +
      ggplot2::labs(
        x = NULL,
        y = "Score",
        fill = col_fraction
      ) +
      theme
  }
  
  p <- p + theme

  p <- p +
    ggplot2::labs(
      x = NULL,
      y = "Score",
      fill = col_fraction
    ) +
    theme
  
  if (length(color_fractions)) {
    p <- p +
      ggplot2::scale_fill_manual(
        values = color_fractions,
        breaks = c("CP", "NP", "ChA"),
        drop = FALSE
      )
  } else {
    p <- p +
      ggplot2::scale_fill_viridis_d(option = "plasma", end = 0.85)
  }
  
  ggsave_dots <-
    set_ggsave_dots(dots, c("filename", "plot", "width", "height"))
  
  rlang::quo(ggplot2::ggsave(
    filename = file.path(filepath, gg_imgname(out_nm)),
    plot = p,
    width = width,
    height = height,
    !!!ggsave_dots
  )) |>
    rlang::eval_tidy()
}


#' Helper for \link{assign_compartment_to_trend_cluster}.
#'
#' Assigns primary subcellular compartments across sample subtypes (when
#' available) and returns the summarized score table alongside column keys.
#'
#' @param df_med Data frame containing median-summarized localization scores by
#'   cluster/module.
#' @param col_x Column name of X values.
#' @param col_y Column name of Y values used for summarization.
#' @param col_cluster Column key of cluster nodes.
#' @param tie_method Method for handling ties in localization scores.
#' @inheritParams anal_prnTrend
hassign_compartment_to_trend_cluster <- function(
    df_med = NULL,
    col_subtype = NULL,
    col_fraction = NULL,
    levels_ref_compartments = NULL,
    col_group = NULL,
    col_order = NULL,
    col_cluster = "cluster",
    col_x = NULL,
    col_y = NULL,
    type_supervision = "both", # Not used
    min_prob_co = 0.2,
    tie_method = "none") {
  if (length(col_subtype) && col_subtype %in% names(df_med)) {
    res <- lapply(
      split(df_med, df_med[[col_subtype]], drop = FALSE),
      function(dfx) {
        tryCatch(
          assign_compartment_to_trend_cluster(
            df_med = dfx,
            tie_method = tie_method,
            col_fraction = col_fraction,
            col_subtype = col_subtype,
            col_cluster = col_cluster,
            col_y = col_y,
            levels_ref_compartments = levels_ref_compartments
          ),
          error = function(e) NULL
        )
      }
    ) |>
      dplyr::bind_rows(.id = col_subtype) |>
      dplyr::ungroup() |>
      dplyr::arrange(!!rlang::sym(col_fraction), !!rlang::sym(col_y))
  } else {
    res <- tryCatch(
      assign_compartment_to_trend_cluster(
        df_med = df_med,
        tie_method = tie_method,
        col_fraction = col_fraction,
        col_subtype = col_subtype,
        col_cluster = col_cluster,
        col_y = col_y,
        levels_ref_compartments = levels_ref_compartments
      ),
      error = function(e) NULL
    )
  }
  
  # Currently use the lowest score across all cell states of `col_subtype`
  if (FALSE) {
    res <- res |>
      dplyr::group_by(!!rlang::sym(col_fraction)) |>
      dplyr::slice(1L) |>
      dplyr::ungroup() |>
      dplyr::select(-tidyselect::any_of(col_subtype))
  }
  
  list(
    res = res,
    col_group = col_group,
    col_order = col_order,
    col_fraction = col_fraction,
    col_subtype = col_subtype,
    col_x = col_x,
    col_y = col_y
  )
}


#' Assign the primary subcellular compartment using median-summarized
#' localization scores.
#'
#' Evaluates a single \code{col_subtype}. There is no guarantee that each
#' compartment will have a corresponding primary cluster.
#'
#' @param df_med Data frame of median-summarized localization scores by
#'   cluster/module.
#' @param col_y Column name of Y values used for summarization.
#' @param col_cluster Column key of cluster nodes.
#' @param tie_method Method for handling ties in localization scores
#'   (\code{"none"}, \code{"all"}, or \code{"first"}).
#' @inheritParams anal_prnTrend
assign_compartment_to_trend_cluster <- function(
    df_med = NULL,
    col_y = "score",
    col_cluster = "cluster",
    col_fraction = NULL,
    col_subtype = NULL,
    levels_ref_compartments = NULL,
    tie_method = "none") {
  df_med <- df_med |>
    dplyr::mutate(
      !!col_fraction := factor(
        !!rlang::sym(col_fraction),
        levels = levels_ref_compartments
      )
    )
  
  subcell_levs <- factor(
    unique(df_med[[col_fraction]]),
    levels = levels_ref_compartments
  )
  
  ## 1. Assign the primary subcellular fraction for each cluster
  df_pri <- df_med |>
    dplyr::select(dplyr::all_of(
      c(col_cluster, "purity", "entropy", col_y, col_fraction)
    )) |>
    dplyr::arrange(
      .data[[col_cluster]],
      dplyr::desc(.data[[col_y]])
    )
  
  # Keep the first combination among multiple col_subtype of Ctrl, Treatment...
  combs <- interaction(
    df_pri[[col_cluster]],
    df_pri[[col_fraction]],
    drop = TRUE
  )
  df_pri <- lapply(
    split(df_pri, combs),
    function(x) x[1, , drop = FALSE]
  ) |>
    dplyr::bind_rows() |>
    dplyr::arrange(
      .data[[col_cluster]],
      dplyr::desc(.data[[col_y]])
    )
  
  # [x] May assign to both fractions if < .01, but not contribute to the thresholds
  # [x] Or count the percent of missing values per group and assign the cluster to
  #  the most complete groups; must be >= 50% values...
  is_unambiguous <- vapply(split(df_pri, df_pri[[col_cluster]]), function(x) {
    nrow_x <- nrow(x)
    
    # Unambiguous assignment of the primary fraction for a cluster module
    if (nrow_x == 1L) {
      return(TRUE)
    }
    
    fracs <- x[[col_fraction]]
    n_fracs <- length(fracs)
    scos <- x[[col_y]]
    # scos[[1]] - scos[[2]] >= .01
    scos[[1]] - scos[[2]] >= 0.025 * exp(-n_fracs / 3)
  }, logical(1L))
  
  # (1.a) Fractions that never peak in localization scores are dropped here
  df_pri <- df_pri |>
    dplyr::group_by(.data[[col_cluster]])
  
  df_sec <- df_pri |>
    dplyr::slice(-1L) |>
    dplyr::ungroup()
  
  df_fst <- df_pri |>
    dplyr::slice(1L) |>
    dplyr::ungroup()
  
  # (1.b) Clusters that are tied in the scores between the primary and the
  # secondary fractions are dropped here
  df_fst[["subcellular..."]] <- df_fst[[col_fraction]]
  df_fst[[col_fraction]][!is_unambiguous] <- NA_character_
  
  # Find the probable score cut-offs for each subcellular group;
  df_pri_min <- df_fst |>
    dplyr::arrange(.data[[col_fraction]], .data[[col_y]]) |>
    dplyr::group_by(.data[[col_fraction]]) |>
    dplyr::slice(1L) |>
    dplyr::filter(!is.na(.data[[col_fraction]]))
  
  if (tie_method != "none") { # "all" or "first"
    ## Add back ties ("1.b" fractions)
    df_tie <- df_fst[!is_unambiguous, , drop = FALSE] |>
      dplyr::filter(
        !.data[["subcellular..."]] %in% df_pri_min[[col_fraction]]
      )
    df_tie[[col_fraction]] <- df_tie[["subcellular..."]]
    
    # Use the minimum score as the cut-off (not maximum)
    df_tie_min <- df_tie |>
      dplyr::arrange(.data[[col_fraction]], .data[[col_y]]) |>
      dplyr::group_by(.data[[col_fraction]]) |>
      dplyr::slice(1L)
    
    df_pri_min <- df_pri_min |>
      dplyr::bind_rows(df_tie_min) |>
      dplyr::arrange(.data[[col_fraction]])
    df_pri_min[["subcellular..."]] <- NULL
    df_pri_min[["is_leading_fraction"]] <- TRUE
    rm(list = c("df_tie", "df_tie_min"))
    
    ## Add back fractions "1.a" by finding the nearest neighbors
    df_sec[["is_leading_fraction"]] <- FALSE
    mis_levs <- subcell_levs[!subcell_levs %in% df_pri_min[[col_fraction]]]
    
    if (length(mis_levs)) {
      # By each panel under a n_clust, e.g., 16
      df_secs <- split(df_sec, df_sec[[col_cluster]])
      
      # By each organelle
      df_no_apex <- lapply(mis_levs, function(l) {
        # The row index of the target organelle 'l' at each panel
        mt_rownums_oks <- lapply(df_secs, function(x) {
          which(x[[col_fraction]] == l)
        })
        mt_rownums_vec <- unlist(mt_rownums_oks, use.names = FALSE)
        
        if (!length(mt_rownums_vec)) {
          return(NULL)
        }
        
        # The panel that gives the lowest row index for the target organelle 'l'
        min_rn <- min(mt_rownums_vec, na.rm = TRUE)
        has_min <- vapply(mt_rownums_oks, function(idx) min_rn %in% idx, logical(1L))
        rns_min <- which(has_min)
        df_secs_min <- df_secs[rns_min]
        
        res_sec <- vector("list", length(rns_min))
        for (i in seq_along(rns_min)) {
          dfx <- df_secs_min[[i]]
          res_sec[[i]] <- dfx[min_rn, , drop = FALSE]
        }
        
        cl_max <- which.max(vapply(res_sec, function(x) x[[col_y]][[1]], numeric(1L)))
        res_sec[[cl_max]]
      }) |>
        dplyr::bind_rows()
      
      if (nrow(df_no_apex)) {
        df_pri_min <- df_pri_min |>
          dplyr::bind_rows(df_no_apex) |>
          dplyr::arrange(.data[[col_fraction]])
      }
    }
  } else {
    df_pri_min[["subcellular..."]] <- NULL
    df_pri_min[["is_leading_fraction"]] <- TRUE
  }
  
  # cluster purity entropy loc_score Fraction is_leading_fraction
  # 12       0.441   0.452     0.239 CP       TRUE
  # 10       0.372   0.465     0.199 NP       TRUE
  # 16       0.502   0.352     0.314 ChA      TRUE
  
  return(df_pri_min)
}


#' Bar plots of median subcellular scores.
#'
#' \code{plot_prnSubcellular} plots the subcellular purity of protein
#' expressions from \code{\link{anal_prnTrend}} or the probabilities from
#' \link{svmSubcell}.
#'
#' @param dat_dir Working data directory. Defaults to \code{get_gl_dat_dir()}.
#' @param levels_group Factor or character levels of data groups.
#' @param col_fraction Column key to sample fractions.
#' @param levels_fraction Factor or character levels of subcellular fractions.
#' @param col_subtype For use with subcellular data. Column key in metadata
#'   (\code{expt_smry.xlsx}) linking to sample subtypes, e.g.,
#'   \code{Control}, \code{Treated}.
#' @param levels_subtype Factor or character levels of sample subtypes, e.g.,
#'   \code{Control}, \code{Treated}.
#' @param pat Regex pattern of input filenames.
#' @param ext File extension of input filenames.
#' @param data_type Type of input data.
#' @param tie_method Not used. Method for tie-breaking.
#' @param type_supervision Supervision mode for use with supervised learning:
#'   \code{"sole"} for supervised learning only; \code{"both"} for both
#'   supervised and unsupervised learning.
#' @param qt Quantile of protein localization scores within a leading
#'   subcellular compartment for thresholding subcellular compartment
#'   specificity.
#' @param min_prob_co Default probability cut-off between high and low
#'   probability profiles for use at \code{method_prob_co = "static"} and
#'   \code{type_supervision = "both"} in supervised learning.
#' @param method_prob_co Method to determine \code{min_prob_co} in supervised
#'   learning. With \code{"static"}, \code{min_prob_co} is used directly; with
#'   \code{"dynamic"}, \code{min_prob_co} is obtained dynamically from data.
#' @param threshold Threshold of the left tail of the higher probability profile
#'   in two-logit mixtures at \code{method_prob_co = "dynamic"} and
#'   \code{type_supervision = "both"} in supervised learning.
#' @param make_plot Logical; set to \code{FALSE} to bypass plotting.
#' @inheritParams anal_prnTrend
#' @inheritParams plot_prnTrend
#' @examples \donttest{
#' # c("Veh_CP", "TG_CP", "Veh_NP", "TG_NP", "Veh_ChA", "TG_ChA")
#' levels_group <- load_ls_group(dat_dir = dat_dir) |>
#'   dplyr::arrange(.data[["Order"]]) |>
#'   dplyr::pull("Group") |>
#'   unique()
#'
#' levels_fraction <- c("CP", "NP", "ChA")
#' levels_subtype <- c("Veh", "TG")
#'
#' # Automatic deduction of 'levels_group' or overruled with custom orders
#' plot_prnSubcellular(
#'   # levels_group = levels_group,
#'   col_fraction = "Fraction",
#'   levels_fraction = levels_fraction,
#'   col_subtype = "Type",
#'   levels_subtype = levels_subtype,
#'   ncol = 4,
#'   limitsize = FALSE
#' )
#' }
#' @export
plot_prnSubcellular <- function(
    dat_dir = NULL,
    col_group = NULL,
    levels_group = NULL,
    col_select = NULL,
    col_order = NULL,
    col_fraction = NULL,
    levels_fraction = NULL,
    levels_ref_compartments = NULL,
    col_subtype = NULL,
    levels_subtype = NULL,
    tie_method = "none",
    type_supervision = c("sole", "both"),
    transfer_svm = FALSE, 
    qt = 0.5,
    min_prob_co = 0.2,
    method_prob_co = c("dynamic", "static"),
    threshold = 0.05,
    n_clust = NULL,
    panel_ids = NULL,
    pat = "Trend_[ONZ]_.*nclust\\d+\\.txt$",
    ext = "txt",
    data_type = "Trend",
    scale_log2r = TRUE,
    complete_cases = FALSE,
    impute_na = FALSE,
    df2 = NULL,
    filepath = NULL,
    filename = NULL,
    make_plot = TRUE,
    theme = NULL,
    ...) {
  if (is.null(dat_dir)) dat_dir <- get_gl_dat_dir()
  if (is.null(filepath)) filepath <- file.path(dat_dir, "Protein", "Trend")
  
  method_prob_co <- match.arg(method_prob_co)
  
  check_dots(c("id", "anal_type", "df", "col_group", "filepath"), ...)
  scale_log2r <- match_logi_gv("scale_log2r", scale_log2r)
  
  id <- tryCatch(
    match_call_arg("normPSM", "group_pep_by"),
    error = function(e) NA_character_
  )
  
  if (!length(id) || anyNA(id)) {
    id <- tryCatch(
      match_call_arg("makePepDIANN", "group_pep_by"),
      error = function(e) NA_character_
    )
  }
  
  if (!length(id) || anyNA(id)) {
    id <- "gene"
  }
  
  if (length(id) != 1L || !id %in% c("prot_acc", "gene")) {
    stop("Value of 'id' need to be one of 'prot_acc', 'gene'.")
  }
  
  type_supervision <- match.arg(type_supervision)
  tie_method <- "none"
  
  dir.create(file.path(filepath, "log"), recursive = TRUE, showWarnings = FALSE)
  
  reload_expts()
  
  runner <- info_anal(
    id = id,
    col_select = col_select,
    col_group = NULL,
    col_order = col_order,
    df2 = df2,
    filepath = filepath,
    filename = filename,
    dat_dir = dat_dir,
    scale_log2r = scale_log2r,
    complete_cases = complete_cases,
    impute_na = impute_na,
    df = NULL,
    anal_type = "Subcellular_plot"
  )
  
  runner(
    levels_group = levels_group,
    col_fraction = col_fraction,
    levels_fraction = levels_fraction,
    levels_ref_compartments = levels_ref_compartments,
    col_subtype = col_subtype,
    levels_subtype = levels_subtype,
    tie_method = tie_method,
    n_clust = n_clust,
    pat = pat,
    ext = ext,
    data_type = data_type,
    type_supervision = type_supervision,
    transfer_svm = transfer_svm, 
    qt = qt,
    min_prob_co = min_prob_co,
    method_prob_co = method_prob_co,
    threshold = threshold,
    panel_ids = panel_ids,
    make_plot = make_plot,
    theme = theme,
    ...
  )
}


#' SVM classification of subcellular locations.
#'
#' Prepares expression and reference marker data, fits support vector machine
#' (SVM) models per sample subtype, and returns predicted subcellular
#' probabilities alongside prepared inputs.
#'
#' @param species Species name; one of \code{"human"}, \code{"mouse"}, or
#'   \code{"rat"}.
#' @param id Identifier column name (e.g., \code{"gene"}).
#' @param dat_dir Working data directory. Defaults to \code{get_gl_dat_dir()}.
#' @param filepath File path for inputs and outputs. Defaults to
#'   \code{file.path(dat_dir, "Protein", "Trend")}.
#' @param label_scheme_sub Metadata data frame describing sample groups,
#'   fractions, and subtypes. Defaults to \code{load_ls_group(dat_dir)}.
#' @param df_ref Data frame of reference subcellular markers.
#' @param col_ref Column key in \code{df_ref} for training labels.
#' @param n_clust Range or vector of cluster numbers to evaluate.
#' @param col_group Column key in metadata linked to sample groups.
#' @param levels_group Factor or character levels of sample groups.
#' @param levels_subtype Factor or character levels of sample subtypes.
#' @param u_subtypes Unique levels of sample types. A \code{NULL} value
#'   indicates a single subtype.
#' @param col_fraction Column key in metadata for subcellular fractions.
#' @param levels_fraction Factor or character levels of subcellular fractions.
#' @param levels_ref_compartments Factor or character levels of reference
#'   subcellular compartments.
#' @param type_supervision Supervision mode (\code{"both"} or \code{"sole"}).
#' @param ranges Named list of parameter grids for \code{cost} and \code{gamma}
#'   used during grid search with a \code{radial} kernel.
#' @param adjust_weights Logical; whether to adjust class weights by Bayesian
#'   priors.
#' @param use_cache Logical; whether to reuse cached SVM results.
#' @param seed Random seed for reproducible SVM training.
#' @param ... Additional arguments passed downstream.
#' @inheritParams anal_prnTrend col_subtype
svmSubcell <- function(
    species = "human",
    id = "gene",
    dat_dir = NULL,
    filepath = NULL,
    label_scheme_sub = NULL,
    df_ref = NULL,
    col_ref = NULL,
    n_clust = NULL,
    col_group = NULL,
    levels_group = NULL,
    col_subtype = NULL,
    levels_subtype = NULL,
    u_subtypes = NULL,
    col_fraction = NULL,
    levels_fraction = c(
      "1K", "3K", "5K", "9K", "12K", "15K", "30K", "79K", "120K", "SN"
    ),
    levels_ref_compartments = NULL,
    type_supervision = c("both", "sole"),
    ranges = list(cost = c(1, 10, 50, 100), gamma = c(0.01, 0.1, 0.5, 1)),
    adjust_weights = FALSE,
    use_cache = FALSE,
    seed = 42,
    ...) {
  type_supervision <- match.arg(type_supervision)
  
  if (is.null(dat_dir)) dat_dir <- get_gl_dat_dir()
  if (is.null(filepath)) filepath <- file.path(dat_dir, "Protein", "Trend")
  if (is.null(label_scheme_sub)) label_scheme_sub <- load_ls_group(dat_dir)
  if (is.null(n_clust)) stop("Provide a range for 'n_clust'.")
  
  ## (1) Obtain expression data and reference data
  tempdata <- prepSubcell(
    species = species,
    id = id,
    dat_dir = dat_dir,
    filepath = filepath,
    label_scheme_sub = label_scheme_sub,
    df_ref = df_ref,
    col_ref = col_ref,
    n_clust = n_clust,
    col_group = col_group,
    col_subtype = col_subtype,
    levels_subtype = levels_subtype,
    u_subtypes = u_subtypes,
    col_fraction = col_fraction,
    levels_fraction = levels_fraction,
    levels_ref_compartments = levels_ref_compartments
  )
  df_exprs <- tempdata[["df_exprs"]]
  df_ref <- tempdata[["df_ref"]] # ids not found in df_exprs excluded
  col_ref <- tempdata[["col_ref"]]
  sc_lookup <- tempdata[["sc_lookup"]]
  
  saveRDS(df_exprs, file.path(filepath, "df_exprs.rds"))
  saveRDS(df_ref, file.path(filepath, "df_ref.rds"))
  rm(list = "tempdata")
  
  if (length(u_subtypes) > 1L && !identical(names(df_exprs), u_subtypes)) {
    stop("Developer: mismatches between expression data and sample types.")
  }
  
  ## (2) Results by sub-types
  res <- vector("list", length(df_exprs))
  names(res) <- names(df_exprs)
  
  for (i in seq_along(res)) {
    sub_tp <- if (length(u_subtypes)) u_subtypes[[i]] else names(df_exprs)[[i]]
    
    res[[i]] <- train_loc_svm(
      df_expr = df_exprs[[i]],
      sub_type = sub_tp,
      df_ref = df_ref,
      col_y = col_ref,
      id = id,
      col_subtype = col_subtype,
      col_fraction = col_fraction,
      filepath = filepath,
      type_supervision = type_supervision, # Not used
      ranges = ranges,
      adjust_weights = adjust_weights,
      use_cache = use_cache,
      seed = seed
    )
  }
  
  ## 'purity' is SVM probability
  #   gene  Fraction    purity entropy svm   loc_score
  # 1 Aaas  Centrosome  0.155    -76.3 ER        11.9
  # ...
  # 5 Aaas  ER         45.5      -76.3 ER      3513.
  
  list(prob = res, expr = df_exprs, col_ref = col_ref)
}


#' Train localization SVM.
#'
#' Fits or loads a radial-kernel support vector machine (SVM) on reference
#' subcellular markers, computes optional prior-adjusted class probabilities,
#' Shannon entropy, and localization scores, and returns a tidy long-format
#' probability table.
#'
#' @param df_expr Matrix or data frame of expression data, typically normalized
#'   intensities summed to one across fractions for each protein.
#' @param sub_type Label of data subtype, e.g., \code{"Control"}.
#' @param df_ref Reference data frame of labeled markers.
#' @param id Identifier column name (e.g., \code{"gene"}).
#' @param col_y Column key in \code{df_ref} for training labels.
#' @param type_supervision Supervision mode (\code{"both"} or \code{"sole"}).
#' @param col_subtype Column key in metadata for sample subtypes.
#' @param col_fraction Column name used for subcellular compartments when
#'   pivoting probabilities and localization scores to long format.
#' @param filepath File path for reading and saving tuned SVM cache files.
#' @param ranges Named list of parameter grids for \code{cost} and \code{gamma}
#'   used during grid search with a \code{radial} kernel.
#' @param adjust_weights Logical; whether to adjust predicted class
#'   probabilities by training set priors.
#' @param use_cache Logical; whether to reuse cached tuned SVM results when
#'   available.
#' @param seed Random seed for reproducible SVM tuning.
#' @param ... Additional arguments (currently unused).
#' @return A tibble of long-format SVM probabilities (\code{purity}),
#'   \code{entropy}, predicted \code{svm} class, and \code{loc_score}.
train_loc_svm <- function(
    df_expr,
    sub_type = NULL,
    df_ref,
    id = "gene",
    col_y = "location",
    type_supervision = c("both", "sole"),
    col_subtype = NULL,
    col_fraction = NULL,
    filepath = NULL,
    ranges = list(cost = c(1, 10, 50, 100), gamma = c(0.01, 0.1, 0.5, 1)),
    adjust_weights = FALSE,
    use_cache = FALSE,
    seed = 42L,
    ...) {
  type_supervision <- match.arg(type_supervision)
  
  ## 1. Setup
  Xmat <- df_expr[df_ref[[id]], , drop = FALSE]
  Xmat <- Xmat[match(rownames(Xmat), df_ref[[id]]), , drop = FALSE]
  
  if (!identical(rownames(Xmat), df_ref[[id]])) {
    stop("Developer: mismatches in identifiers: ", id, ".")
  }
  
  if (!col_y %in% colnames(df_ref)) {
    stop("The column of Y labels ", col_y, " not found in reference data.")
  }
  
  y_factor <- factor(df_ref[[col_y]])
  df_train <- data.frame(Xmat, check.names = FALSE)
  df_train[[col_y]] <- y_factor
  class_names <- levels(y_factor)
  
  ## 2. Training
  file_svmp <- file.path(filepath, "tuned_svmp.rds")
  
  if (!file.exists(file_svmp)) {
    use_cache <- FALSE
  }
  
  class_counts <- table(df_train[[col_y]])
  weights <- max(class_counts) / class_counts
  
  if (use_cache) {
    tuned_svmp <- readRDS(file_svmp)
  } else {
    set.seed(seed)
    
    tuned_svmp <- e1071::tune(
      e1071::svm,
      train.x = stats::reformulate(".", response = col_y),
      data = df_train,
      kernel = "radial",
      class.weights = weights,
      ranges = ranges,
      probability = TRUE,
      scale = TRUE
    )
    
    if (file.exists(file_svmp)) {
      file_svmp_new <- file.path(
        filepath,
        paste0("tuned_svmp_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".rds")
      )
      
      file.copy(file_svmp, file_svmp_new)
    }
    
    saveRDS(tuned_svmp, file_svmp)
  }
  
  svm_model <- tuned_svmp$best.model
  cost_val <- svm_model$cost
  gamma_val <- svm_model$gamma
  
  message(
    "Set 'cost' to: ", cost_val, "\n",
    "set 'gamma' to: ", gamma_val, "\n"
  )
  
  # Calculate training set priors (class proportions)
  priors_raw <- as.numeric(table(df_train[[col_y]]) / nrow(df_train))
  names(priors_raw) <- names(table(df_train[[col_y]]))
  
  # Raw model probabilities for all classes
  svm_preds <- stats::predict(svm_model, newdata = df_expr, probability = TRUE)
  prob_raw <- attr(svm_preds, "probabilities")
  
  if (FALSE) {
    zzz <- data.frame(
      svm = svm_preds,
      rowmax = colnames(prob_raw)[max.col(prob_raw)]
    )
    bads <- which(zzz[["svm"]] != zzz[["rowmax"]])
  }
  
  # Adjusted probability by its corresponding class prior
  priors_aligned <- priors_raw[colnames(prob_raw)]
  prob_adj <- sweep(prob_raw, MARGIN = 2L, STATS = priors_aligned, FUN = "/")
  row_sums <- rowSums(prob_adj, na.rm = TRUE)
  prob_adj <- sweep(prob_adj, MARGIN = 1L, STATS = row_sums, FUN = "/")
  prob_adj <- prob_adj[, class_names, drop = FALSE]
  
  if (FALSE) {
    table(colnames(prob_adj)[max.col(prob_adj)])
  }
  
  # Predict the class with the maximum prior-adjusted probability
  svm_adj <- colnames(prob_adj)[apply(prob_adj, 1L, which.max)]
  names(svm_adj) <- rownames(prob_adj)
  svm_adj <- factor(svm_adj, levels = class_names)
  
  # Final probability
  if (adjust_weights) {
    svm_final <- svm_adj
    prob_final <- prob_adj
  } else {
    svm_final <- svm_preds
    prob_final <- prob_raw
  }
  
  if (FALSE) {
    dplyr::bind_rows(table(zzz$svm), table(svm_adj))
  }
  
  df_pred <- tibble::tibble(!!id := names(svm_final), svm = svm_final)
  
  ## 3. Outputs
  entropies <- -rowSums(prob_final * log10(prob_final), na.rm = TRUE)
  scores_loc <- prob_final * (1 - entropies)
  entropies <- tibble::tibble(!!id := names(entropies), entropy = entropies)
  entropies <- entropies |> dplyr::left_join(df_pred, by = id)
  
  scores_loc <- scores_loc |>
    data.frame(check.names = FALSE) |>
    tibble::rownames_to_column(var = id) |>
    tidyr::pivot_longer(
      -dplyr::all_of(id),
      names_to = col_fraction,
      values_to = "loc_score"
    )
  
  prob_final <- prob_final |>
    data.frame(check.names = FALSE) |>
    tibble::rownames_to_column(var = id) |>
    tidyr::pivot_longer(
      -dplyr::all_of(id),
      names_to = col_fraction,
      values_to = "purity"
    )
  
  ans <- prob_final |>
    dplyr::left_join(entropies, by = id) |>
    dplyr::left_join(scores_loc, by = c(id, col_fraction))
  
  ans
}


#' Find the optimized SVM parameters.
#'
#' Reads a saved \code{e1071::tune} result (\code{tuned_svmp.rds}) and
#' extracts the best \code{cost} and \code{gamma} parameters, falling back to
#' \code{ranges} if the cached file is not found.
#'
#' @param dat_dir Working data directory. Defaults to \code{get_gl_dat_dir()}.
#' @param filepath File path to the SVM results directory. Defaults to
#'   \code{file.path(dat_dir, "Protein", "Trend")}.
#' @param ranges Named list of parameter grids for \code{cost} and \code{gamma}
#'   used during grid search with a \code{radial} kernel.
#' @param shrink_gamma_by Not used. Numeric factor for shrinking \code{gamma}
#'   in SVM.
#' @return A list with elements \code{cost} and \code{gamma} from the best
#'   tuned model, or \code{ranges} when \code{tuned_svmp.rds} is missing.
#' @export
get_svm_pars <- function(
    dat_dir = NULL,
    filepath = NULL,
    ranges = list(cost = c(1, 10, 50, 100), gamma = c(0.01, 0.1, 0.5, 1)),
    shrink_gamma_by = 1) {
  if (is.null(dat_dir)) dat_dir <- get_gl_dat_dir()
  if (is.null(filepath)) filepath <- file.path(dat_dir, "Protein", "Trend")
  
  file_svmp <- file.path(filepath, "tuned_svmp.rds")
  
  if (!file.exists(file_svmp)) {
    warning(
      "File not found: \n\n", file_svmp, "\n\n",
      "Use default ranges."
    )
    return(ranges)
  }
  
  tuned_svmp <- readRDS(file_svmp)
  svm_model <- tuned_svmp$best.model
  cost_val <- svm_model$cost
  gamma_val <- svm_model$gamma
  # gamma_val  <- svm_model$gamma / shrink_gamma_by
  
  list(cost = cost_val, gamma = gamma_val)
}


#' Prepare subcellular data.
#'
#' Loads reference subcellular markers and expression or trend data, maps
#' sample metadata for fractions and subtypes, builds per-subtype normalized
#' expression matrices, and filters reference markers to matched IDs.
#'
#' @param species Species name; one of \code{"human"}, \code{"mouse"}, or
#'   \code{"rat"}.
#' @param id Identifier column name (e.g., \code{"gene"}).
#' @param dat_dir Working data directory. Defaults to \code{get_gl_dat_dir()}.
#' @param filepath File path for inputs and outputs. Defaults to
#'   \code{file.path(dat_dir, "Protein", "Trend")}.
#' @param label_scheme_sub Metadata data frame describing sample groups,
#'   fractions, and subtypes. Defaults to \code{load_ls_group(dat_dir)}.
#' @param df_ref Data frame of reference subcellular markers.
#' @param col_ref Column key in \code{df_ref} specifying reference compartment
#'   labels.
#' @param n_clust Range or vector of cluster numbers used when locating trend
#'   files.
#' @param key_col Column key where data to be used are stored (e.g.,
#'   \code{"log10Int"}).
#' @param col_group Column key in metadata linked to sample groups.
#' @param col_subtype Column key in metadata for sample subtypes.
#' @param levels_subtype Factor or character levels of sample subtypes.
#' @param u_subtypes Unique levels of sample types. A \code{NULL} value
#'   indicates only one subtype.
#' @param col_fraction Column key in metadata for subcellular fractions.
#' @param levels_fraction Factor or character levels of subcellular fractions.
#' @param levels_ref_compartments Factor or character levels of reference
#'   subcellular compartments.
#' @param ... Additional arguments (currently unused).
prepSubcell <- function(
    species = "human",
    id = "gene",
    dat_dir = NULL,
    filepath = NULL,
    label_scheme_sub = NULL,
    df_ref = NULL,
    col_ref = NULL,
    n_clust = NULL,
    key_col = "log10Int",
    col_group = NULL,
    col_subtype = NULL,
    levels_subtype = NULL,
    u_subtypes = NULL,
    col_fraction = NULL,
    levels_fraction = c(
      "1K", "3K", "5K", "9K", "12K", "15K", "30K", "79K", "120K", "SN"
    ),
    levels_ref_compartments = NULL,
    ...) {
  if (is.null(dat_dir)) dat_dir <- get_gl_dat_dir()
  if (is.null(filepath)) filepath <- file.path(dat_dir, "Protein", "Trend")
  if (is.null(label_scheme_sub)) label_scheme_sub <- load_ls_group(dat_dir)
  if (is.null(n_clust)) stop("Provide a range of 'n_clust'.")
  
  abbr_species <- switch(
    species,
    human = "hs",
    mouse = "mm",
    rat = "rn",
    stop("species: ", species, " is not in one of `human`, `mouse` or `rat`.")
  )
  
  if (is.null(df_ref)) {
    df_ref <- load_ref_markers(
      df_ref = df_ref,
      species = species,
      col_ref = col_ref,
      levels_ref_compartments = levels_ref_compartments
    )
  }
  
  if (is.null(col_ref)) {
    stop("Specify the levels of '", col_ref, "' from 'df_ref'.")
    
    if (length(levels_fraction) &&
        all(levels_fraction %in% c("NP", "CP", "ChA"))) {
      df_ref[["location"]] <- df_ref[["location_slim3"]]
      col_ref <- "location_slim3"
    }
  }
  
  if (!col_ref %in% colnames(df_ref)) {
    stop("Column not found from 'df_ref': '", col_ref, "'.")
  }
  
  # Find the file names of secondary 'Trend' inputs
  # (dummies: 'scale_log2r' and 'impute_na')
  scale_log2r <- TRUE
  impute_na <- FALSE
  
  filenames_df2 <- tryCatch(
    find_trend_df2(
      df2 = NULL,
      n_clust = n_clust,
      scale_log2r = scale_log2r,
      impute_na = impute_na,
      filepath = filepath
    ),
    error = function(e) NULL
  )
  
  if (is.null(filenames_df2)) {
    df <- tryCatch(
      readr::read_tsv(file.path(filepath, "Protein_Intensity_summary.tsv")),
      error = function(e) NULL
    )
    
    if (is.null(df)) {
      stop("No inputs under", filepath, "\n", "Run 'anal_prnTrend' first.")
    }
    
    df <- df |>
      tidyr::pivot_longer(
        -dplyr::all_of(id),
        names_to = col_group,
        values_to = key_col
      ) |>
      dplyr::mutate(!!key_col := log10(.data[[key_col]]))
  } else {
    df <- readr::read_tsv(file.path(filepath, filenames_df2[[1]]))
  }
  
  if (no_subtype <- !length(col_subtype)) {
    label_scheme_sub[[col_subtype <- "sample_type_unknown"]] <- "unknown"
  }
  
  sc_lookup <- label_scheme_sub |>
    dplyr::select(dplyr::all_of(c(col_group, col_fraction, col_subtype))) |>
    unique()
  
  u_subtypes <- unique(sc_lookup[[col_subtype]]) # Value: "" if 'no_subtype'?
  rows <- match(df[[col_group]], sc_lookup[[col_group]])
  
  if (!length(levels_subtype)) {
    levels_subtype <- u_subtypes
  }
  
  if (!col_subtype %in% names(df)) {
    df <- dplyr::bind_cols(df, sc_lookup[rows, col_subtype, drop = FALSE])
  }
  
  if (!col_fraction %in% names(df)) {
    df <- dplyr::bind_cols(df, sc_lookup[rows, col_fraction, drop = FALSE])
  }
  
  dfs <- split(df, df[[col_subtype]])
  
  # Match the order of levels_subtype
  if (length(levels_subtype) > 1L) {
    dfs <- dfs[levels_subtype]
  }
  
  # Normalized intensity (percentages)
  df_exprs <- vector("list", length(dfs))
  names(df_exprs) <- names(dfs)
  
  scale <- if (key_col == "log10Int") TRUE else FALSE
  
  for (i in seq_along(dfs)) {
    df_expr <- make_subcell_expr(
      df = dfs[[i]],
      id = id,
      key_col = key_col,
      key_group = col_group,
      col_fraction = col_fraction,
      levels_fraction = levels_fraction,
      scale = scale
    )
    
    local({
      sc_fracs <- sc_lookup[[col_fraction]]
      
      if (any(bads <- !levels_fraction %in% sc_fracs)) {
        stop(
          "User-supplied 'levels_fraction' not found in metadata:\n",
          paste(levels_fraction[bads], collapse = ", ")
        )
      }
    })
    
    # Change from values under 'col_group' to values under 'col_fraction'
    colnames(df_expr) <- sc_lookup[[col_fraction]][
      match(colnames(df_expr), sc_lookup[[col_group]])
    ]
    
    df_expr <- df_expr[, levels_fraction, drop = FALSE]
    df_exprs[[i]] <- df_expr
  }
  
  # Check for identical rownames
  local({
    if ((n_subtypes <- length(u_subtypes)) > 1L) {
      for (i in seq_len(n_subtypes - 1L)) {
        if (!identical(rownames(df_exprs[[i]]), rownames(df_exprs[[i + 1L]]))) {
          stop("Developer: mismatched rownames.")
        }
      }
    }
  })
  
  df_ref <- df_ref[df_ref[[id]] %in% rownames(df_exprs[[1L]]), , drop = FALSE]
  
  if (!nrow(df_ref)) {
    stop(
      "No reference data retained after ID matching. \n",
      "Check the correctness of 'species = ", species, "'."
    )
  }
  
  df_ref <- df_ref[!is.na(df_ref[[id]]), , drop = FALSE]
  
  list(
    df_exprs = df_exprs,
    df_ref = df_ref,
    col_ref = col_ref,
    sc_lookup = sc_lookup,
    abbr_species = abbr_species,
    filenames_df2 = filenames_df2
  )
}


#' Make UMAP for 10-fraction data.
#'
#' Computes 2D or 3D UMAP coordinates for fractionated expression data,
#' especially when sample fractions do not correspond directly to biological
#' compartments, writes the result table to disk, and returns it.
#'
#' @param df_expr Numeric matrix or data frame of expression data with rows as
#'   features and columns as fractions or samples.
#' @param sub_type Sample subtype label added to the output table.
#' @param file_umap Optional output file path for saving UMAP results. Defaults
#'   to \code{file.path(filepath, paste0("umap_", sub_type, ".tsv"))}.
#' @param dat_dir Working data directory. Defaults to \code{get_gl_dat_dir()}
#'   when \code{filepath} is \code{NULL}.
#' @param filepath Output directory path. Defaults to
#'   \code{file.path(dat_dir, "Protein", "Trend")}.
#' @param id Identifier column name in the returned table (e.g.,
#'   \code{"gene"}).
#' @param col_subtype Column name in the returned table for \code{sub_type}.
#' @param scale Logical; if \code{TRUE}, normalize each row by its sum across
#'   columns prior to UMAP.
#' @param d Integer; number of UMAP dimensions (must be at least \code{2}).
#' @param seed Random seed for reproducible UMAP embedding.
smake_f10_umap <- function(
    df_expr,
    sub_type,
    file_umap = NULL,
    dat_dir = NULL,
    filepath = NULL,
    id = "gene",
    col_subtype = "Type",
    scale = TRUE,
    d = 2,
    seed = 42) {
  if (is.null(dat_dir)) dat_dir <- get_gl_dat_dir()
  if (is.null(filepath)) filepath <- file.path(dat_dir, "Protein", "Trend")
  
  if (is.null(file_umap)) {
    file_umap <- file.path(filepath, paste0("umap_", sub_type, ".tsv"))
  }
  
  ncol <- ncol(df_expr)
  rows <- rowSums(is.na(df_expr)) == ncol |
    rowSums(vapply(df_expr, is.infinite, logical(nrow(df_expr)))) == ncol
  df_expr_b <- df_expr[rows, , drop = FALSE]
  df_expr <- df_expr[!rows, , drop = FALSE]
  
  if (scale) {
    row_sums <- rowSums(df_expr, na.rm = TRUE)
    df_expr <- sweep(as.matrix(df_expr), MARGIN = 1L, STATS = row_sums, FUN = "/")
    df_expr[is.na(df_expr) | !is.finite(df_expr)] <- 0
  }
  
  if (d < 2) {
    stop("The UMAP dimension cannot be smaller than 2.")
  }
  
  if (d == 2) {
    set.seed(seed)
    res_umap <- umap::umap(df_expr)
    emb <- res_umap$layout
  } else {
    if (!requireNamespace("uwot", quietly = TRUE)) {
      stop(
        "\n=================================================================",
        "\nRequire package \"uwot\" for 3D UMAP.",
        "\n================================================================="
      )
    }
    
    set.seed(seed)
    res_umap <- uwot::umap(
      df_expr,
      n_components = 3,
      n_neighbors = 15,
      min_dist = 0.1,
      metric = "euclidean"
    )
    emb <- if (is.list(res_umap) && !is.null(res_umap$layout)) res_umap$layout else res_umap
  }
  
  n_dims <- min(as.integer(d), ncol(emb))
  df_umap <- emb[, seq_len(n_dims), drop = FALSE]
  df_umap <- round(df_umap, digits = 2L)
  colnames(df_umap) <- paste0("UMAP", seq_len(n_dims))
  rownames(df_umap) <- rownames(df_expr)
  
  df_umap <- tibble::rownames_to_column(data.frame(df_umap, check.names = FALSE), id)
  df_umap[[col_subtype]] <- sub_type
  
  readr::write_tsv(df_umap, file_umap)
  
  df_umap
}


#' Helper for preparing matrices of expression data by subtype.
#'
#' Splits input data and sample metadata by \code{col_subtype}, optionally
#' orders subtypes according to \code{levels_subtype}, builds normalized
#' expression matrices via \code{\link{make_subcell_expr}}, and verifies that
#' row identifiers align across subtypes.
#'
#' @param label_scheme_sub Metadata data frame describing sample groups,
#'   fractions, and subtypes.
#' @param col_subtype Column key in \code{df} and \code{label_scheme_sub}
#'   identifying sample subtypes.
#' @param levels_subtype Optional character vector specifying the ordering of
#'   sample subtypes.
#' @inheritParams make_subcell_expr
#' @return A named list of expression matrices, one per sample subtype.
hmake_subcell_expr <- function(
    df = NULL,
    label_scheme_sub = NULL,
    id = "gene",
    key_col = "log10Int",
    scale = TRUE,
    key_group = NULL,
    col_subtype = NULL,
    levels_subtype = NULL,
    col_fraction = NULL,
    levels_fraction = NULL) {
  dfs <- split(df, df[[col_subtype]])
  label_schemes <- split(label_scheme_sub, label_scheme_sub[[col_subtype]])
  
  # Match the order of levels_subtype
  if (length(levels_subtype) > 1L) {
    dfs <- dfs[levels_subtype]
    label_schemes <- label_schemes[levels_subtype]
  }
  
  # Normalized intensity (percentages)
  df_exprs <- vector("list", length(dfs))
  names(df_exprs) <- names(dfs)
  
  for (i in seq_along(dfs)) {
    df_exprs[[i]] <- make_subcell_expr(
      df = dfs[[i]],
      id = id,
      key_col = key_col,
      key_group = key_group,
      col_fraction = col_fraction,
      levels_fraction = levels_fraction,
      scale = scale
    )
  }
  
  local({
    u_subtypes <- names(df_exprs)
    
    if ((n_subtypes <- length(u_subtypes)) > 1L) {
      for (i in seq_len(n_subtypes - 1L)) {
        if (!identical(rownames(df_exprs[[i]]), rownames(df_exprs[[i + 1L]]))) {
          stop("Developer: mismatched rownames.")
        }
      }
    }
  })
  
  df_exprs
}


#' Prepare the matrix of expression data.
#'
#' Processes a single sample subtype at a time, converts \code{log10Int} values
#' to linear intensity when requested, pivots sample groups into wide matrix
#' format keyed by \code{id}, and optionally normalizes each row by its total
#' across columns.
#'
#' @param df Input data frame containing \code{id}, \code{key_group}, and
#'   \code{key_col}.
#' @param id Identifier column name (e.g., \code{"gene"}).
#' @param key_col Column key where values used to build the expression matrix
#'   are stored (e.g., \code{"log10Int"}).
#' @param key_group Column key where group information is stored.
#' @param col_fraction Optional column key for subcellular fractions.
#' @param levels_fraction Character or factor vector of subcellular fraction
#'   levels.
#' @param scale Logical; if \code{TRUE}, divide each row by its row sum.
#' @return Numeric matrix of expression values with rows named by \code{id} and
#'   columns corresponding to groups.
make_subcell_expr <- function(
    df = NULL,
    id = "gene",
    key_col = "log10Int", # label_scheme_sub = NULL,
    key_group = "Group",
    col_fraction = NULL,
    levels_fraction = c(
      "1K", "3K", "5K", "9K", "12K", "15K", "30K", "79K", "120K", "SN"
    ),
    scale = TRUE) {
  if (!key_group %in% colnames(df)) {
    print(head(df))
    stop("Developer: column 'group' not found.")
  }
  
  df_expr <- df[, c(id, key_group, key_col), drop = FALSE]
  
  if (key_col == "log10Int") {
    df_expr <- df_expr |>
      dplyr::mutate(Int = 10^(.data[[key_col]])) |>
      dplyr::select(-dplyr::all_of(key_col))
    
    key_col <- "Int"
  }
  
  local({
    u_grps <- unique(df_expr[[key_group]])
    n_grps <- length(u_grps)
    n_levs <- length(levels_fraction)
    
    if (n_grps > n_levs) {
      stop(
        "The number of groups is different to the number of ",
        "fraction levels: \n", key_group, ": ",
        paste(u_grps, collapse = ", "), "\n",
        "levels_fraction", ": ",
        paste(levels_fraction, collapse = ", ")
      )
    }
  })
  
  df_expr <- df_expr |>
    tidyr::pivot_wider(
      names_from = .data[[key_group]],
      values_from = .data[[key_col]]
    )
  
  rns <- df_expr[[id]]
  id_cols <- which(names(df_expr) %in% id)
  df_expr <- as.matrix(df_expr[, -id_cols, drop = FALSE])
  rownames(df_expr) <- rns
  
  # Normalized intensity; do not scale if log2Ratios
  if (scale) {
    row_sums <- rowSums(df_expr, na.rm = TRUE)
    df_expr <- sweep(df_expr, MARGIN = 1L, STATS = row_sums, FUN = "/")
  }
  
  df_expr
}


#' Cluster SVM probabilities for a given sample sub-type using an unsupervised
#' method.
#'
#' Reshapes SVM probability or localization score tables into a wide matrix,
#' optionally normalizes rows, runs unsupervised clustering across \code{n_clust},
#' joins back \code{df_prob}, and caches the result.
#'
#' @param df_prob Data frame of SVM classification (column \code{svm}),
#'   probabilities (column \code{purity}), and localization scores (column
#'   \code{loc_score}).
#' @param sub_type Optional label of the sample subtype being clustered.
#' @param col_score Column key of localization scores or probabilities
#'   (\code{"loc_score"} or \code{"purity"}).
#' @param col_fraction Column key identifying subcellular compartments or
#'   fractions.
#' @param dat_dir Working directory. Defaults to \code{get_gl_dat_dir()}.
#' @param filepath File path for inputs and outputs. Defaults to
#'   \code{file.path(dat_dir, "Protein", "Trend")}.
#' @param id Character string; one of \code{pep_seq}, \code{pep_seq_mod},
#'   \code{prot_acc}, and \code{gene}.
#' @param n_clust Vector or range of numbers of clusters (required; cannot be
#'   \code{NULL}).
#' @param choice Clustering method; one of \code{"cmeans"}, \code{"clara"},
#'   \code{"kmeans"}, \code{"pam"}, or \code{"fanny"}.
#' @param scale Logical; if \code{TRUE}, divide each row by its row sum prior
#'   to clustering.
#' @param use_cache Logical; if \code{TRUE}, load cached clustering results from
#'   \code{trendRes.rds} when available.
#' @param ... Additional arguments passed to clustering helpers.
cluster_svmprobs <- function(
    df_prob = NULL,
    sub_type = NULL,
    col_score = c("loc_score", "purity"),
    col_fraction = NULL,
    dat_dir = NULL,
    filepath = NULL,
    id = "gene",
    n_clust = NULL,
    choice = c("cmeans", "clara", "kmeans", "pam", "fanny"),
    scale = TRUE,
    use_cache = FALSE,
    ...) {
  if (is.null(dat_dir)) dat_dir <- get_gl_dat_dir()
  if (is.null(filepath)) filepath <- file.path(dat_dir, "Protein", "Trend")
  if (is.null(n_clust)) stop("'n_clust' cannot be NULL.")
  
  col_score <- match.arg(col_score)
  choice <- match.arg(choice)
  dots <- rlang::enexprs(...)
  
  file_trend_res <- file.path(filepath, "trendRes.rds")
  if (use_cache && !file.exists(file_trend_res)) {
    use_cache <- FALSE
  }
  
  if (use_cache) {
    return(readRDS(file_trend_res))
  }
  
  # Matrix of compartment purity based on SVM probabilities
  Mat <- df_prob[, c(id, col_fraction, col_score), drop = FALSE] |>
    tidyr::pivot_wider(
      id_cols = tidyselect::all_of(id),
      names_from = tidyselect::all_of(col_fraction),
      values_from = tidyselect::all_of(col_score)
      # values_fill = 0
    )
  
  ids <- Mat[[id]]
  Mat <- as.matrix(Mat[, colnames(Mat) != id, drop = FALSE])
  rownames(Mat) <- ids
  
  if (scale) {
    row_sums <- rowSums(Mat, na.rm = TRUE)
    Mat <- sweep(Mat, MARGIN = 1L, STATS = row_sums, FUN = "/")
  }
  
  if (FALSE) {
    zzz <- colnames(Mat)[max.col(Mat)]
  }
  
  ans_dots <- find_trend_m(
    dots,
    choice = choice,
    n_clust = n_clust,
    df_mean_log2r = Mat
  )
  dots <- ans_dots[["dots"]]
  n_clust <- ans_dots[["n_clust"]]
  # rm(list = c("ans_dots"))
  
  ##  Unsupervised classification of SVM probabilities at each 'n_clust'
  out <- lapply(
    n_clust,
    makeTrendRes,
    df_mean_log2r = Mat,
    choice = choice,
    dots = dots,
    id = id
  )
  
  out <- lapply(out, dplyr::left_join, df_prob, by = id)
  names(out) <- n_clust
  
  if (FALSE) {
    out_nms <- sapply(n_clust, function(cl) {
      out_nm <- paste0("Protein_svmProb_Z_nclust", cl)
      out_nm <- paste(c(out_nm, sub_type), collapse = "_")
      out_nm <- sub("_+$", "", out_nm)
      out_nm <- paste0(out_nm, ".tsv")
    })
  }
  
  saveRDS(out, file_trend_res)
  
  out
}


#' Join the group information for subcellular data.
#'
#' Combines clustered SVM probability tables across sample subtypes for each
#' \code{n_clust}, attaches or joins sample group labels, reorders key
#' columns, writes per-cluster TSV outputs, and returns the combined table
#' invisibly.
#'
#' @param ans_cl List of clustered results per sample subtype, each indexed by
#'   cluster count.
#' @param filepath Output directory path where TSV files are written.
#' @param label_scheme_sub Metadata data frame describing sample groups,
#'   fractions, and subtypes.
#' @param col_group Column key for group information.
#' @param levels_group Factor or character levels of data groups used for
#'   ordering on the X-axis in visualization.
#' @param col_fraction Column key for subcellular fractions or compartments.
#' @param col_subtype Column key for sample subtypes (e.g., \code{"Control"},
#'   \code{"Treated"}).
#' @param n_clust Vector or range of numbers of clusters (default
#'   \code{16:36}).
#' @param no_subtype Logical; whether the data contain only a single subtype
#'   (\code{TRUE}) or multiple subtypes (\code{FALSE}).
#' @param is_pseudo_fraction Logical; whether \code{col_fraction} represents
#'   pseudo/compartment fractions rather than experimental sample fractions.
join_subcell_group <- function(
    ans_cl,
    filepath,
    label_scheme_sub,
    col_group,
    levels_group,
    col_fraction,
    col_subtype,
    n_clust = 16:36,
    no_subtype = FALSE,
    is_pseudo_fraction = TRUE) {
  sc_lookup <- label_scheme_sub |>
    dplyr::select(dplyr::all_of(c(col_group, col_fraction, col_subtype))) |>
    unique()
  
  out_nms <- paste0("Protein_svmProb_Z_nclust", n_clust, ".tsv")
  
  ans <- vector("list", length(n_clust))
  for (i in seq_along(n_clust)) {
    # Combine results from the i-th n_clust for each sub-type
    tempdata <- lapply(ans_cl, `[[`, i) |>
      dplyr::bind_rows(.id = if (no_subtype) NULL else col_subtype)
    
    # Join 'col_group' information:
    # However, 'col_fraction' from ans[[i]] may be pseudo fractions from SVM,
    # such as compartment Centrosome etc., not sample fractions CP, NP...,
    # if experimental fractions do not coincide with compartments
    # In that case values under 'col_group' would be all NA
    if (is_pseudo_fraction) {
      tempdata[[col_group]] <- paste0(
        tempdata[[col_subtype]], "_", tempdata[[col_fraction]]
      )
    } else {
      tempdata <- tempdata |>
        dplyr::left_join(sc_lookup, by = c(col_fraction, col_subtype))
    }
    
    tempdata <- tempdata |>
      reloc_col_before_first(col_group) |>
      reloc_col_after(col_fraction, col_subtype)
    
    u_data_grps <- unique(tempdata[[col_group]])
    missing_grp_levs <- u_data_grps[!u_data_grps %in% levels_group]
    
    if (length(missing_grp_levs)) {
      warning(
        "Mismatched 'levels_group' between data and user's specification:\n",
        paste(missing_grp_levs, collapse = ", "), "\n",
        "Ignore data arrangement by 'levels_group'."
      )
    } else {
      tempdata <- tempdata |>
        dplyr::mutate(
          !!col_group := factor(.data[[col_group]], levels = levels_group)
        )
    }
    
    readr::write_tsv(tempdata, file.path(filepath, out_nms[[i]]))
    
    ans[[i]] <- tempdata
  }
  
  names(ans) <- n_clust
  
  ans <- ans |> dplyr::bind_rows(.id = "n_clust")
  
  invisible(ans)
}


#' Supervised classification of subcellular locations.
#'
#' Runs an end-to-end supervised and optional unsupervised subcellular
#' classification workflow: prepares intensity/trend data, trains radial-kernel
#' SVM models per subtype via \code{\link{svmSubcell}}, clusters predicted
#' probabilities/localization scores via \code{\link{cluster_svmprobs}}, joins
#' sample group metadata via \code{\link{join_subcell_group}}, and
#' summarizes/plots compartment scores via \code{\link{plot_prnSubcellular}} and
#' \code{\link{plotTrend}}.
#'
#' @param id Character string; one of \code{"pep_seq"}, \code{"pep_seq_mod"},
#'   \code{"prot_acc"}, and \code{"gene"}.
#' @param species Character string specifying the species (\code{"human"},
#'   \code{"mouse"}, or \code{"rat"}) for identifying reference subcellular
#'   markers.
#' @param n_clust Integer vector giving the range of cluster numbers to
#'   evaluate. Defaults to \code{16:36}.
#' @param df_ref Optional data frame of reference subcellular markers. See the
#'   package reference documentation for expected columns.
#' @param col_ref Column name in \code{df_ref} indicating subcellular
#'   compartment classes (e.g., \code{"location"} or \code{"location_slim3"}).
#'   Determined automatically when \code{NULL}.
#' @param col_group Column name in the sample metadata defining data groups.
#' @param levels_group Character vector specifying the ordering of data groups
#'   on the X-axis in visualizations. These represent pseudo-group levels, which
#'   typically differ from experimental group levels based on sample fractions.
#' @param col_fraction Column name specifying subcellular fractions.
#' @param levels_fraction Character vector specifying the levels of subcellular
#'   fractions or compartments.
#' @param levels_ref_compartments Character vector specifying the levels of
#'   reference compartments.
#' @param col_subtype Column name defining sample subtypes.
#' @param levels_subtype Character vector specifying sample subtype levels
#'   (e.g., \code{c("Control", "Treated")}).
#' @param col_score Character string specifying the score metric; one of
#'   \code{"loc_score"} (incorporates entropy effects) or \code{"purity"} (uses
#'   pseudo-fraction purity).
#' @param type_supervision Character string specifying supervision mode:
#'   \code{"both"} for supervised and unsupervised learning, or \code{"sole"}
#'   for supervised learning only.
#' @param transfer_svm Logical; if \code{TRUE} and \code{type_supervision =
#'   "both"}, an SVM is used to assign proteins that were not classified by
#'   proteoQ top-feature labeling. Defaults to \code{FALSE}.
#' @param qt Numeric quantile threshold of protein localization scores within a
#'   leading subcellular compartment used to assess compartment specificity.
#' @param choice Unsupervised clustering method used to group supervised
#'   pseudo-fractions; one of \code{"cmeans"}, \code{"clara"}, \code{"kmeans"},
#'   \code{"pam"}, or \code{"fanny"}.
#' @param min_prob_co Minimum probability cutoff separating high- and
#'   low-probability profiles when \code{method_prob_co = "static"} and
#'   \code{type_supervision = "both"}. When \code{NA}, defaults to \code{min(2 /
#'   n_fracs, 0.5)}, where \code{n_fracs} is the number of unique experimental
#'   subcellular fractions.
#' @param method_prob_co Method for determining \code{min_prob_co} in supervised
#'   learning: \code{"static"} uses \code{min_prob_co} directly;
#'   \code{"dynamic"} infers the cutoff from the data.
#' @param threshold Numeric significance or filtering threshold passed
#'   downstream.
#' @param min_prot_n_peps Minimum integer number of detected peptides per
#'   protein required for inclusion.
#' @param ranges Named list with \code{cost} and \code{gamma} numeric vectors
#'   for grid search with an SVM radial kernel.
#' @param adjust_weights Logical; whether to adjust class weights using Bayesian
#'   priors.
#' @param dat_dir Working data directory. Defaults to \code{get_gl_dat_dir()}.
#' @param filepath Input/output directory path. Defaults to
#'   \code{file.path(dat_dir, "Protein", "Trend")}.
#' @param label_scheme Sample metadata table. Loaded via
#'   \code{load_ls_group(dat_dir)} when \code{NULL}.
#' @param col_select Optional column name in \code{label_scheme} used to filter
#'   out rows with \code{NA} values.
#' @param col_order Optional column ordering specification passed to
#'   \code{anal_prnTrend()}.
#' @param make_plot Logical; whether to generate cluster probability plots.
#' @param theme A theme for ggplot2. 
#' @param seed Integer random seed for reproducibility.
#' @param ... Additional arguments passed to internal routines (e.g.,
#'   \code{use_cache}).
#'
#' @import ggplot2 RColorBrewer
#' @example inst/extdata/examples/subcell_supervised_.R
#' @export
classify_subcellular_supervised <- function(
    id = "gene",
    species = "human",
    n_clust = 16:36,
    df_ref = NULL,
    col_ref = NULL,
    col_group = NULL,
    levels_group = NULL,
    col_fraction = NULL,
    levels_fraction = NULL,
    levels_ref_compartments = NULL,
    col_subtype = NULL,
    levels_subtype = NULL,
    col_score = c("loc_score", "purity"),
    type_supervision = c("both", "sole"),
    transfer_svm = FALSE, 
    qt = 0.75,
    choice = c("cmeans", "clara", "kmeans", "pam", "fanny"),
    min_prob_co = NA,
    method_prob_co = c("dynamic", "static"),
    threshold = 0.05,
    min_prot_n_peps = 2L,
    ranges = list(cost = c(1, 10, 50, 100), gamma = c(0.01, 0.1, 0.5, 1)),
    adjust_weights = FALSE,
    dat_dir = NULL,
    filepath = NULL,
    label_scheme = NULL,
    col_select = NULL,
    col_order = NULL,
    make_plot = FALSE,
    theme = theme_classic(base_size = 11), 
    seed = 42L,
    # use_cache = FALSE,
    ...) {
  dots <- rlang::enexprs(...)
  
  method_prob_co <- match.arg(method_prob_co)
  choice <- match.arg(choice)
  
  if (is.null(dat_dir)) dat_dir <- get_gl_dat_dir()
  if (is.null(filepath)) filepath <- file.path(dat_dir, "Protein", "Trend")
  if (is.null(label_scheme)) label_scheme <- load_ls_group(dat_dir)
  
  if (is.null(n_clust)) {
    n_clust <- 16:36
    warning(
      "The range of 'n_clust' not specified; ",
      "use n_clust = ", n_clust[[1]], ":", n_clust[[length(n_clust)]], "."
    )
  }
  
  if (!length(levels_fraction)) {
    stop("Need specification of `levels_fraction`.")
  }
  
  if (!length(levels_ref_compartments)) {
    stop("Need specification of `levels_ref_compartments`.")
  }
  
  if (qt < 0.5) {
    warning("The quantile value is ", qt, "\nConsider a value >= 0.5.")
  }
  
  col_score <- match.arg(col_score)
  is_pseudo_fraction <- !setequal(levels_fraction, levels_ref_compartments)
  
  type_supervision <- match.arg(type_supervision)
  
  check_subcell(
    levels_fraction = levels_fraction,
    levels_subtype = levels_subtype,
    col_subtype = col_subtype
  )
  
  label_scheme_sub <- if (length(col_select)) {
    label_scheme |> dplyr::filter(!is.na(.data[[col_select]]))
  } else {
    label_scheme
  }
  
  u_fracs <- unique(label_scheme[[col_fraction]])
  
  ### (1) Obtain aggregated expression data if no prior 'anal_prnTrend' execution
  use_cache <- dots[["use_cache"]]
  if (is.null(use_cache)) use_cache <- FALSE
  dots[["use_cache"]] <- NULL
  
  file_log10int <- "Protein_Intensity_summary.tsv"
  if (use_cache && !file.exists(file.path(filepath, file_log10int))) {
    use_cache <- FALSE
  }
  
  if (!use_cache) {
    anal_prnTrend(
      col_group = col_group,
      col_order = col_order,
      col_fraction = col_fraction,
      col_subtype = col_subtype,
      cluster_data = FALSE, # for an early return to skip clustering steps
      n_clust = n_clust,
      choice = choice,
      filter_by_npep = exprs(prot_n_pep >= !!min_prot_n_peps)
    )
  }
  
  ### (2) Obtain SVM classification and probability matrix (supervised)
  n_subtype <- length(col_subtype)
  no_subtype <- !n_subtype
  u_subtypes <- if (no_subtype) NULL else unique(label_scheme_sub[[col_subtype]])
  
  ans_svm <- svmSubcell(
    species = species,
    id = id,
    dat_dir = dat_dir,
    filepath = filepath,
    label_scheme_sub = label_scheme_sub,
    df_ref = df_ref,
    col_ref = col_ref,
    col_group = col_group,
    levels_group = levels_group,
    col_subtype = col_subtype,
    levels_subtype = levels_subtype,
    col_fraction = col_fraction,
    levels_fraction = levels_fraction,
    levels_ref_compartments = levels_ref_compartments,
    u_subtypes = u_subtypes,
    n_clust = n_clust,
    type_supervision = type_supervision, # Not used
    ranges = ranges,
    adjust_weights = adjust_weights,
    use_cache = use_cache,
    seed = seed
  )
  
  svm_probs <- ans_svm[["prob"]] # Table: SVM classifications and probabilities
  col_ref <- ans_svm[["col_ref"]] # Updated col_ref if it is NULL originally
  # df_exprs <- ans_svm[["expr"]] # Raw expression data by fractions
  
  if (FALSE) {
    zzz <- svm_probs[[1]] |>
      dplyr::select(dplyr::all_of(c(id, col_fraction, "purity"))) |>
      dplyr::group_by(dplyr::across(dplyr::all_of(c(id)))) |>
      dplyr::slice_max(order_by = purity, n = 1, with_ties = FALSE) |>
      dplyr::ungroup()
    table(zzz[[col_fraction]])
  }
  
  ### (3) Classify SVM probabilities (unsupervised)
  # 
  # ans_cl: list by 'sub_types'
  #  list of data frames by 'n_clust'
  # Not `mapply` since 'u_subtypes' can be NULL
  ans_cl <- vector("list", length(svm_probs))
  names(ans_cl) <- u_subtypes
  
  # Cluster ('cmeans') SVM probabilities by each sub-type
  #  ans_cl[[i]]: A list contains sub-lists by each 'n_clust'
  for (i in seq_along(svm_probs)) {
    # 'loc_score' is used, instead of 'purity', for clustering.
    # This introduces difference between max SVM probability
    #  (encoded by col_fraction) and cmeans classification
    ans_cl[[i]] <- cluster_svmprobs(
      df_prob = svm_probs[[i]],
      sub_type = u_subtypes[[i]],
      col_fraction = col_fraction,
      col_score = col_score,
      dat_dir = dat_dir,
      filepath = filepath,
      id = id,
      n_clust = n_clust,
      choice = choice,
      use_cache = use_cache,
      iter.max = 250
    )
  }
  
  ### (4) Combine data under the same n_clust across all sub_types
  sc_lookup <- label_scheme_sub |>
    dplyr::select(dplyr::all_of(c(col_group, col_fraction, col_subtype))) |>
    unique()
  
  # Join the information of group levels
  join_subcell_group(
    ans_cl = ans_cl,
    filepath = filepath,
    label_scheme_sub = label_scheme_sub,
    col_group = col_group,
    levels_group = levels_group,
    col_fraction = col_fraction,
    col_subtype = col_subtype,
    n_clust = n_clust,
    no_subtype = no_subtype,
    is_pseudo_fraction = is_pseudo_fraction
  )
  
  ### (5) Classify subcellular compartments by 75% quantile (default) statistics
  if (is.na(min_prob_co)) {
    min_prob_co <- if (length(u_fracs)) min(2 / length(u_fracs), 0.5) else 0.5
  }
  
  plot_prnSubcellular(
    col_order = "colnames", # X-axis ordered by compartment
    levels_group = levels_group,
    col_subtype = col_subtype,
    levels_subtype = levels_subtype,
    col_fraction = col_fraction,
    levels_fraction = levels_fraction,
    levels_ref_compartments = levels_ref_compartments,
    type_supervision = type_supervision,
    transfer_svm = transfer_svm, 
    # Default probability cut-off at method_prob_co = "static"
    min_prob_co = min_prob_co,
    method_prob_co = method_prob_co,
    threshold = threshold,
    qt = qt,
    ncol = 6,
    pat = "svmProb_[ONZ]_.*nclust\\d+.*\\.tsv$",
    ext = "tsv",
    data_type = "svmProb",
    limitsize = FALSE,
    make_plot = make_plot
  )
  
  ### (6) Optional: Plot clusters of SVM probabilities
  if (make_plot) {
    try(
      plotTrend(
        id = id,
        dat_dir = dat_dir,
        col_group = NULL,
        col_order = NULL,
        label_scheme_sub = NULL,
        anal_type = "svmProb",
        pat = "svmProb_[ONZ]_.*nclust\\d+\\_{0,1}.*\\.tsv$",
        ext = "tsv",
        n_clust = n_clust,
        panel_ids = NULL,
        show_panel_ids = TRUE,
        group_data_by = "ratio",
        scale_log2r = TRUE,
        complete_cases = FALSE,
        impute_na = FALSE,
        df2 = NULL,
        filepath = filepath,
        filename = "Protein_svmProb_line_Z.png",
        theme = theme,
        ncol = 6,
        ymin = 0,
        ymax = 1,
        limitsize = FALSE
      )
    )
  }
}


#' Unsupervised classification of subcellular locations.
#'
#' Runs trend analysis and clustering via \code{\link{anal_prnTrend}},
#' optionally plots trend clusters via \code{\link{plot_prnTrend}}, and
#' summarizes/plots subcellular localization scores via
#' \code{\link{plot_prnSubcellular}}. Typically used with ChESS MS data of
#' fractions \code{CP}, \code{NP}, and \code{ChA}.
#'
#' @param dat_dir Working data directory. Defaults to \code{get_gl_dat_dir()}.
#' @param filepath Input/output directory path. Defaults to
#'   \code{file.path(dat_dir, "Protein", "Trend")}.
#' @param label_scheme Sample metadata table generated from
#'   \code{\link{load_expts}}. Loaded via \code{load_ls_group(dat_dir)} when
#'   \code{NULL}.
#' @param id Character string; one of \code{"pep_seq"}, \code{"pep_seq_mod"},
#'   \code{"prot_acc"}, and \code{"gene"}.
#' @param species Character string specifying the species (\code{"human"},
#'   \code{"mouse"}, or \code{"rat"}) for identifying reference subcellular
#'   markers.
#' @param n_clust Integer vector giving the range of cluster numbers to evaluate.
#'   Defaults to \code{16:36}.
#' @param choice Unsupervised clustering method; one of \code{"cmeans"},
#'   \code{"clara"}, \code{"kmeans"}, \code{"pam"}, or \code{"fanny"}.
#' @param col_group Column name in the sample metadata defining data groups.
#' @param levels_group Character vector specifying the ordering of data groups on
#'   the X-axis in visualizations. Overrides orderings set by \code{col_order}.
#' @param col_fraction Column name specifying subcellular fractions.
#' @param levels_fraction Character vector specifying the levels of subcellular
#'   fractions or compartments.
#' @param col_subtype Column name defining sample subtypes.
#' @param levels_subtype Character vector specifying sample subtype levels,
#'   e.g., \code{c("Control", "Treated")}.
#' @param col_select Optional column name in \code{label_scheme} used to filter
#'   out rows with \code{NA} values.
#' @param col_order Optional column ordering specification passed to downstream
#'   trend and subcellular routines.
#' @param qt Numeric quantile threshold of protein localization scores within a
#'   leading subcellular compartment used to assess compartment specificity.
#' @param min_prot_n_peps Minimum integer number of detected peptides per
#'   protein required for inclusion.
#' @param make_plot Logical; whether to generate trend and probability cluster
#'   plots.
#' @param seed Integer random seed for reproducibility.
#' @param ... Additional arguments passed to internal routines.
#'
#' @import ggplot2 RColorBrewer
#' @example inst/extdata/examples/subcell_unsupervised_.R
#' @export
classify_subcellular_unsupervised <- function(
    dat_dir = NULL,
    filepath = NULL,
    label_scheme = NULL,
    id = "gene",
    species = "human",
    n_clust = 16:36,
    choice = c("cmeans", "clara", "kmeans", "pam", "fanny"),
    col_group = NULL,
    levels_group = NULL,
    col_fraction = NULL,
    levels_fraction = NULL,
    col_subtype = NULL,
    levels_subtype = NULL,
    col_select = NULL,
    col_order = NULL,
    qt = 0.75,
    min_prot_n_peps = 2L,
    make_plot = TRUE,
    seed = 42L,
    ...) {
  choice <- match.arg(choice)
  
  dots <- rlang::enexprs(...)
  
  if (is.null(dat_dir)) dat_dir <- get_gl_dat_dir()
  if (is.null(filepath)) filepath <- file.path(dat_dir, "Protein", "Trend")
  if (is.null(n_clust)) stop("Specify a range of 'n_clust'.")
  if (is.null(label_scheme)) label_scheme <- load_ls_group(dat_dir)
  
  check_subcell(
    levels_fraction = levels_fraction,
    levels_subtype = levels_subtype,
    col_subtype = col_subtype
  )
  
  label_scheme_sub <- if (length(col_select)) {
    label_scheme |> dplyr::filter(!is.na(.data[[col_select]]))
  } else {
    label_scheme
  }
  
  ### (1) Obtain aggregated expression data
  # min_prot_n_peps <- eval(min_prot_n_peps)
  anal_prnTrend(
    col_select = col_select,
    col_group = col_group,
    col_order = col_order,
    col_fraction = col_fraction,
    col_subtype = col_subtype,
    n_clust = n_clust,
    choice = choice,
    iter.max = 250,
    filter_by_npep = exprs(prot_n_pep >= !!min_prot_n_peps)
  )
  
  ### (2) Optional visualization of trend clusters
  if (make_plot) {
    try(
      plot_prnTrend(
        col_select = col_select,
        col_group = col_group,
        levels_group = levels_group,
        col_order = col_order,
        ymax = 10,
        ymin = -10,
        limitsize = FALSE,
        ncol = 4
      )
    )
  }
  
  ### (3) Classify subcellular
  plot_prnSubcellular(
    col_select = col_select,
    col_order = col_order,
    col_group = col_group,
    levels_group = levels_group,
    col_subtype = col_subtype,
    levels_subtype = levels_subtype,
    col_fraction = col_fraction,
    levels_fraction = levels_fraction,
    levels_ref_compartments = levels_fraction,
    type_supervision = "sole", # Corresponding to SVM alone or unsupervised
    qt = qt,
    ncol = 6,
    pat = "Trend_[ONZ]_.*nclust\\d+\\.txt$",
    ext = "txt",
    data_type = "Trend",
    limitsize = FALSE,
    make_plot = make_plot
  )
}


#' Check the parameters for subcellular analysis.
#'
#' Validates that subcellular fraction levels are supplied with more than one
#' level, guards against un-unquoted symbol strings passed in tidy-eval
#' contexts, and ensures \code{col_subtype} is present when
#' \code{levels_subtype} is specified.
#'
#' @param levels_fraction Character or factor vector of subcellular fraction
#'   levels, e.g., \code{c("CP", "NP", "ChA")}.
#' @param levels_subtype Optional character or factor vector of sample subtype
#'   levels, e.g., \code{c("Control", "Treated")}.
#' @param col_subtype Optional column key in metadata (e.g.,
#'   \code{expt_smry.xlsx}) defining sample subtypes such as control and
#'   treated groups.
#' @return \code{TRUE}, invisibly, if all checks pass.
check_subcell <- function(
    levels_fraction = NULL,
    levels_subtype = NULL,
    col_subtype = NULL) {
  if (!(n_levs <- length(levels_fraction))) {
    stop("'levels_fraction' cannot be empty.")
  } else if (n_levs == 1L) {
    if (identical(levels_fraction, "levels_fraction")) {
      stop(
        "Use 'levels_fraction = !!levels_fraction' ",
        "instead of 'levels_fraction = levels_fraction'."
      )
    }
    
    stop("Need more than one level for 'levels_fraction'.")
  }
  
  if ((n_subtypes <- length(levels_subtype)) == 1L) {
    if (identical(levels_subtype, "levels_subtype")) {
      stop(
        "Use 'levels_subtype = !!levels_subtype' ",
        "instead of 'levels_subtype = levels_subtype'."
      )
    }
  }
  
  if (n_subtypes && (no_subtype <- !length(col_subtype))) {
    stop("Defined 'levels_subtype' but not 'col_subtype'.")
  }
  
  invisible(TRUE)
}


#' Plot UMAP of sub-cellular scores or purity.
#'
#' Inputs are expression data of normalized intensities.
#'
#' @param df_umap A matrix or data frame of UMAP coordinates. Automatically
#'   determined when \code{NULL}.
#' @param id Identifier column name (e.g., \code{"gene"}).
#' @param species Character string specifying the species (e.g., \code{"human"},
#'   \code{"mouse"}, or \code{"rat"}).
#' @param df_ref Optional data frame of reference subcellular markers.
#'   Automatically determined when \code{NULL}.
#' @param col_ref Column key in \code{df_ref} encoding compartment classes; one
#'   of \code{"location"} or \code{"location_slim3"}.
#' @param highlight_markers Logical; whether to highlight marker proteins.
#' @param levels_ref_compartments Factor levels of reference subcellular
#'   compartments used when \code{highlight_markers = TRUE}.
#' @param colors_ref Named color vector mapping reference compartments to colors.
#' @param exclude_chess_np_mito Logical; whether to exclude mitochondrial
#'   proteins found in the \code{NP} fraction in ChESS data.
#' @param n_clust Integer vector giving the range of cluster numbers to evaluate.
#'   Defaults to \code{16:36}.
#' @param key_col Character string specifying the column key whose values are
#'   used for UMAP; one of \code{"log2FC"} or \code{"log10Int"}.
#' @param method_supervision Learning mode: \code{"unsupervised"} or
#'   \code{"supervised"}.
#'
#'   Under \code{"unsupervised"}, experimental fractions must match biological
#'   compartments (e.g., \code{CP}, \code{NP}, and \code{ChA}).
#'
#'   Under \code{"supervised"}, experimental fractions (e.g., \code{F1},
#'   \code{F2}) typically differ from biological compartments (e.g.,
#'   \code{Centrosome}, \code{ER}). However, a \code{"supervised"} workflow can
#'   still be applied when experimental fractions coincide with biological
#'   compartments.
#'
#'   This setting determines which secondary input file \code{df2} (such as
#'   \code{"Protein_Trend_Z_nclust16.txt"} or
#'   \code{"Protein_svmProb_Z_nclust16.tsv"}) is used and which column key
#'   within it encodes subcellular locations for color aesthetics.
#'
#'   Because users may exclude certain levels from UMAP visualization, a simple
#'   set-difference check may be insufficient; this is left to the user's
#'   discretion.
#' @param type_supervision Supervision type used when
#'   \code{method_supervision = "supervised"} (\code{"both"} or \code{"sole"}),
#'   used to automatically determine the column key encoding subcellular
#'   locations when needed.
#' @param col_pred Column key encoding predicted subcellular locations.
#' @param levels_pred Character vector specifying the factor levels of
#'   predictions.
#' @param show_multi_locations Logical; show multi subcellular locations or not.
#' @param col_fraction Column key in metadata for subcellular fractions.
#' @param levels_fraction Factor levels of subcellular fractions or
#'   compartments.
#' @param colors_frac Named color vector mapping subcellular fractions to
#'   colors.
#' @param col_subtype Column key in metadata for sample subtypes.
#' @param levels_subtype Factor levels of sample subtypes or treatment
#'   conditions.
#' @param col_group Column key in metadata linked to sample groups.
#' @param levels_group Factor levels of data groups.
#' @param dat_dir Working data directory. Defaults to \code{get_gl_dat_dir()}.
#' @param label_scheme Sample metadata generated from
#'   \code{\link{load_expts}}.
#' @param df2 Optional secondary input filename of classification results/
#'   probabilities; determined automatically from \code{method_supervision} when
#'   \code{NULL}.
#' @param filepath File path for inputs and outputs. Automatically determined
#'   from \code{dat_dir} when \code{NULL}.
#' @param filename Output filename.
#' @param polygons Optional list of polygon vertices defining regions in UMAP
#'   space.
#' @param exclude_inside Logical; if \code{TRUE}, exclude points inside the
#'   polygon; otherwise exclude points outside the polygon.
#' @param overwrite_umap_res Logical; whether to overwrite UMAP result files.
#' @param wrap_facets Logical; whether to wrap panels into facets.
#' @param wrap_facets_by Column name used to facet plots when
#'   \code{wrap_facets = TRUE}.
#' @param alpha Numeric transparency level in \code{[0, 1]} passed to
#'   \code{ggplot2}.
#' @param break_width Numeric axis break interval.
#' @param hide_grids Logical; whether to hide plot grid lines.
#' @param drop Logical; whether to drop unused factor levels in scales or
#'   facets.
#' @param width_combined Width of the combined plot.
#' @param height_combined Height of the combined plot.
#' @param width_sep Width of plots separated by compartments/facets.
#' @param height_sep Height of plots separated by compartments/facets.
#' @param use_cache Logical; whether to use cached UMAP results when available.
#' @param seed Integer random seed for UMAP.
#' @param ... Additional arguments passed downstream.
#'
#' @examples
#' \dontrun{
#' plot_prnSubcell_UMAP(
#'   dat_dir = dat_dir, id = "gene", species = "human",
#'   df2 = NULL, filepath = NULL, filename = NULL, ext = "pdf",
#'   wrap_facets = TRUE, seed = 123, nrow = 2, ncol = 7, width = 16, height = 6)
#' }
#' @export
plot_prnSubcell_UMAP <- function(
    df_umap = NULL,
    id = "gene",
    species = "human",
    df_ref = NULL,
    col_ref = c("location", "location_slim3"),
    highlight_markers = FALSE,
    levels_ref_compartments = NULL,
    colors_ref = NULL,
    exclude_chess_np_mito = FALSE,
    n_clust = 16:36,
    key_col = c("log2FC", "log10Int"),
    method_supervision = c("unsupervised", "supervised"),
    type_supervision = c("both", "sole"),
    col_pred = "sub_location",
    show_multi_locations= FALSE, 
    levels_pred = NULL,
    col_fraction = NULL,
    levels_fraction = NULL,
    colors_frac = NULL,
    col_subtype = NULL,
    levels_subtype = NULL,
    col_group = NULL,
    levels_group = NULL,
    dat_dir = NULL,
    label_scheme = NULL,
    df2 = NULL,
    filepath = NULL,
    filename = NULL,
    polygons = NULL,
    exclude_inside = TRUE,
    overwrite_umap_res = TRUE,
    wrap_facets = TRUE,
    wrap_facets_by = col_fraction,
    alpha = 1,
    break_width = 5,
    hide_grids = TRUE,
    drop = FALSE,
    width_combined = 5.5,
    height_combined = 4,
    width_sep = 14,
    height_sep = 6,
    use_cache = FALSE,
    seed = 42,
    ...) {
  dots <- rlang::enexprs(...)
  
  if (is.null(levels_pred)) {
    stop("Need to specify the levels of prediction via 'levels_pred'.")
  }
  
  if (!is.logical(drop) || length(drop) != 1L || is.na(drop)) {
    stop("'drop' must be TRUE or FALSE.")
  }
  
  if (!is.logical(wrap_facets) || length(wrap_facets) != 1L || is.na(wrap_facets)) {
    stop("'wrap_facets' must be TRUE or FALSE.")
  }
  
  # For better positioning of marker proteins
  dot_write_tetherome_res <- dots[["write_tetherome_res"]]
  dots[["write_tetherome_res"]] <- NULL
  
  if (!is.null(dot_write_tetherome_res) &&
      is.logical(dot_write_tetherome_res) &&
      !dot_write_tetherome_res) {
    write_tetherome_res <- FALSE
  } else {
    write_tetherome_res <- TRUE
  }
  
  ### 0. Metadata etc.
  if (is.null(dat_dir)) dat_dir <- get_gl_dat_dir()
  if (is.null(filepath)) filepath <- file.path(dat_dir, "Protein", "Trend")
  if (is.null(col_group)) col_group <- "Group"
  if (is.null(col_subtype)) col_subtype <- "Type"
  if (is.null(col_fraction)) col_fraction <- "Fraction"
  
  message("The output path: ", filepath)
  
  method_supervision <- match.arg(method_supervision)
  type_supervision <- match.arg(type_supervision)
  key_col <- match.arg(key_col)
  col_x <- col_group
  col_ref <- match.arg(col_ref)
  
  if (key_col == "log2FC") {
    file_expr <- "Protein_log2FC_summary.tsv"
    scale <- FALSE
  } else if (key_col == "log10Int") {
    file_expr <- "Protein_Intensity_summary.tsv"
    scale <- TRUE
  } else {
    stop("Unknown key_col = ", key_col)
  }
  
  if (is.null(label_scheme)) label_scheme <- load_ls_group(dat_dir = dat_dir)
  
  label_scheme_sub <- label_scheme |>
    dplyr::filter(.data[[col_subtype]] %in% levels_subtype)
  
  ### 1. Marker proteins
  df_ref <- load_ref_markers(
    df_ref = df_ref,
    col_ref = col_ref,
    species = species,
    levels_ref_compartments = levels_ref_compartments
  )
  
  # Insufficient since some levels_ref_compartments
  #  may be excluded by users for UMAP visualization
  # is_pseudo_fraction <- !setequal(levels_fraction, levels_ref_compartments)
  
  ### 2. Find input `df2` of classification probabilities
  if (is.null(df2)) {
    files_2 <- if (method_supervision == "supervised") {
      find_trend_df2(
        df2 = df2,
        n_clust = NULL,
        pat = "Protein_svmProb_Z_nclust\\d+[_]{0,1}.*\\.tsv",
        ext = "tsv",
        scale_log2r = TRUE,
        impute_na = FALSE,
        filepath = filepath
      )
    } else if (method_supervision == "unsupervised") {
      find_trend_df2(
        df2 = df2,
        n_clust = NULL,
        scale_log2r = TRUE,
        impute_na = FALSE,
        filepath = filepath
      )
    } else {
      stop("Unknown 'method_supervision'.")
    }
    
    if (!length(files_2)) {
      warning("No classification results found.")
      return(NULL)
    }
    
    file_2 <- files_2[[1]]
    rm(list = c("files_2"))
  } else {
    if (!file.exists(file.path(filepath, df2))) {
      stop("File not found", file.path(filepath, df2))
    }
    
    file_2 <- df2
  }
  
  ### 3. Load classification results (column sub_location for color aesthetics)
  # Don't filter data by is.na(sub_location) before UMAP;
  # Otherwise, it can cause too many missing values for UMAP
  #
  # Columns 'sub_location": cmeans of svmProb; 'svm': SVM classification
  df <- readr::read_tsv(file.path(filepath, file_2)) |>
    # dplyr::filter(!is.na(.data[["sub_location"]])) |>
    dplyr::left_join(df_ref, by = id)
  
  if (is.null(col_pred) || (length(col_pred) == 1L && is.na(col_pred))) {
    col_pred <- if (method_supervision == "supervised" && type_supervision == "sole") {
      "svm"
    } else {
      "sub_location"
    }
  }
  
  # Note: overrule the supplied 'col_pred = sub_location'
  df <- df |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(id, col_subtype))))
  
  if (show_multi_locations) {
    df <- df |>
      dplyr::filter(!is.na(.data[["sub_location"]]))
  } else {
    df <- df |>
      dplyr::slice_max(order_by = purity, n = 1, with_ties = FALSE)
  }
  
  df <- df |>
    dplyr::ungroup()
  
  if (method_supervision == "unsupervised") {
    if (!is.null(levels_pred)) {
      df <- df |>
        dplyr::filter(.data[[col_pred]] %in% levels_pred)
    }
    
    if (!nrow(df)) {
      stop("No values under '", col_pred, "' matches '",
           paste(levels_pred, collapse = ", "), "'.\n",
           "Probably need a different sets of 'levels_pred'.")
    }
  }
  
  cnms <- colnames(df)
  if (col_subtype %in% cnms && length(levels_subtype)) {
    local({
      u_subtypes <- unique(df[[col_subtype]])
      bads <- levels_subtype[!levels_subtype %in% u_subtypes]
      
      if (length(bads)) {
        warning(
          "The following 'levels_subtype' not found under column '",
          col_subtype, "':\n",
          paste(bads, collapse = "\n "))
        
        warning(
          "The following subtype levels were found under metadata column: '",
          col_subtype, "':\n",
          paste(u_subtypes, collapse = "\n ")
        )
      }
    })
    
    df <- df |>
      dplyr::filter(.data[[col_subtype]] %in% levels_subtype) |>
      dplyr::mutate(
        !!col_subtype :=
          factor(!!rlang::sym(col_subtype), levels = levels_subtype))
    
    if (!nrow(df)) {
      stop("No data entries available after subsetting by 'levels_subtype'.")
    }
  }
  
  # 'col_fraction' encodes pseudo fraction at method_supervision = "supervised"
  if (length(col_fraction) && length(levels_fraction)) {
    local({
      u_fracs <- unique(df[[col_fraction]])
      bads <- levels_fraction[!levels_fraction %in% u_fracs]
      
      if (length(bads)) {
        warning(
          "The following 'levels_fraction' not found under column '",
          col_fraction, "':\n",
          paste(bads, collapse = "\n "))
        
        warning(
          "The following fraction levels were found under metadata column: '",
          col_fraction, "':\n",
          paste(u_fracs, collapse = "\n ")
        )
      }
    })
    
    df <- df |>
      dplyr::filter(.data[[col_fraction]] %in% levels_fraction) |>
      dplyr::mutate(
        !!col_fraction :=
          factor(!!rlang::sym(col_fraction), levels = levels_fraction))
    
    if (!nrow(df)) {
      stop("No data entries available after subsetting by 'levels_fraction'.")
    }
  }
  
  if (col_group %in% cnms && length(levels_group)) {
    local({
      u_grps <- unique(df[[col_group]])
      bads <- levels_group[!levels_group %in% u_grps]
      
      if (length(bads)) {
        warning(
          "The following 'levels_group' not found under the column '",
          col_group, "' in '", file_2, "':\n",
          paste(bads, collapse = "\n "))
        
        warning(
          "The following group levels were found in input data: \n",
          paste(u_grps, collapse = "\n ")
        )
      }
    })
    
    df <- df |>
      dplyr::filter(.data[[col_group]] %in% levels_group) |>
      dplyr::mutate(
        !!col_group :=
          factor(!!rlang::sym(col_group), levels = levels_group))
    
    if (!nrow(df)) {
      stop("No data entries available after subsetting by 'levels_group'.")
    }
  }
  
  if (length(col_pred) && length(levels_pred)) {
    df <- df |>
      dplyr::filter(.data[[col_pred]] %in% levels_pred) |>
      dplyr::mutate(
        !!col_pred := factor(!!rlang::sym(col_pred), levels = levels_pred))
  }
  
  if (col_pred != "sub_location") {
    df <- df |>
      dplyr::mutate(sub_location = factor(sub_location, levels = levels_pred))
  }
  
  if (is.null(filename)) {
    fn_prefix <- if (method_supervision == "unsupervised") {
      paste0(tools::file_path_sans_ext(file_2), "_umap")
    } else if (method_supervision == "supervised") {
      paste0(tools::file_path_sans_ext(file_2), "_sumap")
    } else {
      stop("Unknown 'method_supervision'.")
    }
    
    fn_suffix <- "png"
    filename <- paste0(fn_prefix, ".", fn_suffix)
  } else {
    fn_prefix <- tools::file_path_sans_ext(filename)
    fn_suffix <- tools::file_ext(filename)
  }
  
  files_umap <- if (length(levels_subtype)) {
    file.path(filepath, paste0("umap_", levels_subtype, ".tsv"))
  } else {
    character(0)
  }
  ok_files_umap <- length(files_umap) > 0L && all(file.exists(files_umap))
  
  if (use_cache && !ok_files_umap) {
    use_cache <- FALSE
  }
  
  # 'bind_row' UMAP since one can always subset data by specifying 'levels_subtype'
  
  ### Obtain UMAP coordinates
  if (use_cache) {
    df_umap <- lapply(files_umap, readr::read_tsv) |>
      dplyr::bind_rows() |>
      tibble::tibble()
  } else {
    # Load expression data from disk
    if (file.exists(file.path(filepath, file_expr))) {
      dfs_expr <- sep_data_by_subtype(
        file = file_expr,
        filepath = filepath,
        id = id,
        label_scheme_sub = label_scheme_sub,
        col_group = col_group,
        col_fraction = col_fraction,
        col_subtype = col_subtype,
        levels_subtype = levels_subtype,
        scale = scale
      )
    } else {
      # Obtain expression data directly
      dfs_expr <- hmake_subcell_expr(
        df = df,
        id = id,
        key_col = key_col,
        key_group = col_group,
        label_scheme_sub = label_scheme_sub,
        col_subtype = col_subtype,
        levels_subtype = levels_subtype,
        col_fraction = col_fraction,
        levels_fraction = levels_ref_compartments,
        scale = scale
      )
    }
    
    if (!identical(names(dfs_expr), levels_subtype)) {
      stop("Developer: check for mismatches.")
    }
    
    print(
      paste("The levels of 'levels_ref_compartments': ",
            paste(levels_ref_compartments, collapse = ", "))
    )
    
    if (is.null(df_umap)) {
      df_umap <- mapply(
        smake_f10_umap,
        dfs_expr,
        levels_subtype,
        files_umap,
        MoreArgs = list(
          dat_dir = dat_dir,
          filepath = filepath,
          id = id,
          col_subtype = col_subtype,
          scale = scale,
          d = 2,
          seed = seed
        ),
        SIMPLIFY = FALSE
      ) |>
        dplyr::bind_rows()
    } else {
      df_umap <- df_umap
    }
  }
  
  ### Combine df and df_umap
  if (length(levels_subtype)) {
    df_umap <- df_umap |>
      dplyr::filter(.data[[col_subtype]] %in% levels_subtype)
  }
  
  # col_pred <- "sub_location"
  col_join <- c(id, col_pred)
  key_join <- id
  
  if (length(col_subtype)) {
    col_join <- c(col_join, col_subtype)
    key_join <- c(key_join, col_subtype)
  }
  
  # Add 'sub_location' column for color aesthetics
  df <- df_umap |>
    dplyr::left_join(df, by = key_join)
  
  # Need re-factoring since 'col_subtype' is part of the the 'key_join'
  df <- df |>
    dplyr::mutate(
      !!col_subtype :=
        factor(!!rlang::sym(col_subtype), levels = levels_subtype))
  
  if (exclude_chess_np_mito) {
    df <- local({
      rows <- (!is.na(df[["location"]])) &
        df[["location"]] == "Mitochondrion" &
        df[["sub_location"]] == "NP"
      
      readr::write_tsv(df[rows, ], file.path(filepath, "chess_np_mito.tsv"))
      
      df <- df[!rows, ]
    })
  }
  
  # 'col_fraction' encodes pseudo fractions at 'method_supervision = supervised'
  df <- df |>
    dplyr::arrange_at(c(col_group, col_fraction, col_subtype))
  
  df <- df |>
    dplyr::mutate(
      !!col_pred := as.character(!!rlang::sym(col_pred)),
      !!col_pred := dplyr::coalesce(.data[[col_pred]], "Unknown"),
      !!col_pred := factor(!!rlang::sym(col_pred), levels = levels_pred)
    ) |>
    # Can have NA with some reference levels removed by users or
    # 'id' in df_umap but not in df
    dplyr::filter(!is.na(.data[[col_pred]])) |>
    unique()
  
  n_subtypes <- length(levels_subtype)
  draw_polygon <- lapply(polygons, function(x) !is.null(x))
  
  if (length(draw_polygon)) {
    local({
      nms_polygon <- names(polygons)
      bads <- nms_polygon[!nms_polygon %in% levels_subtype]
      
      # Automatically ignored if names not matched
      if (length(bads)) {
        warning(
          "Ignore polygons not found: \n",
          paste(bads, collapse = "\n")
        )
      }
    })
  } else {
    draw_polygon <- rep_len(FALSE, n_subtypes)
    names(draw_polygon) <- levels_subtype
    draw_polygon <- draw_polygon[levels_subtype]
  }
  
  find_tethers(
    df = df,
    id = id,
    dat_dir = dat_dir,
    filepath = filepath,
    col_fraction = col_fraction,
    levels_fraction = levels_fraction,
    col_subtype = col_subtype,
    levels_subtype = levels_subtype,
    levels_ref_compartments = levels_ref_compartments,
    polygons = polygons,
    exclude_inside = exclude_inside,
    write_tetherome_res = write_tetherome_res
  )
  
  # Make plots
  df_plot <- plot_umap(
    df = df,
    polygons = polygons,
    draw_polygon = draw_polygon,
    highlight_markers = highlight_markers,
    colors_ref = colors_ref,
    id = id,
    col_pred = col_pred,
    levels_pred = levels_pred,
    col_subtype = col_subtype,
    levels_subtype = levels_subtype,
    col_ref = col_ref,
    levels_ref_compartments = levels_ref_compartments,
    col_fraction = col_fraction,
    levels_fraction = levels_fraction,
    colors_frac = colors_frac,
    exclude_inside = exclude_inside,
    # write_tetherome_res = write_tetherome_res,
    filepath = filepath,
    fn_prefix = fn_prefix,
    fn_suffix = fn_suffix,
    alpha = alpha,
    break_width = break_width,
    hide_grids = hide_grids,
    wrap_facet = wrap_facets,
    wrap_facets_by = wrap_facets_by,
    drop = drop,
    width_combined = width_combined,
    height_combined = height_combined,
    width_sep = width_sep,
    height_sep = height_sep,
    !!!dots
  )
  
  invisible(df_plot)
}


#' Helper for finding tetherome proteins.
#'
#' @inheritParams find_tethers_by_subtype
#' @param dat_dir Working data directory.
#' @param filepath Output directory path for tetherome files.
#' @param write_tetherome_res Logical; whether to write tetherome results to
#'   disk.
#' @param out_name Output filename for tetherome results.
find_tethers <- function(
    df,
    id = "gene",
    dat_dir = NULL,
    filepath = NULL,
    col_fraction = "Fraction",
    levels_fraction = NULL,
    col_subtype = "Type",
    levels_subtype = NULL,
    levels_ref_compartments = NULL,
    polygons = NULL,
    exclude_inside = TRUE,
    write_tetherome_res = TRUE,
    out_name = "marker_tetherome.tsv") {
  dfs <- split(df, df[[col_subtype]])
  dfs <- dfs[levels_subtype]
  polygons <- polygons[levels_subtype]
  
  df_tether <- vector("list", length(dfs))
  
  for (i in seq_along(dfs)) {
    df_tether[[i]] <- find_tethers_by_subtype(
      df = dfs[[i]],
      subtype = levels_subtype[[i]],
      polygons = polygons[[i]],
      id = id,
      levels_ref_compartments = levels_ref_compartments,
      col_fraction = col_fraction,
      levels_fraction = levels_fraction,
      col_subtype = col_subtype,
      levels_subtype = levels_subtype,
      exclude_inside = exclude_inside
    )
  }
  
  df_tether <- dplyr::bind_rows(df_tether)
  
  if (isTRUE(write_tetherome_res) && !all(is.na(df_tether[[id]]))) {
    out_path <- file.path(filepath, out_name)
    
    if (file.exists(out_path)) {
      out_name2 <-
        paste0("marker_tetherome_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".tsv")
      out_path2 <- file.path(filepath, out_name2)
      
      file.copy(out_path, out_path2)
    }
    
    readr::write_tsv(df_tether, out_path)
  }
}

#' Find tetherome proteins by sample subtype.
#'
#' @param df Input data frame containing UMAP coordinates, localization scores,
#'   and marker annotations.
#' @param subtype Sample subtype value corresponding to \code{df}.
#' @param polygons Named list of polygon vertices (\code{x} and \code{y}) by
#'   fraction for the given \code{subtype}.
#' @param id Identifier column name (e.g., \code{"gene"}).
#' @param levels_ref_compartments Factor levels of subcellular compartments.
#'   Set \code{levels_ref_compartments = NULL} for automatic determination.
#' @param col_fraction Column key in metadata for subcellular fractions.
#' @param levels_fraction Factor levels of subcellular fractions or
#'   compartments.
#' @param col_subtype Column key in metadata for sample subtypes.
#' @param levels_subtype Factor levels of sample subtypes.
#' @param exclude_inside Logical; if \code{TRUE}, exclude points inside the
#'   polygon; otherwise exclude points outside the polygon.
find_tethers_by_subtype <- function(
    df,
    subtype,
    polygons,
    id = "gene",
    levels_ref_compartments = NULL,
    col_fraction = "Fraction",
    levels_fraction = NULL,
    col_subtype = "Type",
    levels_subtype = NULL,
    exclude_inside = TRUE) {
  df_tether <- vector("list", length(levels_fraction))
  
  for (i in seq_along(levels_fraction)) {
    fr <- levels_fraction[[i]]
    pg <- polygons[[fr]]
    
    df <- hremove_contams(
      df = df,
      id = id,
      col_fraction = col_fraction,
      tether_fraction = fr,
      polygons = pg,
      exclude_inside = exclude_inside
    )
    
    # The results for markers, not for the whole proteome
    df_tether[[i]] <- tibble::tibble(
      !!id := attr(df, "tethers"),
      !!col_subtype := subtype,
      !!col_fraction := fr
    )
  }
  
  df_tether <- dplyr::bind_rows(df_tether)
  
  # Column not existed if all(is.null(polygons))
  ok_polygons <- !all(is.null(polygons))
  
  if (ok_polygons && id %in% colnames(df_tether)) {
    df_tether <- df_tether |>
      # NA gene if no polygon for a fraction
      # dplyr::filter(!is.na(.data[[id]])) |>
      dplyr::mutate(
        !!col_fraction :=
          factor(!!rlang::sym(col_fraction), levels = levels_fraction)
      )
  } else {
    df_tether <- dplyr::mutate(df_tether, !!id := NA_character_)
  }
  
  df_tether
}


#' Helper for plotting UMAP results.
#'
#' @param df Data frame combining UMAP coordinates, marker annotations, and
#'   classification/trend results.
#' @param draw_polygon Logical vector or list indicating whether to draw
#'   polygons per subtype.
#' @param id Identifier column name (e.g., \code{"gene"}).
#' @param col_subtype Column key of sample subtypes.
#' @param levels_subtype Factor levels of sample subtypes.
#' @param levels_ref_compartments Factor levels of subcellular compartments.
#'   Set \code{levels_ref_compartments = NULL} for automatic determination.
#' @param fn_prefix Output filename prefix.
#' @param fn_suffix Output filename suffix (e.g., \code{"png"}).
#' @param wrap_facet Logical; whether to wrap panels into facets.
#' @param ... Additional parameters for plot controls (e.g., \code{ncol},
#'   \code{nrow}, \code{size}, \code{width}, \code{height}, \code{dpi},
#'   \code{xmin}, \code{xmax}, \code{ymin}, \code{ymax}, \code{col_group},
#'   \code{dat_dir}).
#' @inheritParams plot_prnSubcell_UMAP
plot_umap <- function(
    df,
    polygons = NULL,
    draw_polygon = FALSE,
    highlight_markers = FALSE,
    id = "gene",
    col_pred = "sub_location",
    levels_pred = NULL,
    col_fraction = NULL,
    levels_fraction = NULL,
    colors_frac = NULL,
    exclude_inside = TRUE,
    col_subtype = NULL,
    levels_subtype = NULL,
    col_ref = c("location", "location_slim3"),
    levels_ref_compartments = NULL,
    colors_ref = NULL,
    filepath = NULL,
    fn_prefix = NULL,
    fn_suffix = "png",
    alpha = 1,
    drop = FALSE,
    break_width = 5,
    hide_grids = TRUE,
    wrap_facet = TRUE,
    wrap_facets_by = col_fraction,
    width_combined = 6,
    height_combined = 4,
    width_sep = 14,
    height_sep = 6,
    ...) {
  dots <- rlang::enexprs(...)
  
  col_ref <- match.arg(col_ref)
  
  if (is.null(colors_ref)) {
    colors_ref <- prep_subcell_colors(levels_ref_compartments)
  }
  
  if (is.null(colors_frac)) {
    colors_frac <- prep_subcell_colors(levels_pred)
  }
  
  col_group <- eval(dots$col_group)
  dat_dir <- eval(dots$dat_dir)
  if (is.null(col_group)) col_group <- "Group"
  if (is.null(dat_dir)) dat_dir <- get_gl_dat_dir()
  
  ncol <- eval(dots$ncol)
  nrow <- eval(dots$nrow)
  size <- eval(dots$size)
  width <- eval(dots$width)
  height <- eval(dots$height)
  dpi <- eval(dots$dpi)
  
  n_subtypes <- max(length(levels_subtype), 1L)
  
  if (is.null(nrow) && is.null(ncol)) {
    ncol <- 4L
    nrow <- ceiling(n_subtypes / ncol)
  } else if (is.null(nrow)) {
    nrow <- ceiling(n_subtypes / ncol)
  } else if (is.null(ncol)) {
    ncol <- ceiling(n_subtypes / nrow)
  }
  
  if (is.null(width)) width <- length(levels_subtype) * 8 / nrow + 2
  if (is.null(height)) height <- 8 * nrow
  if (is.null(size)) size <- 0.01
  if (is.null(alpha)) alpha <- 0.5
  if (is.null(dpi)) dpi <- 300
  
  dots$col_group <- dots$dat_dir <- NULL
  dots$ncol <- dots$nrow <- dots$width <- dots$height <- dots$size <- dots$dpi <- NULL
  
  xmin <- eval(dots$xmin)
  xmax <- eval(dots$xmax)
  ymin <- eval(dots$ymin)
  ymax <- eval(dots$ymax)
  
  if (is.null(xmin)) xmin <- -15
  if (is.null(xmax)) xmax <- 15
  if (is.null(ymin)) ymin <- -15
  if (is.null(ymax)) ymax <- 15
  
  dots$xmin <- dots$xmax <- dots$ymin <- dots$ymax <- NULL
  
  local({
    if (!is.null(polygons)) {
      vals_poly <- unlist(polygons, recursive = TRUE, use.names = FALSE)
      max_poly <- max(vals_poly, na.rm = TRUE)
      min_poly <- min(vals_poly, na.rm = TRUE)
      
      if (max_poly > xmax) {
        warning(
          "The maximum polygon value ", max_poly, 
          " is greater than xmax = ", xmax)
      }
      
      if (max_poly > ymax) {
        warning(
          "The maximum polygon value ", max_poly, 
          " is greater than ymax = ", ymax)
      }
      
      if (min_poly < xmin) {
        warning(
          "The minimum polygon value ", min_poly, 
          " is less than xmin = ", xmin)
      }
      
      if (min_poly < ymin) {
        warning(
          "The minimum polygon value ", min_poly, 
          " is less than ymin = ", ymin)
      }
    }
  })
  
  if (highlight_markers) {
    plot_sc_markers(
      polygons = polygons,
      draw_polygon = draw_polygon,
      df = df,
      id = id,
      col_x = col_group,
      col_fraction = col_fraction,
      levels_fraction = levels_fraction,
      col_subtype = col_subtype,
      levels_subtype = levels_subtype,
      col_ref = col_ref,
      levels_ref_compartments = levels_ref_compartments,
      colors_ref = colors_ref,
      dat_dir = dat_dir,
      filepath = filepath,
      fn_prefix = fn_prefix,
      fn_suffix = fn_suffix,
      alpha = alpha,
      break_width = break_width,
      hide_grids = hide_grids,
      wrap_facet = wrap_facet,
      wrap_facets_by = wrap_facets_by,
      drop = drop,
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax,
      ncol = ncol,
      nrow = nrow,
      width = width_sep,
      height = height_sep,
      dpi = dpi,
      !!!dots
    )
  } else {
    plot_sc(
      polygons = polygons,
      df = df,
      col_pred = col_pred,
      levels_pred = levels_pred,
      col_subtype = col_subtype,
      levels_subtype = levels_subtype,
      col_fraction = col_fraction,
      levels_fraction = levels_fraction,
      colors_frac = colors_frac,
      dat_dir = dat_dir,
      filepath = filepath,
      fn_prefix = fn_prefix,
      fn_suffix = fn_suffix,
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax,
      break_width = break_width,
      drop = drop,
      hide_grids = hide_grids,
      ncol = ncol,
      nrow = nrow,
      alpha = alpha,
      width_sep = width_sep,
      height_sep = height_sep,
      width_combined = width_combined,
      height = height_combined,
      dpi = dpi,
      !!!dots
    )
  }
  
  invisible(df)
}


#' Plot subcellular UMAP without highlighting markers.
#'
#' @inheritParams plot_umap
plot_sc <- function(
    polygons = NULL,
    df = NULL,
    col_pred = NULL,
    levels_pred = NULL,
    col_subtype = NULL,
    levels_subtype = NULL,
    col_fraction = NULL,
    levels_fraction = NULL,
    colors_frac = NULL,
    dat_dir = NULL,
    filepath = NULL,
    fn_prefix = NULL,
    fn_suffix = "png",
    xmin = -12,
    xmax = 12,
    ymin = -12,
    ymax = 12,
    ncol = 3,
    nrow = 1,
    break_width = 5,
    drop = TRUE,
    hide_grids = TRUE,
    alpha = 1,
    width_sep = 12,
    height_sep = 4,
    width_combined = 4,
    height_combined = 4,
    dpi = 600,
    ...) {
  dots <- rlang::enexprs(...)
  
  height <- eval(dots$height)
  if (is.null(height)) height <- height_combined
  dots$height <- NULL
  
  n_subtypes <- length(levels_subtype)
  
  df_poly <- make_polygons(
    polygons = polygons,
    levels_subtype = levels_subtype,
    levels_fraction = levels_fraction,
    col_subtype = col_subtype
  )
  
  if (nrow(df_poly)) {
    df_poly <- df_poly |>
      dplyr::rename(!!col_pred := !!rlang::sym(col_fraction))
  }
  
  p <- ggplot() +
    geom_point(
      data = df,
      aes(x = UMAP1, y = UMAP2, color = !!rlang::sym(col_pred)),
      shape = 46,
      size = 1,
      alpha = alpha
    ) +
    scale_color_manual(
      values = colors_frac,
      breaks = levels_pred,
      drop = drop
    ) +
    scale_x_continuous(
      limits = c(xmin, xmax),
      breaks = scales::breaks_width(break_width)
    ) +
    scale_y_continuous(
      limits = c(ymin, ymax),
      breaks = scales::breaks_width(break_width)
    ) +
    guides(
      color = guide_legend(
        override.aes = list(size = 3, shape = 16, alpha = 1)
      )
    ) +
    theme_bw() +
    labs(
      title = NULL,
      x = "UMAP 1",
      y = "UMAP 2",
      color = col_pred
    )
  
  if (hide_grids) {
    p <- p +
      theme(
        plot.title = element_text(face = "bold", size = 14),
        legend.title = element_blank(),
        panel.grid = element_blank()
      )
  } else {
    p <- p +
      theme(
        plot.title = element_text(face = "bold"),
        legend.title = element_blank()
      )
  }
  
  if (n_subtypes < 2L) {
    px <- p +
      facet_wrap(
        vars(!!rlang::sym(col_pred)),
        ncol = ncol,
        labeller = label_value,
        drop = drop
      )
  } else {
    px <- p +
      facet_wrap(
        vars(!!rlang::sym(col_subtype), !!rlang::sym(col_pred)),
        ncol = ncol,
        labeller = labeller(.default = label_value, .multi_line = FALSE),
        drop = drop
      )
    
    p <- p +
      facet_wrap(
        vars(!!rlang::sym(col_subtype)),
        ncol = ncol,
        labeller = label_value
      )
  }
  
  if (nrow(df_poly)) {
    px <- px +
      geom_polygon(
        data = df_poly,
        aes(
          x = x,
          y = y,
          group = !!rlang::sym(col_pred)
        ),
        alpha = 0.3,
        color = "gray",
        fill = NA,
        inherit.aes = FALSE
      )
  }
  
  ggsave(
    plot = px,
    file.path(filepath, paste0(fn_prefix, ".", fn_suffix)),
    width = width_sep,
    height = height_sep,
    dpi = dpi
  )
  
  ggsave(
    plot = p,
    file.path(filepath, paste0(fn_prefix, "_combined.", fn_suffix)),
    width = width_combined,
    height = height,
    dpi = dpi
  )
  
  invisible(df)
}


#' Build a data frame of polygon vertices for UMAP overlays.
#'
#' @param n_subtypes Optional integer number of subtypes. Defaults to
#'   \code{length(levels_subtype)} when \code{NULL}.
#' @inheritParams plot_prnSubcell_UMAP
make_polygons <- function(
    polygons = NULL,
    levels_subtype = NULL,
    n_subtypes = NULL,
    levels_fraction = NULL,
    col_subtype = NULL) {
  if (is.null(n_subtypes)) {
    n_subtypes <- length(levels_subtype)
  }
  
  df_poly <- vector("list", n_subtypes)
  names(df_poly) <- levels_subtype
  
  for (i in seq_along(levels_subtype)) {
    sub_type <- levels_subtype[[i]]
    df_poly[[i]] <- make_polygons_by_subtype(
      polygons = polygons[[sub_type]],
      levels_fraction = levels_fraction
    )
  }
  
  df_poly <- df_poly |>
    dplyr::bind_rows(.id = col_subtype)
  
  if (nrow(df_poly)) {
    df_poly <- df_poly |>
      tidyr::drop_na(x, y)
  }
  
  df_poly
}


#' Build a data frame of polygon vertices for one sample subtype.
#'
#' @param n_fracs Optional integer number of fractions. Defaults to
#'   \code{length(levels_fraction)} when \code{NULL}.
#' @inheritParams plot_prnSubcell_UMAP
make_polygons_by_subtype <- function(
    polygons = NULL,
    levels_fraction = NULL,
    n_fracs = NULL,
    col_fraction = "Fraction") {
  if (is.null(polygons)) {
    return(NULL)
  }
  
  if (is.null(n_fracs)) {
    n_fracs <- length(levels_fraction)
  }
  
  df_poly <- vector("list", n_fracs)
  names(df_poly) <- levels_fraction
  
  for (i in seq_along(levels_fraction)) {
    fr <- levels_fraction[[i]]
    pg <- polygons[[fr]]
    
    if (length(pg) > 0L && is.list(pg[[1]])) {
      df_pl <- vector("list", length(pg))
      names(df_pl) <- names(pg)
      
      for (j in seq_along(pg)) {
        p <- pg[[j]]
        
        if (length(p)) {
          stopifnot(length(p[["x"]]) == length(p[["y"]]))
        }
        
        df_pl[[j]] <- tibble::tibble(
          x = p[["x"]],
          y = p[["y"]],
          !!col_fraction := fr
        ) |>
          dplyr::mutate(panel = j)
      }
      
      df_poly[[i]] <- dplyr::bind_rows(df_pl)
    } else {
      if (length(pg)) {
        stopifnot(length(pg[["x"]]) == length(pg[["y"]]))
      }
      
      df_poly[[i]] <- tibble::tibble(
        x = pg[["x"]],
        y = pg[["y"]],
        !!col_fraction := fr
      ) |>
        dplyr::mutate(panel = 1L)
    }
  }
  
  dplyr::bind_rows(df_poly) |>
    dplyr::mutate(
      !!col_fraction :=
        factor(!!rlang::sym(col_fraction), levels = levels_fraction)
    )
}


#' Prepare subcellular color schemes.
#'
#' @param compartments Character vector of subcellular compartment names.
prep_subcell_colors <- function(compartments) {
  set1_colors <- c(
    "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3",
    "#FF7F00", "#FFFF33", "#A65628", "#F781BF"
  )
  add_colors <- c(
    "#008080", "#3A1188", "#808000", "#882255",
    "#00BFFF", "#99d8c9", "#fee6ce"
  )
  last_color <- "#999999"
  palette <- c(set1_colors, add_colors, last_color)
  
  compartments[is.na(compartments)] <- "Unknown"
  compartments <- unique(compartments)
  n_comps <- length(compartments)
  
  if (n_comps > length(palette)) {
    warning("More compartments than available colors; some colors may be NA.")
  }
  
  colors <- palette[seq_len(min(n_comps, length(palette)))]
  if (length(colors) < n_comps) {
    colors <- c(colors, rep(NA_character_, n_comps - length(colors)))
  }
  names(colors) <- compartments
  
  if ("Unknown" %in% compartments) {
    colors["Unknown"] <- last_color
  }
  
  colors
}


#' Helper for loading reference marker protein data.
#'
#' @param df_ref Optional data frame of marker proteins. Loaded automatically from
#'   package data when \code{NULL}.
#' @param col_ref Column name in \code{df_ref} encoding compartment classes; one
#'   of \code{"location"} or \code{"location_slim3"}.
#' @param species Character string specifying the species (\code{"human"},
#'   \code{"mouse"}, or \code{"rat"}).
#' @param levels_ref_compartments Optional character vector of reference
#'   compartment levels to retain and order.
#' @export
load_ref_markers <- function(
    df_ref = NULL,
    col_ref = c("location", "location_slim3"),
    species = "human",
    levels_ref_compartments = NULL) {
  abbr_species <- switch(
    species,
    human = "hs",
    mouse = "mm",
    rat = "rn",
    stop("species: ", species, " is not in one of `human`, `mouse` or `rat`.")
  )
  
  col_ref <- match.arg(col_ref)
  
  if (is.null(df_ref)) {
    db_nm <- paste0("subcell_", abbr_species)
    data(list = db_nm, package = "proteoQ", envir = environment())
    df_ref <- get(db_nm, envir = environment())
  }
  
  if (!col_ref %in% names(df_ref)) {
    stop("Column not found in reference data: ", col_ref)
  }
  
  # E.g., values may be present under "location_slim3" but NA under "location".
  df_ref <- df_ref |> dplyr::filter(!is.na(.data[[col_ref]]))
  
  ## Compile reference compartment levels
  u_ref_levs <- unique(df_ref[[col_ref]])
  
  if (is.null(levels_ref_compartments)) {
    warning("Suggest define explicitly 'levels_ref_compartments'.")
    
    levels_ref_compartments <-
      names(sort(table(df_ref[[col_ref]]), decreasing = TRUE))
  } else {
    if (any(bads <- !levels_ref_compartments %in% u_ref_levs)) {
      stop("Levels of 'levels_ref_compartments' not found in reference data: ",
           paste(levels_ref_compartments[bads], collapse = ", "))
    }
  }
  
  df_ref <- df_ref |>
    dplyr::filter(.data[[col_ref]] %in% levels_ref_compartments) |>
    dplyr::mutate(
      !!col_ref := factor(!!rlang::sym(col_ref), levels = levels_ref_compartments)
    )
  
  if (all(is.na(df_ref[[col_ref]]))) {
    warning("All NA values under '", col_ref, "': \n")
    print(head(df_ref))
  }
  
  df_ref
}


#' Update reference markers by removing tetherome entries.
#'
#' @inheritParams classify_subcellular_supervised
#'
#' @export
update_ref_markers <- function(
    id = "gene",
    species = "human",
    df_ref = NULL,
    col_ref = c("location", "location_slim3"),
    col_fraction = "Fraction",
    col_subtype = "Type",
    levels_ref_compartments = NULL,
    dat_dir = NULL,
    filepath = NULL) {
  if (is.null(dat_dir)) dat_dir <- get_gl_dat_dir()
  if (is.null(filepath)) filepath <- file.path(dat_dir, "Protein", "Trend")
  
  col_ref <- match.arg(col_ref)
  fi_tethers <- file.path(filepath, "marker_tetherome.tsv")
  
  if (!file.exists(fi_tethers)) {
    stop("File not found: ", fi_tethers)
  }
  
  df_tethers <- readr::read_tsv(fi_tethers)
  id_tethers <- paste0(df_tethers[[id]], "_", df_tethers[[col_fraction]])
  
  u_subtypes <- unique(df_tethers[[col_subtype]])
  
  if (length(u_subtypes) > 1L) {
    stop("Only one subtype at a time.")
  }
  
  df_ref <- load_ref_markers(
    df_ref = df_ref,
    col_ref = col_ref,
    species = species,
    levels_ref_compartments = levels_ref_compartments
  )
  
  ids_ref <- paste0(df_ref[[id]], "_", df_ref[[col_ref]])
  bads <- ids_ref %in% id_tethers
  
  df_ref[!bads, ]
}


#' Helper for separating expression data by sample subtype.
#'
#' @param file Optional filename of expression data located inside
#'   \code{filepath}, read when \code{df} is \code{NULL}.
#' @param df Optional data frame of expression data.
#' @param id Identifier column name (e.g., \code{"gene"}).
#' @param scale Logical; whether to row-normalize expression values by their row
#'   sums.
#' @inheritParams plot_prnSubcell_UMAP
sep_data_by_subtype <- function(
    file = NULL,
    df = NULL,
    id = "gene",
    filepath = NULL,
    label_scheme_sub,
    col_group = NULL,
    col_fraction = NULL,
    col_subtype = NULL,
    levels_subtype = NULL,
    scale = TRUE) {
  if (is.null(df)) {
    df <- readr::read_tsv(file.path(filepath, file))
  }
  
  sc_lookup <- label_scheme_sub |>
    dplyr::select(dplyr::all_of(c(col_group, col_fraction, col_subtype))) |>
    unique()
  
  nms <- colnames(df)
  
  dfs <- vector("list", length(levels_subtype))
  names(dfs) <- levels_subtype
  
  for (i in seq_along(levels_subtype)) {
    sids_sub <- sc_lookup |>
      dplyr::filter(.data[[col_subtype]] == levels_subtype[[i]]) |>
      dplyr::pull(.data[[col_group]])
    
    df_expr <- df[, nms %in% sids_sub]
    
    if (scale) {
      df_expr <- df_expr / rowSums(df_expr, na.rm = TRUE)
    }
    
    df_expr <- data.frame(df_expr, check.names = FALSE)
    rownames(df_expr) <- df[[id]]
    
    dfs[[i]] <- df_expr
  }
  
  dfs
}


#' Helper for plotting subcellular marker proteins on UMAP.
#'
#' @param polygons Optional list of polygon vertices defining regions by subtype
#'   and fraction.
#' @param draw_polygon Logical or named logical vector indicating whether to draw
#'   polygons.
#' @param df Data frame combining UMAP coordinates, marker annotations, and
#'   metadata.
#' @param id Identifier column name (e.g., \code{"gene"}).
#' @param col_x Column key for the X-axis.
#' @param col_fraction Column key in metadata for subcellular fractions.
#' @param levels_fraction Factor levels of subcellular fractions or
#'   compartments.
#' @param col_subtype Column key of sample subtypes.
#' @param levels_subtype Factor levels of sample subtypes.
#' @param col_ref Column name in reference marker data encoding compartment
#'   classes; one of \code{"location"} or \code{"location_slim3"}.
#' @param levels_ref_compartments Factor levels of subcellular compartments. Set
#'   \code{levels_ref_compartments = NULL} for automatic determination.
#' @param colors_ref Color scheme mapping reference compartments to colors.
#' @param dat_dir Working data directory. Defaults to \code{get_gl_dat_dir()}.
#' @param filepath File path for inputs and outputs. Defaults to
#'   \code{file.path(dat_dir, "Protein", "Trend")}.
#' @param fn_prefix Output filename prefix.
#' @param fn_suffix Output filename suffix (e.g., \code{"png"}).
#' @param xmin Minimum axis limit for UMAP 1.
#' @param xmax Maximum axis limit for UMAP 1.
#' @param ymin Minimum axis limit for UMAP 2.
#' @param ymax Maximum axis limit for UMAP 2.
#' @param ncol Number of facet columns.
#' @param nrow Number of facet rows.
#' @param width Plot width in inches.
#' @param height Plot height in inches.
#' @param dpi Plot resolution in dots per inch.
#' @param alpha Numeric transparency level in \code{[0, 1]} passed to
#'   \code{ggplot2}.
#' @param break_width Numeric interval for axis breaks.
#' @param hide_grids Logical; whether to hide plot grid lines.
#' @param drop Logical; whether to drop unused factor levels in scales or
#'   facets.
#' @param wrap_facet Logical; whether to wrap panels into facets.
#' @param wrap_facets_by Column name used for faceting when
#'   \code{wrap_facet = TRUE}.
#' @param ... Additional arguments passed to
#'   \code{plot_sc_markers_by_subtype()}.
plot_sc_markers <- function(
    polygons = NULL,
    draw_polygon = TRUE,
    df = NULL,
    id = "gene",
    col_x = "Group",
    col_fraction = "Fraction",
    levels_fraction = NULL,
    col_subtype = "Type",
    levels_subtype = NULL,
    col_ref = c("location", "location_slim3"),
    levels_ref_compartments = NULL,
    colors_ref = NULL,
    dat_dir = NULL,
    filepath = NULL,
    fn_prefix = NULL,
    fn_suffix = "png",
    xmin = -12,
    xmax = 12,
    ymin = -12,
    ymax = 12,
    ncol = 7L,
    nrow = 2L,
    width = 14,
    height = 3,
    dpi = 600,
    alpha = 1,
    break_width = 5L,
    hide_grids = TRUE,
    drop = FALSE,
    wrap_facet = TRUE,
    wrap_facets_by = col_fraction,
    ...) {
  if (is.null(dat_dir)) dat_dir <- get_gl_dat_dir()
  if (is.null(filepath)) filepath <- file.path(dat_dir, "Protein", "Trend")
  
  col_ref <- match.arg(col_ref)
  
  if (length(draw_polygon) == 1L && is.null(names(draw_polygon))) {
    draw_polygon <- rep_len(as.logical(draw_polygon), length(levels_subtype))
    names(draw_polygon) <- levels_subtype
  }
  
  dfs <- split(df, df[[col_subtype]])
  dfs <- dfs[levels_subtype]
  polygons <- polygons[levels_subtype]
  draw_polygon <- draw_polygon[levels_subtype]
  
  for (i in seq_along(levels_subtype)) {
    subtype <- levels_subtype[[i]]
    filename <- paste0(fn_prefix, "_", subtype, ".", fn_suffix)
    
    plot_sc_markers_by_subtype(
      df = dfs[[subtype]],
      subtype = subtype,
      polygons = polygons[[subtype]],
      draw_polygon = draw_polygon[[subtype]],
      id = id,
      col_x = col_x,
      col_fraction = col_fraction,
      levels_fraction = levels_fraction,
      col_subtype = col_subtype,
      levels_subtype = levels_subtype,
      col_ref = col_ref,
      levels_ref_compartments = levels_ref_compartments,
      colors_ref = colors_ref,
      dat_dir = dat_dir,
      filepath = filepath,
      fn_prefix = fn_prefix,
      fn_suffix = fn_suffix,
      filename = filename,
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax,
      ncol = ncol,
      nrow = nrow,
      alpha = alpha,
      drop = drop,
      width = width,
      height = height,
      dpi = dpi,
      break_width = break_width,
      hide_grids = hide_grids,
      wrap_facet = wrap_facet,
      wrap_facets_by = wrap_facets_by,
      ...
    )
  }
}


#' Plot subcellular marker proteins on UMAP for a single subtype.
#'
#' @param df Data frame combining UMAP coordinates, marker annotations, and
#'   metadata for a single subtype.
#' @param subtype Sample subtype value corresponding to \code{df}.
#' @param polygons Optional list of polygon vertices defining regions by
#'   fraction for \code{subtype}.
#' @param draw_polygon Logical; whether to draw polygon overlays.
#' @param id Identifier column name (e.g., \code{"gene"}).
#' @param col_x Column key for the X-axis.
#' @param col_fraction Column key in metadata for subcellular fractions.
#' @param levels_fraction Factor levels of subcellular fractions or
#'   compartments.
#' @param col_subtype Column key of sample subtypes.
#' @param levels_subtype Factor levels of sample subtypes.
#' @param levels_ref_compartments Factor levels of subcellular compartments. Set
#'   \code{levels_ref_compartments = NULL} for automatic determination.
#' @param colors_ref Color scheme mapping reference compartments to colors.
#' @param col_ref Column name in reference marker data encoding compartment
#'   classes; one of \code{"location"} or \code{"location_slim3"}.
#' @param dat_dir Working data directory. Defaults to \code{get_gl_dat_dir()}.
#' @param filepath File path for inputs and outputs. Defaults to
#'   \code{file.path(dat_dir, "Protein", "Trend")}.
#' @param fn_prefix Output filename prefix.
#' @param fn_suffix Output filename suffix (e.g., \code{"png"}).
#' @param filename Optional explicit output filename.
#' @param wrap_facet Logical; whether to wrap panels into facets.
#' @param wrap_facets_by Column name used for faceting when
#'   \code{wrap_facet = TRUE}.
#' @param alpha Numeric transparency level in \code{[0, 1]} passed to
#'   \code{ggplot2}.
#' @param break_width Numeric interval for axis breaks.
#' @param hide_grids Logical; whether to hide plot grid lines.
#' @param drop Logical scalar; whether to drop unused factor levels in scales
#'   or facets.
#' @param xmin Minimum axis limit for UMAP 1.
#' @param xmax Maximum axis limit for UMAP 1.
#' @param ymin Minimum axis limit for UMAP 2.
#' @param ymax Maximum axis limit for UMAP 2.
#' @param ncol Number of facet columns.
#' @param nrow Number of facet rows.
#' @param width Plot width in inches.
#' @param height Plot height in inches.
#' @param dpi Plot resolution in dots per inch.
#' @param ... Additional arguments passed downstream.
plot_sc_markers_by_subtype <- function(
    df,
    subtype,
    polygons = NULL,
    draw_polygon = TRUE,
    id = "gene",
    col_x = "Group",
    col_fraction = "Fraction",
    levels_fraction = NULL,
    col_subtype = "Type",
    levels_subtype = NULL,
    levels_ref_compartments = NULL,
    colors_ref = NULL,
    col_ref = c("location", "location_slim3"),
    dat_dir = NULL,
    filepath = NULL,
    fn_prefix = NULL,
    fn_suffix = "png",
    filename = NULL,
    wrap_facet = TRUE,
    wrap_facets_by = col_fraction,
    alpha = 1,
    break_width = 5L,
    hide_grids = TRUE,
    drop = FALSE,
    xmin = -12,
    xmax = 12,
    ymin = -12,
    ymax = 12,
    ncol = 7L,
    nrow = 2L,
    width = 14,
    height = 3,
    dpi = 600,
    ...) {
  dots <- rlang::enexprs(...)
  
  if (!is.logical(drop) || length(drop) != 1L || is.na(drop)) {
    stop("'drop' must be TRUE or FALSE.")
  }
  
  if (is.null(dat_dir)) dat_dir <- get_gl_dat_dir()
  if (is.null(filepath)) filepath <- file.path(dat_dir, "Protein", "Trend")
  
  col_ref <- match.arg(col_ref)
  draw_polygon <- isTRUE(draw_polygon)
  
  # Expression subset found with marker annotations
  df <- df |>
    dplyr::filter(!is.na(.data[[wrap_facets_by]]))
  
  df_loc <- df |>
    dplyr::filter(!is.na(.data[[col_ref]]))
  
  u_comps <- unique(df_loc[[col_ref]])
  n_comps <- length(u_comps)
  nms_ref <- names(colors_ref)
  
  if (!nrow(df_loc)) {
    warning("No reference data under column '", col_ref, "'.\n",
            "Did you just selected a wrong key of reference column?")
  }
  
  n_fracs <- length(levels_fraction)
  
  p <- ggplot() +
    geom_point(
      data = df,
      aes(x = UMAP1, y = UMAP2),
      color = "gray",
      shape = 1,
      size = 1.5,
      stroke = 0.2
    )
  
  top_layers_1 <- df_loc[[col_ref]] %in% c("Centrosome", "Chromatin")
  top_layers_2 <- df_loc[[col_ref]] %in% c("Nucleus")
  df_loc_top_1 <- df_loc[top_layers_1, ]
  df_loc_top_2 <- df_loc[top_layers_2, ]
  df_loc_others <- df_loc[!(top_layers_1 | top_layers_2), ]
  
  p <- p +
    geom_point(
      data = df_loc_others,
      aes(x = UMAP1, y = UMAP2, fill = !!rlang::sym(col_ref)),
      shape = 21,
      color = "white",
      size = 1.5,
      stroke = 0.1,
      alpha = alpha
    ) +
    geom_point(
      data = df_loc_top_2,
      aes(x = UMAP1, y = UMAP2, fill = !!rlang::sym(col_ref)),
      shape = 21,
      color = "white",
      size = 1.5,
      stroke = 0.1,
      alpha = alpha
    ) +
    geom_point(
      data = df_loc_top_1,
      aes(x = UMAP1, y = UMAP2, fill = !!rlang::sym(col_ref)),
      shape = 21,
      color = "white",
      size = 1.5,
      stroke = 0.1,
      alpha = alpha
    ) +
    scale_fill_manual(values = colors_ref, drop = drop)
  
  p <- p +
    scale_x_continuous(
      limits = c(xmin, xmax),
      breaks = scales::breaks_width(break_width)
    ) +
    scale_y_continuous(
      limits = c(ymin, ymax),
      breaks = scales::breaks_width(break_width)
    )
  
  p <- p +
    theme_minimal(base_size = 14) +
    labs(
      title = NULL,
      x = "UMAP 1",
      y = "UMAP 2"
    )
  
  if (hide_grids) {
    p <- p +
      theme(
        strip.text = element_text(
          size = 14,
          color = "black"
        ),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"),
        legend.title = element_blank()
      )
  } else {
    p <- p +
      theme(
        strip.text = element_text(
          size = 14,
          color = "black"
        ),
        plot.title = element_text(face = "bold"),
        legend.title = element_blank()
      )
  }
  
  p <- p +
    guides(fill = guide_legend(override.aes = list(size = 5, alpha = 1)))
  
  if (wrap_facet) {
    p <- p +
      facet_wrap(
        vars(!!rlang::sym(wrap_facets_by)),
        ncol = ncol,
        labeller = labeller(.default = label_value, .multi_line = FALSE),
        drop = drop
      )
  }
  
  if (draw_polygon) {
    df_poly <- make_polygons_by_subtype(
      polygons = polygons,
      levels_fraction = levels_fraction
    )
    
    if (FALSE) {
      p <- p +
        geom_polygon(
          df_poly,
          mapping = aes(x = x, y = y),
          fill = NA,
          color = "black",
          linewidth = 0.2
        )
    }
    
    p <- p +
      geom_polygon(
        data = df_poly,
        mapping = aes(x = x, y = y, group = interaction(Fraction, panel)),
        fill = NA,
        color = "black",
        linewidth = 0.2
      )
    
    # k <- 10/3; b <- -28/3; 1.5 * k + b
    if (FALSE) {
      p <- p +
        geom_segment(
          # x = -0.2, y = -10, xend = 1.5, yend = -4.333
          # x = 1.5, y = -4.333, xend = -0.2, yend = -10
          data = data.frame(
            x = poly_x_np_cha[[1]],
            y = poly_y_np_cha[[1]],
            xend = poly_x_np_cha[[2]],
            yend = poly_y_np_cha[[2]]
          ),
          aes(x = x, y = y, xend = xend, yend = yend),
          linetype = "longdash",
          color = "darkgray",
          linewidth = 0.5
        )
    }
  }
  
  if (is.null(fn_prefix) || is.null(fn_suffix)) {
    ext_out <- if (is.null(fn_suffix)) "png" else fn_suffix
    filename <- if (draw_polygon) {
      paste0("umap_markers_", subtype, "_polygon.", ext_out)
    } else {
      paste0("umap_markers_", subtype, ".", ext_out)
    }
  } else {
    filename <- paste0(fn_prefix, "_", subtype, ".", fn_suffix)
  }
  
  ggsave(
    filename = file.path(filepath, filename),
    width = width,
    height = height,
    dpi = dpi
  )
  
  p
}


#' Update subcellular protein or peptide tables by contrast.
#'
#' A contrast can be nested.
#'
#' @param contr_elements Character vector of column names or contrast elements
#'   evaluated in \code{df}.
#' @param contr_nm Character string naming the contrast used to match target
#'   columns in \code{df}.
#' @param df Data frame of subcellular protein or peptide results.
#' @param FUN Logical aggregation function (\code{\link[base]{all}} or
#'   \code{\link[base]{any}}) applied across contrast elements per row.
update_subell_by_contr <- function(
    contr_elements = NULL,
    contr_nm = NULL,
    df = NULL,
    FUN = all) {
  # No assigned subcellular locations
  nas <- local({
    dfx <- data.frame(df[, contr_elements, drop = FALSE], check.names = FALSE)
    
    vapply(seq_len(nrow(dfx)), function(i) {
      vals <- dfx[i, , drop = TRUE]
      FUN(is.na(vals) | vals == 0)
    }, logical(1L))
  })
  
  df <- local({
    cnms <- colnames(df)
    escaped_nm <- gsub("([][().^$*+?{|}])", "\\\\\\1", contr_nm)
    
    # No special characters
    cols <- grepl(paste0("\\(", escaped_nm, "\\)$"), cnms)
    
    # Contains special characters such as parentheses
    if (!any(cols)) {
      cols <- grepl(paste0("(", contr_nm, ")"), cnms, fixed = TRUE)
    }
    
    if (!any(cols)) {
      warning("Data column not found.")
      return(df)
    }
    
    dfw <- df[, cols, drop = FALSE]
    dfw[nas, ] <- NA_real_
    df[, cols] <- dfw
    
    df
  })
  
  df
}


#' Update subcellular protein or peptide tables by formula.
#'
#' There can be multiple contrasts under a formula.
#'
#' @param fml_nm Character string naming the formula (optional; included for
#'   call-site consistency).
#' @param fml Formula specification passed to \code{prepFml()}.
#' @param df Data frame of subcellular protein or peptide results.
#' @param label_scheme_sub Metadata data frame describing sample labels and
#'   subtypes.
#' @param FUN Logical aggregation function (\code{\link[base]{all}} or
#'   \code{\link[base]{any}}) passed to \code{update_subell_by_contr()}.
update_subcell_by_fml <- function(
    fml_nm = NULL,
    fml = NULL,
    df = NULL,
    label_scheme_sub = NULL,
    FUN = all) {
  fml_ops <- prepFml(formula = fml, label_scheme_sub = label_scheme_sub)
  
  # Flat
  # if ("elements" %in% names(fml_ops)) {}
  elements <- fml_ops[["elements"]]
  contr_mat <- fml_ops[["contr_mat"]]
  sub_contrs <- fml_ops[["sub_contrs"]] # NULL if no nested structure
  # label_scheme_sub_sub <- fml_ops$label_scheme_sub_sub
  
  if (FALSE && !is.null(sub_contrs)) {
    return(df)
  }
  
  contr_nms <- colnames(contr_mat)
  
  contrs_elements <- if (is.null(sub_contrs)) {
    strsplit(contr_nms, "-")
  } else {
    lapply(sub_contrs, function(x) unique(unlist(strsplit(x, "-"))))
  }
  
  for (i in seq_along(contr_nms)) {
    contr_nm <- contr_nms[[i]]
    contr_elements <- contrs_elements[[i]]
    
    df <- update_subell_by_contr(
      contr_elements = contr_elements,
      contr_nm = contr_nm,
      df = df,
      FUN = FUN
    )
  }
  
  df
}


#' Update subcellular protein or peptide tables.
#'
#' Nullify p-values for entries found but not belonging to a subcellular
#' fraction. Intensity columns matching \code{I[0-9]{3}} and log2-ratio columns
#' matching \code{[NZ]{0,1}_log2R} remain intact.
#'
#' @param data_type Character string specifying data type; one of
#'   \code{"Protein"} or \code{"Peptide"}.
#' @param df Optional data frame from \code{Protein_pVals.txt} or
#'   \code{Peptide_pVals.txt}. Read automatically when \code{NULL}.
#' @param exclude_tetherome Logical; whether to remove tetherome entries by
#'   nullifying p-values.
#' @param exclude_chess_np_mito Logical; whether to exclude CHESS NP/mito
#'   entries during subcellular annotation.
#' @param dat_dir Working data directory. Defaults to \code{get_gl_dat_dir()}.
#' @param filepath File path to the \code{Protein} or \code{Peptide} model
#'   directory. Defaults to \code{file.path(dat_dir, data_type, "Model")}.
#' @param fml_nms Optional character vector of formula names used in
#'   \code{prnSig} or \code{pepSig}.
#' @param label_scheme_sub Optional metadata data frame. Loaded via
#'   \code{load_ls_group()} when \code{NULL}.
#' @param ... Formula definitions (\code{~ ...}) and optional
#'   \code{filter_*}, \code{arrange_*}, or \code{select_*} expressions.
#' @export
update_subcell <- function(
    data_type = c("Protein", "Peptide"),
    df = NULL,
    exclude_tetherome = FALSE,
    exclude_chess_np_mito = FALSE,
    dat_dir = NULL,
    filepath = NULL,
    fml_nms = NULL,
    label_scheme_sub = NULL,
    ...) {
  data_type <- match.arg(data_type)
  filename <- paste0(data_type, "_pVals.txt")
  
  if (is.null(dat_dir)) dat_dir <- get_gl_dat_dir()
  if (is.null(filepath)) filepath <- file.path(dat_dir, data_type, "Model")
  
  group_psm_by <- tryCatch(
    match_call_arg("normPSM", "group_psm_by"),
    error = function(e) NA
  )
  
  if (is.na(group_psm_by)) {
    group_psm_by <- tryCatch(
      match_call_arg("makePepDIANN", "group_psm_by"),
      error = function(e) NA
    )
  }
  
  if (is.na(group_psm_by)) {
    group_psm_by <- "pep_seq_mod"
  }
  
  group_pep_by <- tryCatch(
    match_call_arg("normPSM", "group_pep_by"),
    error = function(e) NA
  )
  
  if (is.na(group_pep_by)) {
    group_pep_by <- tryCatch(
      match_call_arg("makePepDIANN", "group_pep_by"),
      error = function(e) NA
    )
  }
  
  if (is.na(group_pep_by)) {
    group_pep_by <- "gene"
  }
  
  if (is.null(df)) {
    df <- readr::read_tsv(file.path(filepath, filename))
  }
  
  if (is.null(label_scheme_sub)) {
    label_scheme_sub <- load_ls_group(dat_dir = dat_dir)
  }
  
  dots <- rlang::enexprs(...)
  
  dots <- concat_fml_dots(
    fmls = dots[grepl("^\\s*~", dots)],
    fml_nms = fml_nms,
    dots = dots[!grepl("^\\s*~", dots)]
  )
  
  lang_dots <- dots[unlist(lapply(dots, is.language))]
  filter_dots <- lang_dots[grepl("^filter_", names(lang_dots))]
  arrange_dots <- lang_dots[grepl("^arrange_", names(lang_dots))]
  select_dots <- lang_dots[grepl("^select_", names(lang_dots))]
  dots <- dots[!dots %in% c(filter_dots, arrange_dots, select_dots)]
  
  df <- df |>
    filters_in_call(!!!filter_dots) |>
    arrangers_in_call(!!!arrange_dots)
  
  rm(list = c("filter_dots", "arrange_dots", "select_dots"))
  
  fmls <- dots[grepl("^\\s*~", dots)]
  dots <- dots[!names(dots) %in% names(fmls)]
  
  fml_nms <- names(df) %>%
    .[grepl("pVal", .)] %>%
    gsub("(.*)\\.pVal.*", "\\1", .) %>%
    unique() %>%
    .[. %in% names(fmls)]
  
  fmls <- fmls[names(fmls) %in% fml_nms]
  fml_nms <- fml_nms[map_dbl(fml_nms, function(x) which(x == names(fmls)))]
  
  if (!length(fml_nms)) {
    stop("No formula (names) matched to those in 'pepSig' or 'prnSig'.")
  }
  
  ## Add subcellular specificity
  nms_df <- colnames(df)
  
  res_subcell <- add_subcell(
    df = df,
    dat_dir = dat_dir,
    group_pep_by = group_pep_by,
    is_subcellular = TRUE,
    exclude_tetherome = exclude_tetherome,
    exclude_chess_np_mito = exclude_chess_np_mito,
    update_trend_res = if (data_type == "Protein") TRUE else FALSE,
    scale_log2r = TRUE,
    impute_na = FALSE
  )
  df <- res_subcell[["df"]]
  col_fraction <- res_subcell[["col_fraction"]]
  col_subtype <- res_subcell[["col_subtype"]]
  col_subgroup <- res_subcell[["col_group"]]
  rm(list = "res_subcell")
  
  for (i in seq_along(fml_nms)) {
    fml_nm <- fml_nms[[i]]
    fml <- fmls[[i]]
    
    df <- update_subcell_by_fml(
      fml_nm = fml_nm,
      fml = fml,
      df = df,
      label_scheme_sub = label_scheme_sub,
      FUN = all
    )
  }
  
  df <- df[, nms_df[nms_df %in% colnames(df)]]
  
  path_out <- file.path(dat_dir, data_type, "Model", filename)
  readr::write_tsv(df, path_out)
  
  invisible(df)
}


#' Update p-values and log2-ratios by incorporating subcellular specificity.
#'
#' Nullifies statistics for protein and peptide entries that do not match
#' subcellular specificity criteria across \code{"Protein"} and
#' \code{"Peptide"} tables.
#'
#' @param exclude_tetherome Logical; if \code{TRUE}, additionally nullify
#'   statistics for tetherome entries.
#' @param exclude_chess_np_mito Logical; if \code{TRUE}, additionally nullify
#'   statistics for mitochondrial entries under an NP fraction.
#' @param ... Additional arguments passed to \code{\link{update_subcell}}.
#' @export
update_subcell_stat <- function(
    exclude_tetherome = TRUE,
    exclude_chess_np_mito = FALSE,
    ...) {
  update_subcell(
    data_type = "Protein",
    exclude_tetherome = exclude_tetherome,
    exclude_chess_np_mito = exclude_chess_np_mito,
    ...
  )
  
  update_subcell(
    data_type = "Peptide",
    exclude_tetherome = exclude_tetherome,
    exclude_chess_np_mito = exclude_chess_np_mito,
    ...
  )
}


#' Find low-fidelity entries in translocation measures.
#'
#' Identifies low-fidelity entries to exclude from translocation hits when
#' required fraction or subtype conditions lack any values greater than \code{1}.
#'
#' @param from Character string specifying the origin compartment (e.g.,
#'   \code{"CP"}).
#' @param to Character string specifying the destination compartment (e.g.,
#'   \code{"NP"}).
#' @param col_group Column key in metadata linked to sample group information.
#' @param dat_dir Working data directory. Defaults to \code{get_gl_dat_dir()}.
#' @param label_scheme_sub Metadata data frame describing sample groups,
#'   fractions, and subtypes.
#' @param col_fraction Column key in metadata for subcellular fractions.
#' @param levels_fraction Factor levels of subcellular fractions or
#'   compartments.
#' @param col_subtype Column key in metadata for sample subtypes.
#' @param levels_subtype Factor levels of sample subtypes or treatment
#'   conditions.
find_bad_transloc <- function(
    from = "CP",
    to = "NP",
    col_group = "Group",
    dat_dir = NULL,
    label_scheme_sub = NULL,
    col_fraction = "Fraction",
    levels_fraction = c("CP", "NP", "ChA"),
    col_subtype = "Type",
    levels_subtype = c("Veh", "TG")) {
  if (is.null(dat_dir)) dat_dir <- get_gl_dat_dir()
  
  dfN <- make_dfn(dat_dir = dat_dir, col_group = col_group)
  grps <- colnames(dfN)
  
  ty_1 <- levels_subtype[[1]]
  ty_2 <- levels_subtype[[2]]
  
  sc_lookup <- label_scheme_sub |>
    dplyr::select(dplyr::all_of(c(col_group, col_fraction, col_subtype))) |>
    unique() # |> dplyr::rename(Sample_ID := col_group)
  
  idx <- match(grps, sc_lookup[[col_group]])
  labels_frac <- sc_lookup[[col_fraction]][idx]
  labels_subtype <- sc_lookup[[col_subtype]][idx]
  
  # Entries in the `from` or `to` compartment with < 2 counts in all treatment conditions
  dfN_from <- dfN[, labels_frac %in% from, drop = FALSE]
  dfN_to <- dfN[, labels_frac %in% to, drop = FALSE]
  bads_from <- rowSums(dfN_from > 1, na.rm = TRUE) == 0 
  bads_to <- rowSums(dfN_to > 1, na.rm = TRUE) == 0
  
  # Entries in condition_1 or _2 with < 2 counts in both the `from` and `to` subcellular compartments
  dfN_sub_1 <- dfN[, labels_subtype %in% ty_1 & labels_frac %in% c(from, to), drop = FALSE]
  dfN_sub_2 <- dfN[, labels_subtype %in% ty_2 & labels_frac %in% c(from, to), drop = FALSE]
  bads_sub_1 <- rowSums(dfN_sub_1 > 1, na.rm = TRUE) == 0
  bads_sub_2 <- rowSums(dfN_sub_2 > 1, na.rm = TRUE) == 0
  
  bads <- bads_from | bads_to | bads_sub_1 | bads_sub_2
  
  ids_excl <- rownames(dfN)[bads]
  ids_excl
}


#' Find translocation outliers between pairs of subcellular compartments.
#'
#' Computes pairwise subtype differences in subcellular metrics (such as
#' \code{purity}, \code{loc_score}, or \code{entropy}) across compartment
#' pairs, filters low-fidelity translocation entries, flags outliers above
#' \code{transloc_co}, and writes output tables and scatter plots.
#'
#' @param from_to List of character vectors of length 2 specifying compartment
#'   pairs (\code{c(from, to)}) that define the scope of translocation.
#' @param key_col Key column for measures of translocation; one of
#'   \code{"purity"}, \code{"loc_score"}, or \code{"entropy"}.
#' @param levels_ref_compartments Factor levels of subcellular compartments.
#' @param colors Named color vector mapping compartments to colors.
#' @param color_outlier Color used to highlight outlier points.
#' @param levels_subtype Character vector of two sample subtypes or treatment
#'   conditions for pairwise comparison.
#' @param transloc_co Numeric threshold on \code{abs(delta_loc_score)} used to
#'   flag translocation outliers.
#' @param use_updated_subcell Logical; if \code{TRUE}, read cleaned subcellular
#'   metrics from \code{subcell_update}; otherwise read raw trend output.
#' @param col_select Column name in \code{label_scheme} used to filter selected
#'   samples.
#' @param col_order Column name used for ordering.
#' @param id Identifier column name (e.g., \code{"gene"}).
#' @param dat_dir Working data directory. Defaults to \code{get_gl_dat_dir()}.
#' @param filepath Output file path. Defaults to
#'   \code{file.path(dat_dir, "Protein", "Transloc")}.
#' @param scale_log2r Not used. Logical; whether to scale log2-ratio values.
#' @param impute_na Not used. Logical; whether to impute missing values.
#' @param ... Additional arguments, including plot dimensions and aesthetics
#'   (\code{ncol}, \code{nrow}, \code{size}, \code{alpha}, \code{width},
#'   \code{height}, \code{dpi}).
#'
#' @examples \donttest{
#' res <- find_from_to_transloc(
#'   from_to = list(c("CP", "NP"), c("NP", "ChA")),
#'   levels_subtype = c("Veh", "TG"), transloc_co = 0.3, width = 9, height = 3.4
#' )
#' }
#' @return Invisible data frame written to \code{corr_subcell_combined.tsv}.
#' @export
find_from_to_transloc <- function(
    from_to = list(c("CP", "NP"), c("NP", "ChA")),
    key_col = c("purity", "loc_score", "entropy"),
    levels_ref_compartments = c("CP", "NP", "ChA"),
    colors = c("CP" = "coral", "NP" = "skyblue", "ChA" = "mediumseagreen"),
    color_outlier = "red",
    levels_subtype = NULL,
    transloc_co = 0.5,
    use_updated_subcell = TRUE,
    col_select = "Select",
    col_order = "Order", # col_group = "Group",
    id = "gene",
    dat_dir = NULL,
    filepath = NULL,
    scale_log2r = TRUE,
    impute_na = FALSE,
    ...) {
  lens <- lengths(from_to)
  if (!all(lens == 2L)) {
    stop("Lengths of 'from_to' needs to be two for each pair.")
  }
  rm(list = "lens")
  
  key_col <- match.arg(key_col)
  
  if (!length(col_order)) {
    warning("'col_order' not specified; Use the default 'Order'.")
    col_order <- "Order"
  }
  
  if (!length(col_select)) {
    warning("'col_select' not specified; Use the default 'Select'.")
    col_select <- "Select"
  }
  
  dots <- rlang::enexprs(...)
  lang_dots <- dots[unlist(lapply(dots, is.language))]
  filter2_dots <- lang_dots[grepl("^filter2_", names(lang_dots))]
  arrange2_dots <- lang_dots[grepl("^arrange2_", names(lang_dots))]
  dots <- dots[!dots %in% c(filter2_dots, arrange2_dots)]
  
  if (is.null(dat_dir)) dat_dir <- get_gl_dat_dir()
  if (is.null(filepath)) filepath <- file.path(dat_dir, "Protein", "Transloc")
  if (!dir.exists(filepath)) dir.create(filepath, recursive = TRUE)
  
  label_scheme <- load_ls_group(dat_dir = dat_dir)
  
  label_scheme_sub <- label_scheme %>%
    dplyr::filter(!is.na(.data[[col_select]]))
  
  filepath_trend <- file.path(dat_dir, "Protein", "Trend")
  
  files_trend <- find_trend_df2(
    scale_log2r = scale_log2r,
    impute_na = impute_na,
    filepath = filepath_trend
  )
  
  if (!length(files_trend)) {
    stop("No trend results found.", " Run 'anal_prnTrend' first.")
  }
  
  ## Update loc_score, purity, entropy and trend results
  file_one <- files_trend[[1]]
  if (use_updated_subcell) {
    df <- readr::read_tsv(file.path(filepath_trend, "subcell_update", file_one))
  } else {
    df <- readr::read_tsv(file.path(filepath_trend, file_one))
  }
  
  ## Plots
  # Load updated loc_score, purity, entropy and trend results
  col_group <- df[["col_group"]][[1]]
  col_fraction <- df[["col_fraction"]][[1]]
  col_subtype <- df[["col_subtype"]][[1]]
  
  if (!length(levels_subtype)) {
    levels_subtype <- unique(df[[col_subtype]])
  }
  
  n_subtype <- length(levels_subtype)
  if (n_subtype != 2L) {
    stop(
      "Provide two values to 'levels_subtype' for ",
      "pairwise translocation analysis."
    )
  }
  
  cdn_x <- levels_subtype[[1]]
  cdn_y <- levels_subtype[[2]]
  
  df <- df |>
    dplyr::filter(!is.na(sub_location))
  
  df <- df |>
    dplyr::select(dplyr::all_of(c(id, key_col, col_fraction, col_subtype))) |>
    dplyr::filter(!is.na(.data[[id]])) |>
    tidyr::pivot_wider(
      id_cols = dplyr::all_of(c(id, col_fraction)),
      names_from = dplyr::all_of(col_subtype),
      values_from = dplyr::all_of(key_col)
    )
  
  df <- local({
    for (i in seq_along(levels_subtype)) {
      subtype <- levels_subtype[[i]]
      nas <- is.na(df[[subtype]])
      df[[subtype]][nas] <- 0.0
    }
    
    df
  })
  
  df <- df |>
    dplyr::mutate(
      delta_loc_score = .data[[cdn_y]] - .data[[cdn_x]],
      rdelta_loc_score = (.data[[cdn_y]] - .data[[cdn_x]]) / .data[[cdn_x]]
    ) |>
    dplyr::arrange(delta_loc_score)
  
  df <- df |>
    dplyr::mutate(
      !!col_fraction := factor(
        !!rlang::sym(col_fraction),
        levels = levels_ref_compartments
      )
    ) |>
    tidyr::drop_na(dplyr::all_of(levels_subtype))
  
  # Plot arguments
  ncol <- eval(dots$ncol)
  nrow <- eval(dots$nrow)
  size <- eval(dots$size)
  alpha <- eval(dots$alpha)
  width <- eval(dots$width)
  height <- eval(dots$height)
  dpi <- eval(dots$dpi)
  
  n_subtypes <- length(levels_subtype)
  
  if (is.null(nrow)) nrow <- 1
  if (is.null(ncol)) ncol <- 2
  if (is.null(width)) width <- n_subtypes * 8 / nrow + 2
  if (is.null(height)) height <- 8 * nrow
  if (is.null(size)) size <- 0.01
  if (is.null(alpha)) alpha <- 0.5
  if (is.null(dpi)) dpi <- 300
  
  if (is.null(ncol)) {
    if (is.null(nrow)) {
      ncol <- 4L
      nrow <- ceiling(n_subtypes / ncol)
    } else {
      ncol <- ceiling(n_subtypes / nrow)
    }
  } else {
    nrow <- ceiling(n_subtypes / ncol)
  }
  
  dots$ncol <- NULL
  dots$nrow <- NULL
  dots$width <- NULL
  dots$height <- NULL
  dots$alpha <- NULL
  dots$size <- NULL
  dots$dpi <- NULL
  
  # Visualization
  dfs <- ps <- vector("list", length(from_to))
  
  for (i in seq_along(from_to)) {
    pair <- from_to[[i]]
    from <- pair[[1]]
    to <- pair[[2]]
    
    bad_ids <- find_bad_transloc(
      from = from,
      to = to,
      col_group = col_group,
      dat_dir = dat_dir,
      label_scheme_sub = label_scheme_sub,
      col_fraction = col_fraction,
      levels_fraction = levels_ref_compartments,
      col_subtype = col_subtype,
      levels_subtype = levels_subtype
    )
    
    dfs[[i]] <- dfi <- df |>
      dplyr::filter(
        .data[[col_fraction]] %in% pair,
        !.data[[id]] %in% bad_ids
      ) |>
      dplyr::mutate(
        is_outlier = ifelse(abs(delta_loc_score) > transloc_co, TRUE, FALSE)
      )
    
    ps[[i]] <- make_transloc_scatter(
      df = dfi,
      cdn_x = cdn_x,
      cdn_y = cdn_y,
      col_fraction = col_fraction,
      color_outlier = color_outlier,
      colors = colors
    )
    
    fn_prefix <- paste0("corr_subcell_", from, "_", to)
    out_name <- file.path(filepath, paste0(fn_prefix, ".tsv"))
    readr::write_tsv(dfi, out_name)
    
    ggplot2::ggsave(
      filename = file.path(filepath, paste0(fn_prefix, ".png")),
      plot = ps[[i]],
      width = width,
      height = height,
      dpi = dpi
    )
  }
  
  df_combined <- dfs |>
    dplyr::bind_rows() |>
    unique()
  
  out_name_combined <- file.path(filepath, "corr_subcell_combined.tsv")
  readr::write_tsv(df_combined, out_name_combined)
  
  p <- make_transloc_scatter(
    df = df_combined,
    cdn_x = cdn_x,
    cdn_y = cdn_y,
    col_fraction = col_fraction,
    color_outlier = color_outlier,
    colors = colors
  )
  
  ggplot2::ggsave(
    filename = file.path(filepath, "corr_subcell_combined.png"),
    plot = p,
    width = width,
    height = height,
    dpi = dpi
  )
  
  invisible(df_combined)
}


#' Update subcellular purity, entropy, and localization scores.
#'
#' Also updates trend results under the subdirectory \code{subcell_update}.
#'
#' @param id Identifier column name (e.g., \code{"gene"}).
#' @param dat_dir Working data directory. Defaults to \code{get_gl_dat_dir()}.
#' @param filepath File path to protein \code{Trend} results. Defaults to
#'   \code{file.path(dat_dir, "Protein", "Trend")}.
#' @param files Optional character vector of filenames in \code{filepath} for
#'   protein \code{Trend} results.
#' @param col_select Not used. Column key in metadata linked to whether a
#'   sample is selected.
#' @param col_group Not used. Column key in metadata linked to sample groups.
#'   Because values can change from run to run, the active column name is read
#'   from the first entry of \code{df[["col_group"]]}.
#' @param col_order Column key in metadata linked to sample ordering.
#' @param col_fraction Column key in metadata for subcellular fractions.
#' @param col_subtype Not used. Column key in metadata for sample subtypes or
#'   treatment conditions; determined from \code{df[["col_subtype"]]}.
#' @param levels_subtype Factor or character levels of sample subtypes.
#' @param scale_log2r Not used. Logical; whether to scale log2-ratio values.
#' @param impute_na Not used. Logical; whether to impute missing values.
#' @param exclude_chess_np_mito Logical; whether to exclude mitochondrial
#'   proteins found in an NP fraction in ChESS.
#' @param ... Additional arguments passed downstream.
#' @inheritParams load_ref_markers
#'
#' @examples \donttest{
#' update_subcell_metrics(col_group = "Group", levels_subtype = c("Veh", "TG"))
#' }
#'
#' @export
update_subcell_metrics <- function(
    id = "gene",
    dat_dir = NULL,
    filepath = NULL,
    files = NULL,
    col_select = NULL,
    col_order = NULL,
    # col_group = NULL, col_fraction = NULL, col_subtype = NULL,
    levels_subtype = NULL,
    df_ref = NULL,
    exclude_chess_np_mito = FALSE,
    scale_log2r = TRUE,
    impute_na = FALSE,
    ...) {
  dots <- rlang::enexprs(...)
  lang_dots <- dots[unlist(lapply(dots, is.language))]
  filter2_dots <- lang_dots[grepl("^filter2_", names(lang_dots))]
  arrange2_dots <- lang_dots[grepl("^arrange2_", names(lang_dots))]
  dots <- dots[!dots %in% c(filter2_dots, arrange2_dots)]
  
  if (is.null(dat_dir)) dat_dir <- get_gl_dat_dir()
  if (is.null(filepath)) filepath <- file.path(dat_dir, "Protein", "Trend")
  
  if (!length(files)) {
    files <- find_trend_df2(
      scale_log2r = scale_log2r,
      impute_na = impute_na,
      filepath = filepath
    )
  }
  
  df <- readr::read_tsv(file.path(filepath, files[[1]]))
  
  if (isTRUE(exclude_chess_np_mito)) {
    df <- local({
      fi_np_mito <- file.path(filepath, "chess_np_mito.tsv")
      
      if (file.exists(fi_np_mito)) {
        df_np_mito <- readr::read_tsv(fi_np_mito)
        
        rows <- (!is.na(df[["sub_location"]])) &
          df[["sub_location"]] == "NP" &
          df[[id]] %in% df_np_mito[[id]]
        
        df <- df[!rows, , drop = FALSE]
      } else {
        if (is.null(df_ref)) {
          return(df)
        }
        
        df <- df |>
          dplyr::left_join(df_ref, by = id)
        
        rows <- (!is.na(df[["location"]])) &
          df[["location"]] == "Mitochondrion" &
          df[["sub_location"]] == "NP"
        
        # Contains additional columns of 'location' and 'location_slim3'
        df <- df[!rows, , drop = FALSE]
      }
    })
  }
  
  # Retain only proteins with subcellular assignments
  df <- df |>
    dplyr::filter(!is.na(.data[["sub_location"]]))
  
  col_group <- df[["col_group"]][[1]]
  col_fraction <- df[["col_fraction"]][[1]]
  col_subtype <- df[["col_subtype"]][[1]]
  
  if (!length(levels_subtype)) {
    levels_subtype <- unique(df[[col_subtype]])
  }
  
  if (!length(col_order)) {
    warning("'col_order' not specified; Use the default 'Order'.")
    col_order <- "Order"
  }
  
  if (!length(col_select)) {
    warning("'col_select' not specified; Use the default 'Select'.")
    col_select <- "Select"
  }
  
  label_scheme <- load_ls_group(dat_dir = dat_dir)
  
  label_scheme_sub <- label_scheme %>%
    dplyr::filter(!is.na(.data[[col_select]]))
  
  # Aggregated intensity matrix
  df_mean_int <- df[, c(id, col_group, "log10Int"), drop = FALSE] |>
    dplyr::mutate(log10Int = 10^log10Int) |>
    tidyr::pivot_wider(
      id_cols = dplyr::all_of(id),
      names_from = dplyr::all_of(col_group),
      values_from = "log10Int",
      values_fill = 1
    ) |>
    as.data.frame()
  
  rownames(df_mean_int) <- df_mean_int[[id]]
  df_mean_int[[id]] <- NULL
  
  ## Values of purity, entropy and localization score
  grps <- colnames(df_mean_int)
  
  if (!length(n_subtypes <- length(levels_subtype))) {
    levels_subtype <- "unknown"
    n_subtypes <- 1L
    col_subtype <- "sample_type_unknown"
    label_scheme_sub[[col_subtype]] <- levels_subtype
  }
  
  # Subcellular lookup
  sc_lookup <- label_scheme_sub |>
    dplyr::select(dplyr::all_of(c(col_group, col_fraction, col_subtype))) |>
    unique()
  
  purities <- vector("list", n_subtypes)
  # DON'T: names(purities) <- levels_subtype
  for (i in seq_along(levels_subtype)) {
    sids_sub <- sc_lookup |>
      dplyr::filter(.data[[col_subtype]] == levels_subtype[[i]]) |>
      dplyr::pull(.data[[col_group]])
    
    dfy <- df_mean_int[, grps %in% sids_sub, drop = FALSE]
    purities[[i]] <- dfy / rowSums(dfy, na.rm = TRUE)
  }
  rm(list = c("dfy", "sids_sub"))
  
  entropies <- lapply(purities, function(x) {
    x[x == 0] <- 1e-4
    -rowSums(x * log10(x))
  })
  
  scores_loc <- mapply(function(p, y) {
    p * (1 - y)
  }, purities, entropies, SIMPLIFY = FALSE, USE.NAMES = TRUE)
  
  scores_loc <- lapply(scores_loc, function(x) {
    x[x < 1e-3] <- 0.0
    x
  })
  
  purities <- lapply(purities, function(x) {
    x[x < 1e-3] <- 0.0
    x
  })
  
  entropies <- lapply(entropies, function(x) {
    x[x < 1e-3] <- 0.0
    x
  })
  
  purities <- do.call(cbind, purities)
  scores_loc <- do.call(cbind, scores_loc)
  entropies <- do.call(cbind, entropies)
  colnames(entropies) <- levels_subtype
  
  nans <- sapply(purities, is.nan)
  purities[nans] <- NA_real_
  purities <- round(purities, digits = 3L)
  purities <- data.frame(purities, check.names = FALSE)
  purities <- purities[, grps, drop = FALSE]
  
  nans <- sapply(scores_loc, is.nan)
  scores_loc[nans] <- NA_real_
  scores_loc <- round(scores_loc, digits = 3L)
  scores_loc <- data.frame(scores_loc, check.names = FALSE)
  scores_loc <- scores_loc[, grps, drop = FALSE]
  
  nans <- sapply(entropies, is.nan)
  entropies[nans] <- NA_real_
  entropies <- round(entropies, digits = 3L)
  entropies <- data.frame(entropies, check.names = FALSE)
  
  purities <- purities |>
    tibble::rownames_to_column(id) |>
    tidyr::pivot_longer(
      cols = -dplyr::all_of(id),
      names_to = col_group,
      values_to = "purity"
    )
  
  entropies <- entropies |>
    tibble::rownames_to_column(id) |>
    tidyr::pivot_longer(
      cols = -dplyr::all_of(id),
      names_to = col_subtype,
      values_to = "entropy"
    )
  
  scores_loc <- scores_loc |>
    tibble::rownames_to_column(id) |>
    tidyr::pivot_longer(
      cols = -dplyr::all_of(id),
      names_to = col_group,
      values_to = "loc_score"
    )
  
  ## Update purity, loc_score etc. in trend results
  filepath_updated <- file.path(filepath, "subcell_update")
  dir.create(filepath_updated, recursive = TRUE, showWarnings = FALSE)
  
  for (i in seq_along(files)) {
    fni <- files[[i]]
    dfi <- readr::read_tsv(file.path(filepath, fni))
    
    dfx <- list(
      dplyr::select(dfi, -tidyselect::any_of(c("purity", "entropy", "loc_score"))),
      purities,
      scores_loc
    ) |>
      purrr::reduce(dplyr::left_join, by = c(id, col_group)) |>
      dplyr::left_join(entropies, by = c(id, col_subtype))
    
    dfi <- dfx[, colnames(dfi)[colnames(dfi) %in% colnames(dfx)], drop = FALSE]
    readr::write_tsv(dfi, file.path(filepath_updated, fni))
  }
  
  invisible(
    list(
      purity = purities,
      entropy = entropies,
      score_loc = scores_loc,
      sc_lookup = sc_lookup,
      col_fraction = col_fraction,
      col_subtype = col_subtype
    )
  )
}


#' Helper for making translocation scatter plots.
#'
#' @param df Data frame containing pairwise condition values, fraction
#'   annotations, outlier flags, and gene identifiers.
#' @param cdn_x Column name mapped to the X-axis condition.
#' @param cdn_y Column name mapped to the Y-axis condition.
#' @param col_fraction Column key in metadata linked to sample subcellular
#'   fractions.
#' @param color_outlier Color used for outlier points.
#' @param colors Named color vector mapping subcellular fractions to colors.
make_transloc_scatter <- function(
    df,
    cdn_x,
    cdn_y,
    col_fraction,
    color_outlier,
    colors) {
  df_outliers <- dplyr::filter(df, .data[["is_outlier"]])
  
  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = .data[[cdn_x]],
      y = .data[[cdn_y]],
      color = !!rlang::sym(col_fraction)
    )
  ) +
    ggplot2::geom_point(size = 0.8, alpha = 0.4) +
    ggplot2::geom_point(
      data = df_outliers,
      color = color_outlier,
      size = 1.5,
      alpha = 0.5
    ) +
    ggrepel::geom_text_repel(
      data = df_outliers,
      ggplot2::aes(label = .data[["gene"]]),
      color = "black",
      size = 1.8,
      max.overlaps = 15,
      segment.size = 0.1,
      segment.color = "grey30",
      show.legend = FALSE
    ) +
    # scale_color_brewer(palette = "Set2") +
    ggplot2::scale_color_manual(values = colors) +
    ggplot2::scale_y_continuous(
      labels = scales::label_number(accuracy = 0.1),
      breaks = scales::breaks_width(0.4)
    ) +
    ggplot2::scale_x_continuous(
      labels = scales::label_number(accuracy = 0.1),
      breaks = scales::breaks_width(0.4)
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text = ggplot2::element_text(size = 12),
      axis.title = ggplot2::element_text(size = 14),
      panel.grid = ggplot2::element_blank(),
      # legend.text = element_blank(),
      # legend.title = element_blank(),
      legend.position = "none"
    )
  
  p <- p +
    ggplot2::facet_wrap(
      ggplot2::vars(!!rlang::sym(col_fraction)),
      ncol = 3,
      labeller = ggplot2::label_value,
      drop = FALSE
    )
  
  p
}


#' Update protein tables such as \code{Protein.txt} by subcellular locations.
#'
#' Not used.
#'
#' @param id Protein identifier column name (e.g., \code{"gene"}).
#' @param dat_dir Working data directory. Defaults to \code{get_gl_dat_dir()}.
#' @param filepath File path to trend data. Defaults to
#'   \code{file.path(dat_dir, "Protein", "trend")}.
#' @param scale_log2r Not used. Logical; whether to scale log2-ratio values.
#' @param impute_na Not used. Logical; whether to impute missing values.
#' @param ... Additional parameters captured via \code{rlang::enexprs(...)}.
update_subcellular <- function(
    id = "gene",
    dat_dir = NULL,
    filepath = NULL,
    scale_log2r = TRUE,
    impute_na = FALSE,
    ...) {
  if (is.null(dat_dir)) {
    dat_dir <- get_gl_dat_dir()
  }
  
  if (is.null(filepath)) {
    filepath <- file.path(dat_dir, "Protein", "trend")
  }
  
  dots <- rlang::enexprs(...)
  label_scheme_sub <- load_ls_group(dat_dir = dat_dir)
  
  ## Find input `df2`
  df2 <- find_trend_df2(
    df2 = NULL,
    n_clust = NULL,
    scale_log2r = scale_log2r,
    impute_na = impute_na,
    filepath = filepath
  )
  
  if (!length(df2)) {
    stop("No trend results found.", " Run 'anal_prnTrend' first.")
  }
  
  df_trend <- readr::read_tsv(file.path(filepath, df2[[1]]))
  col_fraction <- df_trend[["col_fraction"]][[1]]
  col_subtype <- df_trend[["col_subtype"]][[1]]
  df_trend <- df_trend[, c(id, "loc_score", "sub_location", col_subtype), drop = FALSE]
  
  hupdate_subcellular(
    df_trend = df_trend,
    dat_dir = dat_dir,
    id = id,
    label_scheme_sub = label_scheme_sub,
    col_fraction = col_fraction,
    col_subtype = col_subtype
  )
}


#' Update subcellular protein and peptide tables.
#'
#' Not used.
#'
#' @param df_trend Data frame of trend results.
#' @param dat_dir Working data directory.
#' @param id Identifier column name (e.g., \code{"gene"}).
#' @param label_scheme_sub Metadata data frame describing samples, fractions,
#'   and subtypes.
#' @param col_fraction Column key in metadata linking to subcellular fraction
#'   values.
#' @param col_subtype Column key in metadata linking to sample subtypes.
hupdate_subcellular <- function(
    df_trend,
    dat_dir,
    id = "gene",
    label_scheme_sub = NULL,
    col_fraction = NULL,
    col_subtype = NULL) {
  df_prn <- readr::read_tsv(file.path(dat_dir, "Protein", "Protein.txt"))
  df_pep <- readr::read_tsv(file.path(dat_dir, "Peptide", "Peptide.txt"))
  dfp_prn <- readr::read_tsv(file.path(dat_dir, "Protein", "Model", "Protein_pVals.txt"))
  dfp_pep <- readr::read_tsv(file.path(dat_dir, "Peptide", "Model", "Peptide_pVals.txt"))
  
  metas <- split(
    label_scheme_sub,
    label_scheme_sub[, c(col_fraction, col_subtype), drop = FALSE]
  )
  
  for (i in seq_along(metas)) {
    meta <- metas[[i]]
    
    gns <- df_trend |>
      dplyr::filter(
        sub_location == meta[[col_fraction]][[1]],
        !!rlang::sym(col_subtype) == meta[[col_subtype]][[1]]
      ) |>
      dplyr::pull(.data[[id]])
    
    pats <- paste0("\\(", meta[["Sample_ID"]], "\\)$")
    
    cols_prn <- grepl(paste0(pats, collapse = "|"), colnames(df_prn))
    cols_pep <- grepl(paste0(pats, collapse = "|"), colnames(df_pep))
    rows_prn <- !df_prn[[id]] %in% gns
    rows_pep <- !df_pep[[id]] %in% gns
    
    df_prn[rows_prn, cols_prn] <- NA_real_
    df_pep[rows_pep, cols_pep] <- NA_real_
    
    cols_prnp <- grepl(paste0(pats, collapse = "|"), colnames(dfp_prn))
    cols_pepp <- grepl(paste0(pats, collapse = "|"), colnames(dfp_pep))
    rows_prnp <- !dfp_prn[[id]] %in% gns
    rows_pepp <- !dfp_pep[[id]] %in% gns
    
    dfp_prn[rows_prnp, cols_prnp] <- NA_real_
    dfp_pep[rows_pepp, cols_pepp] <- NA_real_
  }
  
  readr::write_tsv(df_prn, file.path(dat_dir, "Protein", "Protein_subcell.txt"))
  readr::write_tsv(df_pep, file.path(dat_dir, "Peptide", "Peptide_subcell.txt"))
  readr::write_tsv(dfp_prn, file.path(dat_dir, "Protein", "Model", "Protein_pVals_subcell.txt"))
  readr::write_tsv(dfp_pep, file.path(dat_dir, "Peptide", "Model", "Peptide_pVals_subcell.txt"))
  
  invisible(df_prn)
}


#' Helper to remove tethered mitochondrial and ER proteins.
#'
#' Filters or annotates contaminant entries within \code{tether_fraction} using
#' one or more polygon boundaries and attaches the resulting tether IDs as an
#' attribute.
#'
#' @param polygons Polygon vertex specification (either a list with \code{x} and
#'   \code{y} elements or a list of such polygon lists).
#' @param exclude_inside Logical; if \code{TRUE}, exclude points inside the
#'   polygon defined by \code{poly_x} and \code{poly_y}. Otherwise, exclude
#'   points outside of the polygon.
#' @param df Data frame of protein or subcellular observations.
#' @param id Identifier column name (e.g., \code{"gene"}).
#' @param col_fraction Column key in \code{df} for subcellular fractions.
#' @param tether_fraction Fraction value where tetherome entries are evaluated.
hremove_contams <- function(
    polygons = NULL,
    exclude_inside = TRUE,
    df,
    id = "gene",
    col_fraction = "Fraction",
    tether_fraction = "NP") {
  rows <- !is.na(df[[col_fraction]]) & df[[col_fraction]] == tether_fraction
  
  if (is.list(polygons[[1]])) {
    # Nested list
    dfx <- tethers <- vector("list", length(polygons))
    
    for (i in seq_along(polygons)) {
      pg <- polygons[[i]]
      
      dfx[[i]] <- remove_contams(
        poly_x = pg[["x"]],
        poly_y = pg[["y"]],
        exclude_inside = exclude_inside,
        df[rows, , drop = FALSE],
        id = id
      )
      
      tethers[[i]] <- attr(dfx[[i]], "tethers")
    }
    
    ids <- c(dfx[[1]][[id]], tethers[[1]])
    
    if (exclude_inside) {
      oks <- lapply(dfx, `[[`, id) |>
        purrr::reduce(intersect)
      dfx <- dfx[[1]] |>
        dplyr::filter(.data[[id]] %in% oks)
      tethers <- ids[!ids %in% dfx[[id]]]
    } else {
      oks <- lapply(dfx, `[[`, id) |>
        purrr::reduce(union)
      tethers <- ids[!ids %in% oks]
      dfx <- dplyr::bind_rows(dfx)
    }
    
    # rm(list = c("ids", "oks"))
  } else {
    dfx <- remove_contams(
      poly_x = polygons[["x"]],
      poly_y = polygons[["y"]],
      exclude_inside = exclude_inside,
      df[rows, , drop = FALSE],
      id = id
    )
    
    tethers <- attr(dfx, "tethers")
  }
  
  df <- dplyr::bind_rows(df[!rows, , drop = FALSE], dfx)
  attr(df, "tethers") <- tethers
  
  df
}


#' Remove tethered mitochondrial, ER proteins.
#'
#' @param df A data frame.
#' @param An identifiers.
#' @param poly_x The vertices of X coordinates of a polygon.
#' @param poly_x The vertices of Y coordinates of a polygon.
#' @inheritParams hremove_contams
remove_contams <- function (
    poly_x = NULL, poly_y = NULL, exclude_inside = TRUE, df, id = "gene")
{
  if (is.null(poly_x) || is.null(poly_y)) {
    return(df)
  }
  
  inside_status <- in_polygon(df[["UMAP1"]], df[["UMAP2"]], poly_x, poly_y)
  
  ids_inside  <- unique(df[[id]][inside_status > 0])
  ids_outside <- unique(df[[id]][inside_status <= 0])
  
  rows <- df[[id]] %in% ids_inside
  
  df_inside  <- df[rows, ]
  df_outside <- df[!rows, ]
  
  if (exclude_inside) {
    res <- df_outside
    attr(res, "tethers") <- ids_inside
  } else {
    res <- df_inside
    attr(res, "tethers") <- ids_outside
  }
  
  res
}


#' Find points inside a polygon.
#'
#' Tests whether 2D points fall inside a closed polygon using the ray-casting
#' (even-odd) algorithm.
#'
#' @param px Numeric vector of X coordinates for query points.
#' @param py Numeric vector of Y coordinates for query points.
#' @param poly_x Numeric vector of X coordinates defining the polygon vertices.
#' @param poly_y Numeric vector of Y coordinates defining the polygon vertices.
#' @return Logical vector of the same length as \code{px} indicating whether each
#'   point lies inside the polygon.
in_polygon <- function(px, py, poly_x, poly_y) {
  n <- length(poly_x)
  inside <- logical(length(px))
  
  if (!length(px) || n < 3L || length(poly_y) != n) {
    return(inside)
  }
  
  for (i in seq_along(px)) {
    x <- px[i]
    y <- py[i]
    c <- FALSE
    
    j <- n
    for (k in seq_len(n)) {
      xi <- poly_x[k]
      yi <- poly_y[k]
      xj <- poly_x[j]
      yj <- poly_y[j]
      
      if (((yi > y) != (yj > y)) &&
          (x < (xj - xi) * (y - yi) / (yj - yi) + xi)) {
        c <- !c
      }
      j <- k
    }
    inside[i] <- c
  }
  
  inside
}


