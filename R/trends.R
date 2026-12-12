#' Checks Ellipsis Arguments for Trend Clustering
#'
#' Stops with an informative error if `...` supplies arguments that are
#' disallowed or superseded for the selected clustering `choice` in
#' [anal_prnTrend()].
#'
#' @param choice Character scalar specifying the clustering method (`"cmeans"`,
#'   `"clara"`, `"kmeans"`, `"pam"`, or `"fanny"`).
#' @param ... Additional arguments passed to [anal_prnTrend()].
#'
#' @return Called for its side effect of validating `...`; returns `NULL`
#'   invisibly if valid.
checkdots_analTrend <- function(choice, ...) {
  dots <- rlang::enexprs(...)
  dot_names <- names(dots)
  
  if (length(dot_names) == 0L) {
    return(invisible(NULL))
  }
  
  msg_auto <- "determined automatically."
  msg_n_clust <- "replaced with `n_clust`."
  
  if (choice %in% c("cmeans", "kmeans")) {
    blocked_args <- c("x", "centers")
    blocked_msgs <- c(msg_auto, msg_n_clust)
  } else if (choice %in% c("clara", "pam", "fanny")) {
    blocked_args <- c("x", "k")
    blocked_msgs <- c(msg_auto, msg_n_clust)
  } else {
    return(invisible(NULL))
  }
  
  purrr::walk2(
    blocked_args,
    blocked_msgs,
    function(arg_name, reason_msg) {
      if (arg_name %in% dot_names) {
        stop("`", arg_name, "` ", reason_msg, call. = FALSE)
      }
    }
  )
  
  invisible(NULL)
}


#' Compiles Clustering Arguments for Trend Analysis
#'
#' Filters, normalizes, and supplies default arguments for unsupervised
#' clustering methods (`cmeans`, `kmeans`, `clara`, `pam`, and `fanny`) used
#' in [anal_prnTrend()].
#'
#' @param dots Named list of unevaluated expressions captured from `...` via
#'   [rlang::enexprs()].
#' @param choice Character scalar specifying the clustering algorithm (`"cmeans"`,
#'   `"kmeans"`, `"clara"`, `"pam"`, or `"fanny"`). Default is `"cmeans"`.
#' @param n_clust Integer or numeric cluster count. Default is `5L`.
#' @param df_mean_log2r Data frame or matrix of mean `log2Ratio` values used to
#'   compute the default fuzzifier `m` for `cmeans` when `m` is omitted.
#'
#' @return A named list with elements `dots` (filtered and updated argument
#'   expressions/values) and `n_clust` (resolved cluster count).
find_trend_m <- function(
    dots,
    choice = "cmeans",
    n_clust = 5L,
    df_mean_log2r) {
  to_string_arg <- function(val) {
    if (is.character(val) && length(val) == 1L) {
      return(val)
    }
    rlang::as_string(val)
  }
  
  replace_n_clust_arg <- function(dots_list, arg_name, current_n_clust) {
    if (!is.null(dots_list[[arg_name]])) {
      updated_n <- rlang::eval_tidy(dots_list[[arg_name]])
      dots_list[[arg_name]] <- NULL
      warning("Replace the value of `n_clust` with `", arg_name, "`.", call. = FALSE)
      current_n_clust <- updated_n
    }
    list(dots = dots_list, n_clust = current_n_clust)
  }
  
  if (identical(choice, "cmeans")) {
    res <- replace_n_clust_arg(dots, "centers", n_clust)
    dots <- res$dots
    n_clust <- res$n_clust
    
    allowed <- c(
      "iter.max", "verbose", "dist", "method", "m",
      "rate.par", "weights", "control"
    )
    dots <- dots[names(dots) %in% allowed]
    
    str_cols <- intersect(c("dist", "method"), names(dots))
    if (length(str_cols) > 0L) {
      dots[str_cols] <- lapply(dots[str_cols], to_string_arg)
    }
    
    if (is.null(dots[["m"]])) {
      n_obs <- nrow(df_mean_log2r)
      n_dim <- ncol(df_mean_log2r)
      m_val <- 1 + (1418 / n_obs + 22.05) * n_dim^(-2) +
        (12.33 / n_obs + 0.243) * n_dim^(-0.0406 * log(n_obs) - 0.1134)
      message("Set `m` to ", round(m_val, digits = 2L), ".")
      dots[["m"]] <- m_val
    }
  } else if (identical(choice, "kmeans")) {
    res <- replace_n_clust_arg(dots, "centers", n_clust)
    dots <- res$dots
    n_clust <- res$n_clust
    
    allowed <- c("iter.max", "nstart", "algorithm", "trace")
    dots <- dots[names(dots) %in% allowed]
    
    str_cols <- intersect("algorithm", names(dots))
    if (length(str_cols) > 0L) {
      dots[str_cols] <- lapply(dots[str_cols], to_string_arg)
    }
    
    if (is.null(dots[["nstart"]])) {
      dots[["nstart"]] <- 20L
      message("Set `nstart` to 20.")
    }
  } else if (identical(choice, "clara")) {
    res <- replace_n_clust_arg(dots, "k", n_clust)
    dots <- res$dots
    n_clust <- res$n_clust
    
    allowed <- c(
      "metric", "stand", "samples", "sampsize", "trace",
      "medoids.x", "keep.data", "rngR", "pamLike", "correct.d"
    )
    dots <- dots[names(dots) %in% allowed]
    
    str_cols <- intersect("metric", names(dots))
    if (length(str_cols) > 0L) {
      dots[str_cols] <- lapply(dots[str_cols], to_string_arg)
    }
    
    if (is.null(dots[["samples"]])) {
      dots[["samples"]] <- 50L
      message("Set `samples` to 50.")
    }
  } else if (identical(choice, "pam")) {
    res <- replace_n_clust_arg(dots, "k", n_clust)
    dots <- res$dots
    n_clust <- res$n_clust
    
    allowed <- c(
      "diss", "metric", "medoids", "stand", "cluster.only",
      "do.swap", "keep.diss", "keep.data", "pamonce", "trace.lev"
    )
    dots <- dots[names(dots) %in% allowed]
    
    str_cols <- intersect("metric", names(dots))
    if (length(str_cols) > 0L) {
      dots[str_cols] <- lapply(dots[str_cols], to_string_arg)
    }
  } else if (identical(choice, "fanny")) {
    res <- replace_n_clust_arg(dots, "k", n_clust)
    dots <- res$dots
    n_clust <- res$n_clust
    
    allowed <- c(
      "diss", "memb.exp", "metric", "stand", "iniMem.p",
      "cluster.only", "keep.diss", "keep.data", "maxit", "tol", "trace.lev"
    )
    dots <- dots[names(dots) %in% allowed]
    
    str_cols <- intersect("metric", names(dots))
    if (length(str_cols) > 0L) {
      dots[str_cols] <- lapply(dots[str_cols], to_string_arg)
    }
    
    if (is.null(dots[["maxit"]])) {
      dots[["maxit"]] <- 50L
      message("Set `maxit` to 50.")
    }
  } else {
    stop("Unknown `choice = ", choice, "`.", call. = FALSE)
  }
  
  list(dots = dots, n_clust = n_clust)
}


#' Builds Cluster Assignments for Trend Analysis
#'
#' Runs the selected clustering algorithm (`cmeans`, `kmeans`, `clara`, `pam`,
#' or `fanny`) on `df_mean_log2r` and returns a data frame mapping each row
#' identifier to its assigned cluster.
#'
#' @param n_clust Integer or numeric cluster count. If `NULL`, extracted from
#'   `fn` using the `_nclust<digits>` pattern.
#' @param fn Character scalar filename or prefix containing `_nclust<digits>`
#'   when `n_clust` is `NULL`.
#' @param df_mean_log2r Data frame or matrix of mean `log2Ratio` values with
#'   row names corresponding to feature identifiers.
#' @param choice Character scalar specifying the clustering method (`"cmeans"`,
#'   `"kmeans"`, `"clara"`, `"pam"`, or `"fanny"`). Default is `"cmeans"`.
#' @param dots Optional named list of additional arguments passed to the
#'   underlying clustering function.
#' @param id Character scalar naming the output identifier column. Default is
#'   `"gene"`.
#' @param ext Character scalar specifying the output file extension. Default is
#'   `"txt"`.
#'
#' @return A data frame with identifier column `id` and a `cluster` column.
makeTrendRes <- function(
    n_clust = NULL,
    fn = NULL,
    df_mean_log2r = NULL,
    choice = "cmeans",
    dots = NULL,
    id = "gene",
    ext = "txt") {
  if (is.null(n_clust)) {
    if (is.null(fn)) {
      stop("Both 'n_clust' and 'fn' are NULL.", call. = FALSE)
    }
    
    parsed_n <- sub("^.*_nclust([0-9]+).*", "\\1", fn)
    if (identical(parsed_n, fn) || !nzchar(parsed_n)) {
      stop("Could not extract 'n_clust' from 'fn': '", fn, "'.", call. = FALSE)
    }
    
    n_clust <- as.integer(parsed_n)
  }
  
  x_mat <- as.matrix(df_mean_log2r)
  
  if (choice %in% c("cmeans", "kmeans")) {
    args <- c(list(x = x_mat, centers = n_clust), dots)
  } else if (choice %in% c("clara", "pam", "fanny")) {
    args <- c(list(x = x_mat, k = n_clust), dots)
  } else {
    stop("Unknown `choice` ", choice, ".", call. = FALSE)
  }
  
  if (identical(choice, "cmeans")) {
    # Suppress partial argument match warning on 'length' vs 'length.out' inside cmeans
    cl <- suppressWarnings(do.call(e1071::cmeans, args))
  } else if (identical(choice, "kmeans")) {
    cl <- do.call(stats::kmeans, args)
  } else if (choice %in% c("clara", "pam", "fanny")) {
    cl_fn <- switch(
      choice,
      clara = cluster::clara,
      pam   = cluster::pam,
      fanny = cluster::fanny
    )
    cl <- do.call(cl_fn, args)
    names(cl)[names(cl) == "clustering"] <- "cluster"
  }
  
  res_cl <- data.frame(cluster = cl[["cluster"]], stringsAsFactors = FALSE)
  rownames(res_cl) <- rownames(df_mean_log2r)
  
  res_cl <- res_cl |>
    tibble::rownames_to_column(var = "rowname") |>
    dplyr::rename(!!id := "rowname")
  
  res_cl
}


#' Trend Analysis
#'
#' Aggregates expression profiles across groups and performs unsupervised
#' clustering on `log2FC` or `Intensity` values, with optional subcellular
#' fraction purity, localization score, and entropy calculations.
#'
#' When `impute_na = FALSE`, `complete_cases` is forced to `TRUE`.
#'
#' @inheritParams anal_prnTrend
#' @inheritParams info_anal
#' @inheritParams gspaTest
#' @import dplyr purrr
#' @importFrom e1071 cmeans
#' @importFrom cluster clusGap
#'
#' @return A list of data frames (one per cluster count in `n_clust`) returned
#'   invisibly, or a list with `log2R`, `Intensity`, and `res` when
#'   `cluster_data = FALSE`.
analTrend <- function(
    df = NULL,
    id = "gene",
    dat_dir = NULL,
    col_group = "Group",
    col_order = "Order",
    col_fraction = NULL,
    col_subtype = NULL,
    label_scheme_sub = NULL,
    cluster_data = TRUE,
    choice = "cmeans",
    group_data_by = "ratio",
    n_clust = c(4, 6, 8, 12, 16),
    impute_group_na = TRUE,
    scale_log2r = TRUE,
    complete_cases = FALSE,
    impute_na = FALSE,
    p_outlier = 0.05,
    filepath = NULL,
    filename = NULL,
    anal_type = "Trend",
    ...) {
  if (length(col_fraction)) {
    if (is.null(label_scheme_sub[[col_fraction]])) {
      stop("Column '", col_fraction, "' not found in metadata.", call. = FALSE)
    }
    
    if (length(col_subtype)) {
      if (is.null(label_scheme_sub[[col_subtype]])) {
        stop("Column '", col_subtype, "' not found in metadata.", call. = FALSE)
      }
    } else {
      col_subtype <- "sample_type_unknown"
      label_scheme_sub[[col_subtype]] <- "unknown"
      
      warning(
        "Need specification of 'col_subtype' in label_scheme for ",
        "subcellular analysis.\n",
        "Added a placeholder column '", col_subtype, "'.",
        call. = FALSE
      )
    }
  } else if (length(col_subtype)) {
    stop("'col_subtype' defined but not 'col_fraction'.", call. = FALSE)
  }
  
  dots <- rlang::enexprs(...)
  is_lang <- vapply(dots, is.language, logical(1L))
  lang_dots <- dots[is_lang]
  dot_names <- names(lang_dots)
  
  filter_dots <- lang_dots[grepl("^filter_", dot_names)]
  arrange_dots <- lang_dots[grepl("^arrange_", dot_names)]
  reserved_names <- c(names(filter_dots), names(arrange_dots))
  dots <- dots[!names(dots) %in% reserved_names]
  
  if (!nrow(label_scheme_sub)) {
    stop("Empty metadata.", call. = FALSE)
  }
  
  if (!impute_group_na) {
    complete_cases <- to_complete_cases(
      complete_cases = complete_cases,
      impute_na = impute_na
    )
  }
  
  if (complete_cases) {
    df <- my_complete_cases(df, scale_log2r, label_scheme_sub)
  }
  
  if (is.null(dat_dir)) {
    dat_dir <- get_gl_dat_dir()
  }
  
  # Data aggregation by groups
  res <- prepTrend(
    dat_dir = dat_dir,
    df = df,
    id = id,
    col_group = col_group,
    col_order = col_order,
    col_fraction = col_fraction,
    col_subtype = col_subtype,
    label_scheme_sub = label_scheme_sub,
    impute_group_na = impute_group_na,
    scale_log2r = scale_log2r,
    complete_cases = complete_cases,
    impute_na = impute_na,
    anal_type = anal_type,
    p_outlier = p_outlier,
    group_renorm_by = FALSE,
    ...
  )
  
  df_mean_log2r   <- res$df_mean_log2r
  df_mean_int      <- res$df_mean_int
  df_frac_purity   <- res$df_frac_purity
  df_entropy       <- res$df_entropy
  df_score_loc     <- res$df_score_loc
  sc_lookup        <- res$sc_lookup
  label_scheme_sub <- res$label_scheme_sub
  fcts             <- res$fcts
  dots             <- res$dots
  
  # Replace missing values before rounding and writing summary tables
  df_mean_log2r[is.na(df_mean_log2r)] <- 0.0
  df_mean_int[is.na(df_mean_int)] <- 0.0
  df_mean_int <- round(df_mean_int, digits = 0L)
  df_mean_log2r <- round(df_mean_log2r, digits = 3L)
  
  df_mean_log2r |>
    tibble::rownames_to_column(id) |>
    readr::write_tsv(file.path(filepath, "Protein_log2FC_summary.tsv"))
  
  df_mean_int |>
    tibble::rownames_to_column(id) |>
    readr::write_tsv(file.path(filepath, "Protein_Intensity_summary.tsv"))
  
  # Early return when only aggregated data is requested
  if (!cluster_data) {
    return(list(log2R = df_mean_log2r, Intensity = df_mean_int, res = res))
  }
  
  # Determine or validate cluster counts
  fn_prefix <- tools::file_path_sans_ext(filename)
  
  if (length(n_clust)) {
    if (!all(n_clust >= 2L)) {
      stop("All 'n_clust' need to be >= 2.", call. = FALSE)
    }
    if (!all(n_clust %% 1 == 0L)) {
      stop("All 'n_clust' need to be integers.", call. = FALSE)
    }
  } else {
    gap_stat <- cluster::clusGap(df_mean_log2r, kmeans, 10, B = 100)
    n_clust <- cluster::maxSE(
      f = gap_stat$Tab[, "gap"],
      SE.f = gap_stat$Tab[, "SE.sim"]
    )
    message("Set `n_clust` to ", n_clust, ".")
    fn_prefix <- paste0(fn_prefix, n_clust)
  }
  
  ans_dots <- find_trend_m(
    dots,
    choice = choice,
    n_clust = n_clust,
    df_mean_log2r = df_mean_log2r
  )
  dots <- ans_dots[["dots"]]
  n_clust <- ans_dots[["n_clust"]]
  
  if (identical(group_data_by, "ratio")) {
    tempdata <- df_mean_log2r
  } else {
    row_splits <- split(df_mean_int, rownames(df_mean_int))
    scaled_rows <- lapply(row_splits, function(v) {
      minv <- min(v, na.rm = TRUE)
      maxv <- max(v, na.rm = TRUE)
      
      if (minv == maxv) {
        rep_len(0.0, length(v))
      } else {
        (v - minv) / (maxv - minv) * 100
      }
    })
    tempdata <- do.call(rbind, scaled_rows)
  }
  
  res_cl <- lapply(
    n_clust,
    makeTrendRes,
    choice = choice,
    dots = dots,
    id = id,
    df_mean_log2r = tempdata
  )
  
  # Prepare long-format intensity and optional subcellular metrics
  df_mean_log2r <- tibble::rownames_to_column(df_mean_log2r, id)
  
  log10_int_mat <- log10(df_mean_int)
  log10_int_mat[!is.finite(as.matrix(log10_int_mat))] <- NA_real_
  
  df_mean_int_long <- log10_int_mat |>
    tibble::rownames_to_column(id) |>
    tidyr::pivot_longer(
      cols = -dplyr::all_of(id),
      names_to = col_group,
      values_to = "log10Int"
    ) |>
    tidyr::unite("uid", dplyr::all_of(c(id, col_group)), sep = ".", remove = TRUE)
  
  ok_frac_purity <- length(df_frac_purity) > 0L
  
  if (ok_frac_purity) {
    df_frac_purity <- df_frac_purity |>
      tibble::rownames_to_column(id) |>
      tidyr::pivot_longer(
        cols = -dplyr::all_of(id),
        names_to = col_group,
        values_to = "purity"
      ) |>
      tidyr::unite("uid", dplyr::all_of(c(id, col_group)), sep = ".", remove = TRUE)
    
    df_score_loc <- df_score_loc |>
      tibble::rownames_to_column(id) |>
      tidyr::pivot_longer(
        cols = -dplyr::all_of(id),
        names_to = col_group,
        values_to = "loc_score"
      ) |>
      tidyr::unite("uid", dplyr::all_of(c(id, col_group)), sep = ".", remove = TRUE)
    
    df_entropy <- df_entropy |>
      tibble::rownames_to_column(id) |>
      tidyr::pivot_longer(
        cols = -dplyr::all_of(id),
        names_to = "sub_type",
        values_to = "entropy"
      )
    
    if (length(col_subtype)) {
      df_entropy <- df_entropy |>
        tidyr::unite(
          "uid_ent",
          dplyr::all_of(c(id, "sub_type")),
          sep = ".",
          remove = TRUE
        )
    } else {
      df_entropy <- df_entropy |>
        dplyr::rename(uid_ent = dplyr::all_of(id)) |>
        dplyr::select(-dplyr::any_of("sub_type"))
    }
  }
  
  out <- vector("list", length(n_clust))
  for (i in seq_along(n_clust)) {
    outi <- df_mean_log2r |>
      dplyr::left_join(res_cl[[i]], by = id) |>
      tidyr::pivot_longer(
        cols = -dplyr::all_of(c(id, "cluster")),
        names_to = col_group,
        values_to = "log2FC"
      ) |>
      dplyr::mutate(
        !!col_group := factor(.data[[col_group]], levels = fcts)
      ) |>
      dplyr::arrange(.data[[col_group]]) |>
      tidyr::unite(
        "uid",
        dplyr::all_of(c(id, col_group)),
        sep = ".",
        remove = FALSE
      ) |>
      dplyr::left_join(df_mean_int_long, by = "uid")
    
    if (ok_frac_purity) {
      outi <- outi |>
        dplyr::left_join(sc_lookup, by = col_group) |>
        dplyr::left_join(df_frac_purity, by = "uid") |>
        tidyr::unite(
          "uid_ent",
          dplyr::all_of(c(id, col_subtype)),
          sep = ".",
          remove = FALSE
        ) |>
        dplyr::left_join(df_entropy, by = "uid_ent") |>
        dplyr::left_join(df_score_loc, by = "uid")
    } else {
      outi[["uid"]] <- NA_character_
    }
    
    outi <- outi |>
      dplyr::select(-dplyr::any_of(c("uid", "uid_ent"))) |>
      dplyr::left_join(df[, intersect(c(id, "species"), names(df)), drop = FALSE], by = id) |>
      dplyr::mutate(
        log2FC = round(.data[["log2FC"]], digits = 2L),
        log10Int = round(.data[["log10Int"]], digits = 2L)
      )
    
    rds_name <- paste0(sub("\\.txt$", "", filename[[i]]), ".rds")
    saveRDS(
      list(
        data = outi,
        col_group = col_group,
        col_order = col_order,
        col_fraction = col_fraction,
        col_subtype = col_subtype,
        sc_lookup = sc_lookup
      ),
      file.path(filepath, rds_name)
    )
    
    outi[["col_group"]] <- col_group
    outi[["col_order"]] <- col_order
    if (length(col_fraction)) {
      outi[["col_fraction"]] <- col_fraction
    }
    if (length(col_subtype)) {
      outi[["col_subtype"]] <- col_subtype
    }
    
    readr::write_tsv(outi, file.path(filepath, filename[[i]]))
    out[[i]] <- outi
  }
  
  if (length(sc_lookup) && is.data.frame(sc_lookup)) {
    readr::write_tsv(sc_lookup, file.path(filepath, "subcellular_lookup.tsv"))
  }
  
  invisible(out)
}


#' Prepares Data for Trend Analysis
#'
#' Filters, orders, optionally normalizes and imputes missing values in
#' expression data, masks detected outliers per group, computes ordered
#' group-level `log2R` and intensity means, and calculates subcellular
#' fraction metrics prior to trend clustering.
#'
#' @param dat_dir Character string specifying the data directory path. Defaults to
#'   `get_gl_dat_dir()` when `NULL`.
#' @param df Input data frame or matrix passed to matrix preparation.
#' @param id Identifier column name used when preparing expression matrices.
#' @param col_group Column name in `label_scheme_sub` defining sample groups.
#' @param col_order Column name in `label_scheme_sub` defining group/sample
#'   ordering.
#' @param col_fraction Column name specifying subcellular fractions for
#'   `calc_subcell_frac()`.
#' @param col_subtype Column name specifying subtypes for `calc_subcell_frac()`.
#' @param label_scheme_sub Sample metadata data frame containing at least
#'   `Sample_ID`, `col_group`, and `col_order`.
#' @param impute_group_na Logical scalar. If `TRUE`, estimates group baselines
#'   with `base_sigtest_y()` and imputes missing values with
#'   `impute_baseline_ints()` before splitting by group. Default is `TRUE`.
#' @param scale_log2r Logical scalar passed to `prepDM()` to control `log2R`
#'   scaling. Default is `TRUE`.
#' @param complete_cases Logical scalar (currently accepted for compatibility;
#'   not applied directly inside `prepTrend()`). Default is `FALSE`.
#' @param impute_na Logical scalar (currently accepted for compatibility;
#'   not applied directly inside `prepTrend()`). Default is `FALSE`.
#' @param anal_type Analysis type label passed to `prepDM()`. Default is
#'   `"Trend"`.
#' @param p_outlier Numeric threshold in `[0, 1)`. When `p_outlier < 1.0`,
#'   identifies row-wise outliers within each group via `locate_vec_outlier()`
#'   (`k = 1L`) in parallel and sets those entries to `NA_real_` in `dfsR` and
#'   `dfsI`. Default is `0.05`.
#' @param group_renorm_by Grouping specification passed to `make_renorm_data()`
#'   for renormalization. Default is `NULL`.
#' @param int_to_long Logical scalar. Accepted and returned via `dots` for
#'   downstream use when applicable. Default is `TRUE`.
#' @param ... Additional arguments. Arguments named with `filter_` or `arrange_`
#'   prefixes are routed to `filters_in_call()` and `arrangers_in_call()`;
#'   remaining arguments are captured and returned in `dots`.
#'
#' @return A named list containing:
#'   \itemize{
#'     \item `df_mean_log2r`, `df_mean_int`: Data frames of group-wise row
#'       means ordered by `fcts` (with `NaN` converted to `NA_real_`).
#'     \item `df_frac_purity`, `df_entropy`, `df_score_loc`, `sc_lookup`:
#'       Subcellular fraction metrics returned by `calc_subcell_frac()` on
#'       `df_mean_log2r` and `df_mean_int`.
#'     \item `dfR`, `dfI`, `dfN`: Full prepared `log2R` and intensity matrices
#'       after renormalization and optional baseline imputation, plus the
#'       non-missing count summary `dfN`.
#'     \item `dfsR`, `dfsI`: Lists of group-split `log2R` and intensity
#'       matrices after optional outlier masking (`NA_real_`).
#'     \item `grps`, `ugrps`, `sids`, `n_samples`, `fcts`, `label_scheme_sub`:
#'       Group labels, unique groups, sample IDs, sample counts per group,
#'       plot-ordered group names (`fcts_plot_ord`), and filtered/reordered
#'       sample metadata.
#'     \item `dots`: Remaining non-`filter_`/`arrange_` `...` expressions.
#'   }
prepTrend <- function(
    dat_dir = NULL,
    df = NULL,
    id = NULL,
    col_group = NULL,
    col_order = NULL,
    col_fraction = NULL,
    col_subtype = NULL,
    label_scheme_sub = NULL,
    impute_group_na = TRUE,
    scale_log2r = TRUE,
    complete_cases = FALSE,
    impute_na = FALSE,
    anal_type = "Trend",
    p_outlier = 0.05,
    group_renorm_by = NULL,
    int_to_long = TRUE,
    ...) {
  if (is.null(dat_dir)) {
    dat_dir <- get_gl_dat_dir()
  }
  
  dots <- rlang::enexprs(...)
  is_lang <- vapply(dots, is.language, logical(1L))
  lang_dots <- dots[is_lang]
  dot_names <- names(lang_dots)
  
  filter_dots <- lang_dots[grepl("^filter_", dot_names)]
  arrange_dots <- lang_dots[grepl("^arrange_", dot_names)]
  reserved_names <- c(names(filter_dots), names(arrange_dots))
  dots <- dots[!names(dots) %in% reserved_names]
  
  # Filter, order, and prepare data matrices
  prep_dm <- df |>
    filters_in_call(!!!filter_dots) |>
    arrangers_in_call(!!!arrange_dots) |>
    prepDM(
      dat_dir = dat_dir,
      id = id,
      scale_log2r = scale_log2r,
      sub_grp = label_scheme_sub[["Sample_ID"]],
      anal_type = anal_type,
      rm_allna = TRUE
    )
  
  dfR <- prep_dm[["log2R"]]
  dfI <- prep_dm[["Intensity"]]
  
  label_scheme_sub <- label_scheme_sub |>
    dplyr::filter(.data[["Sample_ID"]] %in% colnames(dfR))
  
  # Normalize data to account for the difference in subcellular proportions
  renorm_res <- make_renorm_data(
    df_lgr = dfR,
    df_log2r = NULL,
    df_int = dfI,
    group_renorm_by = group_renorm_by,
    label_scheme_sub = label_scheme_sub,
    group_fct_int = NULL
  )
  
  dfR <- renorm_res[["x1"]]
  dfI <- renorm_res[["y1"]]
  
  label_scheme_sub <- update_ls_by_col_order(
    label_scheme_sub = label_scheme_sub,
    col_group = col_group,
    col_order = col_order
  )
  
  message("Summary of data groups and orders:\n")
  print(tibble::tibble(
    !!col_group := label_scheme_sub[[col_group]],
    !!col_order := label_scheme_sub[[col_order]]
  ))
  
  # Count non-missing values and extract group structure
  dfN <- count_non_na(
    dfR = dfR,
    dfI = dfI,
    label_scheme_sub = label_scheme_sub,
    col_group = col_group
  )
  
  grps  <- attr(dfN, "grps")
  ugrps <- attr(dfN, "ugrps")
  sids  <- attr(dfN, "sids")
  
  if (isTRUE(impute_group_na)) {
    base_res <- base_sigtest_y(
      dfR = dfR,
      dfI = dfI,
      elements = ugrps,
      key_col = col_group,
      label_scheme_sub_sub = label_scheme_sub,
      seed = 1234L
    )
    
    imp_res <- impute_baseline_ints(
      dfsR = base_res[["log2R"]],
      dfsI = base_res[["Intensity"]],
      dfR = dfR,
      dfI = dfI,
      ys_base = base_res[["baseline"]],
      sample_ids = sids,
      impute_low_qualities = TRUE
    )
    
    dfR <- imp_res[["log2R"]]
    dfI <- imp_res[["Intensity"]]
  }
  
  # Separate data by group after any baseline imputation
  grp_sep <- sep_data_by_group(
    elements = ugrps,
    dfR = dfR,
    dfI = dfI,
    sids = sids,
    key_col = col_group,
    label_scheme = label_scheme_sub
  )
  
  dfsR <- lapply(grp_sep, function(grp_item) grp_item[["log2R"]])
  dfsI <- lapply(grp_sep, function(grp_item) grp_item[["Intensity"]])
  n_samples <- lengths(dfsR)
  
  if (!identical(names(dfsR), ugrps)) {
    stop("Developer: mismatched group IDs.", call. = FALSE)
  }
  
  if (p_outlier < 1.0) {
    detected_cores <- parallel::detectCores()
    default_cores <- if (is.na(detected_cores)) 1L else max(1L, detected_cores - 1L)
    n_workers <- getOption("cl.cores", default_cores)
    cl <- parallel::makeCluster(n_workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    
    parallel::clusterExport(
      cl,
      c("locate_vec_outlier"),
      envir = environment(proteoQ:::locate_vec_outlier)
    )
    
    for (i in seq_along(dfsR)) {
      row_vecs <- apply(dfsR[[i]], 1L, function(row_vals) row_vals, simplify = FALSE)
      outlier_df <- parallel::parLapply(
        cl,
        row_vecs,
        locate_vec_outlier,
        p = p_outlier,
        k = 1L
      ) |>
        dplyr::bind_rows()
      
      nas <- is.na(outlier_df)
      dfsI[[i]][nas] <- NA_real_
      dfsR[[i]][nas] <- NA_real_
    }
  }
  
  fcts_plot_ord <- label_scheme_sub |>
    dplyr::distinct(.data[[col_order]], .data[[col_group]]) |>
    dplyr::arrange(.data[[col_order]]) |>
    dplyr::pull(.data[[col_group]])
  
  mean_r_mat <- do.call(cbind, lapply(dfsR, function(mat) rowMeans(mat, na.rm = TRUE)))
  df_mean_log2r <- data.frame(mean_r_mat[, fcts_plot_ord, drop = FALSE], check.names = FALSE)
  
  mean_i_mat <- do.call(cbind, lapply(dfsI, function(mat) rowMeans(mat, na.rm = TRUE)))
  df_mean_int <- data.frame(mean_i_mat[, fcts_plot_ord, drop = FALSE], check.names = FALSE)
  
  df_mean_log2r[vapply(df_mean_log2r, is.nan, logical(nrow(df_mean_log2r)))] <- NA_real_
  df_mean_int[vapply(df_mean_int, is.nan, logical(nrow(df_mean_int)))] <- NA_real_
  
  # Calculate subcellular fraction metrics on group means
  subcell_res <- calc_subcell_frac(
    dfR = df_mean_log2r,
    dfI = df_mean_int,
    label_scheme_sub = label_scheme_sub,
    col_group = col_group,
    col_fraction = col_fraction,
    col_subtype = col_subtype
  )
  
  list(
    df_mean_log2r    = df_mean_log2r,
    df_mean_int      = df_mean_int,
    df_frac_purity   = subcell_res[["purity"]],
    df_entropy       = subcell_res[["entropy"]],
    df_score_loc     = subcell_res[["score_loc"]],
    sc_lookup        = subcell_res[["sc_lookup"]],
    dfR              = dfR,
    dfI              = dfI,
    dfN              = dfN,
    grps             = grps,
    ugrps            = ugrps,
    dfsR             = dfsR,
    dfsI             = dfsI,
    sids             = sids,
    n_samples        = n_samples,
    fcts             = fcts_plot_ord,
    label_scheme_sub = label_scheme_sub,
    dots             = dots
  )
}


#' Calculates Subcellular Intensity Fractions and Localization Metrics
#'
#' Computes fraction purity, Shannon-style entropy (using base-10 logarithms),
#' and localization scores across subcellular fractions and optional sample
#' subtypes from intensity profiles.
#'
#' @param dfR Data frame or matrix of `log2Ratio` values.
#' @param dfI Data frame or matrix of intensity values.
#' @param label_scheme_sub Data frame containing sample and fraction metadata.
#' @inheritParams anal_prnTrend
#'
#' @return `NULL` when `col_fraction` is empty; otherwise a named list with
#'   elements `purity`, `entropy`, `score_loc`, and `sc_lookup`.
calc_subcell_frac <- function(
    dfR = NULL,
    dfI = NULL,
    label_scheme_sub = NULL,
    col_group = NULL,
    col_fraction = NULL,
    col_subtype = NULL) {
  if (!length(col_fraction)) {
    return(NULL)
  }
  
  # Fallback branch when col_subtype is omitted
  if (!length(col_subtype)) {
    purities <- dfI / rowSums(dfI, na.rm = TRUE)
    entropies <- -rowSums(purities * log10(purities), na.rm = TRUE)
    scores_loc <- purities * (1 - entropies)
    
    entropies_df <- data.frame(entropies = entropies, check.names = FALSE)
    
    return(list(
      purity = purities,
      entropy = entropies_df,
      score_loc = scores_loc,
      sc_lookup = NULL
    ))
  }
  
  sc_lookup <- label_scheme_sub |>
    dplyr::select(dplyr::all_of(c(col_group, col_fraction, col_subtype))) |>
    unique()
  
  dfs <- sep_data_by_group(
    elements = unique(sc_lookup[[col_subtype]]),
    dfR = dfR,
    dfI = dfI,
    sids = sc_lookup[[col_group]],
    key_col = col_subtype,
    sid_col = col_group,
    label_scheme = sc_lookup
  )
  
  # Fraction purity within each subtype group
  purities <- vector("list", length(dfs))
  for (i in seq_along(purities)) {
    dfi <- dfs[[i]]
    dfy <- dfi[["Intensity"]]
    purities[[i]] <- dfy / rowSums(dfy, na.rm = TRUE)
  }
  
  entropies <- lapply(purities, function(prob_mat) {
    prob_adj <- prob_mat
    prob_adj[prob_adj == 0] <- 1e-4
    -rowSums(prob_adj * log10(prob_adj), na.rm = TRUE)
  })
  
  scores_loc <- mapply(
    function(purity_mat, entropy_vec) {
      purity_mat * (1 - entropy_vec)
    },
    purities,
    entropies,
    SIMPLIFY = FALSE,
    USE.NAMES = TRUE
  )
  
  threshold_small <- function(x) {
    x[x < 1e-3] <- 0.0
    x
  }
  
  scores_loc <- lapply(scores_loc, threshold_small)
  purities <- lapply(purities, threshold_small)
  entropies <- lapply(entropies, threshold_small)
  
  purities <- do.call(cbind, purities) # data.frame
  entropies <- do.call(cbind, entropies) # matrix
  colnames(entropies) <- names(dfs)
  scores_loc <- do.call(cbind, scores_loc) # data.frame
  
  purity_nans <- vapply(purities, is.nan, logical(nrow(purities)))
  purities[purity_nans] <- NA_real_
  purities <- round(purities, digits = 3L)
  purities <- data.frame(purities, check.names = FALSE)
  purities <- purities[, colnames(dfI), drop = FALSE]
  
  score_nans <- vapply(scores_loc, is.nan, logical(nrow(scores_loc)))
  scores_loc[score_nans] <- NA_real_
  scores_loc <- round(scores_loc, digits = 3L)
  scores_loc <- data.frame(scores_loc, check.names = FALSE)
  scores_loc <- scores_loc[, colnames(dfI), drop = FALSE]
  
  entropies[is.nan(entropies)] <- NA_real_
  entropies <- round(entropies, digits = 3L)
  entropies <- data.frame(entropies, check.names = FALSE)
  
  list(
    purity = purities,
    entropy = entropies,
    score_loc = scores_loc,
    sc_lookup = sc_lookup
  )
}


#' Updates Metadata by Group and Order Columns
#'
#' Removes rows with missing (`NA`) values in `col_group` or `col_order` from
#' `label_scheme_sub`. If all values in `col_order` are `NA`, assigns integer
#' orders based on unique `col_group` levels and emits a warning.
#'
#' @param label_scheme_sub Data frame containing sample metadata, including
#'   `Sample_ID`, `col_group`, and `col_order`.
#' @inheritParams anal_prnTrend
#'
#' @return Updated `label_scheme_sub` data frame.
update_ls_by_col_order <- function(label_scheme_sub, col_group, col_order) {
  grp_nas <- is.na(label_scheme_sub[[col_group]])
  if (any(grp_nas)) {
    message("NA entries under '", col_group, "' removed:\n")
    print(label_scheme_sub[grp_nas, c("Sample_ID", col_group, col_order), drop = FALSE])
    label_scheme_sub <- label_scheme_sub[!grp_nas, , drop = FALSE]
  }
  
  ord_nas <- is.na(label_scheme_sub[[col_order]])
  if (all(ord_nas)) {
    grp_levels <- unique(label_scheme_sub[[col_group]])
    label_scheme_sub[[col_order]] <- as.integer(
      factor(label_scheme_sub[[col_group]], levels = grp_levels)
    )
    warning(
      "No group order specified under '", col_order, "'. ",
      "Use orders under '", col_group, "'.",
      call. = FALSE
    )
    ord_nas <- rep_len(FALSE, nrow(label_scheme_sub))
  }
  
  if (any(ord_nas)) {
    message("NA entries under '", col_order, "' removed:\n")
    print(label_scheme_sub[ord_nas, c("Sample_ID", col_group, col_order), drop = FALSE])
    label_scheme_sub <- label_scheme_sub[!ord_nas, , drop = FALSE]
  }
  
  label_scheme_sub
}


#' Re-normalizes Data Locally by Group
#'
#' Centers `log2R` columns (`df_lgr` and `df_log2r`) within each group defined
#' by `group_renorm_by` by subtracting row-wise group means, and optionally
#' multiplies intensity columns (`df_int`) per group by matched scaling factors
#' in `group_fct_int`.
#'
#' @param df_lgr Optional data frame or matrix of `log2R` values.
#' @param df_log2r Optional data frame or matrix of `log2R` values (for example,
#'   prepared with clustering differences for heat map visualization).
#' @param df_int Optional data frame or matrix of intensity values.
#' @param group_renorm_by Optional single character string naming the column in
#'   `label_scheme_sub` used to group columns for local renormalization. When
#'   `NULL` or not found in `label_scheme_sub`, data are returned unchanged
#'   with `ok_group_renorm = FALSE`.
#' @param group_fct_int Optional named numeric vector of intensity scaling
#'   factors with length equal to the number of unique groups in
#'   `label_scheme_sub[[group_renorm_by]]` and names matching those groups.
#'   If length or group names do not match, a warning is issued and intensity
#'   scaling is skipped.
#' @param label_scheme_sub Data frame containing sample metadata, including the
#'   column named by `group_renorm_by`.
#'
#' @return A named list containing:
#'   \itemize{
#'     \item `x1`: Updated `df_lgr` (or `NULL` if `df_lgr` was `NULL`).
#'     \item `y1`: Updated `df_int` (multiplied by `group_fct_int` per group only
#'       when `ok_group_renorm` is `TRUE` and `group_fct_int` validly matches
#'       all unique groups).
#'     \item `x2`: Updated `df_log2r` (or `NULL` if `df_log2r` was `NULL`).
#'     \item `ok_group_renorm`: Logical scalar indicating whether
#'       `group_renorm_by` resolved to a valid column in `label_scheme_sub`.
#'   }
make_renorm_data <- function(
    df_lgr = NULL,
    df_log2r = NULL,
    df_int = NULL,
    group_renorm_by = NULL,
    group_fct_int = NULL,
    label_scheme_sub = NULL) {
  ok_group_renorm <- is.character(group_renorm_by) &&
    length(group_renorm_by) == 1L &&
    !is.na(group_renorm_by) &&
    (group_renorm_by %in% names(label_scheme_sub))
  
  if (!ok_group_renorm) {
    return(list(
      x1 = df_lgr,
      y1 = df_int,
      x2 = df_log2r,
      ok_group_renorm = FALSE
    ))
  }
  
  grps <- label_scheme_sub[[group_renorm_by]]
  ugrps <- unique(grps)
  n_ugrps <- length(ugrps)
  
  if (is.null(group_fct_int)) {
    group_fct_int <- rep(1.0, n_ugrps)
    ok_scale_int <- FALSE
  } else if (length(group_fct_int) == n_ugrps) {
    nms_grp <- names(group_fct_int)
    ord <- match(ugrps, nms_grp)
    unmatched <- ugrps[is.na(ord)]
    
    if (length(unmatched) > 0L) {
      warning(
        "Group names not found in 'group_fct_int': ",
        paste(unmatched, collapse = ", "),
        call. = FALSE
      )
      ok_scale_int <- FALSE
    } else {
      group_fct_int <- group_fct_int[ord]
      ok_scale_int <- TRUE
    }
  } else {
    warning(
      "Mismatches in the length of 'group_fct_int' and the number ",
      "of unique groups under column '", group_renorm_by, "'.",
      call. = FALSE
    )
    group_fct_int <- rep(1.0, n_ugrps)
    ok_scale_int <- FALSE
  }
  
  for (i in seq_along(ugrps)) {
    cols <- grps == ugrps[[i]]
    
    if (!is.null(df_lgr)) {
      sub_lgr <- df_lgr[, cols, drop = FALSE]
      row_means_lgr <- rowMeans(sub_lgr, na.rm = TRUE)
      df_lgr[, cols] <- sweep(sub_lgr, 1L, row_means_lgr, "-")
    }
    
    if (!is.null(df_log2r)) {
      sub_log2r <- df_log2r[, cols, drop = FALSE]
      row_means_log2r <- rowMeans(sub_log2r, na.rm = TRUE)
      df_log2r[, cols] <- sweep(sub_log2r, 1L, row_means_log2r, "-")
    }
    
    if (isTRUE(ok_scale_int) && !is.null(df_int)) {
      sub_int <- df_int[, cols, drop = FALSE]
      df_int[, cols] <- sub_int * group_fct_int[[i]]
    }
  }
  
  list(
    x1 = df_lgr,
    y1 = df_int,
    x2 = df_log2r,
    ok_group_renorm = TRUE
  )
}


#' Finds Input Files for Trend Plots
#'
#' Locates matching trend analysis output files under `filepath` based on
#' filename pattern, extension, imputation status (`impute_na`), scaling flag
#' (`scale_log2r`), and requested cluster counts (`n_clust`).
#'
#' @param df2 Optional character vector of explicit filenames to validate and
#'   return. When `NULL`, files are discovered automatically under `filepath`.
#' @param filepath Character scalar directory path containing trend files. If
#'   `NULL`, defaults to `file.path(dat_dir, "Protein", "Trend")`.
#' @param n_clust Optional integer vector of cluster counts (each at least `2`)
#'   used to filter matching `_nclust<k>` files when `df2` is `NULL`.
#' @param pat Regular expression pattern used to list candidate files in
#'   `filepath`. Default is `"Trend_[ONZ]_.*nclust\\d+\\.txt$"`.
#' @param ext Character scalar file extension filter. Default is `"txt"`.
#' @param scale_log2r Logical (or `NA`) indicating whether z-scored (`TRUE`),
#'   unscaled/normalized (`FALSE`), or original (`NA`) trend files are
#'   selected when `df2` is `NULL`. Default is `TRUE`.
#' @param impute_na Logical indicating whether imputed (`_impNA`) or
#'   non-imputed trend files are selected when `df2` is `NULL`. Default is
#'   `FALSE`.
#' @param dat_dir Optional character scalar data directory used when `filepath`
#'   is `NULL`. Defaults to [get_gl_dat_dir()].
#'
#' @return Character vector of matched filenames under `filepath`.
find_trend_df2 <- function(
    df2 = NULL,
    filepath = NULL,
    n_clust = NULL,
    pat = "Trend_[ONZ]_.*nclust\\d+\\.txt$",
    ext = "txt",
    scale_log2r = TRUE,
    impute_na = FALSE,
    dat_dir = NULL) {
  if (is.null(filepath)) {
    if (is.null(dat_dir)) {
      dat_dir <- get_gl_dat_dir()
    }
    filepath <- file.path(dat_dir, "Protein", "Trend")
  }
  
  ins <- list.files(path = filepath, pattern = pat)
  if (!length(ins)) {
    stop("No matched input files under ", filepath, call. = FALSE)
  }
  
  if (length(ext) && nzchar(ext)) {
    ins <- ins[tools::file_ext(ins) == ext]
    if (!length(ins)) {
      stop("No matched extension of '", ext, "' under path: ", filepath, call. = FALSE)
    }
  }
  
  if (length(df2)) {
    missing_files <- df2[!df2 %in% ins]
    if (length(missing_files)) {
      stop("File(s) not found: ", paste(missing_files, collapse = ", "), call. = FALSE)
    }
    return(df2)
  }
  
  if (grepl("Trend_[ONZ]_", pat)) {
    ins <- if (isTRUE(impute_na)) {
      ins[grepl("_impNA", ins)]
    } else {
      ins[!grepl("_impNA", ins)]
    }
    
    ins <- if (is.na(scale_log2r)) {
      ins[grepl("_Trend_O_", ins)]
    } else if (isTRUE(scale_log2r)) {
      ins[grepl("_Trend_Z_", ins)]
    } else {
      ins[grepl("_Trend_N_", ins)]
    }
    
    if (!length(ins)) {
      stop(
        "No input files correspond to impute_na = ", impute_na,
        ", scale_log2r = ", scale_log2r,
        call. = FALSE
      )
    }
  }
  
  if (!length(n_clust)) {
    return(ins)
  }
  
  if (!all(n_clust >= 2L)) {
    stop("Values of 'n_clust' need to be greater than or equal to 2.", call. = FALSE)
  }
  
  if (!all(n_clust %% 1 == 0L)) {
    stop("Values of 'n_clust' need to be integers.", call. = FALSE)
  }
  
  raw_counts <- sub("^.*_nclust([0-9]+).*", "\\1", ins)
  valid_idx <- grepl("^[0-9]+$", raw_counts)
  possibles <- stats::setNames(as.integer(raw_counts[valid_idx]), ins[valid_idx])
  
  matched_clusts <- n_clust[n_clust %in% possibles]
  df2 <- names(possibles[possibles %in% matched_clusts])
  
  if (!length(df2)) {
    stop(
      "No input files correspond to impute_na = ", impute_na,
      ", scale_log2r = ", scale_log2r,
      " at n_clust = ", paste(n_clust, collapse = ","),
      call. = FALSE
    )
  }
  
  df2
}


#' Plots Expression Trends Across Groups
#'
#' Generates cluster or profile trend plots from trend analysis output files
#' (`df2`) for peptide or protein identifiers, optionally applying custom
#' `ggplot2` themes and facet panel identifiers.
#'
#' @param id Character scalar specifying the feature identifier column
#'   (`"gene"`, `"prot_acc"`, `"pep_seq"`, or `"pep_seq_mod"`). Default is
#'   `"gene"`.
#' @param anal_type Character scalar specifying the analysis type (for example,
#'   `"Trend"` or custom analysis labels such as results from `svmProb`).
#'   Default is `"Trend"`.
#' @param panel_ids Optional vector or specification of panel IDs for plotting.
#' @param pat Regular expression pattern used to locate input trend files
#'   (`df2`) when `df2` is `NULL`. Default is `"Trend_[ONZ]_.*nclust\\d+\\.txt$"`.
#' @param ext Character scalar specifying the input file extension. Default is
#'   `"txt"`.
#' @param data_type Character scalar specifying the data type to plot (`"ratio"`
#'   or `"intensity"`). Default is `"ratio"`.
#' @param df Optional primary data frame passed through to [plotTrend_sub()].
#' @inheritParams plot_prnTrend
#' @inheritParams info_anal
#' @inheritParams gspaTest
#' @import dplyr purrr ggplot2 RColorBrewer
#'
#' @return Result of [mapply()] over matched `df2` files (returned invisibly or
#'   from [plotTrend_sub()]).
plotTrend <- function(
    id = "gene",
    dat_dir = NULL,
    anal_type = "Trend",
    col_group = NULL,
    col_order = NULL,
    levels_group = NULL,
    label_scheme_sub = NULL,
    data_type = "ratio",
    pat = "Trend_[ONZ]_.*nclust\\d+\\.txt$",
    ext = "txt",
    n_clust = NULL,
    panel_ids = NULL,
    show_panel_ids = TRUE,
    group_data_by = "ratio",
    scale_log2r = TRUE,
    complete_cases = FALSE,
    impute_na = FALSE,
    df2 = NULL,
    filepath = NULL,
    filename = NULL,
    theme = NULL,
    df = NULL,
    ...) {
  prev_warn <- getOption("warn")
  options(warn = 1L)
  on.exit(options(warn = prev_warn), add = TRUE)
  
  if (is.null(dat_dir)) {
    dat_dir <- get_gl_dat_dir()
  }
  
  if (identical(anal_type, "Trend")) {
    if (!nrow(label_scheme_sub)) {
      stop("Empty metadata.", call. = FALSE)
    }
  } else {
    label_scheme_sub <- NULL
  }
  
  dots <- rlang::enexprs(...)
  
  df2 <- find_trend_df2(
    df2 = df2,
    n_clust = n_clust,
    scale_log2r = scale_log2r,
    pat = pat,
    ext = ext,
    impute_na = impute_na,
    filepath = filepath,
    dat_dir = dat_dir
  )
  
  # Extract custom filename prefixes based on identifier type
  if (id %in% c("pep_seq", "pep_seq_mod")) {
    prefix_pat <- paste0("^(.*?)_?Peptide_", anal_type, ".*$")
    custom_prefix <- vapply(
      df2,
      function(fn_str) sub(prefix_pat, "\\1", fn_str),
      character(1L)
    )
  } else if (id %in% c("prot_acc", "gene")) {
    prefix_pat <- paste0("^(.*?)_?Protein_", anal_type, ".*$")
    custom_prefix <- vapply(
      df2,
      function(fn_str) sub(prefix_pat, "\\1", fn_str),
      character(1L)
    )
  } else {
    stop("Unknown id = ", id, call. = FALSE)
  }
  
  fn_suffix <- sub("^.*\\.([^.]*)$", "\\1", filename)[1L]
  fn_prefix <- sub("\\.[^.]*$", "", filename)[1L]
  
  proteoq_trend_theme <- theme_bw() + theme(
    axis.text.x        = element_text(angle = 60, vjust = 0.5, size = 24),
    axis.ticks.x       = element_blank(),
    axis.text.y        = element_text(angle = 0, vjust = 0.5, size = 24),
    axis.title.x       = element_text(colour = "black", size = 24),
    axis.title.y       = element_text(colour = "black", size = 24),
    plot.title         = element_text(
      face = "bold", colour = "black", size = 20, hjust = 0.5, vjust = 0.5
    ),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.background   = element_rect(fill = "#f5f5f5", colour = NA),
    strip.text.x       = element_text(size = 24, colour = "black", angle = 0),
    strip.text.y       = element_text(size = 24, colour = "black", angle = 90),
    plot.margin        = unit(c(5.5, 55, 5.5, 5.5), "points"),
    legend.key         = element_rect(colour = NA, fill = "transparent"),
    legend.background  = element_rect(colour = NA, fill = "transparent"),
    legend.position    = "none",
    legend.title       = element_text(colour = "black", size = 18),
    legend.text        = element_text(colour = "black", size = 18),
    legend.text.align  = 0,
    legend.box         = NULL
  )
  
  if (is.null(theme)) {
    theme <- proteoq_trend_theme
  }
  
  mapply(
    plotTrend_sub,
    df2 = df2,
    custom_prefix = custom_prefix,
    MoreArgs = list(
      fn_prefix        = fn_prefix,
      fn_suffix        = fn_suffix,
      df               = df,
      id               = id,
      col_group        = col_group,
      col_order        = col_order,
      levels_group     = levels_group,
      complete_cases   = complete_cases,
      panel_ids        = panel_ids,
      show_panel_ids   = show_panel_ids,
      group_data_by    = group_data_by,
      filepath         = filepath,
      ext              = ext,
      label_scheme_sub = label_scheme_sub,
      theme            = theme,
      dots             = dots
    ),
    SIMPLIFY = FALSE
  )
}


#' Plots Trends at a Given Cluster Count
#'
#' Reads a trend clustering output table (`df2`) for a specific cluster count,
#' applies optional secondary filters, ordering, and intensity scaling, and
#' saves the resulting trend plot to disk.
#'
#' @param df2 Character scalar filename of the trend input table under
#'   `filepath`.
#' @param custom_prefix Character scalar prepended to the output filename.
#'   Default is `""`.
#' @param fn_prefix Character scalar prefix for the output filename. Default is
#'   `"Protein_Trend_line_Z"`.
#' @param fn_suffix Character scalar file extension for the output image.
#'   Default is `"png"`.
#' @param df Optional data frame passed from the caller.
#' @param filepath Character scalar directory path for input and output files.
#' @param ext Character scalar file extension of `df2`. Default is `"txt"`.
#' @param label_scheme_sub Optional metadata subset data frame; `NULL` when
#'   plotting custom data matrices.
#' @param dots Named list of additional captured arguments from `plotTrend()`.
#' @inheritParams plotTrend
#' @import dplyr ggplot2 RColorBrewer
#'
#' @return Result of [ggplot2::ggsave()] (or `NULL` when `label_scheme_sub`
#'   is `NULL`).
plotTrend_sub <- function(
    df2 = NULL,
    custom_prefix = "",
    fn_prefix = "Protein_Trend_line_Z",
    fn_suffix = "png",
    df = NULL,
    id = "gene",
    col_group = NULL,
    col_order = NULL,
    levels_group = NULL,
    complete_cases = FALSE,
    panel_ids = NULL,
    show_panel_ids = TRUE,
    group_data_by = "ratio",
    filepath = NULL,
    ext = "txt",
    label_scheme_sub = NULL,
    theme = NULL,
    dots = NULL) {
  prev_warn <- getOption("warn")
  options(warn = 1L)
  on.exit(options(warn = prev_warn), add = TRUE)
  
  n_pat <- paste0("^.*_nclust([0-9]+)[^0-9]*\\.", ext, "$")
  n <- as.numeric(sub(n_pat, "\\1", df2))
  
  out_nm <- paste0(custom_prefix, fn_prefix, "_nclust", n, ".", fn_suffix)
  src_path <- file.path(filepath, df2)
  
  col_spec <- if (!is.null(col_group) && nzchar(col_group)) {
    do.call(
      readr::cols,
      stats::setNames(list(readr::col_factor()), col_group)
    )
  } else {
    NULL
  }
  
  df <- tryCatch(
    readr::read_tsv(src_path, col_types = col_spec, show_col_types = FALSE),
    error = function(err) NULL
  )
  
  if (!is.null(dim(df))) {
    message("File loaded: ", src_path)
  } else {
    stop("Non-existent file or directory: ", src_path, call. = FALSE)
  }
  
  df <- df |>
    dplyr::mutate(cluster = as.integer(.data[["cluster"]]))
  
  n_panels <- length(panel_ids)
  if (n_panels > 0L) {
    df <- df |>
      dplyr::filter(.data[["cluster"]] %in% panel_ids) |>
      dplyr::mutate(cluster = factor(.data[["cluster"]], levels = panel_ids))
  } else {
    df <- df |>
      dplyr::mutate(cluster = factor(.data[["cluster"]]))
    n_panels <- n
  }
  
  eval_dot <- function(x) {
    if (is.null(x)) {
      return(NULL)
    }
    rlang::eval_tidy(x)
  }
  
  ymin <- eval_dot(dots[["ymin"]])
  ymax <- eval_dot(dots[["ymax"]])
  ybreaks <- eval_dot(dots[["ybreaks"]])
  ncol <- dots[["ncol"]]
  nrow <- dots[["nrow"]]
  width <- dots[["width"]]
  height <- dots[["height"]]
  color <- dots[["color"]]
  alpha <- dots[["alpha"]]
  
  if (is.null(ymin)) ymin <- -2
  if (is.null(ymax)) ymax <- -ymin
  if (is.null(ybreaks)) ybreaks <- 1
  if (is.null(color)) color <- "#2c7fb8"
  if (is.null(alpha)) alpha <- 0.25
  
  if (is.null(ncol)) {
    if (is.null(nrow)) {
      ncol <- 4L
      nrow <- ceiling(n_panels / ncol)
    } else {
      ncol <- ceiling(n_panels / nrow)
    }
  } else if (is.null(nrow)) {
    nrow <- ceiling(n_panels / ncol)
  }
  
  used_args <- c("ymin", "ymax", "ybreaks", "ncol", "nrow", "width", "height", "color", "alpha")
  dots[used_args] <- NULL
  
  if (length(dots) > 0L && any(grepl("^filter_", names(dots)))) {
    stop("Primary `filter_` deprecated; use secondary `filter2_`.", call. = FALSE)
  }
  
  is_lang <- vapply(dots, is.language, logical(1L))
  lang_dots <- dots[is_lang]
  lang_names <- names(lang_dots)
  
  filter2_dots <- lang_dots[grepl("^filter2_", lang_names)]
  arrange2_dots <- lang_dots[grepl("^arrange2_", lang_names)]
  reserved_names <- c(names(filter2_dots), names(arrange2_dots))
  dots <- dots[!names(dots) %in% reserved_names]
  
  n_clust <- length(unique(df[["cluster"]]))
  if (is.null(width)) width <- n_clust * 8 / nrow + 2
  if (is.null(height)) height <- 8 * nrow
  
  facet_layer <- if (isTRUE(show_panel_ids)) {
    ggplot2::facet_wrap(ggplot2::vars(.data[["cluster"]]), nrow = nrow, labeller = ggplot2::label_value)
  } else {
    list(
      ggplot2::facet_wrap(ggplot2::vars(.data[["cluster"]]), nrow = nrow, labeller = function(x) ""),
      ggplot2::theme(
        strip.text = ggplot2::element_blank(),
        strip.background = ggplot2::element_blank(),
        plot.subtitle = ggplot2::element_blank()
      )
    )
  }
  
  ggsave_dots <- set_ggsave_dots(dots, c("filename", "plot", "width", "height"))
  
  # Custom data matrix branch
  if (is.null(label_scheme_sub)) {
    p <- ggplot2::ggplot(
      data = df,
      mapping = ggplot2::aes(
        # x = .data[["compartment"]],
        x = .data[[col_fraction]],
        y = .data[["loc_score"]],
        group = .data[[id]]
      )
    ) +
      ggplot2::geom_line(colour = color, alpha = alpha) +
      ggplot2::scale_y_continuous(limits = c(ymin, ymax), breaks = c(ymin, 0, ymax)) +
      ggplot2::labs(title = "", x = "", y = "Score") +
      theme +
      facet_layer
    
    rlang::quo(
      ggplot2::ggsave(
        filename = file.path(filepath, gg_imgname(out_nm)),
        plot = p,
        width = width,
        height = height,
        !!!ggsave_dots
      )
    ) |>
      rlang::eval_tidy()
    
    return(invisible(NULL))
  }
  
  # Default trend data branch
  if (!length(levels_group)) {
    grp_col <- df[["col_group"]][1L]
    ord_col <- df[["col_order"]][1L]
    
    levels_group <- label_scheme_sub |>
      dplyr::arrange(.data[[ord_col]]) |>
      dplyr::pull(.data[[grp_col]]) |>
      unique()
  }
  
  levs_df <- levels(df[["group"]])
  mis_levs <- levs_df[!levs_df %in% levels_group]
  
  if (length(mis_levs) > 0L) {
    if (length(mis_levs) > 12L) {
      mis_levs <- c(mis_levs[seq_len(12L)], "...")
    }
    
    stop(
      "\n--- Mismatches in data levels ---\n\n",
      "Levels in `", df2, "`:\n", paste(mis_levs, collapse = ", "),
      "\n\n",
      "Levels by `levels_group`:\n", paste(levels_group, collapse = ", "),
      "\n\n",
      "Check consistency between `anal_prnTrend(col_group = ...)` ",
      "and `plot_prnTrend(col_group = ...)` for file `", df2, "`.",
      call. = FALSE
    )
  }
  
  df <- df |>
    dplyr::filter(.data[[col_group]] %in% levels_group) |>
    filters_in_call(!!!filter2_dots) |>
    arrangers_in_call(!!!arrange2_dots) |>
    dplyr::mutate(
      !!col_group := factor(.data[[col_group]], levels = levels_group)
    )
  
  if (isTRUE(complete_cases)) {
    df <- df[stats::complete.cases(df), , drop = FALSE]
  }
  
  if (identical(group_data_by, "ratio")) {
    y_label <- expression("Ratio (" * log[2] * ")")
    col_y <- "log2FC"
  } else {
    y_label <- expression("Intensity")
    col_y <- "Intensity"
    
    df[[col_y]] <- 10^df[["log10Int"]]
    
    split_dfs <- split(df, df[[id]])
    scaled_dfs <- lapply(split_dfs, function(dx) {
      v <- dx[[col_y]]
      minv <- min(v, na.rm = TRUE)
      maxv <- max(v, na.rm = TRUE)
      
      dx[[col_y]] <- if (minv == maxv) {
        rep_len(0.0, length(v))
      } else {
        (v - minv) / (maxv - minv) * 100
      }
      
      dx
    })
    df <- dplyr::bind_rows(scaled_dfs)
    
    ymin <- 0
    ymax <- 100
  }
  
  p <- ggplot2::ggplot(
    data = df,
    mapping = ggplot2::aes(
      x = .data[[col_group]],
      y = .data[[col_y]],
      group = .data[[id]]
    )
  ) +
    ggplot2::geom_line(colour = color, alpha = alpha) +
    ggplot2::scale_y_continuous(limits = c(ymin, ymax), breaks = c(ymin, 0, ymax)) +
    ggplot2::labs(title = "", x = "", y = y_label) +
    theme +
    facet_layer
  
  rlang::quo(
    ggplot2::ggsave(
      filename = file.path(filepath, gg_imgname(out_nm)),
      plot = p,
      width = width,
      height = height,
      !!!ggsave_dots
    )
  ) |>
    rlang::eval_tidy()
}


#' Trend Analysis of Peptide Data
#'
#' Performs unsupervised clustering of `log2FC` or `Intensity` values across
#' conditions or time points for peptide-level data.
#'
#' @rdname anal_prnTrend
#' @export
anal_pepTrend <- function(
    dat_dir = NULL,
    col_select = NULL,
    col_group = NULL,
    col_order = NULL,
    col_fraction = NULL,
    col_subtype = NULL,
    cluster_data = TRUE,
    choice = c("cmeans", "clara", "kmeans", "pam", "fanny"),
    n_clust = NULL,
    group_data_by = c("ratio", "intensity"),
    scale_log2r = TRUE,
    complete_cases = FALSE,
    impute_na = FALSE,
    impute_group_na = TRUE,
    p_outlier = 0.05,
    df = NULL,
    filepath = NULL,
    filename = NULL,
    ...) {
  dots <- rlang::enexprs(...)
  
  on.exit(
    if (exists(".saveCall", envir = environment()) && isTRUE(.saveCall)) {
      c(as.list(environment())[names(formals())], dots) |>
        save_call("anal_pepTrend")
    },
    add = TRUE
  )
  
  prev_warn <- getOption("warn")
  prev_partial <- getOption("warnPartialMatchArgs")
  options(warn = 1L, warnPartialMatchArgs = TRUE)
  on.exit(
    options(warn = prev_warn, warnPartialMatchArgs = prev_partial),
    add = TRUE
  )
  
  if (is.null(dat_dir)) {
    dat_dir <- get_gl_dat_dir()
  }
  
  if (is.null(filepath)) {
    filepath <- file.path(dat_dir, "Peptide", "Trend")
  }
  
  check_dots(c("id", "df2", "anal_type"), ...)
  scale_log2r <- match_logi_gv("scale_log2r", scale_log2r)
  
  choice_candidates <- eval(formals(anal_prnTrend)[["choice"]])
  purrr::walk(choice_candidates, function(choice_name) {
    check_formalArgs("anal_prnTrend", choice_name)
  })
  
  id <- tryCatch(
    match_call_arg("normPSM", "group_psm_by"),
    error = function(err) NA_character_
  )
  
  if (is.na(id)) {
    id <- tryCatch(
      match_call_arg("makeProtDIANN", "group_psm_by"),
      error = function(err) NA_character_
    )
  }
  
  if (is.na(id)) {
    id <- tryCatch(
      match_call_arg("makeProtSpn", "group_psm_by"),
      error = function(err) NA_character_
    )
  }
  
  if (is.na(id)) {
    id <- "pep_seq_mod"
  }
  
  stopifnot(id %in% c("pep_seq", "pep_seq_mod"), length(id) == 1L)
  
  choice <- match.arg(choice)
  group_data_by <- match.arg(group_data_by)
  
  checkdots_analTrend(choice, ...)
  
  dir.create(file.path(filepath, "log"), recursive = TRUE, showWarnings = FALSE)
  
  reload_expts()
  
  runner <- info_anal(
    id = id,
    df = df,
    dat_dir = dat_dir,
    col_select = col_select,
    col_group = col_group,
    col_order = col_order,
    col_fraction = col_fraction,
    col_subtype = col_subtype,
    scale_log2r = scale_log2r,
    complete_cases = complete_cases,
    impute_na = impute_na,
    impute_group_na = impute_group_na,
    df2 = NULL,
    filepath = filepath,
    filename = filename,
    anal_type = "Trend"
  )
  
  .saveCall <- TRUE
  
  runner(
    choice = choice,
    cluster_data = cluster_data,
    n_clust = n_clust,
    p_outlier = p_outlier,
    group_data_by = group_data_by,
    ...
  )
}


#' Trend Analysis of Protein Data
#'
#' Performs unsupervised clustering of `log2FC` or `Intensity` values across
#' conditions or time points.
#'
#' When `impute_na = FALSE`, `complete_cases` is forced to `TRUE`.
#'
#' @inheritParams prnCorr_logFC
#' @inheritParams anal_prnNMF
#' @inheritParams prnHM
#' @inheritParams prnSig
#' @param dat_dir Character scalar. Path to the data directory. If `NULL`,
#'   defaults to [get_gl_dat_dir()].
#' @param col_fraction Character scalar naming a column in `expt_smry.xlsx`
#'   indicating subcellular fractions for fraction purity assessment. `NULL`
#'   skips subcellular location score calculation.
#' @param col_subtype Character scalar naming a column in `expt_smry.xlsx`
#'   indicating sample subtypes within subcellular fractions when purity is
#'   assessed independently per subtype.
#' @param cluster_data Logical. If `TRUE`, runs unsupervised clustering. Set to
#'   `FALSE` to return aggregated `log2Ratio` and intensity data without
#'   clustering. Default is `TRUE`.
#' @param choice Character scalar specifying the clustering algorithm. Must be
#'   one of `"cmeans"`, `"clara"`, `"kmeans"`, `"pam"`, or `"fanny"`. Default
#'   is `"cmeans"`.
#' @param n_clust Numeric vector specifying cluster count(s). If `NULL`, the
#'   number of clusters is estimated via [cluster::clusGap()]. Overrides
#'   `centers` in [e1071::cmeans()] or [stats::kmeans()] and `k` in
#'   [cluster::clara()] or [cluster::pam()].
#' @param impute_na Logical. If `TRUE`, uses data with imputed missing values.
#'   Default is `FALSE`.
#' @param p_outlier Numeric scalar specifying the Type-I error threshold for
#'   outlier assessment. Set to `1.0` to skip outlier removal. Default is `0.05`.
#' @param filepath Character scalar specifying the output directory path. If
#'   `NULL`, defaults to `file.path(dat_dir, "Protein", "Trend")`.
#' @param type Character scalar specifying the data level (`"Protein"` or
#'   `"Peptide"`).
#' @param group_data_by Character scalar specifying whether clustering uses
#'   `"ratio"` (`log2Ratio`) or `"intensity"` (apex-normalized intensity).
#'   Default is `"ratio"`.
#' @param ... Additional arguments:
#'   - `filter_`: Row-filtering expressions against the linked primary table; see
#'     [normPSM()].
#'   - `arrange_`: Row-ordering expressions against the linked primary table; see
#'     [prnHM()].
#'   - Algorithm-specific arguments forwarded to [e1071::cmeans()],
#'     [stats::kmeans()], [cluster::clara()], or [cluster::pam()]. For
#'     [e1071::cmeans()], `m` follows Schwaemmle and Jensen when omitted, and
#'     `x` is determined automatically.
#'
#' @return Classified `log2FC` / trend analysis results.
#' @import dplyr ggplot2
#'
#' @example inst/extdata/examples/prnTrend_.R
#'
#' @seealso
#' *Metadata*: [load_expts()] for metadata preparation and a reduced working
#' example in data normalization.
#'
#' *Data normalization*: [normPSM()], [PSM2Pep()], [mergePep()], [standPep()],
#' [Pep2Prn()], [standPrn()], [purgePSM()], [purgePep()], [pepHist()],
#' [prnHist()], [extract_raws()], and [extract_psm_raws()].
#'
#' *Variable arguments of `filter_...`*: [contain_str()], [contain_chars_in()],
#' [not_contain_str()], [not_contain_chars_in()], [start_with_str()],
#' [end_with_str()], [start_with_chars_in()], and [ends_with_chars_in()].
#'
#' *Missing values*: [pepImp()] and [prnImp()].
#'
#' *Informatics*: [pepSig()], [prnSig()], [pepVol()], [prnVol()], [prnGSPA()],
#' [gspaMap()], [prnGSPAHM()], [prnGSVA()], [prnGSEA()], [pepMDS()],
#' [prnMDS()], [pepPCA()], [prnPCA()], [pepLDA()], [prnLDA()], [pepHM()],
#' [prnHM()], [pepCorr_logFC()], [prnCorr_logFC()], [pepCorr_logInt()],
#' [prnCorr_logInt()], [anal_prnTrend()], [plot_prnTrend()], [cluego()],
#' [anal_pepNMF()], [anal_prnNMF()], [plot_pepNMFCon()], [plot_prnNMFCon()],
#' [plot_pepNMFCoef()], [plot_prnNMFCoef()], and [plot_metaNMF()].
#'
#' *Custom databases*: [Uni2Entrez()], [Ref2Entrez()], [prepGO()], [prepMSig()],
#' [prepString()], and [anal_prnString()].
#'
#' *Column keys in PSM, peptide and protein outputs*:
#' `system.file("extdata", "psm_keys.txt", package = "proteoQ")`,
#' `system.file("extdata", "peptide_keys.txt", package = "proteoQ")`, and
#' `system.file("extdata", "protein_keys.txt", package = "proteoQ")`.
#'
#' @export
anal_prnTrend <- function(
    dat_dir = NULL,
    col_select = NULL,
    col_group = NULL,
    col_order = NULL,
    col_fraction = NULL,
    col_subtype = NULL,
    cluster_data = TRUE,
    choice = c("cmeans", "clara", "kmeans", "pam", "fanny"),
    n_clust = NULL,
    group_data_by = c("ratio", "intensity"),
    scale_log2r = TRUE,
    complete_cases = FALSE,
    impute_na = FALSE,
    impute_group_na = TRUE,
    p_outlier = 0.05,
    df = NULL,
    filepath = NULL,
    filename = NULL,
    ...) {
  dots <- rlang::enexprs(...)
  
  on.exit(
    if (exists(".saveCall", envir = environment()) && isTRUE(.saveCall)) {
      c(as.list(environment())[names(formals())], dots) |>
        save_call("anal_prnTrend")
    },
    add = TRUE
  )
  
  prev_warn <- getOption("warn")
  prev_partial <- getOption("warnPartialMatchArgs")
  options(warn = 1L, warnPartialMatchArgs = TRUE)
  on.exit(
    options(warn = prev_warn, warnPartialMatchArgs = prev_partial),
    add = TRUE
  )
  
  if (is.null(dat_dir)) {
    dat_dir <- get_gl_dat_dir()
  }
  
  if (is.null(filepath)) {
    filepath <- file.path(dat_dir, "Protein", "Trend")
  }
  
  check_dots(c("id", "df2", "anal_type"), ...)
  scale_log2r <- match_logi_gv("scale_log2r", scale_log2r)
  
  choice_candidates <- eval(formals(anal_prnTrend)[["choice"]])
  purrr::walk(choice_candidates, function(choice_name) {
    check_formalArgs("anal_prnTrend", choice_name)
  })
  
  id <- tryCatch(
    match_call_arg("normPSM", "group_pep_by"),
    error = function(err) NA_character_
  )
  
  if (is.na(id)) {
    id <- tryCatch(
      match_call_arg("makePepDIANN", "group_pep_by"),
      error = function(err) NA_character_
    )
  }
  
  if (is.na(id)) {
    id <- tryCatch(
      match_call_arg("makePepSpn", "group_pep_by"),
      error = function(err) NA_character_
    )
  }
  
  if (is.na(id)) {
    id <- "gene"
  }
  
  stopifnot(id %in% c("prot_acc", "gene"), length(id) == 1L)
  
  choice <- match.arg(choice)
  group_data_by <- match.arg(group_data_by)
  
  checkdots_analTrend(choice, ...)
  
  dir.create(file.path(filepath, "log"), recursive = TRUE, showWarnings = FALSE)
  
  reload_expts()
  
  runner <- info_anal(
    id = id,
    df = df,
    dat_dir = dat_dir,
    col_select = col_select,
    col_group = col_group,
    col_order = col_order,
    col_fraction = col_fraction,
    col_subtype = col_subtype,
    scale_log2r = scale_log2r,
    complete_cases = complete_cases,
    impute_na = impute_na,
    impute_group_na = impute_group_na,
    df2 = NULL,
    filepath = filepath,
    filename = filename,
    anal_type = "Trend"
  )
  
  .saveCall <- TRUE
  
  runner(
    choice = choice,
    cluster_data = cluster_data,
    n_clust = n_clust,
    p_outlier = p_outlier,
    group_data_by = group_data_by,
    ...
  )
}


#' Plots Peptide Expression Trends
#'
#' Plots trend trajectories from peptide-level trend clustering results
#' produced by [anal_pepTrend()].
#'
#' @rdname anal_prnTrend
#' @export
plot_pepTrend <- function(
    dat_dir = NULL,
    col_select = NULL,
    col_order = NULL,
    col_group = NULL,
    levels_group = NULL,
    n_clust = NULL,
    panel_ids = NULL,
    show_panel_ids = TRUE,
    scale_log2r = TRUE,
    complete_cases = FALSE,
    impute_na = FALSE,
    df2 = NULL,
    filepath = NULL,
    filename = NULL,
    theme = NULL,
    ...) {
  if (is.null(dat_dir)) {
    dat_dir <- get_gl_dat_dir()
  }
  
  if (is.null(filepath)) {
    filepath <- file.path(dat_dir, "Peptide", "Trend")
  }
  
  check_dots(c("id", "anal_type", "df", "col_group", "filepath"), ...)
  scale_log2r <- match_logi_gv("scale_log2r", scale_log2r)
  
  id <- tryCatch(
    match_call_arg("normPSM", "group_psm_by"),
    error = function(err) NA_character_
  )
  
  if (is.na(id)) {
    id <- tryCatch(
      match_call_arg("makePepDIANN", "group_psm_by"),
      error = function(err) NA_character_
    )
  }
  
  if (is.na(id)) {
    id <- "pep_seq_mod"
  }
  
  stopifnot(id %in% c("pep_seq", "pep_seq_mod"), length(id) == 1L)
  
  group_data_by <- "ratio"
  call_rda_path <- file.path(dat_dir, "Calls", "anal_pepTrend.rda")
  if (file.exists(call_rda_path)) {
    rda_env <- new.env(parent = emptyenv())
    load(file = call_rda_path, envir = rda_env)
    saved_pars <- rda_env[["call_pars"]]
    if (!is.null(saved_pars) && !is.null(saved_pars[["group_data_by"]])) {
      group_data_by <- saved_pars[["group_data_by"]]
    }
  }
  
  dir.create(file.path(filepath, "log"), recursive = TRUE, showWarnings = FALSE)
  
  reload_expts()
  
  runner <- info_anal(
    id = id,
    col_select = col_select,
    col_group = col_group,
    col_order = col_order,
    df = NULL,
    df2 = df2,
    filepath = filepath,
    filename = filename,
    dat_dir = dat_dir,
    scale_log2r = scale_log2r,
    complete_cases = complete_cases,
    impute_na = impute_na,
    anal_type = "Trend_line"
  )
  
  runner(
    levels_group = levels_group,
    n_clust = n_clust,
    panel_ids = panel_ids,
    show_panel_ids = show_panel_ids,
    group_data_by = group_data_by,
    theme = theme,
    ...
  )
}


#' Plots Protein Expression Trends
#'
#' Plots trend trajectories from protein-level trend clustering results
#' produced by [anal_prnTrend()].
#'
#' Reads `Protein_Trend_[...].txt` files under `.../Protein/Trend`.
#'
#' @section `Protein_Trend_[...].txt` columns:
#' * `id`: Gene name or protein accession identifier.
#' * `cluster`: Cluster ID assigned to the feature.
#' * `group`: Sample group name.
#' * `log2FC`: Mean `log2FC` for the feature within the group and cluster.
#'
#' @inheritParams anal_prnNMF
#' @inheritParams prnCorr_logFC
#' @inheritParams prnHist
#' @param levels_group Optional character vector setting factor levels for the
#'   `group` column on the x-axis. When non-null, overrides the order defined by
#'   `col_order` and `group`.
#' @param df2 Optional character vector of secondary trend output filenames
#'   generated by [anal_prnTrend()] (such as `Protein_Trend_Z_nclust6.txt`).
#' @param panel_ids Optional vector of panel IDs to subset for plotting.
#' @param show_panel_ids Logical. Whether to display facet panel labels.
#'   Default is `TRUE`.
#' @param scale_log2r Logical. When `TRUE`, selects `_Z` files; when `FALSE`,
#'   selects `_N` files. Errors if no matching files exist. Default is `TRUE`.
#' @param impute_na Logical. When `TRUE`, selects `_impNA` files; when `FALSE`,
#'   selects non-imputed files. Errors if no matching files exist. Default is
#'   `FALSE`.
#' @param p_outlier Numeric scalar Type-I error threshold used in outlier
#'   assessment.
#' @param n_clust Optional numeric vector of cluster IDs from
#'   [anal_prnTrend()] to plot. `NULL` plots all available cluster IDs.
#' @param ... Additional arguments:
#'   - `filter2_`: Row-filtering expressions applied to secondary trend files;
#'     see [prnGSPAHM()].
#'   - `arrange2_`: Row-ordering expressions applied to secondary trend files;
#'     see [prnGSPAHM()].
#'   - Plot arguments including `ymin`, `ymax`, `ybreaks`, `nrow`, `width`,
#'     `height`, `color`, and `alpha`.
#' @import purrr
#'
#' @example inst/extdata/examples/prnTrend_.R
#'
#' @seealso
#' *Metadata*: [load_expts()] for metadata preparation and a reduced working
#' example in data normalization.
#'
#' *Data normalization*: [normPSM()], [PSM2Pep()], [mergePep()], [standPep()],
#' [Pep2Prn()], [standPrn()], [purgePSM()], [purgePep()], [pepHist()],
#' [prnHist()], [extract_raws()], and [extract_psm_raws()].
#'
#' *Variable arguments of `filter_...`*: [contain_str()], [contain_chars_in()],
#' [not_contain_str()], [not_contain_chars_in()], [start_with_str()],
#' [end_with_str()], [start_with_chars_in()], and [ends_with_chars_in()].
#'
#' *Missing values*: [pepImp()] and [prnImp()].
#'
#' *Informatics*: [pepSig()], [prnSig()], [pepVol()], [prnVol()], [prnGSPA()],
#' [gspaMap()], [prnGSPAHM()], [prnGSVA()], [prnGSEA()], [pepMDS()],
#' [prnMDS()], [pepPCA()], [prnPCA()], [pepLDA()], [prnLDA()], [pepHM()],
#' [prnHM()], [pepCorr_logFC()], [prnCorr_logFC()], [pepCorr_logInt()],
#' [prnCorr_logInt()], [anal_prnTrend()], [plot_prnTrend()], [cluego()],
#' [anal_pepNMF()], [anal_prnNMF()], [plot_pepNMFCon()], [plot_prnNMFCon()],
#' [plot_pepNMFCoef()], [plot_prnNMFCoef()], and [plot_metaNMF()].
#'
#' *Custom databases*: [Uni2Entrez()], [Ref2Entrez()], [prepGO()], [prepMSig()],
#' [prepString()], and [anal_prnString()].
#'
#' *Column keys in PSM, peptide and protein outputs*:
#' `system.file("extdata", "psm_keys.txt", package = "proteoQ")`,
#' `system.file("extdata", "peptide_keys.txt", package = "proteoQ")`, and
#' `system.file("extdata", "protein_keys.txt", package = "proteoQ")`.
#'
#' @export
plot_prnTrend <- function(
    dat_dir = NULL,
    col_select = NULL,
    col_order = NULL,
    col_group = NULL,
    levels_group = NULL,
    n_clust = NULL,
    panel_ids = NULL,
    show_panel_ids = TRUE,
    scale_log2r = TRUE,
    complete_cases = FALSE,
    impute_na = FALSE,
    df2 = NULL,
    filepath = NULL,
    filename = NULL,
    theme = NULL,
    ...) {
  if (is.null(dat_dir)) {
    dat_dir <- get_gl_dat_dir()
  }
  
  if (is.null(filepath)) {
    filepath <- file.path(dat_dir, "Protein", "Trend")
  }
  
  check_dots(c("id", "anal_type", "df", "col_group", "filepath"), ...)
  scale_log2r <- match_logi_gv("scale_log2r", scale_log2r)
  
  id <- tryCatch(
    match_call_arg("normPSM", "group_pep_by"),
    error = function(err) NA_character_
  )
  
  if (is.na(id)) {
    id <- tryCatch(
      match_call_arg("makeProtDIANN", "group_pep_by"),
      error = function(err) NA_character_
    )
  }
  
  if (is.na(id)) {
    id <- tryCatch(
      match_call_arg("makeProtSpn", "group_pep_by"),
      error = function(err) NA_character_
    )
  }
  
  if (is.na(id)) {
    id <- "gene"
  }
  
  stopifnot(id %in% c("prot_acc", "gene"), length(id) == 1L)
  
  group_data_by <- "ratio"
  call_rda_path <- file.path(dat_dir, "Calls", "anal_prnTrend.rda")
  if (file.exists(call_rda_path)) {
    rda_env <- new.env(parent = emptyenv())
    load(file = call_rda_path, envir = rda_env)
    saved_pars <- rda_env[["call_pars"]]
    if (!is.null(saved_pars) && !is.null(saved_pars[["group_data_by"]])) {
      group_data_by <- saved_pars[["group_data_by"]]
    }
  }
  
  dir.create(file.path(filepath, "log"), recursive = TRUE, showWarnings = FALSE)
  
  reload_expts()
  
  runner <- info_anal(
    id = id,
    col_select = col_select,
    col_group = col_group,
    col_order = col_order,
    df = NULL,
    df2 = df2,
    filepath = filepath,
    filename = filename,
    dat_dir = dat_dir,
    scale_log2r = scale_log2r,
    complete_cases = complete_cases,
    impute_na = impute_na,
    anal_type = "Trend_line"
  )
  
  runner(
    levels_group = levels_group,
    n_clust = n_clust,
    panel_ids = panel_ids,
    show_panel_ids = show_panel_ids,
    group_data_by = group_data_by,
    theme = theme,
    ...
  )
}


