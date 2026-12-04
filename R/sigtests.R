#' Computes Sample Row Variances Across Columns
#'
#' Calculates the sample variance across columns for each row of a numeric
#' matrix or data frame. Rows with fewer than two non-missing values return
#' `NA_real_`.
#'
#' @param x Numeric matrix or data frame with numeric columns.
#' @param na.rm Logical scalar indicating whether missing values (`NA`) are
#'   removed prior to calculation. Default is `TRUE`.
#'
#' @return A numeric vector of length `nrow(x)` containing row variances.
#' @noRd
rowVars <- function(x, na.rm = TRUE) {
  mat <- as.matrix(x)
  n_obs <- rowSums(!is.na(mat))
  n_obs[n_obs < 2L] <- NA_real_
  
  row_means <- rowMeans(mat, na.rm = na.rm)
  centered <- sweep(mat, 1L, row_means, "-")
  sq_diff <- centered^2
  
  rowSums(sq_diff, na.rm = na.rm) / (n_obs - 1)
}


#' Filters Rows by Row Variance Threshold
#'
#' Filters rows of a numeric matrix or data frame using row variances computed
#' across selected columns. Keeps rows whose row variance meets or exceeds both
#' the `var_cutoff` quantile and a minimum variance floor (`1e-3`).
#'
#' @param df Numeric matrix or data frame of values to filter.
#' @param cols Optional integer or character vector of column indices or names
#'   used to compute row variances. Defaults to all columns of `df`.
#' @param var_cutoff Numeric scalar probability in `[0, 1]` passed as `probs` to
#'   [stats::quantile()] on row variances. Default is `1e-3`.
#' @inheritParams info_anal
#' @inheritParams gn_rollup
#' @inheritParams prnSig
#'
#' @return Filtered data frame or matrix retaining rows meeting the variance
#'   criterion.
#' @noRd
filterData <- function(df, cols = NULL, var_cutoff = 1e-3) {
  if (!is.numeric(var_cutoff) || length(var_cutoff) != 1L ||
      is.na(var_cutoff) || var_cutoff < 0 || var_cutoff > 1) {
    stop("'var_cutoff' must be a single numeric value between 0 and 1.", call. = FALSE)
  }
  
  if (is.null(cols)) {
    cols <- seq_len(ncol(df))
  }
  
  if (length(cols) > 1L) {
    sub_df <- df[, cols, drop = FALSE]
    rvs <- rowVars(sub_df, na.rm = TRUE)
    
    qt <- stats::quantile(rvs, probs = var_cutoff, na.rm = TRUE, names = FALSE)
    threshold <- max(qt, 1e-3, na.rm = TRUE)
    keep_rows <- !is.na(rvs) & (rvs >= threshold)
    df <- df[keep_rows, , drop = FALSE]
  }
  
  df
}


#' Extracts Group Names from Contrast Expressions
#'
#' Parses contrast strings (such as `(A+B+C)/3-D`) by removing denominators and
#' parentheses, splitting on `+` and `-` operators, and returning unique group
#' identifiers either as a list per contrast or a flattened vector.
#'
#' @param contrs Character vector of contrast expressions.
#' @param flatten Logical scalar. If `TRUE`, flattens extracted group names into
#'   a single unique character vector; otherwise returns a list of character
#'   vectors matching `contrs`. Default is `TRUE`.
#'
#' @return A character vector when `flatten = TRUE`, or a list of character
#'   vectors when `flatten = FALSE`.
#' @noRd
find_contrast_elements <- function(contrs, flatten = TRUE) {
  if (!length(contrs)) {
    return(if (isTRUE(flatten)) character(0L) else list())
  }
  
  cleaned <- contrs |>
    gsub("/[0-9]+", "", x = _) |>
    gsub("[()]", "", x = _)
  
  split_terms <- stringr::str_split(cleaned, "[+-]\\s*", simplify = FALSE)
  
  vecs <- lapply(split_terms, function(terms) {
    trimmed <- trimws(terms)
    non_empty <- trimmed[nzchar(trimmed)]
    unique(non_empty)
  })
  
  if (isTRUE(flatten)) {
    return(unique(unlist(vecs, use.names = FALSE)))
  }
  
  vecs
}


#' Extracts flat, unique Group Names from Contrast Expressions
#'
#' Parses contrast strings (such as `(A+B+C)/3-D`) by removing denominators and
#' parentheses, splitting on `+` and `-` operators, and returning unique group
#' identifiers either as a list per contrast or a flattened vector.
#'
#' @param contrs Character vector of contrast expressions.
#' @return A character vector when `flatten = TRUE`.
#' @noRd
find_flat_contrast_elements <- function (contrs) {
  find_contrast_elements(contrs = contrs, flatten = TRUE)
}


' Extracts nested Group Names from Contrast Expressions
#'
#' Parses contrast strings (such as `(A+B+C)/3-D`) by removing denominators and
#' parentheses, splitting on `+` and `-` operators, and returning unique group
#' identifiers either as a list per contrast or a flattened vector.
#'
#' @param contrs Character vector of contrast expressions.
#' @return AA list of character vectors when `flatten = FALSE`.
#' @noRd
find_nested_contrast_elements <- function (contrs) {
  find_contrast_elements(contrs = contrs, flatten = FALSE)
}


#' Prepares Model Formulas and Contrast Design Specifications
#'
#' Parses model formulas (including contrast specifications and optional random
#' effects terms) against sample metadata in `label_scheme_sub` and builds
#' design specifications for downstream modeling.
#'
#' @param formula Formula or contrast expression specifying model terms,
#'   contrasts, and optional random effects.
#' @param label_scheme_sub Data frame containing sample metadata and group
#'   columns.
#' @param flatten Logical scalar. If `TRUE`, extracts and compiles contrast
#'   elements across all contrasts together; if `FALSE`, prepares design
#'   specifications per individual contrast. Default is `TRUE`.
#' @param ... Additional arguments captured for downstream use.
#' @inheritParams gspaTest
#' @inheritParams model_onechannel
#'
#' @return A design specification object or list of design specifications
#'   returned by [prep_formula_design()].
#' @noRd
prepFml <- function(formula, label_scheme_sub, flatten = TRUE, ...) {
  dots <- rlang::enexprs(...)
  
  fml_last <- find_formula_last(formula)
  key_col <- find_formula_key(fml_last)
  base <- find_formula_base(fml_last)
  
  label_scheme_sub <- label_scheme_sub |>
    dplyr::filter(!is.na(.data[[key_col]]))
  
  new_levels <- find_formula_new_levels(
    formula = fml_last,
    base = base,
    key_col = key_col,
    label_scheme_sub = label_scheme_sub
  )
  
  if (is.null(new_levels)) {
    new_contrs <- split_formula_contrasts(fml_last) # Split by the parenthesis
    contrs <- as.character(new_contrs)
    new_contrs <- compile_formula_new_contrasts(new_contrs)
    sub_contrs <- find_sub_contrs(new_contrs) # Split by the first '-' within each pair of parentheses
    random_vars <- find_random_vars(fml_last)
    
    if (isTRUE(flatten)) {
      new_elements <- find_flat_contrast_elements(new_contrs)
      elements <- compile_formula_elements(new_elements)

      fml_ops <- prep_formula_design(
        key_col = key_col,
        elements = elements,
        sub_contrs = sub_contrs,
        contrs = contrs,
        new_contrs = new_contrs,
        random_vars = random_vars,
        label_scheme_sub = label_scheme_sub
      )
    } else {
      new_elements <- find_nested_contrast_elements(new_contrs)
      elements <- lapply(new_elements, compile_formula_elements)

      n_contrs <- length(new_contrs)
      fml_ops <- vector("list", n_contrs)
      for (i in seq_len(n_contrs)) {
        sub_meta <- dplyr::filter(
          label_scheme_sub,
          .data[[key_col]] %in% elements[[i]]
        )
        
        fml_ops[[i]] <- prep_formula_design(
          key_col = key_col,
          elements = elements[[i]],
          sub_contrs = sub_contrs[[i]],
          contrs = contrs[[i]],
          new_contrs = new_contrs[[i]],
          random_vars = random_vars,
          label_scheme_sub = sub_meta
        )
      }
      
      message("\ncontrs: ", paste(contrs, collapse = ", "), "\n")
      message("new_contrs: ", paste(new_contrs, collapse = ", "), "\n")
      message("elements: ", paste(elements, collapse = ", "), "\n")
      message("new_elements: ", paste(new_elements, collapse = ", "), "\n\n")
    }
  } else {
    contrs <- paste(new_levels[-1L], new_levels[1L], sep = "-")
    new_contrs <- contrs
    elements <- new_levels
    sub_contrs <- NULL
    random_vars <- find_random_vars(fml_last)
    
    fml_ops <- prep_formula_design(
      key_col = key_col,
      elements = elements,
      sub_contrs = sub_contrs,
      contrs = contrs,
      new_contrs = new_contrs,
      random_vars = random_vars,
      label_scheme_sub = label_scheme_sub
    )
  }
  
  fml_ops
}


#' Prepares Contrast Design Matrix and Contrast Matrix
#'
#' Builds a group indicator design matrix and contrast matrix from filtered
#' sample metadata, contrast expressions, and contrast elements for linear
#' modeling.
#'
#' @param elements Character vector of contrast group elements to retain.
#' @param sub_contrs Optional list of sub-contrasts for nested contrast
#'   structures. Default is `NULL`.
#' @param contrs Character vector of contrast display names.
#' @param new_contrs Character vector of contrast expressions formatted with
#'   sanitized group names for contrast matrix construction.
#' @param random_vars Random-effect variable specifications extracted from the
#'   model formula.
#' @param key_col Character scalar naming the grouping column in
#'   `label_scheme_sub`.
#' @param label_scheme_sub Data frame containing sample metadata and group
#'   identifiers.
#'
#' @return A named list containing `key_col`, `elements`, `contrs`,
#'   `new_contrs`, `random_vars`, `design`, `contr_mat`, `sub_contrs`, and
#'   `label_scheme_sub_sub`.
#' @noRd
prep_formula_design <- function(
    elements,
    sub_contrs = NULL,
    contrs,
    new_contrs,
    random_vars,
    key_col,
    label_scheme_sub) {
  label_scheme_sub_sub <- label_scheme_sub |>
    dplyr::filter(.data[[key_col]] %in% elements) |>
    dplyr::mutate(!!rlang::sym(key_col) := factor(.data[[key_col]]))
  
  if (!nrow(label_scheme_sub_sub)) {
    stop(
      "No samples were found for contrasts: ", paste(contrs, collapse = ", "),
      "\nCheck the terms under column '", key_col, "'.",
      call. = FALSE
    )
  }
  
  grp_labels <- label_scheme_sub_sub[[key_col]]
  design <- stats::model.matrix(~ 0 + grp_labels)
  colnames(design) <- levels(grp_labels)
  rownames(design) <- label_scheme_sub_sub[["Sample_ID"]]
  
  new_design_nms <- colnames(design) |>
    gsub("+", ".plus.", x = _, fixed = TRUE) |>
    gsub("-", ".minus.", x = _, fixed = TRUE)
  
  new_design <- design
  colnames(new_design) <- new_design_nms
  
  contr_mat <- limma::makeContrasts(
    contrasts = new_contrs,
    levels = data.frame(new_design, check.names = FALSE)
  )
  colnames(contr_mat) <- contrs
  rownames(contr_mat) <- colnames(design)
  
  message("random_vars: ", as.character(random_vars), "\n\n")
  
  if (!any(lengths(sub_contrs))) {
    sub_contrs <- NULL
  }
  
  list(
    key_col = key_col,
    elements = elements,
    contrs = contrs,
    new_contrs = new_contrs,
    random_vars = random_vars,
    design = design,
    contr_mat = contr_mat,
    sub_contrs = sub_contrs,
    label_scheme_sub_sub = label_scheme_sub_sub
  )
}


#' Extracts the Final Term String from a Formula Specification
#'
#' Converts a formula or formula-like object to character strings, removes
#' whitespace and standalone `~` tokens, and returns the last remaining element.
#'
#' @param formula Formula object, call, or character vector representing a model
#'   or contrast specification.
#'
#' @return Character scalar containing the final non-tilde element of
#'   `formula`, or `NULL` if no elements remain.
#' @noRd
find_formula_last <- function(formula) {
  fml <- as.character(formula) |>
    gsub("\\s+", "", x = _)
  
  fml <- fml[fml != "~"]
  if (!length(fml)) {
    return(NULL)
  }
  
  fml[[length(fml)]]
}


#' Extracts Random-Effect Variables from a Formula String
#'
#' Strips contrast bracket expressions from a formula string, parses the
#' formula terms, identifies random-effect terms containing `|`, and returns
#' the grouping variable names.
#'
#' @param fml_last Character scalar or formula-like string representing the
#'   formula specification.
#'
#' @return Character vector of random-effect variable names, or `character(0)`
#'   if none are present.
#' @noRd
find_random_vars <- function(fml_last) {
  if (!length(fml_last) || is.null(fml_last)) {
    return(character(0L))
  }
  
  fml_str <- as.character(fml_last)[1L]
  if (!nzchar(trimws(fml_str))) {
    return(character(0L))
  }
  
  cleaned_str <- gsub("\\[[^\\]]*\\]", "", fml_str)
  fml_obj <- stats::as.formula(paste("~", cleaned_str))
  term_labels <- attr(stats::terms.formula(fml_obj), "term.labels")
  
  rand_terms <- term_labels[grepl("\\|", term_labels)]
  if (!length(rand_terms)) {
    return(character(0L))
  }
  
  rand_terms |>
    sub("^[^|]+\\|\\s*", "", x = _) |>
    trimws()
}


#' Extracts the Key Column Name from a Formula Specification
#'
#' Extracts the grouping or term column name preceding bracketed contrast or
#' term expressions in a formula string.
#'
#' @param formula Formula object, call, or character string containing a key
#'   column and bracketed expression.
#'
#' @return Character scalar naming the key column, or `NULL` if `formula` is
#'   empty.
#' @noRd
find_formula_key <- function(formula) {
  if (!length(formula) || is.null(formula)) {
    return(NULL)
  }
  
  fml_str <- as.character(formula)[1L]
  key_col <- gsub("^(.*?)\\[\\s*~?.*\\].*$", "\\1", x = fml_str)
  trimws(key_col)
}


#' Extracts the Base Term from a Tilde-Bracket Formula Specification
#'
#' Extracts the baseline expression inside `[~ ...]` when a formula string
#' specifies a tilde-prefixed reference or baseline group, returning `NULL`
#' otherwise.
#'
#' @param formula Formula object, call, or character string to inspect for a
#'   `[~ ...]` baseline specification.
#'
#' @return Character scalar containing the trimmed base expression, or `NULL`
#'   when no `[~ ...]` specification is present.
#' @noRd
find_formula_base <- function(formula) {
  if (!length(formula) || is.null(formula)) {
    return(NULL)
  }
  
  fml_str <- as.character(formula)[1L]
  if (!grepl("\\[\\s*~\\s*", fml_str)) {
    return(NULL)
  }
  
  base_str <- gsub("^.*\\[\\s*~\\s*([^\\]]*)\\].*$", "\\1", x = fml_str)
  trimws(base_str)
}


#' Splits Bracketed Contrast Expressions into Individual Contrasts
#'
#' Extracts the comma-separated contrast specifications inside `[...]` in a
#' formula string, strips surrounding quotes, splits on commas, and trims
#' whitespace around each contrast.
#'
#' @param formula Formula object, call, or character string containing a
#'   bracketed contrast list.
#'
#' @return Character vector of individual contrast expressions, or
#'   `character(0)` if `formula` is empty or lacks brackets.
#' @noRd
split_formula_contrasts <- function(formula) {
  if (!length(formula) || is.null(formula)) {
    return(character(0L))
  }
  
  fml_str <- as.character(formula)[1L]
  if (!grepl("\\[.*\\]", fml_str)) {
    return(character(0L))
  }
  
  inside_brackets <- gsub("^.*\\[(.*)\\].*$", "\\1", x = fml_str)
  unquoted <- gsub("\"", "", x = inside_brackets, fixed = TRUE)
  
  parts <- stringr::str_split(unquoted, ",\\s*", simplify = TRUE)
  trimws(as.character(parts))
}


#' Compiles Contrast Expressions with Sanitized Operators
#'
#' Normalizes contrast strings by removing whitespace, replacing `+` and `-`
#' inside angle-bracketed tokens with `.plus.` and `.minus.`, and stripping
#' remaining spaces and angle brackets.
#'
#' @param new_contrs Character vector of contrast expressions to compile.
#'
#' @return Character vector of compiled contrast strings, or `character(0)`
#'   when `new_contrs` is empty or `NULL`.
#' @noRd
compile_formula_new_contrasts <- function(new_contrs) {
  if (!length(new_contrs) || is.null(new_contrs)) {
    return(character(0L))
  }
  
  out <- as.character(new_contrs) |>
    gsub("\\s+", "", x = _)
  
  while (any(grepl("<[^>]*[+-][^>]*>", out))) {
    out <- out |>
      sub("<([^>]*?)\\+([^>]*?)>", "<\\1.plus.\\2>", x = _) |>
      sub("<([^>]*?)\\-([^>]*?)>", "<\\1.minus.\\2>", x = _)
  }
  
  gsub("[ <>]+", "", x = out)
}


#' Restores Operators in Compiled Formula Elements
#'
#' Converts `.plus.` and `.minus.` tokens back into `+` and `-` operators
#' across contrast element names.
#'
#' @param elements Character vector of compiled contrast element names.
#'
#' @return Character vector with `.plus.` and `.minus.` replaced by `+` and
#'   `-`, or `character(0)` if `elements` is empty or `NULL`.
#' @noRd
compile_formula_elements <- function(elements) {
  if (!length(elements) || is.null(elements)) {
    return(character(0L))
  }
  
  as.character(elements) |>
    gsub(".plus.", "+", x = _, fixed = TRUE) |>
    gsub(".minus.", "-", x = _, fixed = TRUE)
}


#' Extracts Parenthesized Sub-Contrasts from Contrast Expressions
#'
#' Searches contrast strings for parenthesized expressions (such as
#' `(C_NP-A_NP)-(C_CP-A_CP)`) and returns the inner contrast substrings per
#' input element.
#'
#' @param new_contrs Character vector of contrast expressions to inspect for
#'   nested parenthesized sub-contrasts.
#'
#' @return A list of character vectors, one per element of `new_contrs`,
#'   containing extracted sub-contrast strings or `character(0)` when no
#'   parenthesized sub-contrast is present.
#' @noRd
find_sub_contrs <- function(new_contrs) {
  if (!length(new_contrs) || is.null(new_contrs)) {
    return(list())
  }
  
  contr_vec <- as.character(new_contrs)
  matches <- regmatches(
    contr_vec,
    gregexpr("(?<=\\().*?(?=\\))", contr_vec, perl = TRUE)
  )
  
  lapply(matches, function(sub_vec) {
    if (!length(sub_vec)) {
      return(character(0L))
    }
    trimws(sub_vec)
  })
}


#' Resolves Reference Level Ordering from a Formula Specification
#'
#' Determines group level ordering for a formula specification by placing a
#' baseline reference level first when present, returning existing levels for
#' formulas without bracketed contrasts, or returning `NULL` when explicit
#' contrasts are provided in brackets.
#'
#' @param formula Formula object, call, or character string specifying model
#'   terms or contrasts.
#' @param key_col Character scalar naming the grouping column in
#'   `label_scheme_sub`.
#' @param base Optional character scalar naming the reference baseline group, or
#'   `NULL` when no `[~ ...]` base is specified.
#' @param label_scheme_sub Data frame containing sample metadata and group
#'   labels.
#'
#' @return Character vector of ordered group levels, or `NULL` when bracketed
#'   contrasts govern model construction.
#' @noRd
find_formula_new_levels <- function(formula, key_col, base, label_scheme_sub) {
  fml_str <- paste(as.character(formula), collapse = " ")
  col_vals <- label_scheme_sub[[key_col]]
  
  raw_levels <- if (is.factor(col_vals)) {
    levels(col_vals)
  } else {
    as.character(unique(col_vals[!is.na(col_vals)]))
  }
  
  if (!is.null(base)) {
    new_levels <- c(
      raw_levels[raw_levels == base],
      raw_levels[raw_levels != base]
    )
  } else if (!grepl("\\[", fml_str)) {
    new_levels <- raw_levels
  } else {
    new_levels <- NULL
  }
  
  new_levels
}


#' Computes Benjamini-Hochberg Adjusted P-Values for Thresholded P-Values
#'
#' Filters column-wise p-values against `pval_cutoff` (setting values above the
#' cutoff to `NA_real_`), applies Benjamini-Hochberg false discovery rate
#' adjustment per column, appends adjusted p-value columns renamed from `pVal`
#' to `adjP`, and formats matching `pVal` and `adjP` columns in scientific
#' notation.
#'
#' @param df_pval Data frame or matrix containing p-value columns.
#' @param pval_cutoff Numeric scalar threshold; p-values greater than
#'   `pval_cutoff` are masked with `NA_real_` prior to adjustment.
#' @inheritParams prnSig
#'
#' @return A data frame containing the original columns and corresponding
#'   Benjamini-Hochberg adjusted columns with row names preserved.
#' @noRd
my_padj <- function(df_pval, pval_cutoff) {
  pval_list <- as.list(df_pval)
  
  masked_list <- lapply(pval_list, function(col_vals) {
    ifelse(!is.na(col_vals) & (col_vals <= pval_cutoff), 1, NA_real_)
  })
  
  thresholded_list <- mapply(
    function(mask_flag, raw_pval) {
      mask_flag * raw_pval
    },
    masked_list,
    pval_list,
    SIMPLIFY = FALSE
  )
  
  adj_list <- lapply(thresholded_list, function(thresh_pval) {
    stats::p.adjust(thresh_pval, method = "BH")
  })
  
  adj_df <- dplyr::bind_cols(adj_list)
  names(adj_df) <- gsub("pVal", "adjP", names(adj_df), fixed = TRUE)
  
  rn <- rownames(df_pval)
  combined_df <- dplyr::bind_cols(
    tibble::as_tibble(df_pval, rownames = NULL),
    adj_df
  )
  
  combined_df <- combined_df |>
    dplyr::mutate(
      dplyr::across(
        dplyr::matches("pVal\\s+"),
        function(x) format(x, scientific = TRUE, digits = 2)
      ),
      dplyr::across(
        dplyr::matches("adjP\\s+"),
        function(x) format(x, scientific = TRUE, digits = 2)
      )
    )
  
  out_df <- as.data.frame(combined_df, stringsAsFactors = FALSE)
  if (!is.null(rn)) {
    rownames(out_df) <- rn
  }
  
  out_df
}


#' Summarizes Linear Model P-Values, Adjusted P-Values, and Log2 Fold Changes
#'
#' Filters contrast p-values by p-value threshold, log2 fold-change threshold,
#' and per-group measured count criteria; computes multiple-testing adjusted
#' p-values; rounds log2 ratio and fold-change columns; and combines results
#' into a summary data frame.
#'
#' @param pvals Data frame of raw p-values across contrasts.
#' @param log2rs Data frame of log2 fold changes or ratio columns across
#'   contrasts.
#' @param dfN Optional data frame or matrix of counts of measured values per
#'   sample group. Default is `NULL`.
#' @param contr_nms Optional character vector or list of contrast names. Default
#'   is `NULL`.
#' @param flat_contr_elements List of elements within a pair of quotation marks
#'   (contrast).
#' @param pval_cutoff Numeric scalar p-value cutoff. Default is `1`.
#' @param logFC_cutoff Numeric scalar fold-change cutoff converted via `log2()`.
#'   Default is `0`.
#' @param padj_method Character scalar passed as `method` to
#'   [stats::p.adjust()]. Default is `"BH"`.
#' @param is_nested Logical; are contrasts nested or not. Not yet consider a mix
#'   of nested and flat contrasts.
#' @param min_n_per_nested_group Minimum number of non-missing (`non-NA`)
#'   observations required within a scope to qualify information borrowing.
#' @inheritParams prnSig
#'
#' @return A data frame combining filtered p-values, adjusted p-values (`adjP`),
#'   and rounded log2 ratio / fold-change columns with row names preserved.
#' @noRd
lm_summary <- function(
    pvals,
    log2rs,
    dfN = NULL,
    contr_nms = NULL,
    element_pairs = NULL, 
    flat_contr_elements = NULL,
    nested_contr_elements = NULL, 
    is_nested = FALSE, 
    pval_cutoff = 1,
    logFC_cutoff = 0,
    min_n_per_nested_group = 3, 
    padj_method = "BH") {
  if (!is.numeric(pval_cutoff) || length(pval_cutoff) != 1L || is.na(pval_cutoff)) {
    stop("'pval_cutoff' must be a single non-NA numeric value.", call. = FALSE)
  }
  if (!is.numeric(logFC_cutoff) || length(logFC_cutoff) != 1L ||
      is.na(logFC_cutoff) || logFC_cutoff < 0) {
    stop("'logFC_cutoff' must be a single non-NA numeric value greater than or equal to 0.", call. = FALSE)
  }
  
  ids <- rownames(pvals)
  n_contrs <- ncol(pvals)
  fc_cutoff_log2 <- log2(logFC_cutoff)
  
  if (TRUE) {
    # NO mapply: 'nested_contr_elements' can be NULL
    pass_counts <- vector("list", length(flat_contr_elements))
    
    # By each contrast
    for (i in seq_along(pass_counts)) {
      pass_counts[[i]] <- check_contr_counts(
        nested_contr_elements = nested_contr_elements[[i]], 
        flat_contr_elements = flat_contr_elements[[i]], 
        min_n_per_nested_group = min_n_per_nested_group, 
        dfN = dfN
      )
    }
  } else {
    pass_counts <- lapply(flat_contr_elements, function(x) {
      valid_cols <- intersect(x, colnames(dfN))
      if (!length(valid_cols)) {
        return(rep(FALSE, nrow(dfN)))
      }
      dfN_sub <- dfN[, valid_cols, drop = FALSE]
      # At least one group with >= 2 measures; 
      # also consistent with impute all_NA groups
      rowSums(dfN_sub > 1, na.rm = TRUE) > 0
    })
  }

  pass_pvals <- lapply(pvals, function(x) x <= pval_cutoff)
  pass_fcs <- lapply(log2rs, function(x) abs(x) >= fc_cutoff_log2)
  
  pass_all <- vector("list", n_contrs)
  for (i in seq_len(n_contrs)) {
    criteria_list <- list(pass_pvals[[i]], pass_fcs[[i]], pass_counts[[i]])
    combined_mask <- Reduce(`&`, criteria_list)
    pass_all[[i]] <- ifelse(isTRUE_vec(combined_mask), combined_mask, NA)
  }
  
  filtered_pvals <- purrr::map2(pvals, pass_all, function(pval_col, mask_col) {
    pval_col * mask_col
  })
  
  adj_cols <- lapply(filtered_pvals, function(p) {
    stats::p.adjust(p, method = padj_method)
  })
  
  adj_df <- as.data.frame(adj_cols, check.names = FALSE)
  names(adj_df) <- gsub("pVal", "adjP", names(adj_df), fixed = TRUE)
  if (!is.null(ids)) {
    rownames(adj_df) <- ids
  }
  
  adj_tbl <- tibble::rownames_to_column(adj_df, var = "rowname")
  pval_tbl <- tibble::as_tibble(filtered_pvals, rownames = NULL)
  
  res_padj <- dplyr::bind_cols(pval_tbl, adj_tbl) |>
    tibble::column_to_rownames(var = "rowname")
  
  rounded_log2rs <- log2rs |>
    dplyr::mutate(
      dplyr::across(
        dplyr::matches("^log2Ratio|^FC\\s*\\("),
        function(col_vals) round(col_vals, digits = 2L)
      )
    )
  
  if (!is.null(ids)) {
    rownames(rounded_log2rs) <- ids
  }
  
  cbind.data.frame(res_padj, rounded_log2rs, stringsAsFactors = FALSE)
}


#' Filter proteins by group-level replicate counts and missingness
#'
#' Evaluates group-level non-missing observation counts (`dfN`) against two
#' completeness rules across specified contrast pairs and group sets.
#'
#' @param dfN Numeric matrix or data frame of non-missing sample counts per
#'   protein (rows) and experimental group (columns).
#' @param flat_contr_elements List of elements within a pair of quotation marks
#'   (contrast).
#'
#' @param nested_contr_elements Elements under a contrast at a nested structure.
#' @param min_n_per_nested_group Minimum number of non-missing (`non-NA`)
#'   observations required within a scope to qualify information borrowing.
#' @return A logical vector indicating proteins that pass both filtering
#'   criteria across all blocks in `element_pairs` and `flat_contr_elements`.
check_contr_counts <- function (
    nested_contr_elements = NULL, flat_contr_elements = NULL, dfN = NULL, 
    min_n_per_nested_group = 3L) {
  if (is.null(dfN) || is.null(flat_contr_elements) || 
      !length(flat_contr_elements)) {
    return(NULL)
  }
  
  ### By a contrast
  # All-NA groups was previously handled to obtain pVals and log2FCs.
  # Now check the veracity of information neighbors
  # 
  # (1) At least half of the element groups with >= 2 measures; 
  # (2) At least half of the element groups are not all-NA values 
  #     at n_grps = 2 or 1/4 at n_grps = 4
  # Also consistent with impute all_NA groups
  
  cnms <- colnames(dfN)

  # (1) In each pair of elements under the current contrast, 
  # at least one group has >= min_n_per_nested_group counts of measures.
  if (!is.null(nested_contr_elements)) {
    ok_nested_contr_elements <- lapply(
      nested_contr_elements, function (p) {
        valid_cols <- intersect(p, cnms)
        
        n_grps <- length(valid_cols)
        if (!n_grps) {
          return(rep(FALSE, nrow(dfN)))
        }
        if(n_grps != 2) {
          stop("Developer: expect exactly two columns of data.")
        }
        dfN_sub <- dfN[, valid_cols, drop = FALSE]
        
        sparse_group_allowance <- ceiling(max(1, n_grps / 2))
        all_na_group_allowance <- floor(max(1, n_grps / 4))
        
        (rowSums(dfN_sub >= min_n_per_nested_group, na.rm = TRUE) >= sparse_group_allowance) & 
          (rowSums(dfN_sub == 0, na.rm = TRUE) <= all_na_group_allowance)
      }
    )
    ok_nested_contr_elements <- Reduce(`&`, ok_nested_contr_elements)
  } else {
    ok_nested_contr_elements <- NULL
  }
  
  # [x] For both nested and flat contrasts.
  # Under the contrast, the number of completely missing groups <= .25 (1/4).
  if (!is.null(flat_contr_elements)) {
    valid_cols <- intersect(flat_contr_elements, cnms)
    n_grps <- length(valid_cols)
    if (!n_grps) {
      return(rep(FALSE, nrow(dfN)))
    }
    dfN_sub <- dfN[, valid_cols, drop = FALSE]
    
    sparse_group_allowance <- ceiling(max(1, n_grps / 2))
    all_na_group_allowance <- floor(max(1, n_grps / 4))
    
    ok_flat_contr_elements <- (rowSums(dfN_sub >= 2, na.rm = TRUE) >= sparse_group_allowance) &
      (rowSums(dfN_sub == 0, na.rm = TRUE) <= all_na_group_allowance)
  } else {
    ok_flat_contr_elements <- NULL
  }

  if (!(is.null(ok_nested_contr_elements) | is.null(ok_flat_contr_elements))) {
    ok_flat_contr_elements <- ok_flat_contr_elements & ok_nested_contr_elements
  }
  
  ok_flat_contr_elements
}


#' Validates Contrast Names and Design Column Sample Counts
#'
#' Checks `contr_nms` for duplicate contrast names and warns when any column in
#' `design` has only a single sample assigned (`colSums(design) == 1`).
#'
#' @param contr_nms Character vector of contrast names to check for
#'   duplicates.
#' @param design Numeric matrix or data frame representing the model design or
#'   contrast indicator matrix.
#' @param formula Formula object, call, or character string used in warning
#'   messages.
#'
#' @return Invisible `NULL`. Called for validation side effects.
#' @noRd
check_contrast_names <- function(contr_nms, design, formula) {
  dups <- which(duplicated(contr_nms))
  if (length(dups) > 0L) {
    stop(
      "Duplicated contrasts found: ",
      paste(contr_nms[dups], collapse = ", "),
      call. = FALSE
    )
  }
  
  if (!is.null(design) && length(design) > 0L) {
    col_sums <- colSums(design, na.rm = TRUE)
    single_sample <- !is.na(col_sums) & (col_sums == 1)
    
    if (any(single_sample)) {
      fml_str <- paste(as.character(formula), collapse = " ")
      bad_names <- names(col_sums)[single_sample]
      warning(
        "Single sample condition: ",
        paste(bad_names, collapse = ", "),
        " under `",
        fml_str,
        "`.",
        call. = FALSE
      )
    }
  }
  
  invisible(NULL)
}


#' Runs Single-Channel Modeling Across Formula Design Specifications
#'
#' Iterates over a list of contrast design specifications (`fml_ops`), invokes
#' [model_onechannel()] for each specification, and combines the resulting
#' model tables column-wise.
#'
#' @param fml_ops List of formula design specifications produced by
#'   [prepFml()] or [prep_formula_design()]. Default is `NULL`.
#' @param formula Optional formula or contrast specification passed to
#'   [model_onechannel()]. Default is `NULL`.
#' @param id Character scalar naming the feature identifier column.
#' @param flatten Logical scalar indicating whether contrast elements are
#'   flattened across contrasts. Default is `TRUE`.
#' @param label_scheme_sub Data frame containing sample metadata and group
#'   assignments.
#' @inheritParams model_onechannel
#'
#' @return A data frame combining the per-specification outputs from
#'   [model_onechannel()] via [dplyr::bind_cols()].
#' @noRd
hmodel_onechannel <- function(
    fml_ops = NULL,
    formula = NULL,
    dfR = NULL,
    dfI = NULL,
    id,
    flatten = TRUE,
    min_n_per_nested_group = 3L, 
    label_scheme_sub,
    complete_cases = FALSE,
    impute_group_na = TRUE,
    perc_baseline_intensity = 1e-4,
    abs_baselne_intensity = 1e5,
    method = "limma",
    padj_method = "BH",
    var_cutoff = 1e-3,
    pval_cutoff = 1.00,
    logFC_cutoff = log2(1),
    ...) {
  if (!length(fml_ops) || is.null(fml_ops)) {
    return(dplyr::tibble())
  }
  
  non_fml_dots <- rlang::enexprs(...)
  df_op <- vector("list", length(fml_ops))
  
  for (i in seq_along(df_op)) {
    df_op[[i]] <- model_onechannel(
      fml_ops = fml_ops[[i]],
      formula = formula,
      dfR = dfR,
      dfI = dfI,
      id = id,
      label_scheme_sub = label_scheme_sub,
      complete_cases = complete_cases,
      impute_group_na = impute_group_na,
      perc_baseline_intensity = perc_baseline_intensity,
      abs_baselne_intensity = abs_baselne_intensity,
      min_n_per_nested_group = min_n_per_nested_group, 
      method = method,
      padj_method = padj_method,
      var_cutoff = var_cutoff,
      pval_cutoff = pval_cutoff,
      logFC_cutoff = logFC_cutoff,
      !!!non_fml_dots
    )
  }
  
  dplyr::bind_cols(df_op)
}


#' Fits Linear and Mixed-Effect Models for Single-Channel Contrast Formulas
#'
#' Fits single-channel linear models across contrast design specifications,
#' optionally performs baseline-informed group NA imputation and blocking via
#' random effects, summarizes p-values, adjusted p-values, and log2 fold
#' changes, and appends any features filtered out prior to modeling.
#'
#' @param fml_ops Optional precomputed list of contrast design specifications
#'   from [prepFml()] or [prep_formula_design()]. Default is `NULL`.
#' @param formula Optional formula or contrast expression specifying model
#'   terms, contrasts, and random effects. Default is `NULL`.
#' @param dfR Optional data frame or matrix of log2 ratios or reporter values.
#'   Default is `NULL`.
#' @param dfI Optional data frame or matrix of feature intensities used for
#'   missing-value counting and group imputation. Default is `NULL`.
#' @param id Character scalar naming the feature identifier column.
#' @param flatten Logical scalar indicating whether contrast elements are
#'   flattened across contrasts. Default is `TRUE`.
#' @param label_scheme_sub Data frame containing sample metadata and group
#'   labels.
#' @param complete_cases Logical scalar; if `TRUE`, retains only complete rows
#'   in `dfR` prior to variance filtering. Default is `FALSE`.
#' @param impute_group_na Logical scalar; if `TRUE` and `dfI` is supplied,
#'   performs baseline-informed group missing-value imputation. Default is
#'   `TRUE`.
#' @param perc_baseline_intensity Numeric scalar percentile used to estimate
#'   baseline intensity thresholds. Default is `1e-4`.
#' @param abs_baselne_intensity Numeric scalar absolute baseline intensity floor.
#'   Default is `1e5`.
#' @param method Character scalar specifying the modeling method. Default is
#'   `"limma"`.
#' @param padj_method Character scalar passed to [stats::p.adjust()]. Default is
#'   `"BH"`.
#' @param var_cutoff Numeric scalar variance quantile cutoff passed to
#'   [filterData()]. Default is `1e-3`.
#' @param pval_cutoff Numeric scalar p-value cutoff passed to [lm_summary()].
#'   Default is `1.00`.
#' @param logFC_cutoff Numeric scalar fold-change cutoff passed to
#'   [lm_summary()]. Default is `log2(1)`.
#' @param ... Additional arguments passed to [prepFml()].
#' @param min_n_per_nested_group Minimum number of non-missing (`non-NA`)
#'   observations required within a scope to qualify information borrowing.
#' @inheritParams info_anal
#' @inheritParams gspaTest
#' @inheritParams prnSig
#'
#' @importFrom MASS ginv
#' @return A data frame of modeling results across contrasts, including rows
#'   removed during filtering.
#' @noRd
model_onechannel <- function(
    fml_ops = NULL,
    formula = NULL,
    dfR = NULL,
    dfI = NULL,
    id,
    flatten = TRUE,
    min_n_per_nested_group = 3L, 
    label_scheme_sub,
    complete_cases = FALSE,
    impute_group_na = TRUE,
    perc_baseline_intensity = 1e-4,
    abs_baselne_intensity = 1e5,
    method = "limma",
    padj_method = "BH",
    var_cutoff = 1e-3,
    pval_cutoff = 1.00,
    logFC_cutoff = log2(1),
    ...) {
  old_warn <- getOption("warn")
  options(warn = 1L)
  on.exit(options(warn = old_warn), add = TRUE)
  
  if (is.null(fml_ops)) {
    fml_ops <- prepFml(
      formula = formula,
      label_scheme_sub = label_scheme_sub,
      flatten = flatten,
      ...
    )
  }
  
  elements <- fml_ops[["elements"]]
  contr_mat <- fml_ops[["contr_mat"]]
  design <- fml_ops[["design"]]
  key_col <- fml_ops[["key_col"]]
  random_vars <- fml_ops[["random_vars"]]
  
  # Contrasts: Split by contrasts (quotation marks)
  contr_nms <- colnames(contr_mat)
  
  # Split by the first '-' within each pair of parentheses; otherwise NULL.
  # (Contains '-' for nested contrasts)
  sub_contrs <- fml_ops[["sub_contrs"]]
  is_nested <- length(sub_contrs) > 0
  
  label_scheme_sub_sub <- fml_ops[["label_scheme_sub_sub"]]
  
  check_contrast_names(
    contr_nms = contr_nms,
    design = design,
    formula = formula
  )
  
  df_nms <- tibble::tibble(!!rlang::sym(id) := rownames(dfR))
  
  if (isTRUE(complete_cases)) {
    dfR <- dfR[stats::complete.cases(dfR), , drop = FALSE]
  }
  
  sids <- label_scheme_sub_sub[["Sample_ID"]]
  dfR <- filterData(dfR, var_cutoff = var_cutoff)
  dfR <- dfR[, sids, drop = FALSE]
  
  if (!is.null(dfI)) {
    dfI <- dfI[, sids, drop = FALSE]
    dfI <- dfI[rownames(dfI) %in% rownames(dfR), , drop = FALSE]
    
    if (!identical(colnames(dfI), colnames(dfR))) {
      stop("Developer: Check mismatches between Intensity and Ratio data.", call. = FALSE)
    }
    if (!identical(nrow(dfI), nrow(dfR))) {
      stop("Developer: Check mismatches between Intensity and Ratio data.", call. = FALSE)
    }
  }
  
  dfN <- count_non_na(
    dfR = dfR,
    dfI = dfI,
    label_scheme_sub = label_scheme_sub_sub,
    col_group = key_col
  )
  ugrps <- attr(dfN, "ugrps")
  n_ugrps <- length(ugrps)
  
  # List of all possible paired comparisons in a term
  element_pairs <- local({
    flat_contrs <- if (is_nested) {
      unique(unlist(sub_contrs, recursive = FALSE))
    } else {
      unique(contr_nms)
    }
    
    lapply(flat_contrs, find_flat_contrast_elements)
  })
  # stopifnot(all(lengths(element_pairs) == 2))

  if (sum(lengths(element_pairs)) > n_ugrps) {
    warning(
      "Duplicated groups in\n",
      paste(unlist(element_pairs), collapse = ", "),
      "\nPartial imputation from the last occurrence will be used.\n",
      "Consider using 'flatten = FALSE'.",
      call. = FALSE
    )
  }
  
  sid_pairs <- lapply(element_pairs, function(grp_pair) {
    label_scheme_sub_sub |>
      dplyr::filter(.data[[key_col]] %in% grp_pair) |>
      dplyr::pull("Sample_ID")
  })
  
  # List of elements by each contrast (delimited by a pair of quotation marks)
  flat_contr_elements <- lapply(contr_nms, function(x) {
    unique(find_flat_contrast_elements(x))
  })
  
  # Nested list of elements by each contrast (delimited by sub-contrast - a pair of parenthesis)
  nested_contr_elements <- if (is_nested) {
    lapply(sub_contrs, function(x) {
      unique(find_nested_contrast_elements(x))
    })
  } else {
    NULL
  }
  
  if (isTRUE(impute_group_na) && !is.null(dfI)) {
    dfI[dfI < 1.0] <- 1.0
    
    ans_base_y <- base_sigtest_y(
      dfR = dfR,
      dfI = dfI,
      elements = elements,
      key_col = key_col,
      perc_baseline_intensity = perc_baseline_intensity,
      abs_baselne_intensity = abs_baselne_intensity,
      label_scheme_sub_sub = label_scheme_sub_sub,
      seed = 1234L
    )
    dfsR <- ans_base_y[["log2R"]]
    dfsI <- ans_base_y[["Intensity"]]
    ys_base <- ans_base_y[["baseline"]]
    
    mapply(
      function(r_mat, i_mat) {
        if (!identical(rownames(r_mat), rownames(i_mat))) {
          stop("Developer: check for mismatched row names.", call. = FALSE)
        }
        if (!identical(colnames(r_mat), colnames(i_mat))) {
          stop("Developer: check for mismatched column names.", call. = FALSE)
        }
        NULL
      },
      dfsR,
      dfsI
    )
    
    # [x] A pair of parentheses (sub-contrast) defines the data scope.
    # [x] Update data by each sub-contrast within a contrast (quotation marks).
    # [x] Assume each group shows up once within a contrast, 
    #     which is the case for translocation assessment by Delta-of-delta.
    # [x] Otherwise, later group imputation will overwrite the previous, e.g, 
    #     use (A+B-C/2) an avoid (A-C)+(B-C). 
    # 
    # [x] Try to stick to the convention of no duplicated groups in a contrast.
    
    if (is_nested) {
      for (i in seq_along(element_pairs)) {
        # By sub-contrast
        pairi <- element_pairs[[i]]
        sidsi <- sid_pairs[[i]]
        
        ans2 <- impute_baseline_ints(
          dfsR = dfsR[pairi],
          dfsI = dfsI[pairi],
          dfR = dfR[, sidsi, drop = FALSE],
          dfI = dfI[, sidsi, drop = FALSE],
          ys_base = ys_base[pairi],
          min_n_per_nested_group = min_n_per_nested_group, 
          sample_ids = sidsi
        )
        dfI[, sidsi] <- ans2[["Intensity"]]
        dfR[, sidsi] <- ans2[["log2R"]]
        
        tempi <- sep_data_by_group(
          elements = elements,
          dfR = dfR,
          dfI = dfI,
          sids = sids,
          key_col = key_col,
          label_scheme = label_scheme_sub_sub
        )
        dfsI <- lapply(tempi, function(item) item[["Intensity"]])
        dfsR <- lapply(tempi, function(item) item[["log2R"]])
      }
      
      dfI <- dfI[, sids, drop = FALSE]
      dfR <- dfR[, sids, drop = FALSE]
    } else {
      ans2 <- impute_baseline_ints(
        dfsR = dfsR,
        dfsI = dfsI,
        dfR = dfR,
        dfI = dfI,
        ys_base = ys_base,
        min_n_per_nested_group = min_n_per_nested_group, 
        sample_ids = sids
      )
      dfI <- ans2[["Intensity"]]
      dfR <- ans2[["log2R"]]
      dfI <- dfI[, sids, drop = FALSE]
      dfR <- dfR[, sids, drop = FALSE]
    }
  }
  
  n_samples <- ncol(dfR)
  if (n_samples < 4L) {
    fml_label <- paste(as.character(formula), collapse = " ")
    warning(
      fml_label,
      ": the total number of samples is ",
      n_samples,
      ".\nMay need more samples for statistical tests.",
      call. = FALSE
    )
  }
  
  if (length(random_vars)) {
    if (length(random_vars) > 1L) {
      warning(
        "Uses only the first random variable: ",
        random_vars[1L],
        call. = FALSE
      )
    }
    
    design_random <- label_scheme_sub_sub[[random_vars[1L]]]
    corfit <- suppressWarnings(
      limma::duplicateCorrelation(
        dfR,
        design = design,
        block = design_random
      )
    )
    
    fit <- suppressWarnings(
      limma::lmFit(
        dfR,
        design = design,
        block = design_random,
        correlation = corfit$consensus
      ) |>
        limma::contrasts.fit(contr_mat) |>
        limma::eBayes()
    )
  } else {
    fit <- suppressWarnings(
      limma::lmFit(dfR, design = design) |>
        limma::contrasts.fit(contr_mat) |>
        limma::eBayes()
    )
  }
  
  print(design)
  print(contr_mat)
  
  log2rs <- data.frame(fit$coefficients, check.names = FALSE)
  pvals <- data.frame(fit$p.value, check.names = FALSE)
  names(log2rs) <- paste0("log2Ratio (", names(log2rs), ")")
  names(pvals) <- paste0("pVal (", names(pvals), ")")
  
  if (!identical(rownames(dfN), rownames(pvals))) {
    stop("Developer: check for mismatches.", call. = FALSE)
  }
  
  res_lm <- lm_summary(
    pvals = pvals,
    log2rs = log2rs,
    dfN = dfN,
    contr_nms = contr_nms,
    element_pairs = element_pairs, 
    flat_contr_elements = flat_contr_elements,
    nested_contr_elements = nested_contr_elements, 
    is_nested = is_nested, 
    min_n_per_nested_group = min_n_per_nested_group, 
    pval_cutoff = pval_cutoff,
    logFC_cutoff = logFC_cutoff,
    padj_method = padj_method
  )
  
  missing_mask <- !(df_nms[[id]] %in% rownames(res_lm))
  bads <- df_nms[missing_mask, , drop = FALSE] |>
    tibble::column_to_rownames(var = id)
  
  df_op <- dplyr::bind_rows(res_lm, bads)
  
  replace_na_vals <- FALSE
  if (isTRUE(replace_na_vals)) {
    df_op <- df_op |>
      dplyr::mutate(
        dplyr::across(
          dplyr::matches("^(pVal \\(|adjP \\()"),
          function(col_vals) tidyr::replace_na(as.numeric(col_vals), 1)
        ),
        dplyr::across(
          dplyr::matches("^log2Ratio \\("),
          function(col_vals) tidyr::replace_na(col_vals, 0.0)
        ),
        dplyr::across(
          dplyr::matches("^FC \\("),
          function(col_vals) tidyr::replace_na(col_vals, 1.0)
        )
      )
  }
  
  df_op
}


#' Performs Statistical Significance Testing Across Formulas and Contrasts
#'
#' Filters and prepares data matrices, saves formula configurations to disk,
#' computes linear or mixed-effects models across formula specifications via
#' [model_onechannel()] or [hmodel_onechannel()], appends test outputs to the
#' input data frame, formats p-value and adjusted p-value columns, and writes
#' formatted text and Excel deliverables.
#'
#' @param df Input data frame containing expression or ratio measurements along
#'   with feature metadata columns.
#' @param id Character scalar naming the feature identifier column (e.g.,
#'   `"pep_seq"`, `"pep_seq_mod"`, `"prot_acc"`, or `"gene"`).
#' @param label_scheme_sub Data frame containing sample metadata and group
#'   assignments.
#' @param flatten Logical scalar; if `TRUE`, flattens contrast designs into a
#'   single modeling table. Default is `TRUE`.
#' @param scale_log2r Logical scalar indicating whether to log2-scale ratio
#'   data during matrix preparation. Default is `TRUE`.
#' @param complete_cases Logical scalar; if `TRUE`, retains only complete cases
#'   prior to variance filtering. Default is `FALSE`.
#' @param impute_na Logical scalar indicating whether overall missing-value
#'   imputation was applied. Default is `FALSE`.
#' @param impute_group_na Logical scalar; if `TRUE`, performs baseline-informed
#'   group NA imputation. Default is `TRUE`.
#' @param perc_baseline_intensity Numeric scalar percentile used for baseline
#'   intensity calculations. Default is `1e-4`.
#' @param abs_baselne_intensity Numeric scalar absolute baseline intensity
#'   floor. Default is `1e5`.
#' @param rm_allna Logical scalar indicating whether all-NA columns should be
#'   removed during preparation. Default is `FALSE`.
#' @param method_replace_na Character scalar specifying simple missing-value
#'   replacement strategies (e.g., `"none"` or `"min"`). Default is `"none"`.
#' @param filepath Character scalar giving the target output directory path.
#' @param filename Character scalar giving the target output file name base.
#' @param method Character scalar specifying the modeling method passed to
#'   [model_onechannel()].
#' @param padj_method Character scalar specifying the p-value adjustment method.
#' @param var_cutoff Numeric scalar variance quantile cutoff for filtering features.
#' @param pval_cutoff Numeric scalar raw p-value cutoff.
#' @param logFC_cutoff Numeric scalar fold-change cutoff.
#' @param data_type Character scalar specifying the dataset entity type, either
#'   `"Peptide"` or `"Protein"`.
#' @param anal_type Character scalar defining the analysis workflow type.
#' @param ... Dynamic dots containing filter, arrange, and formula specifications.
#'
#' @return Invisibly returns `df_op`, the combined data frame containing original
#'   metadata, calculated ratios, log2 fold changes, p-values, and adjusted p-values.
#' @noRd
sigTest <- function(
    df,
    id,
    label_scheme_sub,
    flatten = TRUE,
    scale_log2r = TRUE,
    complete_cases = FALSE,
    impute_na = FALSE,
    impute_group_na = TRUE,
    perc_baseline_intensity = 1e-4,
    abs_baselne_intensity = 1e5,
    rm_allna = FALSE,
    min_n_per_nested_group = 3L, 
    method_replace_na = "none",
    filepath,
    filename,
    method,
    padj_method,
    var_cutoff,
    pval_cutoff,
    logFC_cutoff,
    data_type,
    anal_type,
    ...) {
  old_warn <- getOption("warn")
  options(warn = 1L)
  on.exit(options(warn = old_warn), add = TRUE)
  
  dat_dir <- get_gl_dat_dir()
  
  stopifnot(vapply(
    c(var_cutoff, pval_cutoff, logFC_cutoff),
    is.numeric,
    logical(1L)
  ))
  
  dots <- rlang::enexprs(...)
  lang_dots <- dots[vapply(dots, is.language, logical(1L))]
  filter_dots <- lang_dots[grepl("^filter_", names(lang_dots))]
  arrange_dots <- lang_dots[grepl("^arrange_", names(lang_dots))]
  dots <- dots[!dots %in% c(filter_dots, arrange_dots)]
  non_fml_dots <- dots[!purrr::map_lgl(dots, is_formula)]
  dots <- dots[purrr::map_lgl(dots, is_formula)]
  
  if (id %in% c("pep_seq", "pep_seq_mod")) {
    pepSig_formulas <- dots
    save(
      pepSig_formulas,
      file = file.path(dat_dir, "Calls/pepSig_formulas.rda")
    )
    rm(list = "pepSig_formulas")
  } else if (id %in% c("prot_acc", "gene")) {
    if (!length(dots)) {
      dots <- concat_fml_dots()
    }
    
    prnSig_formulas <- dots
    save(
      prnSig_formulas,
      file = file.path(dat_dir, "Calls", "prnSig_formulas.rda")
    )
    rm(list = "prnSig_formulas")
  }
  
  fn_prefix2 <- if (impute_na) "_impNA_pVals.txt" else "_pVals.txt"
  
  tempdata <- df |>
    filters_in_call(!!!filter_dots) |>
    arrangers_in_call(!!!arrange_dots) |>
    prepDM(
      id = id,
      scale_log2r = scale_log2r,
      sub_grp = label_scheme_sub$Sample_ID,
      anal_type = anal_type,
      rm_allna = rm_allna
    )
  dfR <- tempdata[["log2R"]]
  dfI <- tempdata[["Intensity"]]
  rm(list = "tempdata")
  
  label_scheme_sub <- label_scheme_sub |>
    dplyr::filter(.data$Sample_ID %in% colnames(dfR))
  
  dfR <- local({
    if (!impute_na && identical(method_replace_na, "min")) {
      row_mins <- apply(dfR, 1L, FUN = min, na.rm = TRUE)
      row_sds <- apply(dfR, 1L, FUN = stats::sd, na.rm = TRUE)
      row_sds[is.na(row_sds)] <- 5e-3
      n_nas <- rowSums(is.na(dfR))
      
      for (i in seq_along(row_mins)) {
        n_i <- n_nas[[i]]
        if (n_i > 0L) {
          vals <- stats::rnorm(
            n_i,
            mean = row_mins[[i]] - 1,
            sd = row_sds[[i]] / 5
          )
          x <- dfR[i, ]
          x[is.na(x)] <- vals
          dfR[i, ] <- x
        }
      }
    }
    dfR
  })
  
  fml_ops <- lapply(
    dots,
    prepFml,
    label_scheme_sub = label_scheme_sub,
    flatten = flatten,
    ...
  )
  
  df_op <- vector("list", length(dots))
  names(df_op) <- names(fml_ops)
  
  for (i in seq_along(df_op)) {
    dots_i <- dots[[i]]
    fml_ops_i <- fml_ops[[i]]
    
    if (flatten) {
      df_op[[i]] <- model_onechannel(
        formula = dots_i,
        fml_ops = fml_ops_i,
        dfR = dfR,
        dfI = dfI,
        id = id,
        label_scheme_sub = label_scheme_sub,
        complete_cases = complete_cases,
        impute_group_na = impute_group_na,
        perc_baseline_intensity = perc_baseline_intensity,
        abs_baselne_intensity = abs_baselne_intensity,
        min_n_per_nested_group = min_n_per_nested_group, 
        method = method,
        padj_method = padj_method,
        var_cutoff = var_cutoff,
        pval_cutoff = pval_cutoff,
        logFC_cutoff = logFC_cutoff,
        !!!non_fml_dots
      )
    } else {
      df_op[[i]] <- hmodel_onechannel(
        formula = dots_i,
        fml_ops = fml_ops_i,
        dfR = dfR,
        dfI = dfI,
        id = id,
        label_scheme_sub = label_scheme_sub,
        complete_cases = complete_cases,
        impute_group_na = impute_group_na,
        perc_baseline_intensity = perc_baseline_intensity,
        abs_baselne_intensity = abs_baselne_intensity,
        min_n_per_nested_group = min_n_per_nested_group, 
        method = method,
        padj_method = padj_method,
        var_cutoff = var_cutoff,
        pval_cutoff = pval_cutoff,
        logFC_cutoff = logFC_cutoff,
        !!!non_fml_dots
      )
    }
  }
  
  df_op <- do.call("cbind", df_op)
  
  local({
    dir.create(
      file.path(dat_dir, "Calls"),
      recursive = TRUE,
      showWarnings = FALSE
    )
    
    type <- if (identical(data_type, "Peptide")) {
      "pep"
    } else if (identical(data_type, "Protein")) {
      "prn"
    } else {
      stop("`data_type` needs to be either `Peptide` or `Protein`.")
    }
    
    file <- paste0(type, "Sig_imp", if (impute_na) "TRUE" else "FALSE", ".rda")
    
    call_pars <- as.list(c(
      scale_log2r = scale_log2r,
      complete_cases = complete_cases,
      impute_na = impute_na
    ))
    
    save(call_pars, file = file.path(dat_dir, "Calls", file))
  })
  
  df_op <- df_op |>
    tibble::rownames_to_column(id) |>
    dplyr::mutate(
      !!rlang::sym(id) := forcats::fct_na_value_to_level(!!rlang::sym(id))
    ) |>
    dplyr::right_join(df, y = _, by = id)
  
  tempdata <- df_op |>
    dplyr::mutate(
      dplyr::across(
        dplyr::matches("pVal\\s+"),
        function(x) format(x, scientific = TRUE, digits = 2L)
      ),
      dplyr::across(
        dplyr::matches("adjP\\s+"),
        function(x) format(x, scientific = TRUE, digits = 2L)
      )
    )
  
  utils::write.table(
    tempdata,
    file = file.path(filepath, paste0(data_type, fn_prefix2)),
    sep = "\t",
    col.names = TRUE,
    row.names = FALSE
  )
  
  wb <- openxlsx::createWorkbook("proteoQ")
  openxlsx::addWorksheet(wb, sheetName = "Results")
  openxlsx::writeData(wb, sheet = "Results", tempdata)
  openxlsx::saveWorkbook(
    wb,
    file = file.path(filepath, paste0(data_type, "_pVals.xlsx")),
    overwrite = TRUE
  )
  
  invisible(df_op)
}


#' Imputes All-NA Group Intensities Using Complementary Group Means
#'
#' Identifies rows where all intensity values in group `g` are missing while at
#' least one complementary group has three or more non-missing values, then
#' updates those rows using the minimum of baseline intensities `b` and mean
#' complementary intensities across other groups.
#'
#' @param dfRg Data frame or matrix of log2 ratios for group `g`.
#' @param dfIg Data frame or matrix of intensities for group `g`.
#' @param g Character scalar naming the target group.
#' @param b Numeric vector of baseline intensities aligned with columns of
#'   `dfIg`.
#' @param dfsR List of log2-ratio data frames or matrices across groups.
#' @param dfsI List of intensity data frames or matrices across groups.
#' @param grps Character vector of group labels corresponding to `dfsR` and
#'   `dfsI`.
#' @param min_n_per_nested_group Minimum number of non-missing (`non-NA`)
#'   observations required within a scope to qualify information borrowing.
#' @return A list containing updated `log2R` and `Intensity` objects,
#'   complementary row means (`ybars_c`), logical row indicators `rows_a` and
#'   `rows_b`, and logical flag `imp` indicating whether imputation occurred.
#' @noRd
himpute_baseline <- function(dfRg, dfIg, g, b, dfsR, dfsI, grps, min_n_per_nested_group = 3L) {
  oths <- !(grps %in% g)
  dfIc <- dfsI[oths]
  
  n_rows <- nrow(dfIg)
  n_cols <- ncol(dfIg)
  all_nas <- rowSums(is.na(dfIg)) == n_cols
  
  okc <- if (length(dfIc) > 0L) {
    comp_flags <- lapply(dfIc, function(comp_df) {
      rowSums(!is.na(comp_df), na.rm = TRUE) >= min_n_per_nested_group
    })
    Reduce(`|`, comp_flags)
  } else {
    rep(FALSE, n_rows)
  }
  
  okc_a <- all_nas & okc
  okc_b <- all_nas & !okc
  
  ybars_c <- if (length(dfIc) > 0L) {
    comp_means <- sapply(dfIc, function(comp_df) {
      rowMeans(comp_df, na.rm = TRUE)
    })
    means_vec <- rowMeans(comp_means, na.rm = TRUE)
    means_vec[is.nan(means_vec)] <- NA_real_
    means_vec
  } else {
    rep(NA_real_, n_rows)
  }
  
  if (!any(all_nas)) {
    return(list(
      log2R = dfRg,
      Intensity = dfIg,
      ybars_c = ybars_c,
      rows_a = okc_a,
      rows_b = okc_b,
      imp = FALSE
    ))
  }
  
  if (any(okc_a)) {
    ybars_c_sub <- ybars_c[okc_a]
    for (j in seq_len(n_cols)) {
      b_j <- rep(b[[j]], length.out = length(ybars_c_sub))
      dfIg[okc_a, j] <- pmin(b_j, ybars_c_sub, na.rm = TRUE)
    }
  }
  
  list(
    log2R = dfRg,
    Intensity = dfIg,
    ybars_c = ybars_c,
    rows_a = okc_a,
    rows_b = okc_b,
    imp = TRUE
  )
}


#' Imputes Baseline Group Intensities and Updates Log2 Ratios
#'
#' Runs `himpute_baseline()` across each group in `dfsR` and `dfsI`,
#' optionally overwrites low-quality rows per group when
#' `impute_low_qualities` is `TRUE`, binds and orders columns by `sample_ids`,
#' and recomputes `log2R` values for rows flagged in `rows_a` relative to row
#' mean intensities.
#'
#' @param dfsR Named list of group-level `log2R` data frames or matrices.
#' @param dfsI Named list of group-level intensity data frames or matrices
#'   aligned with `dfsR`.
#' @param dfR Data frame or matrix of full-dataset `log2R` values (accepted
#'   in the signature; reconstructed from group outputs in the returned list).
#' @param dfI Data frame or matrix of full-dataset intensities (accepted in
#'   the signature; reconstructed from group outputs in the returned list).
#' @param ys_base List or vector of baseline intensity inputs passed per group
#'   as `b` to `himpute_baseline()` (in `prepTrend()`, a named list of group
#'   baseline vectors from `base_sigtest_y()`).
#' @param sample_ids Character vector specifying the column order for the
#'   combined `Intensity` and `log2R` tables.
#' @param impute_low_qualities Logical scalar. If `TRUE`, for rows flagged as
#'   `TRUE` in each group's `rows_b` logical vector, sets `log2R` to
#'   `replace_lows_by` and `Intensity` to the row-wise mean of `ybars_c`
#'   across groups (with `NaN` set to `NA_real_`). Default is `FALSE`.
#' @param replace_lows_by Numeric scalar replacement value assigned to `log2R`
#'   on flagged `rows_b` rows when `impute_low_qualities = TRUE`. Default is
#'   `0.0`.
#' @param max_fold Numeric scalar accepted in the signature (not currently
#'   referenced inside `impute_baseline_ints()`). Default is `100`.
#'
#' @return A named list containing:
#'   \itemize{
#'     \item `log2R`: Combined data frame of `log2R` values ordered by
#'       `sample_ids`, with rows in `rows_a` recomputed as
#'       `log2(sub_I / rowMeans(sub_I, na.rm = TRUE))` (`NaN` converted to
#'       `NA_real_`).
#'     \item `Intensity`: Combined data frame of imputed intensities ordered by
#'       `sample_ids`.
#'     \item `rows_a`: Integer vector of row indices where the combined
#'       logical `rows_a` mask across groups is `TRUE`.
#'     \item `rows_b`: Integer vector of row indices where the combined
#'       logical `rows_a` mask is `FALSE` (`which(!rows_a)`).
#'   }
#' @noRd
impute_baseline_ints <- function(
    dfsR,
    dfsI,
    dfR,
    dfI,
    ys_base,
    sample_ids,
    min_n_per_nested_group = 3L, 
    impute_low_qualities = FALSE,
    replace_lows_by = 0.0,
    max_fold = 100) {
  grps <- names(dfsR)
  
  ans <- mapply(
    himpute_baseline,
    dfRg = dfsR,
    dfIg = dfsI,
    g = grps,
    b = ys_base,
    MoreArgs = list(
      dfsR = dfsR,
      dfsI = dfsI,
      grps = grps, 
      min_n_per_nested_group = min_n_per_nested_group
    ),
    SIMPLIFY = FALSE
  )
  
  if (isTRUE(impute_low_qualities)) {
    rows_bs <- lapply(ans, function(item) item[["rows_b"]])
    ybars_mat <- sapply(ans, function(item) item[["ybars_c"]])
    ybars_c <- rowMeans(ybars_mat, na.rm = TRUE)
    ybars_c[is.nan(ybars_c)] <- NA_real_
    
    for (i in seq_along(ans)) {
      rows_bi <- which(rows_bs[[i]])
      if (length(rows_bi) > 0L) {
        ans[[i]][["log2R"]][rows_bi, ] <- replace_lows_by
        ans[[i]][["Intensity"]][rows_bi, ] <- ybars_c[rows_bi]
      }
    }
  }
  
  imp_list <- lapply(ans, function(item) item[["Intensity"]])
  ratio_list <- lapply(ans, function(item) item[["log2R"]])
  
  dfI <- dplyr::bind_cols(imp_list)
  dfR <- dplyr::bind_cols(ratio_list)
  
  dfI <- dfI[, sample_ids, drop = FALSE]
  dfR <- dfR[, sample_ids, drop = FALSE]
  
  if (!identical(names(dfR), names(dfI))) {
    stop("Developer: check mismatched sample IDs.", call. = FALSE)
  }
  
  rows_a_list <- lapply(ans, function(item) item[["rows_a"]])
  rows_a <- Reduce(`|`, rows_a_list)
  
  if (any(rows_a)) {
    sub_I <- dfI[rows_a, , drop = FALSE]
    sub_means <- rowMeans(sub_I, na.rm = TRUE)
    sub_R <- log2(sweep(as.matrix(sub_I), 1L, sub_means, FUN = "/"))
    sub_R[is.nan(sub_R)] <- NA_real_
    dfR[rows_a, ] <- sub_R
  }
  
  list(
    log2R = dfR,
    Intensity = dfI,
    rows_a = which(rows_a),
    rows_b = which(!rows_a)
  )
}


#' Computes Baseline Intensities and Group-Separated Data Tables
#'
#' Computes a global minimum baseline intensity threshold (`gl_min`) as the
#' maximum of the minimum observed intensity in `dfI`, the
#' `perc_baseline_intensity` quantile of `dfI`, and `abs_baselne_intensity`.
#' Splits `dfR` and `dfI` by group via `sep_data_by_group()`, estimates a
#' per-group slope from row variances and group intensity tables via
#' `find_baseline_slope()` (defaulting to `1.8` on error or `NA`), generates
#' random draws on the `log10` scale around `log10(gl_min)` via `gen_randoms()`,
#' transforms them back via `10^base_vals + gl_min`, and caps values exceeding
#' `10^(log10_gl_min + 0.5)`.
#'
#' @param dfR Data frame or matrix of `log2R` values.
#' @param dfI Data frame or matrix of feature intensities aligned with `dfR`.
#' @param elements Optional character vector or list of group identifiers passed
#'   to `sep_data_by_group()`. Default is `NULL`.
#' @param key_col Optional character scalar naming the grouping column in
#'   `label_scheme_sub_sub` passed to `sep_data_by_group()`. Default is `NULL`.
#' @param label_scheme_sub_sub Data frame of sample metadata corresponding to
#'   `dfR`.
#' @param perc_baseline_intensity Numeric scalar probability passed to
#'   `stats::quantile()` on `dfI` when computing `gl_min`. Default is `1e-4`.
#' @param abs_baselne_intensity Numeric scalar absolute floor included in the
#'   `max()` calculation for `gl_min` (note the spelling in the parameter name).
#'   Default is `1e5`.
#' @param seed Optional integer seed for reproducible random baseline
#'   generation; when non-null, `.Random.seed` is saved and restored on exit.
#'   Default is `NULL`.
#'
#' @return A named list containing:
#'   \itemize{
#'     \item `baseline`: Named list of numeric baseline intensity vectors per
#'       group after back-transformation (`10^base_vals + gl_min`) and upper
#'       capping.
#'     \item `log2R`: List of group-separated `log2R` tables from
#'       `sep_data_by_group()`.
#'     \item `Intensity`: List of group-separated intensity tables from
#'       `sep_data_by_group()`.
#'   }
#' @noRd
base_sigtest_y <- function(
    dfR,
    dfI,
    elements = NULL,
    key_col = NULL,
    label_scheme_sub_sub,
    perc_baseline_intensity = 1e-4,
    abs_baselne_intensity = 1e5,
    seed = NULL) {
  sids <- colnames(dfR)
  
  gl_min <- max(
    min(dfI, na.rm = TRUE),
    stats::quantile(dfI, perc_baseline_intensity, na.rm = TRUE),
    abs_baselne_intensity
  )
  log10_gl_min <- log10(gl_min)
  
  sep_out <- sep_data_by_group(
    elements = elements,
    dfR = dfR,
    dfI = dfI,
    sids = sids,
    key_col = key_col,
    label_scheme = label_scheme_sub_sub
  )
  dfsR <- lapply(sep_out, function(item) item[["log2R"]])
  dfsI <- lapply(sep_out, function(item) item[["Intensity"]])
  n_samples <- lengths(dfsR)
  
  row_vars_list <- lapply(dfsI, rowVars)
  slopes <- mapply(
    function(rv, int_df) {
      tryCatch(
        find_baseline_slope(rv, int_df),
        error = function(e) NA_real_
      )
    },
    row_vars_list,
    dfsI
  )
  slopes[is.na(slopes)] <- 1.8
  
  if (!is.null(seed)) {
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (had_seed) {
      old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      on.exit(
        assign(".Random.seed", old_seed, envir = .GlobalEnv),
        add = TRUE
      )
    } else {
      on.exit(
        if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
          rm(".Random.seed", envir = .GlobalEnv)
        },
        add = TRUE
      )
    }
    set.seed(seed)
  }
  
  ys_base <- mapply(
    function(n_samp, sigma_val) {
      gen_randoms(n_samp, mu = log10_gl_min, sigma = sigma_val)
    },
    n_samples,
    slopes,
    SIMPLIFY = FALSE
  )
  
  upper_cap <- 10^(log10_gl_min + 0.5)
  ys_base <- lapply(ys_base, function(base_vals) {
    scaled_vals <- 10^base_vals + gl_min
    ifelse(
      scaled_vals > upper_cap,
      10^(log10_gl_min + 0.3 + stats::rnorm(1L, sd = 0.15)),
      scaled_vals
    )
  })
  names(ys_base) <- names(dfsI)
  
  list(
    baseline = ys_base,
    log2R = dfsR,
    Intensity = dfsI
  )
}


#' Separates Ratio and Intensity Tables by Contrast Group Elements
#'
#' Subsets sample IDs from `label_scheme` for each group element in
#' `elements`, matches them against `sids`, and extracts corresponding columns
#' from `dfR` and `dfI` while preserving matrix/data-frame dimensions.
#'
#' @param elements Character vector of contrast group element names.
#' @param dfR Optional data frame or matrix of log2 ratios. Default is `NULL`.
#' @param dfI Optional data frame or matrix of feature intensities. Default is
#'   `NULL`.
#' @param sids Character vector of sample IDs aligned with columns of `dfR` and
#'   `dfI`.
#' @param key_col Character scalar naming the group column in `label_scheme`.
#' @param label_scheme Data frame containing sample metadata and group labels.
#' @param sid_col Character scalar naming the sample ID column in
#'   `label_scheme`. Default is `"Sample_ID"`.
#'
#' @return A named list of length `length(elements)`, where each element is a
#'   list with components `log2R` and `Intensity` (or `NULL` when the
#'   corresponding input is `NULL`).
#' @noRd
sep_data_by_group <- function(
    elements,
    dfR = NULL,
    dfI = NULL,
    sids,
    key_col,
    label_scheme,
    sid_col = "Sample_ID") {
  if (!length(elements) || is.null(elements)) {
    return(list())
  }
  
  elem_vec <- as.character(elements)
  
  ans <- lapply(elem_vec, function(grp_elem) {
    sids_sub <- label_scheme |>
      dplyr::filter(.data[[key_col]] %in% grp_elem) |>
      dplyr::pull(.data[[sid_col]])
    
    oks <- sids %in% sids_sub
    
    dfR_sub <- if (is.null(dfR)) {
      NULL
    } else {
      dfR[, oks, drop = FALSE]
    }
    
    dfI_sub <- if (is.null(dfI)) {
      NULL
    } else {
      dfI[, oks, drop = FALSE]
    }
    
    list(log2R = dfR_sub, Intensity = dfI_sub)
  })
  
  names(ans) <- elem_vec
  ans
}


#' Counts Non-Missing Values per Sample Group
#'
#' Maps sample columns to group labels via `label_scheme_sub`, splits ratio and
#' intensity tables by unique group using [sep_data_by_group()], counts
#' non-`NA` entries per feature in each group, and attaches grouping metadata
#' as attributes.
#'
#' @param dfR Optional data frame or matrix of log2 ratios. Default is `NULL`.
#' @param dfI Optional data frame or matrix of feature intensities used for
#'   counting non-missing values. Default is `NULL`.
#' @param label_scheme_sub Data frame containing sample metadata, including
#'   `Sample_ID` and `col_group`. Default is `NULL`.
#' @param col_group Character scalar naming the grouping column in
#'   `label_scheme_sub`. Default is `"Group"`.
#'
#' @return A numeric matrix of non-`NA` counts per group (rows as features,
#'   columns as unique groups in `ugrps`), with `grps`, `ugrps`, `sids`,
#'   `dfsR`, and `dfsI` attached as attributes.
#' @noRd
count_non_na <- function(
    dfR = NULL,
    dfI = NULL,
    label_scheme_sub = NULL,
    col_group = "Group") {
  ref_tbl <- if (!is.null(dfI)) dfI else dfR
  mat_cols <- colnames(ref_tbl)
  sids <- label_scheme_sub[["Sample_ID"]]
  
  mts <- match(mat_cols, sids)
  grps <- label_scheme_sub[[col_group]][mts]
  ugrps <- unique(grps)
  ugrps <- ugrps[!is.na(ugrps)]
  
  sep_out <- sep_data_by_group(
    elements = ugrps,
    dfR = dfR,
    dfI = dfI,
    sids = mat_cols,
    key_col = col_group,
    label_scheme = label_scheme_sub
  )
  
  dfsR <- lapply(sep_out, function(item) item[["log2R"]])
  dfsI <- lapply(sep_out, function(item) item[["Intensity"]])
  
  count_sources <- if (!is.null(dfI)) dfsI else dfsR
  dfN <- if (length(count_sources) > 0L) {
    count_cols <- lapply(count_sources, function(grp_mat) {
      rowSums(!is.na(grp_mat))
    })
    out_mat <- do.call(cbind, count_cols)
    colnames(out_mat) <- ugrps
    out_mat
  } else {
    n_rows <- if (!is.null(ref_tbl)) nrow(ref_tbl) else 0L
    matrix(numeric(0L), nrow = n_rows, ncol = 0L)
  }
  
  attr(dfN, "grps") <- grps
  attr(dfN, "ugrps") <- ugrps
  attr(dfN, "sids") <- sids
  attr(dfN, "dfsR") <- dfsR
  attr(dfN, "dfsI") <- dfsI
  
  dfN
}


#' Builds a Group-Level Non-Missing Count Matrix for Trend Analysis
#'
#' Resolves the feature identifier column (`"prot_acc"` or `"gene"`), loads
#' primary trend data and sample group metadata, prepares log2-ratio and
#' intensity matrices via [prepDM()], and computes per-group non-missing counts
#' via [count_non_na()].
#'
#' @param dat_dir Optional character scalar giving the analysis directory path.
#'   Defaults to `get_gl_dat_dir()` when `NULL`.
#' @param col_group Character scalar naming the group column in the sample
#'   metadata. Default is `"Group"`.
#' @param ... Additional arguments passed to downstream helpers.
#'
#' @return A numeric matrix of non-`NA` counts per sample group as returned by
#'   [count_non_na()], with grouping attributes attached.
#' @noRd
make_dfn <- function(dat_dir = NULL, col_group = "Group", ...) {
  anal_type <- "Trend"
  scale_log2r <- TRUE
  impute_na <- FALSE
  
  if (is.null(dat_dir)) {
    dat_dir <- get_gl_dat_dir()
  }
  
  id <- tryCatch(
    match_call_arg("normPSM", "group_pep_by"),
    error = function(e) NA_character_
  )
  
  if (length(id) != 1L || is.na(id)) {
    id <- tryCatch(
      match_call_arg("makeProtDIANN", "group_pep_by"),
      error = function(e) NA_character_
    )
  }
  
  if (length(id) != 1L || is.na(id)) {
    id <- "gene"
  }
  
  if (!identical(length(id), 1L) || !(id %in% c("prot_acc", "gene"))) {
    stop("Value of 'id' needs to be one of 'prot_acc' or 'gene'.", call. = FALSE)
  }
  
  df <- find_pri_df(
    dat_dir = dat_dir,
    anal_type = anal_type,
    id = id,
    impute_na = impute_na
  )
  
  label_scheme_sub <- load_ls_group(dat_dir)
  
  tempdata <- df |>
    prepDM(
      dat_dir = dat_dir,
      id = id,
      scale_log2r = scale_log2r,
      sub_grp = label_scheme_sub[["Sample_ID"]],
      anal_type = anal_type,
      rm_allna = TRUE,
      ...
    )
  
  dfR <- tempdata[["log2R"]]
  dfI <- tempdata[["Intensity"]]
  
  count_non_na(
    dfR = dfR,
    dfI = dfI,
    label_scheme_sub = label_scheme_sub,
    col_group = col_group
  )
}


#' Estimates the Log10 Variance-to-Intensity Slope for Baseline Imputation
#'
#' Computes the linear regression slope of `log10` variance (`x`) on `log10`
#' mean intensity (`y`) across features whose mean log10 intensity meets or
#' exceeds `log10(abs_baselne_intensity)`.
#'
#' @param x Numeric vector of within-group intensity variances per feature.
#' @param y Data frame or numeric matrix of intensities with samples in columns
#'   and features in rows aligned with `x`.
#' @param abs_baselne_intensity Numeric scalar minimum intensity threshold on
#'   the original intensity scale. Default is `1e5`.
#' @inheritParams prnSig
#'
#' @return Numeric scalar slope estimate from [stats::lm()], or `NA_real_` if
#'   insufficient valid observations exist to fit the slope.
#' @noRd
find_baseline_slope <- function(x, y, abs_baselne_intensity = 1e5) {
  if (is.null(x) || is.null(y) || length(x) == 0L) {
    return(NA_real_)
  }
  
  y_mat <- as.matrix(y)
  if (length(x) != nrow(y_mat)) {
    stop(
      "Length of 'x' must match the number of rows in 'y'.",
      call. = FALSE
    )
  }
  
  lx <- suppressWarnings(log10(as.numeric(x)))
  ly <- suppressWarnings(log10(y_mat))
  
  valid_lx <- is.finite(lx)
  if (!any(valid_lx)) {
    return(NA_real_)
  }
  
  lx <- lx[valid_lx]
  ly <- ly[valid_lx, , drop = FALSE]
  
  ybar <- rowMeans(ly, na.rm = TRUE)
  ybar[is.nan(ybar)] <- NA_real_
  
  thresh_log10 <- log10(abs_baselne_intensity)
  keep_rows <- is.finite(ybar) & (ybar >= thresh_log10) & is.finite(lx)
  
  if (sum(keep_rows) < 2L) {
    return(NA_real_)
  }
  
  lx_sub <- lx[keep_rows]
  ybar_sub <- ybar[keep_rows]
  
  if (stats::var(ybar_sub) == 0) {
    return(NA_real_)
  }
  
  fit <- stats::lm(lx_sub ~ ybar_sub)
  unname(stats::coef(fit)[["ybar_sub"]])
}


#' Generates Truncated Normal Random Values Around a Baseline Mean
#'
#' Draws random values from `stats::rnorm(mean = mu, sd = sigma)` and retains
#' values within two standard deviations of `mu` until `n` values are collected.
#'
#' @param n Integer scalar number of random values to generate. Default is `3L`.
#' @param mu Numeric scalar center of the distribution (typically log10
#'   baseline intensity). Default is `5.0`.
#' @param sigma Numeric scalar spread parameter (typically the log10
#'   variance-to-intensity slope). Default is `1.8`.
#' @param seed Optional integer seed for reproducible random number
#'   generation. Default is `NULL`.
#'
#' @return Numeric vector of length `n` containing accepted draws within two
#'   standard deviations of `mu`.
#' @noRd
gen_randoms <- function(n = 3L, mu = 5.0, sigma = 1.8, seed = NULL) {
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 0) {
    stop("'n' must be a single non-negative numeric value.", call. = FALSE)
  }
  n <- as.integer(n)
  if (n == 0L) {
    return(numeric(0L))
  }
  
  if (!is.numeric(mu) || length(mu) != 1L || !is.finite(mu)) {
    stop("'mu' must be a single finite numeric value.", call. = FALSE)
  }
  
  if (!is.numeric(sigma) || length(sigma) != 1L || !is.finite(sigma) || sigma <= 0) {
    stop("'sigma' must be a single positive finite numeric value.", call. = FALSE)
  }
  
  if (!is.null(seed)) {
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (had_seed) {
      old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      on.exit(
        assign(".Random.seed", old_seed, envir = .GlobalEnv),
        add = TRUE
      )
    } else {
      on.exit(
        if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
          rm(".Random.seed", envir = .GlobalEnv)
        },
        add = TRUE
      )
    }
    set.seed(seed)
  }
  
  accepted <- numeric(0L)
  bound <- 2 * sigma
  
  while (length(accepted) < n) {
    needed <- n - length(accepted)
    draws <- stats::rnorm(needed, mean = mu, sd = sigma)
    kept <- draws[abs(draws - mu) <= bound]
    accepted <- c(accepted, kept)
  }
  
  accepted[seq_len(n)]
}


#' Significance Tests of Peptide or Protein Log2 Fold Changes
#'
#' `pepSig` performs significance tests against peptide log2 fold changes.
#'
#' @rdname prnSig
#' @import purrr
#' @export
pepSig <- function(
    dat_dir = NULL,
    scale_log2r = TRUE,
    impute_na = FALSE,
    impute_group_na = TRUE,
    perc_baseline_intensity = 1e-4,
    abs_baselne_intensity = 1e5,
    complete_cases = FALSE,
    rm_allna = FALSE,
    flatten = FALSE,
    min_n_per_nested_group = 3L, 
    var_cutoff = 1e-3,
    pval_cutoff = 1.00,
    logFC_cutoff = log2(1),
    df = NULL,
    filepath = NULL,
    filename = NULL,
    ...) {
  on.exit(
    {
      dots_exprs <- rlang::enexprs(...)
      formal_vals <- mget(
        names(formals()),
        envir = rlang::current_env(),
        inherits = FALSE
      )
      c(formal_vals, dots_exprs) |>
        save_call("pepSig")
    },
    add = TRUE
  )
  
  if (is.null(dat_dir)) {
    dat_dir <- get_gl_dat_dir()
  }
  
  if (is.null(filepath)) {
    filepath <- file.path(dat_dir, "Peptide", "Model")
  }
  
  check_dots(c("id", "anal_type", "df2"), ...)
  
  id <- tryCatch(
    match_call_arg("normPSM", "group_psm_by"),
    error = function(e) "pep_seq_mod"
  )
  
  if (!identical(length(id), 1L) || !(id %in% c("pep_seq", "pep_seq_mod"))) {
    stop(
      "'id' must be a single value of 'pep_seq' or 'pep_seq_mod'.",
      call. = FALSE
    )
  }
  
  scale_log2r <- match_logi_gv("scale_log2r", scale_log2r)
  
  dir.create(
    file.path(filepath, "log"),
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  reload_expts()
  
  logical_flags <- list(scale_log2r, impute_na, complete_cases, rm_allna)
  if (!all(vapply(logical_flags, rlang::is_logical, logical(1L)))) {
    stop(
      "'scale_log2r', 'impute_na', 'complete_cases', and 'rm_allna' must be logical.",
      call. = FALSE
    )
  }
  
  numeric_cutoffs <- list(var_cutoff, pval_cutoff, logFC_cutoff)
  if (!all(vapply(numeric_cutoffs, is.numeric, logical(1L)))) {
    stop(
      "'var_cutoff', 'pval_cutoff', and 'logFC_cutoff' must be numeric.",
      call. = FALSE
    )
  }
  
  runner <- info_anal(
    df = df,
    df2 = NULL,
    id = id,
    scale_log2r = scale_log2r,
    complete_cases = complete_cases,
    impute_na = FALSE,
    impute_group_na = impute_group_na,
    method_replace_na = "none",
    filepath = filepath,
    filename = filename,
    anal_type = "Model"
  )
  
  runner(
    method = "limma",
    flatten = flatten,
    min_n_per_nested_group = min_n_per_nested_group, 
    padj_method = "BH",
    var_cutoff = var_cutoff,
    pval_cutoff = pval_cutoff,
    logFC_cutoff = logFC_cutoff,
    perc_baseline_intensity = perc_baseline_intensity,
    abs_baselne_intensity = abs_baselne_intensity,
    rm_allna = rm_allna,
    ...
  )
}


#' Significance Tests of Peptide or Protein Log2 Fold Changes
#'
#' `prnSig` performs significance tests against protein log2 fold changes.
#'
#' In general, special characters such as `+` or `-` should be avoided in
#' contrast terms. Occasionally, such as in biological studies, it may be
#' convenient to use `A+B` to denote a combined treatment of `A` and `B`. In
#' that case, put term(s) containing `+` or `-` inside pointy brackets. The
#' syntax in the following hypothetical example compares the effects of `A`,
#' `B`, `A+B`, and the average of `A` and `B` against control `C`:
#'
#' `prnSig(fml = ~ Term["A - C", "B - C", "<A + B> - C", "(A + B)/2 - C"])`
#'
#' Note that `<A + B>` stands for a single combined condition whereas `(A + B)`
#' combines two terms.
#'
#' @inheritParams prnHist
#' @inheritParams prnHM
#' @inheritParams normPSM
#' @param filename File name for saving results. Defaults to `Peptide_pVals.txt`
#'   for peptides and `Protein_pVals.txt` for proteins.
#' @param impute_na Depreciated. Logical; if TRUE, data with the imputation of
#'   missing values will be used. The default is FALSE.
#' @param impute_group_na Logical; if `TRUE`, impute intensity values that are
#'   exclusively `NA` within a sample group defined in `label_scheme`.
#' @param perc_baseline_intensity Estimated percentage of baseline intensity
#'   relative to measured intensities.
#' @param abs_baselne_intensity Absolute intensity floor used when
#'   `impute_group_na = TRUE`.
#' @param var_cutoff Numeric variance cutoff on `log2FC`. Entries with variances
#'   smaller than this threshold are excluded from linear modeling. Default is
#'   `1e-3`.
#' @param pval_cutoff Numeric raw p-value cutoff (`pVal`). Entries with p-values
#'   exceeding this threshold are excluded from multiple-testing correction.
#'   Default is `1.00`.
#' @param logFC_cutoff Numeric fold-change cutoff on `log2FC`. Entries with
#'   absolute `log2FC` smaller than this threshold are excluded from
#'   multiple-testing correction. Default is `log2(1)`.
#' @param flatten Logical; whether to flatten nested contrast formulas. When
#'   `flatten = TRUE`, the sample scope is flattened across all contrasts under a
#'   `Term`, which changes how missing values are handled.
#' @param min_n_per_nested_group Minimum number of non-missing (`non-NA`)
#'   observations required within a scope to qualify information borrowing.
#' @param ... User-defined formulas for linear modeling (`~ Term["A - C", "B -
#'   C"]`), optional additive random effects (`+ (1|col_key_1) +
#'   (1|col_key_2)`), and `filter_` or `arrange_` expressions.
#'
#' @return The primary output is `.../Peptide/Model/Peptide_pVals.txt` for
#'   peptide data or `.../Protein/Model/Protein_pVals.txt` for protein data.
#'   When `impute_na = TRUE`, outputs are written to `Peptide_impNA_pvals.txt`
#'   or `Protein_impNA_pvals.txt`.
#'
#' @example inst/extdata/examples/prnSig_.R
#' @seealso
#' *Metadata* \cr
#' [load_expts()] for metadata preparation and a reduced working example in data
#' normalization \cr
#'
#' *Data normalization* \cr
#' [normPSM()] for extended examples in PSM data normalization \cr [PSM2Pep()]
#' for extended examples in PSM to peptide summarization \cr [mergePep()] for
#' extended examples in peptide data merging \cr [standPep()] for extended
#' examples in peptide data normalization \cr [Pep2Prn()] for extended examples
#' in peptide to protein summarization \cr [standPrn()] for extended examples in
#' protein data normalization \cr [purgePSM()] and [purgePep()] for extended
#' examples in data purging \cr [pepHist()] and [prnHist()] for extended
#' examples in histogram visualization \cr [extract_raws()] and
#' [extract_psm_raws()] for extracting MS file names \cr
#'
#' *Variable arguments of `filter_...`* \cr
#' [contain_str()], [contain_chars_in()], [not_contain_str()],
#' [not_contain_chars_in()], [start_with_str()], [end_with_str()],
#' [start_with_chars_in()], and [ends_with_chars_in()] for data subsetting by
#' character strings \cr
#'
#' *Missing values* \cr
#' [pepImp()] and [prnImp()] for missing value imputation \cr
#'
#' *Informatics* \cr
#' [pepSig()] and [prnSig()] for significance tests \cr [pepVol()] and
#' [prnVol()] for volcano plot visualization \cr [prnGSPA()] for gene set
#' enrichment analysis by protein significance pVals \cr [gspaMap()] for mapping
#' GSPA to volcano plot visualization \cr [prnGSPAHM()] for heat map and network
#' visualization of GSPA results \cr [prnGSVA()] for gene set variance analysis
#' \cr [prnGSEA()] for data preparation for online GSEA \cr [pepMDS()] and
#' [prnMDS()] for MDS visualization \cr [pepPCA()] and [prnPCA()] for PCA
#' visualization \cr [pepLDA()] and [prnLDA()] for LDA visualization \cr
#' [pepHM()] and [prnHM()] for heat map visualization \cr [pepCorr_logFC()],
#' [prnCorr_logFC()], [pepCorr_logInt()], and [prnCorr_logInt()] for correlation
#' plots \cr [anal_prnTrend()] and [plot_prnTrend()] for trend analysis and
#' visualization \cr [anal_pepNMF()], [anal_prnNMF()], [plot_pepNMFCon()],
#' [plot_prnNMFCon()], [plot_pepNMFCoef()], [plot_prnNMFCoef()], and
#' [plot_metaNMF()] for NMF analysis and visualization \cr
#'
#' *Custom databases* \cr
#' [Uni2Entrez()] for lookups between UniProt accessions and Entrez IDs \cr
#' [Ref2Entrez()] for lookups among RefSeq accessions, gene names, and Entrez
#' IDs \cr [prepGO()] for gene ontology downloads \cr [prepMSig()] for molecular
#' signatures \cr [prepString()] and [anal_prnString()] for STRING-DB \cr
#'
#' *Column keys in PSM, peptide, and protein outputs* \cr
#' `system.file("extdata", "psm_keys.txt", package = "proteoQ")` \cr
#' `system.file("extdata", "peptide_keys.txt", package = "proteoQ")` \cr
#' `system.file("extdata", "protein_keys.txt", package = "proteoQ")`
#'
#' @import dplyr ggplot2
#' @export
prnSig <- function(
    dat_dir = NULL,
    scale_log2r = TRUE,
    impute_na = FALSE,
    impute_group_na = TRUE,
    perc_baseline_intensity = 1e-4,
    abs_baselne_intensity = 1e5,
    complete_cases = FALSE,
    rm_allna = FALSE,
    flatten = FALSE,
    min_n_per_nested_group = 3L, 
    var_cutoff = 1e-3,
    pval_cutoff = 1.00,
    logFC_cutoff = log2(1),
    df = NULL,
    filepath = NULL,
    filename = NULL,
    ...) {
  on.exit(
    {
      formula_rda <- file.path(get_gl_dat_dir(), "Calls/prnSig_formulas.rda")
      saved_formulas <- NULL
      if (file.exists(formula_rda)) {
        load_env <- new.env(parent = emptyenv())
        load(formula_rda, envir = load_env)
        saved_formulas <- load_env[["prnSig_formulas"]]
      }
      
      dots_exprs <- rlang::enexprs(...)
      combined_dots <- if (!is.null(saved_formulas)) {
        my_union(dots_exprs, saved_formulas)
      } else {
        dots_exprs
      }
      
      formal_vals <- mget(
        names(formals()),
        envir = rlang::current_env(),
        inherits = FALSE
      )
      
      c(formal_vals, combined_dots) |>
        save_call("prnSig")
    },
    add = TRUE
  )
  
  if (is.null(dat_dir)) {
    dat_dir <- get_gl_dat_dir()
  }
  
  if (is.null(filepath)) {
    filepath <- file.path(dat_dir, "Protein", "Model")
  }
  
  check_dots(c("id", "anal_type", "df2"), ...)
  
  id <- tryCatch(
    match_call_arg("normPSM", "group_pep_by"),
    error = function(e) NA_character_
  )
  
  if (length(id) != 1L || is.na(id)) {
    id <- tryCatch(
      match_call_arg("makePepDIANN", "group_pep_by"),
      error = function(e) "gene"
    )
  }
  
  if (!identical(length(id), 1L) || !(id %in% c("prot_acc", "gene"))) {
    stop(
      "'id' must be a single value of 'prot_acc' or 'gene'.",
      call. = FALSE
    )
  }
  
  flatten_arg <- tryCatch(
    match_call_arg("pepSig", "flatten"),
    error = function(e) NA
  )
  if (length(flatten_arg) == 1L && !is.na(flatten_arg) && 
      !identical(flatten, flatten_arg)) {
    warning("Coerce to 'flatten = TRUE' to match 'pepSig' arguments.")
    flatten <- flatten_arg
  }
  
  scale_log2r <- match_logi_gv("scale_log2r", scale_log2r)
  
  dir.create(
    file.path(filepath, "log"),
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  reload_expts()
  
  logical_flags <- list(scale_log2r, impute_na, complete_cases, rm_allna)
  if (!all(vapply(logical_flags, rlang::is_logical, logical(1L)))) {
    stop(
      "'scale_log2r', 'impute_na', 'complete_cases', and 'rm_allna' must be logical.",
      call. = FALSE
    )
  }
  
  numeric_cutoffs <- list(var_cutoff, pval_cutoff, logFC_cutoff)
  if (!all(vapply(numeric_cutoffs, is.numeric, logical(1L)))) {
    stop(
      "'var_cutoff', 'pval_cutoff', and 'logFC_cutoff' must be numeric.",
      call. = FALSE
    )
  }
  
  runner <- info_anal(
    df = df,
    df2 = NULL,
    id = id,
    scale_log2r = scale_log2r,
    complete_cases = complete_cases,
    impute_na = FALSE,
    impute_group_na = impute_group_na,
    method_replace_na = "none",
    filepath = filepath,
    filename = filename,
    anal_type = "Model"
  )
  
  runner(
    method = "limma",
    flatten = flatten,
    min_n_per_nested_group = min_n_per_nested_group, 
    padj_method = "BH",
    var_cutoff = var_cutoff,
    pval_cutoff = pval_cutoff,
    logFC_cutoff = logFC_cutoff,
    perc_baseline_intensity = perc_baseline_intensity,
    abs_baselne_intensity = abs_baselne_intensity,
    rm_allna = rm_allna,
    ...
  )
}


