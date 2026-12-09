#' Volcano plots
#'
#' Generates volcano plots across one or more contrast formulas, optionally
#' integrating gene-set enrichment (`GSPA`) cutoffs, highlights, and output
#' directories.
#'
#' @param df Data frame or tibble containing quantitative values, sample/contrast
#'   columns, and a `species` column.
#' @param df2 Optional secondary data frame passed through to [byfml_volcano()].
#' @param id Character scalar giving the column name in `df` used to set row
#'   names (default `"gene"`).
#' @param id_gspa Character scalar specifying the gene identifier type passed to
#'   [load_dbs()] (default `"entrez"`).
#' @param adjP Logical; if `TRUE`, uses adjusted p-values (`adjP`) in place of
#'   raw `pVal` columns (default `FALSE`).
#' @param topn_labels Non-negative numeric scalar specifying how many top
#'   features to label on each plot (default `20`).
#' @param add_id_table Logical; if `TRUE`, appends or includes an identifier
#'   summary table in downstream plotting (default `TRUE`).
#' @param anal_type Character label describing the analysis type passed to
#'   [byfml_volcano()] (default `"Volcano"`).
#' @param gspval_cutoff Numeric p-value cutoff (or vector recycled across
#'   formulas) for gene-set significance (default `5e-2`).
#' @param gslogFC_cutoff Numeric `log2` fold-change cutoff (or vector recycled
#'   across formulas) for gene sets (default `log2(1.2)`).
#' @param show_gspa_cutoff_lines Logical; if `TRUE`, draws gene-set cutoff lines
#'   on the plot (default `TRUE`).
#' @param topn_gsets Numeric scalar (or vector) limiting the number of top gene
#'   sets displayed (default `Inf`).
#' @param show_sig Character scalar controlling how significant features are
#'   highlighted (default `"none"`).
#' @param show_passed_only Logical; if `TRUE`, restricts display or filtering to
#'   features passing cutoffs (default `TRUE`).
#' @param fml_nms Optional character vector of formula names to match against
#'   contrast columns in `df`.
#' @param gset_nms Character vector of gene-set database names passed to
#'   [load_dbs()], or `NULL` to skip loading gene sets (default `"go_sets"`).
#' @param gset_ids Optional character vector of gene-set IDs or regex patterns
#'   used to subset loaded gene sets.
#' @param scale_log2r Logical; if `TRUE`, scales `log2` ratios in downstream
#'   processing (default `TRUE`).
#' @param complete_cases Logical; if `TRUE`, restricts analysis to complete cases
#'   (default `FALSE`).
#' @param impute_na Logical; if `TRUE`, imputes missing values downstream
#'   (default `FALSE`).
#' @param is_subcellular Logical; if `TRUE`, enables subcellular annotation
#'   behavior downstream (default `FALSE`).
#' @param filepath Optional output directory path where per-formula
#'   subdirectories are created.
#' @param filename Optional base filename passed to [byfml_volcano()].
#' @param use_gl_bg Logical; if `TRUE`, uses a background layer in downstream
#'   rendering (default `FALSE`).
#' @param theme Optional `ggplot2` theme object; defaults to an internal
#'   volcano plot theme when `NULL`.
#' @param highlights Optional vector or specification of features to highlight.
#' @param grids Optional grid specification passed to [byfml_volcano()].
#' @param ... Additional arguments: named formula expressions (`~ ...`),
#'   `filter_*` or `arrange_*` language expressions handled by
#'   [filters_in_call()] and [arrangers_in_call()], or extra arguments
#'   forwarded to [byfml_volcano()].
#'
#' @return Invisibly returns `NULL` after generating plots via [byfml_volcano()].
#' @import limma stringr purrr dplyr ggplot2
#' @importFrom magrittr %>% %T>% %$% %<>%
#' @export
plotVolcano <- function(
    df = NULL, df2 = NULL, id = "gene", id_gspa = "entrez",
    adjP = FALSE, topn_labels = 20, add_id_table = TRUE, anal_type = "Volcano",
    gspval_cutoff = 5E-2, gslogFC_cutoff = log2(1.2),
    show_gspa_cutoff_lines = TRUE, topn_gsets = Inf, show_sig = "none",
    show_passed_only = TRUE, fml_nms = NULL, gset_nms = "go_sets",
    gset_ids = NULL, scale_log2r = TRUE, complete_cases = FALSE,
    impute_na = FALSE, is_subcellular = FALSE, filepath = NULL,
    filename = NULL, use_gl_bg = FALSE, theme = NULL, highlights = NULL,
    grids = NULL, ...) {
  options(warn = 1L)
  
  if (!requireNamespace("ggrepel", quietly = TRUE)) {
    stop(
      "\n================================================================",
      "\nNeed package \"ggrepel\" for this function to work.",
      "\n================================================================"
    )
  }
  
  if (is.null(df) || !is.data.frame(df)) {
    stop("'df' must be a non-null data frame or tibble.")
  }
  
  if (!id %in% names(df)) {
    stop(sprintf("Column '%s' specified by 'id' was not found in 'df'.", id))
  }
  
  stopifnot(vapply(
    c(scale_log2r, complete_cases, impute_na, adjP),
    rlang::is_logical,
    logical(1L)
  ))
  
  stopifnot(vapply(
    c(gspval_cutoff, gslogFC_cutoff, topn_gsets),
    is.numeric,
    logical(1L)
  ))
  
  stopifnot(is.numeric(topn_labels), length(topn_labels) == 1L, topn_labels >= 0L)
  
  df <- as.data.frame(df)
  rownames(df) <- df[[id]]
  
  df <- df |>
    dplyr::select(
      !dplyr::matches("I[0-9]{3}|log2_R[0-9]{3}|^.*\\.FC \\(.*\\)$")
    )
  
  dots <- rlang::enexprs(...)
  is_fml_expr <- vapply(
    dots,
    function(x) rlang::is_formula(x) || (is.language(x) && grepl("^\\s*~", paste(deparse(x), collapse = ""))),
    logical(1L)
  )
  
  dots <- concat_fml_dots(
    fmls = dots[is_fml_expr],
    fml_nms = fml_nms,
    dots = dots[!is_fml_expr]
  )
  
  lang_dots <- dots[vapply(dots, is.language, logical(1L))]
  dot_names <- names(lang_dots) %||% rep("", length(lang_dots))
  
  filter_dots <- lang_dots[grepl("^filter_", dot_names)]
  arrange_dots <- lang_dots[grepl("^arrange_", dot_names)]
  select_dots <- lang_dots[grepl("^select_", dot_names)]
  
  excluded_names <- unique(c(names(filter_dots), names(arrange_dots), names(select_dots)))
  excluded_names <- excluded_names[nzchar(excluded_names)]
  if (length(excluded_names)) {
    dots <- dots[!names(dots) %in% excluded_names]
  }
  
  df <- df |>
    filters_in_call(!!!filter_dots) |>
    arrangers_in_call(!!!arrange_dots)
  
  if (adjP) {
    df <- df |>
      dplyr::select(-dplyr::contains("pVal"))
    names(df) <- gsub("adjP", "pVal", names(df))
  } else {
    df <- df |>
      dplyr::select(-dplyr::contains("adjP"))
  }
  
  fml_mask <- vapply(
    dots,
    function(x) rlang::is_formula(x) || (is.language(x) && grepl("^\\s*~", paste(deparse(x), collapse = ""))),
    logical(1L)
  )
  fmls <- dots[fml_mask]
  dots <- dots[!fml_mask]
  
  avail_contrasts <- names(df)[grepl("pVal", names(df))] |>
    gsub("(.*)\\.pVal.*", "\\1", x = _) |>
    unique()
  
  fml_names <- names(fmls) %||% character(0)
  fml_nms <- avail_contrasts[avail_contrasts %in% fml_names]
  
  if (!length(fml_nms)) {
    stop("No formula (names) matched to those in 'pepSig' or 'prnSig'.")
  }
  
  fmls <- fmls[fml_nms]
  fml_nms <- fml_nms[order(match(fml_nms, names(fmls)))]
  
  if (!is.null(filepath)) {
    purrr::walk(
      file.path(filepath, fml_nms),
      function(x) dir.create(x, recursive = TRUE, showWarnings = FALSE)
    )
  }
  
  col_ind <- fml_nms |>
    purrr::map(function(x) grepl(paste0("^", x, "\\."), names(df))) |>
    `names<-`(paste0("nm_", seq_along(fml_nms))) |>
    dplyr::bind_cols() |>
    rowSums() |>
    magrittr::is_greater_than(0)
  
  species <- unique(df$species)
  species <- as.character(species[!is.na(species)])
  
  if (!length(species)) {
    stop("Species information not found from input data.")
  }
  
  if (is.null(gset_nms)) {
    gsets <- NULL
  } else {
    gsets <- load_dbs(gset_nms = gset_nms, species = species, id = id_gspa)
  }
  
  if (!is.null(gset_ids)) {
    pattern <- paste(gset_ids, collapse = "|")
    gsets <- gsets[grepl(pattern, names(gsets))]
    
    if (!length(gsets)) {
      stop("No matched 'gset_ids' from the current gene sets.")
    }
  }
  
  if (is.null(theme)) {
    theme <- ggplot2::theme_bw() +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 0, vjust = 0.5, size = 24),
        axis.ticks.x = ggplot2::element_blank(),
        axis.text.y = ggplot2::element_text(angle = 0, vjust = 0.5, size = 24),
        axis.title.x = ggplot2::element_text(colour = "black", size = 24),
        axis.title.y = ggplot2::element_text(colour = "black", size = 24),
        plot.title = ggplot2::element_text(
          face = "bold", colour = "black", size = 14, hjust = 0.5, vjust = 0.5
        ),
        panel.grid.major.x = ggplot2::element_blank(),
        panel.grid.minor.x = ggplot2::element_blank(),
        panel.grid.major.y = ggplot2::element_blank(),
        panel.grid.minor.y = ggplot2::element_blank(),
        strip.text.x = ggplot2::element_text(size = 16, colour = "black", angle = 0),
        strip.text.y = ggplot2::element_text(size = 16, colour = "black", angle = 90),
        legend.key = ggplot2::element_rect(colour = NA, fill = "transparent"),
        legend.background = ggplot2::element_rect(colour = NA, fill = "transparent"),
        legend.position = "none",
        legend.title = ggplot2::element_text(colour = "black", size = 18),
        legend.text = ggplot2::element_text(colour = "black", size = 18),
        legend.text.align = 0,
        legend.box = NULL
      )
  }
  
  purrr::pwalk(
    list(fml_nms, gspval_cutoff, gslogFC_cutoff, topn_gsets),
    byfml_volcano,
    df = df,
    df2 = df2,
    col_ind = col_ind,
    id = id,
    id_gspa = id_gspa,
    filepath = filepath,
    filename = filename,
    adjP = adjP,
    topn_labels = topn_labels,
    anal_type = anal_type,
    show_sig = show_sig,
    show_passed_only = show_passed_only,
    show_gspa_cutoff_lines = show_gspa_cutoff_lines,
    gsets = gsets,
    gset_ids = gset_ids,
    is_subcellular = is_subcellular,
    scale_log2r = scale_log2r,
    complete_cases = complete_cases,
    impute_na = impute_na,
    highlights = highlights,
    add_id_table = add_id_table,
    grids = grids,
    use_gl_bg = use_gl_bg,
    theme = theme,
    !!!dots
  )
  
  invisible(NULL)
}


#' Filter to rows with complete p-values
#'
#' Subsets a data frame to rows that have non-missing (`!is.na()`) values across
#' p-value columns.
#'
#' @param df A data frame or tibble containing p-value columns.
#'
#' @return A subset of `df` containing only rows with complete p-value entries.
#' 
#' @examples
#' \dontest{
#' dat <- data.frame(
#'   gene = c("G1", "G2", "G3"),
#'   pVal.A = c(0.01, NA, 0.04),
#'   pVal.B = c(0.02, 0.05, 0.03)
#' )
#' proteoQ:::pval_complete_cases(dat)
#' }
#'
#' @noRd
pval_complete_cases <- function(df) {
  if (!is.data.frame(df)) {
    stop("'df' must be a data frame or tibble.")
  }
  
  pval_cols <- grep("(^|\\.)pVal(\\s+|\\.|$)", names(df), value = TRUE)
  if (!length(pval_cols)) {
    stop("No p-value columns found in 'df'.")
  }
  
  rows <- df |>
    dplyr::select(dplyr::all_of(pval_cols)) |>
    stats::complete.cases()
  
  if (!any(rows)) {
    stop("None of the cases are complete.")
  }
  
  df[rows, , drop = FALSE]
}


#' Formula-specific volcano plots
#'
#' Subsets contrast-specific columns for a single formula name (`fml_nm`),
#' optionally filters to complete p-value cases, and invokes
#' `byfile_plotVolcano()` to generate volcano plots.
#'
#' @param fml_nm Character scalar naming the contrast/formula prefix to extract
#'   from `df`. Regex metacharacters in `fml_nm` are escaped automatically.
#' @param gspval_cutoff Numeric p-value cutoff for gene-set significance.
#' @param gslogFC_cutoff Numeric `log2` fold-change cutoff for gene sets.
#' @param topn_gsets Numeric scalar limiting the number of top gene sets
#'   displayed.
#' @param df Data frame or tibble containing shared annotation columns and
#'   contrast-prefixed columns (`<fml_nm>.<col>`).
#' @param df2 Optional secondary data frame passed through to
#'   `byfile_plotVolcano()`.
#' @param col_ind Logical vector indicating contrast-specific columns in `df`
#'   across formulas; non-matching columns (`!col_ind`) are retained as shared
#'   columns.
#' @param id Character scalar giving the column name in `df` used for
#'   identifiers/row names.
#' @param id_gspa Character scalar specifying the gene identifier type for gene
#'   sets (default `"entrez"`).
#' @param filepath Optional output directory path passed to
#'   `byfile_plotVolcano()`.
#' @param filename Optional base filename passed to `byfile_plotVolcano()`.
#' @param adjP Logical; if `TRUE`, treats p-values as adjusted p-values
#'   (default `FALSE`).
#' @param topn_labels Non-negative numeric scalar specifying how many top
#'   features to label.
#' @param add_id_table Logical; if `TRUE`, includes an identifier summary table
#'   (default `TRUE`).
#' @param anal_type Character label describing the analysis type passed to
#'   `byfile_plotVolcano()` (default `"Volcano"`).
#' @param show_sig Logical or character indicator controlling significance
#'   display (default `FALSE`).
#' @param show_passed_only Logical; if `TRUE`, restricts display or filtering to
#'   features passing cutoffs (default `TRUE`).
#' @param show_gspa_cutoff_lines Logical; if `TRUE`, draws gene-set cutoff lines
#'   (default `TRUE`).
#' @param gsets Optional gene-set list/object passed to `byfile_plotVolcano()`.
#' @param gset_ids Optional character vector of gene-set IDs passed to
#'   `byfile_plotVolcano()`.
#' @param is_subcellular Logical; if `TRUE`, enables subcellular annotation
#'   behavior (default `FALSE`).
#' @param scale_log2r Logical; if `TRUE`, scales `log2` ratios (default `TRUE`).
#' @param complete_cases Logical; if `TRUE`, filters rows using
#'   `pval_complete_cases()` (default `FALSE`).
#' @param impute_na Logical; if `TRUE`, imputes missing values downstream
#'   (default `FALSE`).
#' @param highlights Optional vector or specification of features to highlight.
#' @param grids Optional grid specification passed to `byfile_plotVolcano()`.
#' @param use_gl_bg Logical; if `TRUE`, uses a background layer in downstream
#'   rendering (default `FALSE`).
#' @param theme Optional `ggplot2` theme object passed to `byfile_plotVolcano()`.
#' @param ... Additional arguments forwarded to `byfile_plotVolcano()`.
#'
#' @inheritParams info_anal
#' @inheritParams prnVol
#' @inheritParams prnGSPAMap
#' @inheritParams fml_gspa
#'
#' @return The result returned by the plotting closure from
#'   `byfile_plotVolcano()`.
#' @import purrr dplyr stringr
#' @importFrom magrittr %>% %T>% %$% %<>%
#' @noRd
byfml_volcano <- function(
    fml_nm = NULL, gspval_cutoff, gslogFC_cutoff, topn_gsets,
    df, df2, col_ind, id, id_gspa = "entrez", filepath, filename, adjP = FALSE,
    topn_labels, add_id_table = TRUE, anal_type = "Volcano", show_sig = FALSE,
    show_passed_only = TRUE, show_gspa_cutoff_lines = TRUE,
    gsets = NULL, gset_ids = NULL, is_subcellular = FALSE, scale_log2r = TRUE,
    complete_cases = FALSE, impute_na = FALSE, highlights = NULL,
    grids = NULL, use_gl_bg = FALSE, theme = NULL, ...) {
  if (is.null(fml_nm) || !is.character(fml_nm) || length(fml_nm) != 1L || !nzchar(fml_nm)) {
    stop("'fml_nm' must be a non-empty character scalar.")
  }
  
  if (!is.data.frame(df)) {
    stop("'df' must be a data frame or tibble.")
  }
  
  if (length(col_ind) != ncol(df) || !is.logical(col_ind)) {
    stop("'col_ind' must be a logical vector with length equal to ncol(df).")
  }
  
  pat <- paste0("^", stringr::str_escape(fml_nm), "\\.")
  
  fml_df <- df |>
    dplyr::select(dplyr::matches(pat)) |>
    dplyr::rename_with(\(x) sub(pat, "", x))
  
  out_df <- dplyr::bind_cols(df[, !col_ind, drop = FALSE], fml_df) |>
    as.data.frame()
  
  if (!is.null(id) && id %in% names(out_df)) {
    rownames(out_df) <- out_df[[id]]
  }
  
  if (isTRUE(complete_cases)) {
    out_df <- pval_complete_cases(out_df)
    if (!is.null(id) && id %in% names(out_df)) {
      rownames(out_df) <- out_df[[id]]
    }
  }
  
  plot_fn <- byfile_plotVolcano(
    df = out_df,
    df2 = df2,
    id = id,
    id_gspa = id_gspa,
    fml_nm = fml_nm,
    filepath = filepath,
    filename = filename,
    adjP = adjP,
    topn_labels = topn_labels,
    anal_type = anal_type,
    gsets = gsets,
    gset_ids = gset_ids,
    is_subcellular = is_subcellular,
    scale_log2r = scale_log2r,
    impute_na = impute_na
  )
  
  plot_fn(
    gspval_cutoff = gspval_cutoff,
    gslogFC_cutoff = gslogFC_cutoff,
    topn_gsets = topn_gsets,
    show_sig = show_sig,
    show_passed_only = show_passed_only,
    show_gspa_cutoff_lines = show_gspa_cutoff_lines,
    highlights = highlights,
    add_id_table = add_id_table,
    grids = grids,
    use_gl_bg = use_gl_bg,
    theme = theme,
    ...
  )
}


#' Plot volcano plots by analysis mode
#'
#' Extracts contrast group names from `log2Ratio (...)` columns and returns a
#' plotting closure configured for either standard volcano plots (`"Volcano"`)
#' or gene-set enrichment volcano plots (`"mapGSPA"`).
#'
#' @param df Data frame or tibble containing quantitative and `log2Ratio (...)`
#'   columns.
#' @param df2 Optional character vector of GSPA input file names or secondary
#'   data passed downstream.
#' @param id Character scalar giving the feature identifier column name in `df`
#'   (default `"gene"`).
#' @param id_gspa Character scalar specifying the gene identifier type for gene
#'   sets (default `"entrez"`).
#' @param fml_nm Character scalar naming the formula/contrast subdirectory.
#' @param filepath Output base directory path.
#' @param filename Optional base output file name.
#' @param adjP Logical; if `TRUE`, uses adjusted p-values (default `FALSE`).
#' @param topn_labels Non-negative numeric scalar giving the number of top
#'   features to label (default `20`).
#' @param add_id_table Logical; if `TRUE`, includes an identifier summary table
#'   (default `TRUE`).
#' @param anal_type Character scalar selecting the plot mode: `"Volcano"` or
#'   `"mapGSPA"` (default `"Volcano"`).
#' @param gsets Optional gene-set collection passed to [gsVolcano()].
#' @param gset_ids Optional character vector of gene-set IDs passed to
#'   [gsVolcano()].
#' @param is_subcellular Logical; if `TRUE`, enables subcellular annotation
#'   behavior (default `FALSE`).
#' @param show_gspa_cutoff_lines Logical; if `TRUE`, displays GSPA cutoff lines
#'   (default `TRUE`).
#' @param scale_log2r Logical (or `NA` for original scale in `"mapGSPA"`)
#'   controlling `log2` ratio scaling (default `TRUE`).
#' @param impute_na Logical; if `TRUE`, selects or applies imputed-NA outputs
#'   (default `FALSE`).
#' @param highlights Optional vector or specification of features to highlight.
#' @param use_gl_bg Logical; if `TRUE`, uses a background layer in downstream
#'   rendering (default `FALSE`).
#' @param theme Optional `ggplot2` theme object.
#' @param ... Additional arguments forwarded to [fullVolcano()] or [gsVolcano()].
#'
#' @return A function accepting cutoff, display, and `...` arguments that
#'   executes [fullVolcano()] (for `anal_type = "Volcano"`) or [gsVolcano()]
#'   (for `anal_type = "mapGSPA"`).
#' @import limma stringr purrr dplyr
#' @importFrom magrittr %>% %T>% %$% %<>%
#' @noRd
byfile_plotVolcano <- function(
    df = NULL, df2 = NULL, id = "gene", id_gspa = "entrez", fml_nm = NULL,
    filepath = NULL, filename = NULL, adjP = FALSE, topn_labels = 20,
    add_id_table = TRUE, anal_type = "Volcano", gsets = NULL, gset_ids = NULL,
    is_subcellular = FALSE, show_gspa_cutoff_lines = TRUE, scale_log2r = TRUE,
    impute_na = FALSE, highlights = NULL, use_gl_bg = FALSE, theme = NULL,
    ...) {
  if (is.null(df) || !is.data.frame(df)) {
    stop("'df' must be a non-null data frame or tibble.")
  }
  
  anal_type <- match.arg(anal_type, choices = c("Volcano", "mapGSPA"))
  
  contrast_groups <- names(df)[grep("^log2Ratio\\s+\\(", names(df))] |>
    gsub("^log2Ratio\\s+\\(|\\)$", "", x = _)
  
  if (anal_type == "Volcano") {
    return(function(
    gspval_cutoff = 1, gslogFC_cutoff = 0, topn_gsets = 0,
    show_gspa_cutoff_lines = TRUE,
    show_sig = "none", show_passed_only = FALSE, highlights = NULL,
    add_id_table = TRUE, grids = NULL, use_gl_bg = FALSE,
    theme = NULL, ...) {
      fullVolcano(
        df = df,
        id = id,
        contrast_groups = contrast_groups,
        theme = theme,
        fml_nm = fml_nm,
        filepath = filepath,
        filename = filename,
        adjP = adjP,
        topn_labels = topn_labels,
        highlights = highlights,
        add_id_table = add_id_table,
        grids = grids,
        is_subcellular = is_subcellular,
        scale_log2r = scale_log2r,
        impute_na = impute_na,
        ...
      )
    })
  }
  
  function(
    gspval_cutoff = 5E-2, gslogFC_cutoff = log2(1.2), topn_gsets = Inf,
    show_gspa_cutoff_lines = TRUE,
    show_sig = "none", show_passed_only = TRUE, highlights = NULL,
    add_id_table = TRUE, grids = NULL, use_gl_bg = FALSE,
    theme = NULL, ...) {
    if (is.null(fml_nm) || !nzchar(fml_nm)) {
      stop("`fml_nm` is required for `mapGSPA` volcano plots.")
    }
    
    if (is.null(filepath) || !nzchar(filepath)) {
      stop("`filepath` is required for `mapGSPA` volcano plots.")
    }
    
    filepath_fml <- file.path(filepath, fml_nm)
    in_names <- list.files(path = filepath_fml, pattern = "_GSPA_[ONZ].*\\.txt$")
    
    if (!length(in_names)) {
      warning("No GSPA inputs under ", filepath_fml)
      return(invisible(NULL))
    }
    
    if (length(df2)) {
      if (any(grepl("_essmap|_essmeta|_resgreedy", df2))) {
        stop("Do not use `_essmap`, `_essmeta` or `_resgreedy` for `df2`.")
      }
      
      non_exists <- df2[!df2 %in% in_names]
      if (length(non_exists)) {
        stop("Missing file(s): ", paste(non_exists, collapse = ", "))
      }
    } else {
      in_names <- in_names[!grepl("_essmap|_essmeta|_resgreedy", in_names)]
      in_names <- if (isTRUE(impute_na)) {
        in_names[grepl("_impNA", in_names)]
      } else {
        in_names[!grepl("_impNA", in_names)]
      }
      
      if (is.na(scale_log2r)) {
        in_names <- in_names[grepl("_GSPA_O", in_names)]
      } else if (isTRUE(scale_log2r)) {
        in_names <- in_names[grepl("_GSPA_Z", in_names)]
      } else {
        in_names <- in_names[grepl("_GSPA_N", in_names)]
      }
      
      if (!length(in_names)) {
        stop(
          "No inputs correspond to impute_na = ", impute_na,
          ", scale_log2r = ", scale_log2r,
          " at fml_nms = ", fml_nm
        )
      }
      
      df2 <- in_names
    }
    
    if (!is.null(grids)) {
      contrast_groups <- contrast_groups[grids]
    }
    
    purrr::walk(
      df2,
      gsVolcano,
      df = df,
      id = id,
      contrast_groups = contrast_groups,
      gsea_key = "term",
      gsets = gsets,
      gset_ids = gset_ids,
      id_gspa = id_gspa,
      theme = theme,
      fml_nm = fml_nm,
      filepath = filepath,
      filename = filename,
      adjP = adjP,
      topn_labels = topn_labels,
      add_id_table = add_id_table,
      show_sig = show_sig,
      show_passed_only = show_passed_only,
      gspval_cutoff = gspval_cutoff,
      gslogFC_cutoff = gslogFC_cutoff,
      show_gspa_cutoff_lines = show_gspa_cutoff_lines,
      topn_gsets = topn_gsets,
      is_subcellular = is_subcellular,
      scale_log2r = scale_log2r,
      impute_na = impute_na,
      use_gl_bg = use_gl_bg,
      ...
    )
  }
}


#' Subset data frame columns for a volcano plot contrast
#'
#' Extracts contrast-specific columns matching `keys` for contrast `x`, strips
#' the trailing contrast suffix from those column names, attaches a `Contrast`
#' column, and binds them with non-contrast columns from `df`.
#'
#' @param x Character scalar naming the target contrast (as it appears inside
#'   parentheses, such as `"trt_vs_ctrl"` in `"log2Ratio (trt_vs_ctrl)"`).
#' @param df Data frame or tibble containing contrast-specific and shared
#'   columns.
#' @param keys Character vector of column prefixes to extract for contrast `x`
#'   (default `c("pVal", "adjP", "log2Ratio")`).
#'
#' @return A data frame containing shared columns from `df`, renamed
#'   contrast-specific columns for `x`, and a `Contrast` column set to `x`.
#'
#' @examples
#' \donttest{
#' dat <- data.frame(
#'   gene = c("G1", "G2"),
#'   `pVal (A_vs_B)` = c(0.01, 0.20),
#'   `log2Ratio (A_vs_B)` = c(1.5, -0.3),
#'   `pVal (C_vs_B)` = c(0.04, 0.50),
#'   `log2Ratio (C_vs_B)` = c(0.8, 0.1),
#'   check.names = FALSE
#' )
#' proteoQ:::subset_volcano_df("A_vs_B", dat)
#' }
#'
#' @noRd
subset_volcano_df <- function(x, df, keys = c("pVal", "adjP", "log2Ratio")) {
  if (missing(x) || !is.character(x) || length(x) != 1L || !nzchar(x)) {
    stop("'x' must be a non-empty character scalar.", call. = FALSE)
  }
  
  if (missing(df) || is.null(df) || !is.data.frame(df)) {
    stop("'df' must be a non-null data frame or tibble.", call. = FALSE)
  }
  
  if (!is.character(keys) || !length(keys)) {
    stop("'keys' must be a non-empty character vector.", call. = FALSE)
  }
  
  nms <- colnames(df)
  suffix <- paste0(" (", x, ")")
  
  cols_list <- lapply(keys, function(key) {
    grepl(paste0("^", stringr::str_escape(key), "\\s+\\("), nms) &
      endsWith(nms, suffix)
  })
  sel_cols <- purrr::reduce(cols_list, `|`)
  
  if (!any(sel_cols)) {
    stop(
      sprintf("No columns matched contrast '%s' for keys: %s", x, paste(keys, collapse = ", ")),
      call. = FALSE
    )
  }
  
  dfa <- df[, sel_cols, drop = FALSE]
  colnames(dfa) <- sub("\\s+\\(.*\\)$", "", names(dfa))
  dfa <- dfa |>
    dplyr::mutate(Contrast = x)
  
  pat_i <- paste0("^(", paste(stringr::str_escape(keys), collapse = "|"), ")\\s+\\(")
  dfb <- df[, !grepl(pat_i, nms), drop = FALSE]
  
  dplyr::bind_cols(dfb, dfa)
}


#' Volcano plots for all proteins or peptides in a dataset
#'
#' Builds multi-contrast volcano plots across `contrast_groups`, optionally
#' applying subcellular filtering and feature highlights, saves the plot and
#' summary `.rds` output, and writes Venn summaries via `summ_venn()`.
#'
#' @param df Data frame or tibble containing quantitative and contrast columns.
#' @param id Character scalar giving the feature identifier column name in `df`
#'   (default `"gene"`).
#' @param contrast_groups Character vector of contrast groups defined under a
#'   formula at `fml_nm`.
#' @param theme Optional `ggplot2` theme object applied to the volcano plot.
#' @param fml_nm Character scalar naming the formula/contrast subdirectory.
#' @param filepath Output base directory path.
#' @param filename Output file name (including extension) written under
#'   `file.path(filepath, fml_nm)`.
#' @param adjP Logical; if `TRUE`, defaults the y-axis label to adjusted
#'   p-values (default `FALSE`).
#' @param topn_labels Non-negative numeric scalar specifying how many top
#'   features per contrast to label (default `20`).
#' @param add_id_table Logical; if `TRUE`, labels points by `Index` and adds an
#'   identifier lookup table via `geom_table()` (default `TRUE`).
#' @param highlights Optional expression or list of length one evaluated against
#'   `dfw` to select highlighted features.
#' @param grids Optional index or logical vector used to subset
#'   `contrast_groups`.
#' @param is_subcellular Logical; if `TRUE`, annotates and subsets data using
#'   subcellular localization metadata (default `FALSE`).
#' @param scale_log2r Logical; if `TRUE`, scales `log2` ratios in subcellular
#'   processing (default `TRUE`).
#' @param impute_na Logical; if `TRUE`, passes imputed-NA state to subcellular
#'   processing (default `FALSE`).
#' @param ... Additional arguments, including optional plot parameters (`xco`,
#'   `yco`, `title`, `x_label`, `y_label`, `nrow`, `xmin`, `xmax`, `ymin`,
#'   `ymax`, `width`, `height`) and options forwarded to `ggsave()`.
#'
#' @return Invisibly returns the saved list of plot data and parameters.
#' @import dplyr purrr ggplot2
fullVolcano <- function(
    df = NULL, id = "gene", contrast_groups = NULL,
    theme = NULL, fml_nm = NULL, filepath = NULL,
    filename = NULL, adjP = FALSE, topn_labels = 20,
    add_id_table = TRUE,
    highlights = NULL, grids = NULL, is_subcellular = FALSE,
    scale_log2r = TRUE, impute_na = FALSE, ...) {
  if (is.null(df) || !is.data.frame(df)) {
    stop("'df' must be a non-null data frame or tibble.")
  }
  
  if (!length(contrast_groups)) {
    stop("No constrasts available.")
  }
  
  if (is.null(filename) || !nzchar(filename)) {
    stop("'filename' must be a non-empty character scalar.")
  }
  
  if (!is.null(grids)) {
    contrast_groups <- contrast_groups[grids]
  }
  
  dat_dir <- get_gl_dat_dir()
  load(file = file.path(dat_dir, "label_scheme.rda"))
  
  if (isTRUE(is_subcellular)) {
    df <- local({
      res_subcell <- add_subcell(
        df = df, dat_dir = dat_dir, group_pep_by = id,
        is_subcellular = is_subcellular, scale_log2r = scale_log2r,
        impute_na = impute_na
      )
      
      df_sub <- res_subcell[["df"]]
      col_fraction <- res_subcell[["col_fraction"]]
      col_subgroup <- res_subcell[["col_group"]]
      
      ans_fr <- check_gspa_subcellular(
        fml_nm = fml_nm, dat_dir = dat_dir, label_scheme_sub = label_scheme,
        col_fraction = col_fraction, col_group = col_subgroup
      )
      subcell_frac <- ans_fr[["frac"]]
      subcell_grps <- ans_fr[["grp"]]
      subcell_grps <- subcell_grps[subcell_grps %in% colnames(df_sub)]
      
      if (length(subcell_frac) == 1L && length(subcell_grps)) {
        df_sub <- df_sub[purrr::reduce(df_sub[, subcell_grps, drop = FALSE], `|`), , drop = FALSE]
      }
      
      df_sub
    })
  }
  
  dots <- rlang::enexprs(...)
  xco <- if (is.null(dots[["xco"]])) 1.2 else eval(dots[["xco"]])
  yco <- if (is.null(dots[["yco"]])) 0.05 else eval(dots[["yco"]])
  title <- if (is.null(dots[["title"]])) NULL else eval(dots[["title"]])
  
  x_label <- if (is.null(dots[["x_label"]])) {
    expression("Ratio (" * log[2] * ")")
  } else {
    eval(dots[["x_label"]])
  }
  
  y_label <- if (is.null(dots[["y_label"]])) {
    if (isTRUE(adjP)) {
      expression("adjP (" * -log[10] * ")")
    } else {
      expression("pVal (" * -log[10] * ")")
    }
  } else {
    eval(dots[["y_label"]])
  }
  
  dfw <- lapply(
    contrast_groups,
    subset_volcano_df,
    df = df,
    keys = c("pVal", "adjP", "log2Ratio")
  )
  
  if (length(dfw) > 1L) {
    ncols <- vapply(dfw, ncol, integer(1L))
    if (length(unique(ncols)) > 1L) {
      stop("Uneven number of columns detected. ", "Please report the bug.")
    }
    
    nms <- lapply(dfw, names)
    nms_1 <- nms[[1]]
    nms_all <- unique(unlist(nms))
    if (length(nms_1) != length(nms_all)) {
      stop("Uneven column names detected. ", "Please report the bug.")
    }
  }
  
  dfw <- do.call(rbind, dfw) |>
    dplyr::mutate(
      Contrast = factor(Contrast, levels = contrast_groups),
      valence = ifelse(.data[["log2Ratio"]] > 0, "pos", "neg")
    ) |>
    dplyr::filter(!is.na(pVal)) |>
    dplyr::mutate(Index = dplyr::row_number())
  
  dfw_sub <- dfw |>
    dplyr::filter((pVal < yco) & (abs(log2Ratio) > log2(xco))) |>
    dplyr::arrange(Contrast, pVal) |>
    dplyr::group_by(Contrast) |>
    dplyr::mutate(Index = dplyr::row_number()) |>
    data.frame(check.names = FALSE)
  
  if (!nrow(dfw_sub)) {
    warning("No data for visualization.")
    return(invisible(NULL))
  }
  
  if (is.null(highlights)) {
    dfw_high <- dfw_sub[0, , drop = FALSE]
  } else {
    if (!is.list(highlights)) {
      highlights <- list(highlights)
    }
    
    if (length(highlights) > 1L) {
      stop("Single expression for `highlights`.")
    }
    
    rows <- eval(highlights[[1]], dfw)
    dfw_high <- dfw[rows, , drop = FALSE] |>
      dplyr::filter(!is.na(.data[[id]]))
  }
  
  dfw_sub_top20 <- if (nrow(dfw_high)) dfw_high else dfw_sub
  dfw_sub_top20 <- dfw_sub_top20 |>
    dplyr::group_by(Contrast) |>
    dplyr::top_n(n = -topn_labels, wt = pVal) |>
    data.frame(check.names = FALSE)
  
  dt_entries <- vapply(contrast_groups, function(ct) {
    sub_ct <- dfw_sub_top20[dfw_sub_top20[["Contrast"]] == ct, c("Index", id), drop = FALSE]
    csv_str <- to_csv_(sub_ct)
    if (!grepl("\n", csv_str)) {
      csv_str <- paste0(csv_str, "\n1,\"NA\"")
    }
    csv_str
  }, character(1L))
  
  dt <- data.frame(
    Contrast = factor(contrast_groups, levels = contrast_groups),
    stringsAsFactors = FALSE
  )
  dt[[id]] <- dt_entries
  
  fn_prefix <- tools::file_path_sans_ext(filename)
  myPalette <- c("#377EB8", "#E41A1C")
  
  tempdata <- if (nrow(dfw_high)) dfw_high else dfw_sub
  dfw_greater <- tempdata[tempdata[["valence"]] == "pos", , drop = FALSE]
  dfw_less <- tempdata[tempdata[["valence"]] == "neg", , drop = FALSE]
  
  ucont <- unique(dfw$Contrast)
  nucont <- length(ucont)
  
  nrow <- if (is.null(dots$nrow)) {
    if (nucont > 3L) 2L else 1L
  } else {
    eval(dots$nrow)
  }
  stopifnot(nrow >= 1L)
  
  if (is.null(dots$xmax)) {
    xmax <- ceiling(pmax(
      abs(min(dfw$log2Ratio, na.rm = TRUE)),
      max(dfw$log2Ratio, na.rm = TRUE)
    ))
  } else {
    xmax <- eval(dots$xmax)
  }
  
  if (xmax <= 0) {
    warning("No data for visualization.")
    return(invisible(NULL))
  }
  
  xmin <- if (is.null(dots$xmin)) -xmax else eval(dots$xmin)
  stopifnot(xmin < 0)
  
  if (is.null(dots$ymax)) {
    ymax <- ceiling(max(-log10(dfw$pVal), na.rm = TRUE)) * 1.1
  } else {
    ymax <- eval(dots$ymax)
  }
  stopifnot(ymax > 0)
  
  ymin <- if (is.null(dots$ymin)) 0 else eval(dots$ymin)
  stopifnot(ymin < ymax)
  
  make_uid <- function(d) paste(d[[id]], d[["Contrast"]], sep = "\r")
  dfw[["uid"]] <- make_uid(dfw)
  dfw_greater[["uid"]] <- make_uid(dfw_greater)
  dfw_less[["uid"]] <- make_uid(dfw_less)
  
  dfw_no_sig <- dfw |>
    dplyr::filter(!.data[["uid"]] %in% c(dfw_greater[["uid"]], dfw_less[["uid"]]))
  
  p <- ggplot() +
    geom_point(
      data = dfw_no_sig,
      mapping = aes(x = log2Ratio, y = -log10(pVal)),
      size = 1.5, fill = "#252525", color = "#252525", shape = 21,
      alpha = 0.2, stroke = 0.5
    )
  
  if (is.null(highlights)) {
    p <- p +
      geom_point(
        data = dfw_greater,
        mapping = aes(x = log2Ratio, y = -log10(pVal)),
        size = 2, fill = myPalette[2], color = "white", shape = 21,
        alpha = 0.6, stroke = 0.5
      ) +
      geom_point(
        data = dfw_less,
        mapping = aes(x = log2Ratio, y = -log10(pVal)),
        size = 2, fill = myPalette[1], color = "white", shape = 21,
        alpha = 0.6, stroke = 0.5
      )
  } else {
    if (!"mean_lint" %in% names(dfw_greater) || !"mean_lint" %in% names(dfw_less)) {
      stop("Column 'mean_lint' is required when 'highlights' is non-null.")
    }
    
    p <- p +
      geom_point(
        data = dfw_greater,
        mapping = aes(x = log2Ratio, y = -log10(pVal), size = mean_lint),
        fill = myPalette[2], color = "white", shape = 21,
        alpha = 0.6, stroke = 0.5
      ) +
      geom_point(
        data = dfw_less,
        mapping = aes(x = log2Ratio, y = -log10(pVal), size = mean_lint),
        fill = myPalette[1], color = "white", shape = 21,
        alpha = 0.6, stroke = 0.5
      )
  }
  
  p <- p +
    geom_hline(yintercept = -log10(yco), linetype = "longdash", linewidth = 0.5) +
    geom_vline(xintercept = -log2(xco), linetype = "longdash", linewidth = 0.5) +
    geom_vline(xintercept = log2(xco), linetype = "longdash", linewidth = 0.5) +
    scale_x_continuous(limits = c(xmin, xmax)) +
    scale_y_continuous(limits = c(ymin, ymax)) +
    labs(title = title, x = x_label, y = y_label) +
    theme
  
  key_label <- if (isTRUE(add_id_table)) "Index" else id
  
  if (nrow(dfw_sub_top20) > 0L && isTRUE(as.logical(topn_labels))) {
    p <- p +
      ggrepel::geom_text_repel(
        data = dfw_sub_top20,
        mapping = aes(
          x = log2Ratio,
          y = -log10(pVal),
          label = !!rlang::sym(key_label),
          color = !!rlang::sym(key_label)
        ),
        size = 3,
        alpha = 0.5,
        na.rm = TRUE,
        box.padding = 0.35,
        point.padding = 0.5,
        max.overlaps = Inf,
        min.segment.length = 0
      ) +
      facet_wrap(~Contrast, nrow = nrow, labeller = label_value)
    
    if (isTRUE(add_id_table)) {
      p <- p + geom_table(
        data = dt,
        aes(table = !!rlang::sym(id)),
        x = -xmax * 0.85,
        y = ymax / 2
      )
    }
  } else {
    p <- p + facet_wrap(~Contrast, nrow = nrow, labeller = label_value)
  }
  
  width <- if (is.null(dots$width)) {
    if (nrow > 1L) 6 * nucont / nrow + 1 else 6 * nucont / nrow
  } else {
    eval(dots$width)
  }
  
  height <- if (is.null(dots$height)) 6 * nrow else eval(dots$height)
  
  ggsave_dots <- set_ggsave_dots(dots, c("filename", "plot", "width", "height"))
  
  rlang::eval_tidy(
    rlang::quo(ggsave(
      filename = file.path(filepath, fml_nm, filename),
      plot = p, width = width, height = height,
      !!!ggsave_dots
    ))
  )
  
  summ_venn(
    df = dfw_greater, id = id, contrast_groups = contrast_groups,
    filepath = filepath, direction = paste0(fn_prefix, "_greater"),
    fml_nm = fml_nm
  )
  summ_venn(
    df = dfw_less, id = id, contrast_groups = contrast_groups,
    filepath = filepath, direction = paste0(fn_prefix, "_less"),
    fml_nm = fml_nm
  )
  
  out <- list(
    data = dfw,
    greater = dfw_greater,
    less = dfw_less,
    topns = dfw_sub_top20,
    highlights = dfw_high,
    topn_labels = dt,
    palette = myPalette,
    xco = xco,
    yco = yco,
    xmin = xmin,
    xmax = xmax,
    ymin = ymin,
    ymax = ymax,
    title = title,
    x_label = x_label,
    y_label = y_label,
    theme = theme
  )
  
  saveRDS(out, file.path(filepath, fml_nm, paste0(fn_prefix, ".rds")))
  saveRDS(out, file.path(filepath, fml_nm, "Protein_Volcano_default.rds"))
  
  invisible(out)
}


#' Summarize Venn counts and per-contrast statistics
#'
#' Builds a binary presence/absence matrix across `contrast_groups` for all
#' identifiers in `df`, generates a Venn diagram via `plot_venn()`, and writes
#' a combined table of membership indicators and per-contrast `pVal` and
#' `log2Ratio` values to disk.
#'
#' @param df Data frame or tibble containing identifier, `Contrast`, `pVal`,
#'   and `log2Ratio` columns.
#' @param id Character scalar giving the feature identifier column name in `df`.
#' @param contrast_groups Character vector of contrast group names to include
#'   in the Venn summary.
#' @param filepath Output base directory path.
#' @param direction Character label indicating direction or subset prefix (for
#'   example, `"greater"` or `"less"`) used in output file naming.
#' @param fml_nm Character scalar naming the formula/contrast subdirectory.
#' @param max_size Integer scalar giving the maximum allowed number of contrast
#'   groups before skipping Venn generation (default `20L`).
#'
#' @inheritParams plot_venn
#'
#' @return Invisibly returns the merged summary data frame written to
#'   `<direction>_venn.txt`, or `NULL` when `length(contrast_groups) > max_size`
#'   or `df` has no valid identifiers.
#' @importFrom magrittr %>% %T>% %$% %<>%
#' @noRd
summ_venn <- function(df, id, contrast_groups, filepath, direction, fml_nm,
                      max_size = 20L) {
  if (missing(df) || is.null(df) || !is.data.frame(df)) {
    stop("'df' must be a non-null data frame or tibble.")
  }
  
  if (missing(id) || !is.character(id) || length(id) != 1L || !nzchar(id)) {
    stop("'id' must be a non-empty character scalar.")
  }
  
  req_cols <- c(id, "Contrast", "pVal", "log2Ratio")
  missing_cols <- setdiff(req_cols, names(df))
  if (length(missing_cols)) {
    stop("Missing required column(s) in 'df': ", paste(missing_cols, collapse = ", "))
  }
  
  if (missing(filepath) || is.null(filepath) || !nzchar(filepath)) {
    stop("'filepath' must be a non-empty character scalar.")
  }
  
  if (missing(direction) || !is.character(direction) || length(direction) != 1L || !nzchar(direction)) {
    stop("'direction' must be a non-empty character scalar.")
  }
  
  if (missing(fml_nm) || is.null(fml_nm) || !is.character(fml_nm) || length(fml_nm) != 1L || !nzchar(fml_nm)) {
    stop("'fml_nm' must be a non-empty character scalar.")
  }
  
  len <- length(contrast_groups)
  if (!len) {
    warning("No contrast groups provided to summ_venn().")
    return(invisible(NULL))
  }
  
  if (len > max_size) {
    message("The number of contrasts is more than ", max_size, ".")
    return(invisible(NULL))
  }
  
  valid_ids <- df[[id]]
  valid_ids <- valid_ids[!is.na(valid_ids) & nzchar(as.character(valid_ids))]
  universe <- sort(unique(as.character(valid_ids)))
  
  if (!length(universe)) {
    warning("No non-missing identifiers found in column '", id, "'.")
    return(invisible(NULL))
  }
  
  counts <- matrix(
    0L,
    nrow = length(universe),
    ncol = len,
    dimnames = list(universe, contrast_groups)
  )
  
  others <- vector("list", len)
  names(others) <- contrast_groups
  
  for (grp in contrast_groups) {
    df_grp <- df[as.character(df[["Contrast"]]) == grp, c(id, "pVal", "log2Ratio"), drop = FALSE]
    df_grp[[id]] <- as.character(df_grp[[id]])
    df_grp <- df_grp[!is.na(df_grp[[id]]) & nzchar(df_grp[[id]]), , drop = FALSE]
    df_grp <- df_grp[!duplicated(df_grp[[id]]), , drop = FALSE]
    
    counts[, grp] <- as.integer(rownames(counts) %in% df_grp[[id]])
    
    nm_p <- paste0(fml_nm, ".pVal (", grp, ")")
    nm_r <- paste0(fml_nm, ".log2Ratio (", grp, ")")
    
    others[[grp]] <- df_grp |>
      dplyr::rename(!!nm_p := pVal, !!nm_r := log2Ratio)
  }
  
  plot_venn(counts, filepath, direction, fml_nm)
  
  counts_tbl <- counts |>
    as.data.frame(check.names = FALSE) |>
    tibble::rownames_to_column(id)
  
  stats_tbl <- purrr::reduce(others, dplyr::full_join, by = id)
  
  out_path <- file.path(filepath, fml_nm, paste0(direction, "_venn.txt"))
  ans <- dplyr::left_join(counts_tbl, stats_tbl, by = id)
  readr::write_tsv(ans, out_path)
  
  invisible(ans)
}


#' Plot Venn diagrams from count matrices
#'
#' Draws a Venn diagram using `limma::vennDiagram()` and saves it as a PNG
#' file under `file.path(filepath, fml_nm)`.
#'
#' @param Counts Binary or logical count matrix of set memberships from
#'   [summ_venn()], with features as rows and contrast groups as columns.
#' @param filepath Output base directory path.
#' @param direction Character label indicating direction or subset prefix (such
#'   as `"greater"` or `"less"`).
#' @param fml_nm Character scalar naming the formula/contrast subdirectory.
#'
#' @return Invisibly returns `NULL` after writing the PNG file, or `NULL` when
#'   `Counts` is `NULL`, empty, or has more than 5 columns.
#' @noRd
plot_venn <- function(Counts, filepath, direction, fml_nm) {
  if (is.null(Counts)) {
    return(invisible(NULL))
  }
  
  if (!is.matrix(Counts) && !is.data.frame(Counts)) {
    stop("'Counts' must be a matrix or data frame.")
  }
  
  Counts <- as.matrix(Counts)
  
  if (nrow(Counts) == 0L || ncol(Counts) == 0L) {
    warning("No rows or columns in 'Counts' to plot Venn diagram.")
    return(invisible(NULL))
  }
  
  if (ncol(Counts) > 5L) {
    warning("No Venn diagrams with more than 5 groups.")
    return(invisible(NULL))
  }
  
  if (is.null(filepath) || !nzchar(filepath)) {
    stop("'filepath' must be a non-empty character scalar.")
  }
  
  if (is.null(fml_nm) || !nzchar(fml_nm)) {
    stop("'fml_nm' must be a non-empty character scalar.")
  }
  
  if (is.null(direction) || !nzchar(direction)) {
    stop("'direction' must be a non-empty character scalar.")
  }
  
  n_cols <- ncol(Counts)
  palette_n <- max(3L, min(9L, n_cols))
  circle_cols <- RColorBrewer::brewer.pal(n = palette_n, name = "Set1")[seq_len(n_cols)]
  
  out_dir <- file.path(filepath, fml_nm)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_file <- file.path(out_dir, paste0(direction, "_venn.png"))
  
  grDevices::png(out_file, width = 3, height = 3, units = "in", res = 300)
  on.exit(grDevices::dev.off(), add = TRUE)
  
  limma::vennDiagram(
    limma::vennCounts(Counts),
    circle.col = circle_cols,
    cex = 0.5
  )
  
  invisible(NULL)
}


#' Helper for gene-set volcano plots of protein or peptide log2 fold changes
#'
#' Loads saved `prnGSPA` call parameters and enrichment results for a formula
#' and GSPA result file, filters gene sets and features, and dispatches
#' per-term volcano plots via `plot_gspa_volcano()`.
#'
#' @param df2 Character scalar naming the GSPA result file (`.txt`) under
#'   `file.path(filepath, fml_nm)`.
#' @param df Data frame or tibble containing quantitative and contrast columns.
#' @param id Character scalar giving the feature identifier column name in `df`
#'   (default `"gene"`).
#' @param contrast_groups Character vector of contrast groups defined under
#'   `fml_nm`.
#' @param gsea_key Character string; the column key indicating the terms of gene
#'   sets (default `"term"`).
#' @param gsets Named list or collection of gene sets keyed by term name.
#' @param gset_ids Optional character vector of gene-set IDs or regex patterns
#'   used to filter `gsea_res$term`.
#' @param id_gspa Character scalar specifying the gene identifier type for gene
#'   sets (default `"entrez"`).
#' @param fml_nm Character scalar naming the formula/contrast subdirectory.
#' @param filepath Output base directory path.
#' @param filename Base output filename.
#' @param adjP Logical; if `TRUE`, uses adjusted p-values for axis labeling
#'   (default `FALSE`).
#' @param topn_labels Non-negative numeric scalar giving the number of top
#'   features per contrast to label (default `20`).
#' @param add_id_table Logical; if `TRUE`, includes an identifier lookup table
#'   (default `TRUE`).
#' @param show_sig Character scalar or indicator controlling significance display
#'   (default `"none"`).
#' @param show_passed_only Logical; if `TRUE`, only visualize pathways that have
#'   passed a significant threshold (default `TRUE`).
#' @param gspval_cutoff Numeric gene-set p-value cutoff (default `1e-6`).
#' @param gslogFC_cutoff Numeric gene-set `log2` fold-change cutoff (default
#'   `log2(1.2)`).
#' @param show_gspa_cutoff_lines Logical; if `TRUE`, draws GSPA cutoff lines
#'   (default `TRUE`).
#' @param topn_gsets Numeric scalar limiting the number of top gene sets
#'   plotted (default `Inf`).
#' @param is_subcellular Logical; if `TRUE`, applies subcellular filtering and
#'   annotation (default `FALSE`).
#' @param scale_log2r Logical; if `TRUE`, scales `log2` ratios in subcellular
#'   processing (default `TRUE`).
#' @param impute_na Logical; if `TRUE`, passes imputed-NA state to subcellular
#'   processing (default `FALSE`).
#' @param theme Optional `ggplot2` theme object.
#' @param use_gl_bg Logical; if `TRUE`, uses a background layer in downstream
#'   plotting (default `FALSE`).
#' @param ... Additional arguments, including optional axis/cutoff overrides
#'   (`xco`, `yco`, `x_label`, `y_label`), `filter2_*` / `arrange2_*`
#'   expressions, and arguments forwarded to `plot_gspa_volcano()`.
#'
#' @return Invisibly returns the list of plot outputs from `lapply()`, or
#'   `NULL` when no GSPA terms or features remain to plot.
#' @import dplyr ggplot2
#' @importFrom magrittr %>% %T>% %$% %<>%
gsVolcano <- function(
    df2 = NULL, df = NULL, id = "gene", contrast_groups = NULL,
    gsea_key = "term", gsets = NULL, gset_ids = NULL, id_gspa = "entrez",
    fml_nm = NULL, filepath = NULL, filename = NULL, adjP = FALSE,
    topn_labels = 20, add_id_table = TRUE, show_sig = "none",
    show_passed_only = TRUE, gspval_cutoff = 1E-6, gslogFC_cutoff = log2(1.2),
    show_gspa_cutoff_lines = TRUE, topn_gsets = Inf, is_subcellular = FALSE,
    scale_log2r = TRUE, impute_na = FALSE, theme = NULL, use_gl_bg = FALSE,
    ...) {
  options(warn = 1L)
  
  if (is.null(df) || !is.data.frame(df)) {
    stop("'df' must be a non-null data frame or tibble.")
  }
  
  if (is.null(df2) || !is.character(df2) || length(df2) != 1L || !nzchar(df2)) {
    stop("'df2' must be a non-empty character scalar naming a GSPA file.")
  }
  
  if (is.null(fml_nm) || !nzchar(fml_nm)) {
    stop("'fml_nm' is required for gsVolcano().")
  }
  
  if (is.null(filepath) || !nzchar(filepath)) {
    stop("'filepath' is required for gsVolcano().")
  }
  
  if (!length(contrast_groups)) {
    stop("No contrasts available.")
  }
  
  dat_dir <- get_gl_dat_dir()
  load(file = file.path(dat_dir, "label_scheme.rda"))
  
  par_filepath <- file.path(
    dat_dir, "Calls",
    paste0(sub("\\.txt$", "@", df2), fml_nm, ".rda")
  )
  
  call_pars <- if (file.exists(par_filepath)) {
    env <- new.env(parent = emptyenv())
    load(par_filepath, envir = env)
    env$call_pars
  } else {
    NULL
  }
  
  if (!is.null(call_pars)) {
    par_filter_dots <- call_pars[vapply(call_pars, is.language, logical(1L))]
    par_filter_dots <- par_filter_dots[grepl("^filter_", names(par_filter_dots) %||% "")]
    
    if (length(par_filter_dots)) {
      message(
        "\nApply the following vararg(s) from matching 'prnGSPA' to: ",
        fml_nm, ".\n",
        paste(vapply(par_filter_dots, function(x) paste(deparse(x), collapse = ""), character(1L)), collapse = "\n")
      )
      df <- filters_in_call(df, !!!par_filter_dots)
    }
  }
  
  if (isTRUE(is_subcellular)) {
    df <- local({
      res_subcell <- add_subcell(
        df = df, dat_dir = dat_dir, group_pep_by = "gene",
        is_subcellular = is_subcellular, scale_log2r = scale_log2r,
        impute_na = impute_na
      )
      
      df_sub <- res_subcell[["df"]]
      col_fraction <- res_subcell[["col_fraction"]]
      col_subgroup <- res_subcell[["col_group"]]
      
      ans_fr <- check_gspa_subcellular(
        fml_nm = fml_nm, dat_dir = dat_dir, label_scheme_sub = label_scheme,
        col_fraction = col_fraction, col_group = col_subgroup
      )
      subcell_frac <- ans_fr[["frac"]]
      subcell_grps <- ans_fr[["grp"]]
      subcell_grps <- subcell_grps[subcell_grps %in% colnames(df_sub)]
      
      if (length(subcell_frac) == 1L && length(subcell_grps)) {
        df_sub <- df_sub[purrr::reduce(df_sub[, subcell_grps, drop = FALSE], `|`), , drop = FALSE]
      }
      
      df_sub
    })
  }
  
  use_adjP <- call_pars$use_adjP
  if (!is.null(use_adjP) && !identical(isTRUE(use_adjP), isTRUE(adjP))) {
    warning(
      "\nCurrent analysis: `adjP = ", adjP, "`.\n",
      "Data `", df2, "@", fml_nm,
      "`: based on `prnGSPA(use_adjP = ", use_adjP, ")`\n",
      "May consider `prnGSPAMap(adjP = ", use_adjP, ")` for ",
      df2, "@", fml_nm, ".\n",
      "  See also `?prnGSPAMap` for analyses against a specific ",
      "file and formula.\n\n"
    )
  }
  
  pval_cutoff <- if (length(call_pars$pval_cutoff)) call_pars$pval_cutoff else 0.05
  logFC_cutoff <- if (length(call_pars$logFC_cutoff)) call_pars$logFC_cutoff else log2(1.2)
  
  custom_prefix <- sub("(.*_{0,1})(Protein|Peptide)_GSPA.*", "\\1", df2)
  out_dir <- file.path(filepath, fml_nm, custom_prefix)
  dir.create(path = out_dir, recursive = TRUE, showWarnings = FALSE)
  
  fn_suffix <- tools::file_ext(filename)
  filename <- paste0(custom_prefix, filename)
  
  dots <- rlang::enexprs(...)
  xco <- if (is.null(dots$xco)) 1.2 else eval(dots$xco)
  yco <- if (is.null(dots$yco)) 0.05 else eval(dots$yco)
  
  x_label <- if (is.null(dots$x_label)) {
    expression("Ratio (" * log[2] * ")")
  } else {
    eval(dots$x_label)
  }
  
  y_label <- if (is.null(dots$y_label)) {
    if (isTRUE(adjP)) {
      expression("adjP (" * -log[10] * ")")
    } else {
      expression("pVal (" * -log[10] * ")")
    }
  } else {
    eval(dots$y_label)
  }
  
  gspa_file <- file.path(filepath, fml_nm, df2)
  gsea_res <- tryCatch(
    readr::read_tsv(
      gspa_file,
      col_types = readr::cols(
        term = readr::col_character(),
        is_essential = readr::col_logical(),
        size = readr::col_double(),
        ess_size = readr::col_double(),
        contrast = readr::col_character(),
        p_val = readr::col_double(),
        q_val = readr::col_double(),
        log2fc = readr::col_double()
      ),
      show_col_types = FALSE
    ),
    error = function(e) NULL
  )
  
  if (is.null(gsea_res) || !is.data.frame(gsea_res)) {
    warning("Failed to read GSPA input file: ", gspa_file)
    return(invisible(NULL))
  }
  
  if (is.null(gset_ids)) {
    if ("pass" %in% names(gsea_res) && isTRUE(show_passed_only)) {
      gsea_res <- gsea_res |> dplyr::filter(.data[["pass"]])
    }
  } else {
    rows <- gset_ids |>
      lapply(function(pat_id) grep(pat_id, gsea_res$term)) |>
      unlist(recursive = FALSE, use.names = FALSE) |>
      unique()
    gsea_res <- gsea_res[rows, , drop = FALSE]
  }
  
  if (!nrow(gsea_res)) {
    warning("No GSPA data remained after filtration.")
    
    if (length(gset_ids) == 1L && !is.null(gsets)) {
      matched_sets <- names(gsets)[grepl(gset_ids, names(gsets))]
      if (length(matched_sets)) {
        gsea_res <- dplyr::bind_rows(gsea_res, data.frame(term = matched_sets, stringsAsFactors = FALSE))
      }
    }
    
    if (!nrow(gsea_res)) {
      return(invisible(NULL))
    }
  }
  
  message("Secondary file loaded: ", gspa_file)
  
  lang_dots <- dots[vapply(dots, is.language, logical(1L))]
  dot_names <- names(lang_dots) %||% rep("", length(lang_dots))
  filter2_dots <- lang_dots[grepl("^filter2_", dot_names)]
  arrange2_dots <- lang_dots[grepl("^arrange2_", dot_names)]
  select2_dots <- lang_dots[grepl("^select2_", dot_names)]
  
  drop_names <- unique(c(names(filter2_dots), names(arrange2_dots), names(select2_dots)))
  drop_names <- drop_names[nzchar(drop_names)]
  if (length(drop_names)) {
    dots <- dots[!names(dots) %in% drop_names]
  }
  
  gsea_res <- gsea_res |>
    dplyr::mutate(score = abs(.data[["score"]])) |>
    dplyr::arrange(.data[["score"]], abs(.data[["log2Ratio"]])) |>
    filters_in_call(!!!filter2_dots) |>
    arrangers_in_call(!!!arrange2_dots)
  
  if (!nrow(gsea_res)) {
    stop("No GSPA terms available after data filtration.")
  }
  
  n_gsets_keep <- min(dplyr::n_distinct(gsea_res[[gsea_key]]), topn_gsets)
  n_rows_keep <- as.integer(n_gsets_keep * length(contrast_groups))
  
  terms <- gsea_res |>
    dplyr::arrange(dplyr::desc(.data[["score"]])) |>
    dplyr::slice_head(n = n_rows_keep) |>
    dplyr::select(dplyr::all_of(gsea_key)) |>
    unique() |>
    unlist(use.names = FALSE)
  terms <- terms[terms %in% names(gsets)]
  
  gsea_res <- gsea_res |>
    dplyr::mutate(
      score = round(.data[["score"]], digits = 1L),
      log2Ratio = round(.data[["log2Ratio"]], digits = 2L)
    ) |>
    dplyr::rename(log2Ratio_gs = log2Ratio)
  
  if (length(terms)) {
    dfw <- do.call(
      rbind,
      lapply(contrast_groups, function(x) {
        subset_volcano_df(x = x, df = df, keys = c("pVal", "adjP", "log2Ratio"))
      })
    ) |>
      dplyr::mutate(
        Contrast = factor(Contrast, levels = contrast_groups),
        pVal = as.numeric(pVal),
        valence = ifelse(log2Ratio > 0, "pos", "neg")
      ) |>
      dplyr::filter(!is.na(pVal))
    
    lapply(
      terms,
      plot_gspa_volcano,
      gsets = gsets,
      gsea_res = gsea_res,
      dfw = dfw,
      is_subcellular = is_subcellular,
      id = id,
      id_gspa = id_gspa,
      show_sig = show_sig,
      show_gspa_cutoff_lines = show_gspa_cutoff_lines,
      topn_labels = topn_labels,
      add_id_table = add_id_table,
      xco = xco,
      yco = yco,
      pval_cutoff = pval_cutoff,
      logFC_cutoff = logFC_cutoff,
      filepath = filepath,
      fml_nm = fml_nm,
      custom_prefix = custom_prefix,
      fn_suffix = fn_suffix,
      x_label = x_label,
      y_label = y_label,
      theme = theme,
      use_gl_bg = use_gl_bg,
      dots = dots
    )
  }
  
  invisible(NULL)
}


#' Volcano plots of protein log2 fold changes under given gene sets
#'
#' Generates per-gene-set volcano plots across contrasts for features belonging
#' to gene set `gt`, optionally applying subcellular filtering, gene-set
#' significance cutoffs, label tables, and global background points.
#'
#' @param gt Character scalar naming the target gene set term in `gsets` and
#'   `gsea_res`.
#' @param gsets Named list or collection of gene sets keyed by term name
#'   (default `"go_sets"`).
#' @param gsea_res Data frame or tibble of gene-set enrichment results
#'   containing at least `term` and `contrast` columns.
#' @param dfw Data frame or tibble of per-contrast feature statistics (`pVal`,
#'   `log2Ratio`, `Contrast`, and `id_gspa`).
#' @param is_subcellular Logical; if `TRUE`, applies subcellular contrast
#'   filtering when `pVal` and `log2Ratio` are evaluated (default `FALSE`).
#' @param id Character scalar giving the feature identifier column name in `dfw`
#'   (default `"gene"`).
#' @param id_gspa Character scalar giving the column name in `dfw` matched
#'   against members of `gsets[[gt]]` (default `"entrez"`).
#' @param show_sig Character scalar controlling whether gene-set scores are
#'   appended to contrast facet labels (default `"none"`).
#' @param topn_labels Non-negative integer or numeric scalar giving how many
#'   top features per contrast to label (default `20L`).
#' @param show_gspa_cutoff_lines Logical; if `TRUE`, draws gene-set `pVal` and
#'   `log2FC` cutoff lines (default `TRUE`).
#' @param add_id_table Logical; if `TRUE`, labels features by `Index` and adds
#'   an identifier lookup table via `geom_table()` (default `TRUE`).
#' @param xco Numeric fold-change cutoff on the linear scale (default `1.2`).
#' @param yco Numeric p-value cutoff (default `0.05`).
#' @param pval_cutoff Numeric gene-set p-value cutoff used when
#'   `show_gspa_cutoff_lines = TRUE` (default `0.05`).
#' @param logFC_cutoff Numeric gene-set `log2` fold-change cutoff used when
#'   `show_gspa_cutoff_lines = TRUE` (default `log2(1.2)`).
#' @param filepath Output base directory path.
#' @param fml_nm Character scalar naming the formula/contrast subdirectory.
#' @param custom_prefix Character prefix prepended to output file names and used
#'   as a subdirectory under `file.path(filepath, fml_nm)`.
#' @param fn_suffix Character file extension (without leading dot) used when
#'   saving the plot image.
#' @param x_label Optional x-axis label expression or character string.
#' @param y_label Optional y-axis label expression or character string.
#' @param theme Optional `ggplot2` theme object.
#' @param use_gl_bg Logical; if `TRUE`, replaces background points with data
#'   from `Protein_Volcano_default.rds` when available (default `FALSE`).
#' @param myPalette Character vector of length 2 giving colors for positive and
#'   negative significant points (default `c("#377EB8", "#E41A1C")`).
#' @param dots List of captured expressions (`rlang::enexprs(...)`) passed from
#'   `gsVolcano()`, supporting optional `xmax`, `xmin`, `ymax`, `ymin`, `size`,
#'   `nrow`, `width`, `height`, and `ggsave()` arguments.
#'
#' @return Invisibly returns `NULL` after saving the plot and `.txt` summary
#'   table, or `NULL` when no matching gene set or features are found.
#' @import dplyr ggplot2
#' @importFrom magrittr %>% %T>% %$% %<>%
#' @noRd
plot_gspa_volcano <- function(
    gt, gsets = "go_sets", gsea_res = NULL, dfw = NULL, is_subcellular = FALSE,
    id = "gene", id_gspa = "entrez", show_sig = "none", topn_labels = 20L,
    show_gspa_cutoff_lines = TRUE, add_id_table = TRUE, xco = 1.2, yco = 0.05,
    pval_cutoff = 0.05, logFC_cutoff = log2(1.2), filepath = NULL, fml_nm = NULL,
    custom_prefix = NULL, fn_suffix = NULL, x_label = NULL, y_label = NULL,
    theme = NULL, use_gl_bg = FALSE, myPalette = c("#377EB8", "#E41A1C"),
    dots = list()) {
  if (is.null(gsets) || !is.list(gsets)) {
    stop("'gsets' must be a named list of gene sets.")
  }
  
  if (is.null(dfw) || !is.data.frame(dfw)) {
    stop("'dfw' must be a non-null data frame or tibble.")
  }
  
  gsets_sub <- gsets[names(gsets) == gt]
  nm_gset <- names(gsets_sub)
  n_gsets <- length(gsets_sub)
  
  if (!n_gsets) {
    message("No data found for gene set: ", gt)
    return(invisible(NULL))
  }
  
  if (n_gsets > 1L) {
    warning("Multiple gene sets matched; use the first one.")
  }
  
  gsets_sub <- gsets_sub[[1]]
  nm_gset <- nm_gset[[1]]
  
  fn <- gsub(":", "~", gsub("/", "or", nm_gset), fixed = TRUE)
  if (nchar(fn) > 50L) {
    fn <- stringr::str_sub(fn, 1L, 50L)
  }
  
  res_sub <- if (!is.null(gsea_res) && is.data.frame(gsea_res) && "term" %in% names(gsea_res)) {
    gsea_res[as.character(gsea_res$term) == gt, , drop = FALSE] |>
      data.frame(check.names = FALSE)
  } else {
    data.frame(check.names = FALSE)
  }
  
  if (!id_gspa %in% names(dfw)) {
    stop(sprintf("Column '%s' specified by 'id_gspa' was not found in 'dfw'.", id_gspa))
  }
  
  dfw_sub <- dfw[as.character(dfw[[id_gspa]]) %in% gsets_sub, , drop = FALSE]
  if (!nrow(dfw_sub)) {
    return(invisible(NULL))
  }
  
  xmax <- if (is.null(dots$xmax)) {
    ceiling(pmax(
      abs(min(dfw_sub$log2Ratio, na.rm = TRUE)),
      max(dfw_sub$log2Ratio, na.rm = TRUE)
    ))
  } else {
    val <- eval(dots$xmax)
    stopifnot(val > 0)
    val
  }
  
  xmin <- if (is.null(dots$xmin)) {
    -xmax
  } else {
    val <- eval(dots$xmin)
    stopifnot(val < 0)
    val
  }
  
  ymax <- if (is.null(dots$ymax)) {
    ceiling(max(-log10(dfw_sub$pVal), na.rm = TRUE)) * 1.1
  } else {
    val <- eval(dots$ymax)
    stopifnot(val > 0)
    val
  }
  
  ymin <- if (is.null(dots$ymin)) {
    0
  } else {
    val <- eval(dots$ymin)
    stopifnot(val < ymax)
    val
  }
  
  size <- if (is.null(dots$size)) {
    3
  } else {
    val <- eval(dots$size)
    stopifnot(val > 0)
    val
  }
  
  Levels <- levels(dfw_sub$Contrast) %||% unique(as.character(dfw_sub$Contrast))
  
  if (isTRUE(is_subcellular)) {
    dfw_sub <- local({
      sub_contrs <- regmatches(
        dfw_sub$Contrast,
        gregexpr("(?<=\\().*?(?=\\))", dfw_sub$Contrast, perl = TRUE)
      )
      
      contrs_elements <- if (!any(lengths(sub_contrs))) {
        do.call(rbind, strsplit(as.character(dfw_sub$Contrast), "-"))
      } else {
        elems <- lapply(sub_contrs, function(x) unique(unlist(strsplit(x, "-"))))
        do.call(rbind, elems)
      }
      
      nas <- vapply(seq_len(nrow(dfw_sub)), function(i) {
        cols_i <- intersect(contrs_elements[i, ], colnames(dfw_sub))
        if (!length(cols_i)) {
          return(FALSE)
        }
        vals <- dfw_sub[i, cols_i, drop = TRUE]
        all(is.na(vals) | vals == 0)
      }, logical(1L))
      
      dfw_sub[["pVal"]][nas] <- NA_real_
      dfw_sub[["log2Ratio"]][nas] <- NA_real_
      dfw_sub
    })
  }
  
  dfw_sub <- dfw_sub |>
    dplyr::arrange(.data[["Contrast"]], .data[["pVal"]]) |>
    dplyr::group_by(.data[["Contrast"]]) |>
    dplyr::mutate(Index = dplyr::row_number()) |>
    data.frame(check.names = FALSE) |>
    dplyr::mutate(Contrast = as.character(.data[["Contrast"]]))
  
  if (nrow(res_sub) && "contrast" %in% names(res_sub)) {
    dfw_sub <- dplyr::left_join(dfw_sub, res_sub, by = c("Contrast" = "contrast"))
  }
  
  dfw_sub <- dfw_sub |>
    dplyr::mutate(Contrast = factor(.data[["Contrast"]], levels = Levels)) |>
    dplyr::arrange(.data[["Contrast"]]) |>
    dplyr::mutate(newContrast = .data[["Contrast"]])
  
  u_contrs <- unique(as.character(dfw_sub$newContrast))
  if (length(u_contrs) < length(Levels)) {
    Levels <- Levels[Levels %in% u_contrs]
  }
  
  if (!identical(show_sig, "none") && "score" %in% names(dfw_sub)) {
    if (grepl("^p", show_sig) || grepl("^q", show_sig)) {
      dfw_sub <- dfw_sub |>
        dplyr::mutate(newContrast = paste0(as.character(.data[["Contrast"]]), " (S = ", .data[["score"]], ")"))
    }
  }
  
  newLevels <- unique(as.character(dfw_sub$newContrast))
  lg2xco <- log2(xco)
  
  dfw_sub <- dfw_sub |>
    dplyr::mutate(newContrast = factor(.data[["newContrast"]], levels = newLevels)) |>
    dplyr::arrange(.data[["newContrast"]])
  
  dfw_sub_top20 <- dfw_sub |>
    dplyr::group_by(.data[["newContrast"]]) |>
    dplyr::top_n(n = -topn_labels, wt = .data[["pVal"]]) |>
    dplyr::filter(.data[["pVal"]] <= yco, abs(.data[["log2Ratio"]]) >= lg2xco)
  
  dt_rows <- lapply(newLevels, function(x) {
    sub_x <- dfw_sub_top20[as.character(dfw_sub_top20[["newContrast"]]) == x, c("Index", id), drop = FALSE] |>
      data.frame(check.names = FALSE)
    csv_txt <- to_csv_(sub_x)
    if (!grepl("\n", csv_txt)) {
      csv_txt <- paste0(csv_txt, "\n1,\"NA\"")
    }
    csv_txt
  })
  
  dt <- data.frame(
    newContrast = factor(newLevels, levels = newLevels),
    Gene = unlist(dt_rows, use.names = FALSE),
    stringsAsFactors = FALSE
  )
  
  dfw_greater <- dfw_sub |>
    dplyr::filter(.data[["pVal"]] < yco & .data[["log2Ratio"]] > lg2xco)
  dfw_less <- dfw_sub |>
    dplyr::filter(.data[["pVal"]] < yco & .data[["log2Ratio"]] < -lg2xco)
  
  dt_pos <- if (nrow(dfw_greater) > nrow(dfw_less)) -xmax * 0.85 else xmax * 0.6
  
  nrow <- if (is.null(dots$nrow)) {
    if (length(unique(dfw_sub$Contrast)) > 3L) 2L else 1L
  } else {
    eval(dots$nrow)
  }
  
  make_uid <- function(d) paste(d[[id]], as.character(d[["newContrast"]]), sep = "\r")
  dfw_sub[["uid"]] <- make_uid(dfw_sub)
  dfw_greater[["uid"]] <- make_uid(dfw_greater)
  dfw_less[["uid"]] <- make_uid(dfw_less)
  
  dfw_sub <- dfw_sub |>
    dplyr::filter(!.data[["uid"]] %in% c(dfw_greater[["uid"]], dfw_less[["uid"]]))
  
  if (isTRUE(use_gl_bg)) {
    dat_dir <- get_gl_dat_dir()
    fi_gl <- file.path(dat_dir, "Protein", "Volcano", fml_nm, "Protein_Volcano_Z.rds")
    fi_gl2 <- file.path(dat_dir, "Protein", "Volcano", fml_nm, "Protein_Volcano_default.rds")
    if (file.exists(fi_gl)) {
      res_gl <- readRDS(fi_gl)
      dfw_sub <- dplyr::bind_rows(
        res_gl[["data"]],
        res_gl[["greater"]],
        res_gl[["less"]]
      )
    } else if (file.exists(fi_gl2)) {
      res_gl <- readRDS(fi_gl2)
      dfw_sub <- dplyr::bind_rows(
        res_gl[["data"]],
        res_gl[["greater"]],
        res_gl[["less"]]
      )
    } else {
      warning("Global background file not found: ", fi_gl2)
    }
  }
  
  p <- ggplot() +
    geom_point(
      data = dfw_sub,
      mapping = aes(x = .data[["log2Ratio"]], y = -log10(.data[["pVal"]])),
      size = size, fill = "#252525", color = "#252525", shape = 21,
      alpha = 0.1, stroke = 0.5
    ) +
    geom_point(
      data = dfw_greater,
      mapping = aes(x = .data[["log2Ratio"]], y = -log10(.data[["pVal"]])),
      size = size, fill = myPalette[2], color = "white", shape = 21,
      alpha = 0.6, stroke = 0.5
    ) +
    geom_point(
      data = dfw_less,
      mapping = aes(x = .data[["log2Ratio"]], y = -log10(.data[["pVal"]])),
      size = size, fill = myPalette[1], color = "white", shape = 21,
      alpha = 0.6, stroke = 0.5
    ) +
    labs(title = nm_gset, x = x_label, y = y_label) +
    scale_x_continuous(limits = c(xmin, xmax)) +
    scale_y_continuous(limits = c(ymin, ymax)) +
    theme +
    geom_hline(yintercept = -log10(yco), linetype = "longdash", linewidth = 0.5) +
    geom_vline(xintercept = -lg2xco, linetype = "longdash", linewidth = 0.5) +
    geom_vline(xintercept = lg2xco, linetype = "longdash", linewidth = 0.5)
  
  if (isTRUE(show_gspa_cutoff_lines)) {
    p <- p +
      geom_hline(
        yintercept = -log10(pval_cutoff),
        linetype = "longdash", linewidth = 0.5, color = "#fc9272"
      ) +
      geom_vline(
        xintercept = -logFC_cutoff,
        linetype = "longdash", linewidth = 0.5, color = "#fc9272"
      ) +
      geom_vline(
        xintercept = logFC_cutoff,
        linetype = "longdash", linewidth = 0.5, color = "#fc9272"
      )
  }
  
  p <- p + facet_wrap(~newContrast, nrow = nrow, labeller = label_value)
  
  key_label <- if (isTRUE(add_id_table)) "Index" else id
  
  if (nrow(dfw_sub_top20) > 0L) {
    p <- p +
      ggrepel::geom_text_repel(
        data = dfw_sub_top20,
        mapping = aes(
          x = .data[["log2Ratio"]],
          y = -log10(.data[["pVal"]]),
          label = .data[[key_label]],
          color = .data[[key_label]]
        ),
        size = 3,
        alpha = 0.5,
        na.rm = TRUE,
        box.padding = 0.35,
        point.padding = 0.5,
        max.overlaps = Inf,
        min.segment.length = 0
      )
    
    if (isTRUE(add_id_table)) {
      p <- p + geom_table(data = dt, aes(table = .data[["Gene"]]), x = dt_pos, y = ymax / 2)
    }
  }
  
  width <- if (is.null(dots$width)) {
    if (nrow > 1L) {
      6 * length(unique(dfw_sub$newContrast)) / nrow + 1
    } else {
      6 * length(unique(dfw$Contrast)) / nrow
    }
  } else {
    eval(dots$width)
  }
  
  height <- if (is.null(dots$height)) 6 * nrow else eval(dots$height)
  
  out_dir <- file.path(filepath, fml_nm, custom_prefix)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  ggsave_dots <- set_ggsave_dots(dots, c("filename", "plot", "width", "height"))
  
  rlang::eval_tidy(
    rlang::quo(
      ggsave(
        filename = file.path(out_dir, paste0(fn, ".", fn_suffix)),
        plot = p,
        width = width,
        height = height,
        !!!ggsave_dots
      )
    )
  )
  
  utils::write.table(
    dfw_sub,
    file = file.path(out_dir, paste0(fn, ".txt")),
    sep = "\t",
    col.names = TRUE,
    row.names = FALSE,
    quote = FALSE
  )
  
  invisible(NULL)
}


#' Rank plot of protein iBAQ values
#'
#' Computes mean `iBAQ` abundance per group (with optional dilution scaling),
#' ranks features within each group, writes summary tables, and saves a
#' faceted rank-abundance plot with highlighted subcellular markers or custom
#' features.
#'
#' @param outname Character scalar giving the output plot file name saved under
#'   `file.path(dat_dir, "Protein")`.
#' @param highlights Optional character vector of feature identifiers to
#'   highlight in addition to subcellular markers.
#' @param group_pep_by Character scalar giving the identifier column name in
#'   `iBAQ.txt` used for grouping and labels (default `"gene"`).
#' @param col_group Optional column name or symbol in `label_scheme` defining
#'   sample groups (default `Group`).
#' @param subcellular Named list of character vectors defining marker features for
#'   subcellular compartments (`cytosol`, `pm`, `er`, `golgi`, `mito`, `lyso`,
#'   `endosome`, `nuclear`).
#' @param show_subcelluar Logical; if `TRUE`, highlights and labels subcellular
#'   marker features (default `TRUE`).
#' @param ... Additional arguments passed to [ggplot2::ggsave()], such as
#'   `width` and `height`.
#'
#' @return Invisibly returns the saved `ggplot` object.
#' @import dplyr purrr ggplot2 ggrepel
#' @importFrom magrittr %>% %T>%
#' @export
plot_ibaq <- function(
    outname = NULL, highlights = NULL, group_pep_by = "gene",
    col_group = NULL,
    subcellular = list(
      cytosol = c("Actb", "Acta1", "Actbl2", "Gapdh"),
      pm = c("Atp1a1"),
      er = c("Canx", "Calr", "Hspa5"),
      golgi = c("Golga2", "Golga1"),
      mito = c("Tomm20", "Vdac1"),
      lyso = c("Lamp1", "Lamp2", "Ctsd"),
      endosome = c("Eea1", "Rab5a"),
      nuclear = c("H4c1", "H2ax", "H1-2", "Npm1")
    ),
    show_subcelluar = TRUE,
    ...) {
  if (!requireNamespace("ggrepel", quietly = TRUE)) {
    stop(
      "\n================================================================",
      "\nNeed package \"ggrepel\" for this function to work.",
      "\n================================================================"
    )
  }
  
  if (is.null(outname) || !is.character(outname) || length(outname) != 1L || !nzchar(outname)) {
    stop("'outname' must be a non-empty character scalar.")
  }
  
  stopifnot(is.logical(show_subcelluar), length(show_subcelluar) == 1L)
  
  dots <- rlang::enexprs(...)
  
  col_expr <- rlang::enexpr(col_group)
  group_col_nm <- if (is.null(col_expr)) {
    "Group"
  } else if (is.symbol(col_expr)) {
    rlang::as_string(col_expr)
  } else if (is.character(col_expr) && length(col_expr) == 1L) {
    col_expr
  } else {
    eval(col_expr)
  }
  
  nms_sub <- names(subcellular) %||% character(0)
  prot_all <- unique(unlist(subcellular, recursive = FALSE, use.names = FALSE))
  
  if (isTRUE(show_subcelluar)) {
    list2env(subcellular, envir = environment())
    highlights <- setdiff(highlights, prot_all)
  } else {
    if (length(nms_sub)) {
      list2env(
        stats::setNames(as.list(rep(list(NULL), length(nms_sub))), nms_sub),
        envir = environment()
      )
    }
    prot_all <- NULL
  }
  
  dat_dir <- get_gl_dat_dir()
  df <- readr::read_tsv(file.path(dat_dir, "iBAQ.txt"), show_col_types = FALSE)
  
  if (!group_pep_by %in% names(df)) {
    stop(sprintf("Column '%s' specified by 'group_pep_by' was not found in 'iBAQ.txt'.", group_pep_by))
  }
  
  load(file = file.path(dat_dir, "label_scheme.rda"))
  
  if (!group_col_nm %in% names(label_scheme)) {
    stop(sprintf("Column '%s' was not found in 'label_scheme'.", group_col_nm))
  }
  
  grps <- label_scheme[[group_col_nm]]
  ugrps <- unique(grps[!is.na(grps)])
  sids <- label_scheme[["Sample_ID"]]
  
  nms <- names(df)
  cols <- grepl("^iBAQ \\(", nms)
  names(df)[cols] <- gsub("^iBAQ \\((.*)\\)$", "\\1", nms[cols])
  
  if ("Fold_dilute" %in% names(label_scheme) && !all(is.na(label_scheme$Fold_dilute))) {
    mts <- match(names(df)[cols], sids)
    dilute_fac <- ifelse(is.na(mts), 1, label_scheme$Fold_dilute[mts])
    df[, cols] <- sweep(as.matrix(df[, cols, drop = FALSE]), 2L, dilute_fac, `*`)
  }
  
  if (!length(ugrps)) {
    dfx <- tibble::tibble(
      !!group_pep_by := df[[group_pep_by]],
      Overall = rowMeans(df[, cols, drop = FALSE], na.rm = TRUE)
    )
  } else {
    cnms <- colnames(df)
    grp_cols <- lapply(ugrps, function(g) {
      sub_sids <- label_scheme[["Sample_ID"]][!is.na(grps) & grps == g]
      matched_cols <- intersect(cnms, sub_sids)
      vals <- if (length(matched_cols)) {
        rowMeans(df[, matched_cols, drop = FALSE], na.rm = TRUE)
      } else {
        rep(NA_real_, nrow(df))
      }
      tibble::tibble(!!g := vals)
    }) |>
      dplyr::bind_cols()
    
    dfx <- dplyr::bind_cols(df[, group_pep_by, drop = FALSE], grp_cols)
  }
  
  dfx <- dfx |>
    tidyr::pivot_longer(
      cols = -dplyr::all_of(group_pep_by),
      names_to = "group",
      values_to = "y"
    ) |>
    dplyr::filter(!is.na(.data[["y"]]), .data[["y"]] > 0) |>
    dplyr::group_by(.data[["group"]]) |>
    dplyr::mutate(
      !!group_pep_by := stats::reorder(.data[[group_pep_by]], log10(.data[["y"]]), FUN = base::max)
    ) |>
    dplyr::arrange(dplyr::desc(.data[["y"]]), .by_group = TRUE) |>
    dplyr::mutate(rank = dplyr::row_number()) |>
    dplyr::ungroup()
  
  fnx <- tools::file_path_sans_ext(basename(outname))
  out_dir <- file.path(dat_dir, "Protein")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  readr::write_tsv(dfx, file.path(out_dir, paste0(fnx, "_iBAQ.tsv")))
  
  target_ids <- unique(c(highlights, prot_all))
  dfx_high <- dfx[dfx[[group_pep_by]] %in% target_ids, , drop = FALSE]
  
  id_col <- dfx_high[[group_pep_by]]
  dfx_high <- dfx_high |>
    dplyr::mutate(
      label_group = dplyr::case_when(
        id_col %in% nuclear ~ "Nuclear",
        id_col %in% cytosol ~ "Cytosol",
        id_col %in% pm ~ "PM",
        id_col %in% er ~ "ER",
        id_col %in% golgi ~ "Golgi",
        id_col %in% mito ~ "Mitochondrial",
        id_col %in% lyso ~ "Lysosome",
        id_col %in% endosome ~ "Endosome",
        TRUE ~ "Other"
      )
    )
  
  readr::write_tsv(dfx_high, file.path(out_dir, paste0(fnx, "_highlight_iBAQ.tsv")))
  
  n_panels <- max(1L, dplyr::n_distinct(dfx$group))
  nrow_val <- 1L
  width <- if (is.null(dots$width)) {
    6 * n_panels / nrow_val
  } else {
    eval(dots$width)
  }
  height <- if (is.null(dots$height)) {
    6 * nrow_val
  } else {
    eval(dots$height)
  }
  
  marker_palette <- c(
    Mitochondrial = "#4C72B0",
    Golgi = "#DD8452",
    ER = "#55A868",
    Lysosome = "#BCBDDC",
    Nuclear = "#756BB1",
    Cytosol = "#8C564B",
    PM = "#E377C2",
    Endosome = "#17BECF",
    Other = "red"
  )
  
  p <- ggplot2::ggplot(data = dfx, mapping = ggplot2::aes(x = .data[["rank"]], y = log10(.data[["y"]]))) +
    ggplot2::geom_point(
      size = 0.5, fill = "gray", color = "#252525", shape = 21,
      alpha = 0.2, stroke = 0.25
    ) +
    ggplot2::geom_point(
      data = dfx_high,
      mapping = ggplot2::aes(x = .data[["rank"]], y = log10(.data[["y"]])),
      size = 2, fill = "#D55E00", color = "white", shape = 21,
      alpha = 0.6, stroke = 0.5
    ) +
    ggrepel::geom_text_repel(
      data = dfx_high,
      mapping = ggplot2::aes(label = .data[[group_pep_by]], color = .data[["label_group"]]),
      size = 3,
      box.padding = 0.3,
      point.padding = 0.2,
      max.overlaps = Inf,
      segment.size = 0.25,
      segment.color = "grey70",
      show.legend = FALSE
    ) +
    ggplot2::scale_color_manual(values = marker_palette) +
    ggplot2::guides(color = "none") +
    ggplot2::facet_wrap(~group) +
    ggplot2::labs(title = NULL, x = "Rank", y = expression("iBAQ (" * log[10] * ")")) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor.x = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor.y = ggplot2::element_blank()
    )
  
  ggsave_dots <- set_ggsave_dots(dots, c("filename", "plot", "width", "height"))
  
  rlang::eval_tidy(
    rlang::quo(
      ggplot2::ggsave(
        filename = file.path(out_dir, outname),
        plot = p,
        dpi = 600,
        width = width,
        height = height,
        !!!ggsave_dots
      )
    )
  )
  
  invisible(p)
}


#' Volcano Plots for Peptide Significance Results
#'
#' `pepVol` visualizes volcano plots of peptide significance testing results
#' across contrasts via `info_anal()`.
#'
#' @rdname prnVol
#' @import purrr
#' @export
pepVol <- function(
    dat_dir = NULL,
    scale_log2r = TRUE,
    complete_cases = FALSE,
    impute_na = FALSE,
    adjP = FALSE,
    topn_labels = 20,
    add_id_table = TRUE,
    df = NULL,
    filepath = NULL,
    filename = NULL,
    fml_nms = NULL,
    theme = NULL,
    highlights = NULL,
    grids = NULL,
    is_subcellular = FALSE,
    ...) {
  if (is.null(dat_dir)) {
    dat_dir <- get_gl_dat_dir()
  }
  
  if (is.null(filepath)) {
    filepath <- file.path(dat_dir, "Peptide", "Volcano")
  }
  
  check_dots(c("id", "anal_type", "df2"), ...)
  check_deprecated_args(list(c("show_labels", "topn_labels")), ...)
  
  id <- tryCatch(
    match_call_arg("normPSM", "group_psm_by"),
    error = function(e) NA_character_
  )
  
  if (length(id) != 1L || is.na(id)) {
    id <- tryCatch(
      match_call_arg("makePepDIANN", "group_psm_by"),
      error = function(e) "pep_seq_mod"
    )
  }
  
  if (!identical(length(id), 1L) || !(id %in% c("pep_seq", "pep_seq_mod"))) {
    stop(
      "'id' must be a single value of 'pep_seq' or 'pep_seq_mod'.",
      call. = FALSE
    )
  }
  
  if (!is.numeric(topn_labels) || length(topn_labels) != 1L || is.na(topn_labels) || topn_labels < 0) {
    stop(
      "'topn_labels' must be a single non-negative number.",
      call. = FALSE
    )
  }
  
  scale_log2r <- match_pepSig_scale_log2r(
    scale_log2r = scale_log2r,
    impute_na = impute_na
  )
  
  dir.create(
    file.path(filepath, "log"),
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  reload_expts()
  
  runner <- info_anal(
    df = df,
    df2 = NULL,
    id = id,
    filepath = filepath,
    filename = filename,
    scale_log2r = scale_log2r,
    complete_cases = complete_cases,
    impute_na = impute_na,
    anal_type = "Volcano"
  )
  
  runner(
    fml_nms = fml_nms,
    adjP = adjP,
    topn_labels = topn_labels,
    theme = theme,
    highlights = highlights,
    add_id_table = add_id_table,
    grids = grids,
    is_subcellular = is_subcellular,
    ...
  )
}


#' Volcano Plots for Protein Significance Results
#'
#' `prnVol` visualizes volcano plots of protein significance testing results
#' across contrasts via `info_anal()`.
#'
#' @inheritParams prnGSPA
#' @inheritParams prnHist
#' @param adjP Logical; if `TRUE`, use adjusted p-values (Benjamini-Hochberg)
#'   on the y-axis instead of raw p-values. Default is `FALSE`.
#' @param topn_labels Non-negative integer specifying how many top species with
#'   the lowest p-values are labeled in each plot. At `topn_labels = 0`, no
#'   feature labels are shown. Default is `20`.
#' @param add_id_table Logical; whether to append identifier tables to the
#'   visualization output. Default is `TRUE`.
#' @param fml_nms Optional character vector of formula names to include in the
#'   volcano plot output. Default is `NULL`.
#' @param theme Optional ggplot2 theme object applied to plots. Default is
#'   `NULL`.
#' @param highlights Optional list or specification of entries to highlight.
#'   See also `filter_` expressions in `...`. Default is `NULL`.
#' @param grids Integer or integer vector selecting subset panels (grids) of
#'   contrasts within a group (for example, `grids = 2:3` skips the first
#'   grid). When `NULL`, all available grids are shown.
#' @param is_subcellular Logical; whether volcano plots use subcellular
#'   annotation mode. Default is `FALSE`.
#' @param ... `filter_` expressions for row subsetting (see [normPSM()]) and
#'   optional plotting arguments: `xco` (fold-change cutoffs; default `-1.2`
#'   and `1.2`), `yco` (p-value cutoff; default `0.05`), `width`, `height`,
#'   `nrow`, `xmin`, `xmax`, `ymin`, `ymax`, `x_label`, and `y_label`.
#'
#' @import dplyr ggplot2
#' @example inst/extdata/examples/prnVol_.R
#' @seealso
#' *Metadata* \cr
#' [load_expts()] for metadata preparation and a reduced working example in
#' data normalization \cr
#'
#' *Data normalization* \cr
#' [normPSM()] for extended examples in PSM data normalization \cr
#' [PSM2Pep()] for extended examples in PSM to peptide summarization \cr
#' [mergePep()] for extended examples in peptide data merging \cr
#' [standPep()] for extended examples in peptide data normalization \cr
#' [Pep2Prn()] for extended examples in peptide to protein summarization \cr
#' [standPrn()] for extended examples in protein data normalization \cr
#' [purgePSM()] and [purgePep()] for extended examples in data purging \cr
#' [pepHist()] and [prnHist()] for extended examples in histogram visualization
#' \cr
#' [extract_raws()] and [extract_psm_raws()] for extracting MS file names \cr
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
#' [pepSig()] and [prnSig()] for significance tests \cr
#' [pepVol()] and [prnVol()] for volcano plot visualization \cr
#' [prnGSPA()] for gene set enrichment analysis by protein significance pVals \cr
#' [prnGSPAMap()] for mapping GSPA to volcano plot visualization \cr
#' [prnGSPAHM()] for heat map and network visualization of GSPA results \cr
#' [prnGSVA()] for gene set variance analysis \cr
#' [prnGSEA()] for data preparation for online GSEA \cr
#' [pepMDS()] and [prnMDS()] for MDS visualization \cr
#' [pepPCA()] and [prnPCA()] for PCA visualization \cr
#' [pepLDA()] and [prnLDA()] for LDA visualization \cr
#' [pepHM()] and [prnHM()] for heat map visualization \cr
#' [pepCorr_logFC()], [prnCorr_logFC()], [pepCorr_logInt()], and
#' [prnCorr_logInt()] for correlation plots \cr
#' [anal_prnTrend()] and [plot_prnTrend()] for trend analysis and visualization
#' \cr
#' [anal_pepNMF()], [anal_prnNMF()], [plot_pepNMFCon()], [plot_prnNMFCon()],
#' [plot_pepNMFCoef()], [plot_prnNMFCoef()], and [plot_metaNMF()] for NMF
#' analysis and visualization \cr
#'
#' *Custom databases* \cr
#' [Uni2Entrez()] for lookups between UniProt accessions and Entrez IDs \cr
#' [Ref2Entrez()] for lookups among RefSeq accessions, gene names, and Entrez
#' IDs \cr
#' [prepGO()] for gene ontology downloads \cr
#' [prepMSig()] for molecular signatures \cr
#' [prepString()] and [anal_prnString()] for STRING-DB \cr
#'
#' *Column keys in PSM, peptide, and protein outputs* \cr
#' `system.file("extdata", "psm_keys.txt", package = "proteoQ")` \cr
#' `system.file("extdata", "peptide_keys.txt", package = "proteoQ")` \cr
#' `system.file("extdata", "protein_keys.txt", package = "proteoQ")`
#'
#' @export
prnVol <- function(
    dat_dir = NULL,
    scale_log2r = TRUE,
    complete_cases = FALSE,
    impute_na = FALSE,
    adjP = FALSE,
    topn_labels = 20,
    add_id_table = TRUE,
    df = NULL,
    filepath = NULL,
    filename = NULL,
    fml_nms = NULL,
    theme = NULL,
    highlights = NULL,
    grids = NULL,
    is_subcellular = FALSE,
    ...) {
  if (is.null(dat_dir)) {
    dat_dir <- get_gl_dat_dir()
  }
  
  if (is.null(filepath)) {
    filepath <- file.path(dat_dir, "Protein", "Volcano")
  }
  
  check_dots(c("id", "anal_type", "df2"), ...)
  check_deprecated_args(list(c("show_labels", "topn_labels")), ...)
  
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
  
  if (!is.numeric(topn_labels) || length(topn_labels) != 1L || is.na(topn_labels) || topn_labels < 0) {
    stop(
      "'topn_labels' must be a single non-negative number.",
      call. = FALSE
    )
  }
  
  scale_log2r <- match_prnSig_scale_log2r(
    scale_log2r = scale_log2r,
    impute_na = impute_na
  )
  
  dir.create(
    file.path(filepath, "log"),
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  reload_expts()
  
  runner <- info_anal(
    df = df,
    df2 = NULL,
    id = id,
    filepath = filepath,
    filename = filename,
    scale_log2r = scale_log2r,
    complete_cases = complete_cases,
    impute_na = impute_na,
    anal_type = "Volcano"
  )
  
  runner(
    fml_nms = fml_nms,
    adjP = adjP,
    topn_labels = topn_labels,
    add_id_table = add_id_table,
    theme = theme,
    highlights = highlights,
    grids = grids,
    is_subcellular = is_subcellular,
    ...
  )
}


#' Volcano plots of peptide log2 fold changes under proteins
#'
#' Visualizes volcano plots of peptides grouped under their parent proteins or
#' gene-set identifiers via the `mapGSPA` workflow in `info_anal()`.
#'
#' @param gset_nms Character vector of gene-set collection names passed to
#'   `check_gset_nms()` and downstream `GSPA` mapping (default
#'   `c("go_sets", "c2_msig", "kinsub")`).
#' @param gset_ids Optional character vector of gene-set or protein IDs used to
#'   subset gene sets.
#' @param grids Optional index or logical vector used to subset contrast
#'   groups.
#' @param id_gspa Character scalar specifying the peptide/feature identifier
#'   column used for grouping or gene-set matching (default `"pep_seq_mod"`).
#' @param scale_log2r Logical; controls `log2` ratio scaling and is reconciled
#'   against `impute_na` via `match_prnSig_scale_log2r()` (default `TRUE`).
#' @param complete_cases Logical; if `TRUE`, restricts analysis to complete cases
#'   (default `FALSE`).
#' @param impute_na Logical; if `TRUE`, uses imputed-NA data and scaling rules
#'   (default `FALSE`).
#' @param df Optional primary data frame or tibble passed to `info_anal()`.
#' @param df2 Optional secondary data frame or file specification passed to
#'   `info_anal()`.
#' @param filepath Optional output directory path passed to `info_anal()`.
#' @param filename Optional base output file name passed to `info_anal()`.
#' @param fml_nms Optional character vector of formula/contrast names.
#' @param adjP Logical; if `TRUE`, uses adjusted p-values (default `FALSE`).
#' @param topn_labels Non-negative numeric scalar specifying how many top
#'   features per contrast to label (default `20`).
#' @param add_id_table Logical; if `TRUE`, includes an identifier lookup table
#'   (default `TRUE`).
#' @param show_sig Character scalar controlling significance display:
#'   `"none"`, `"pVal"`, or `"qVal"` (default `"none"`).
#' @param show_passed_only Logical; if `TRUE`, restricts display to entries
#'   passing significance thresholds (default `TRUE`).
#' @param gspval_cutoff Numeric p-value cutoff for gene-set significance
#'   (default `5e-2`).
#' @param gslogFC_cutoff Numeric `log2` fold-change cutoff for gene sets
#'   (default `log2(1.2)`).
#' @param topn_gsets Numeric scalar limiting the number of top gene sets
#'   displayed (default `Inf`).
#' @param theme Optional `ggplot2` theme object.
#' @param use_gl_bg Logical; if `TRUE`, uses a background layer in downstream
#'   rendering (default `FALSE`).
#' @param is_subcellular Logical; if `TRUE`, enables subcellular annotation and
#'   filtering (default `FALSE`).
#' @param show_gspa_cutoff_lines Logical; if `TRUE`, draws gene-set cutoff lines
#'   (default `TRUE`).
#' @param ... Additional arguments passed to `info_anal()` and its returned
#'   plotting closure. Note that `id` and `anal_type` are disallowed in `...`.
#'
#' @rdname prnGSPAMap
#' @import purrr dplyr
#' @export
pepGSPAMap <- function(
    gset_nms = c("go_sets", "c2_msig", "kinsub"),
    gset_ids = NULL, grids = NULL, id_gspa = "pep_seq_mod",
    scale_log2r = TRUE, complete_cases = FALSE,
    impute_na = FALSE, df = NULL, df2 = NULL,
    filepath = NULL, filename = NULL, fml_nms = NULL,
    adjP = FALSE, topn_labels = 20, add_id_table = TRUE,
    show_sig = "none", show_passed_only = TRUE,
    gspval_cutoff = 5E-2, gslogFC_cutoff = log2(1.2),
    topn_gsets = Inf, theme = NULL, use_gl_bg = FALSE,
    is_subcellular = FALSE, show_gspa_cutoff_lines = TRUE,
    ...) {
  check_dots(c("id", "anal_type"), ...)
  
  check_deprecated_args(
    list(
      c("pval_cutoff", "gspval_cutoff"),
      c("logFC_cutoff", "gslogFC_cutoff"),
      c("show_labels", "topn_labels")
    ),
    ...
  )
  
  id <- tryCatch(
    match_call_arg("normPSM", "group_psm_by"),
    error = function(e) NA_character_
  )
  
  if (length(id) != 1L || is.na(id)) {
    id <- tryCatch(
      match_call_arg("makePepDIANN", "group_psm_by"),
      error = function(e) NA_character_
    )
  }
  
  if (length(id) != 1L || is.na(id)) {
    id <- "pep_seq_mod"
  }
  
  stopifnot(length(id) == 1L, id %in% c("pep_seq", "pep_seq_mod"))
  
  scale_log2r <- match_prnSig_scale_log2r(
    scale_log2r = scale_log2r,
    impute_na = impute_na
  )
  
  show_sig <- match.arg(show_sig, choices = c("none", "pVal", "qVal"))
  
  check_gset_nms(gset_nms)
  reload_expts()
  
  plot_runner <- info_anal(
    df = df,
    df2 = df2,
    id = id,
    id_gspa = id_gspa,
    filepath = filepath,
    filename = filename,
    scale_log2r = scale_log2r,
    complete_cases = complete_cases,
    impute_na = impute_na,
    anal_type = "mapGSPA"
  )
  
  if (!is.function(plot_runner)) {
    return(invisible(plot_runner))
  }
  
  plot_runner(
    fml_nms = fml_nms,
    gset_ids = gset_ids,
    grids = grids,
    adjP = adjP,
    topn_labels = topn_labels,
    add_id_table = add_id_table,
    gspval_cutoff = gspval_cutoff,
    gslogFC_cutoff = gslogFC_cutoff,
    show_gspa_cutoff_lines = show_gspa_cutoff_lines,
    topn_gsets = topn_gsets,
    show_sig = show_sig,
    show_passed_only = show_passed_only,
    gset_nms = gset_nms,
    use_gl_bg = use_gl_bg,
    theme = theme,
    is_subcellular = is_subcellular,
    ...
  )
}


#' Volcano Plots of Protein Log2 Fold Changes Under Gene Sets
#'
#' `prnGSPAMap` visualizes volcano plots of protein subgroups belonging to
#' enriched gene sets from `prnGSPA()` via `info_anal()`.
#'
#' @inheritParams prnGSPA
#' @inheritParams prnVol
#' @inheritParams prnHist
#' @inheritParams plot_prnTrend
#' @inheritParams anal_prnTrend
#' @param gset_ids Optional vector of gene set IDs to visualize. When not
#'   `NULL`, entries from `gset_nms` are overruled. Default is `NULL`.
#' @param filename Output file name; uses a system default per gene set when
#'   `NULL`.
#' @param show_sig Character string specifying which significance values to display
#'   in the plot facet grid. Choices are `"none"`, `"pVal"`, and `"qVal"`.
#'   Default is `"none"`.
#' @param show_passed_only Logical; if `TRUE`, visualize only gene sets passing
#'   the enrichment significance and fold-change thresholds. Default is `TRUE`.
#' @param gspval_cutoff Numeric scalar or vector of enrichment p-value cutoffs
#'   for gene set filtering. Gene sets with p-values at or above this threshold
#'   are excluded. Default is `1e-2` in the signature (`0.05` when passed via
#'   contrast settings).
#' @param gslogFC_cutoff Numeric scalar or vector of absolute enrichment `log2FC`
#'   cutoffs for gene set filtering. Gene sets with absolute `log2FC` below this
#'   threshold are excluded. Default is `log2(1.2)`.
#' @param topn_gsets Numeric scalar or vector specifying the top gene sets
#'   ordered by increasing p-value to plot. Default is `.Machine$integer.max`.
#'   Custom gene sets must include terms present in preceding `prnGSPA()` runs;
#'   including all databases used in `prnGSPA()` avoids missing terms.
#' @param show_gspa_cutoff_lines Logical; whether to display GSPA cutoff lines on
#'   plots. Default is `TRUE`.
#' @param use_gl_bg Logical; if `TRUE`, use global background data rather than
#'   gene-set-scoped background. Default is `FALSE`.
#' @param is_subcellular Logical; whether the data includes subcellular
#'   specificity. Default is `FALSE`.
#' @param ... `filter_` expressions for row filtering against `df` (see
#'   [normPSM()]), `filter2_` expressions against `df2` (see [prnGSPAHM()]),
#'   and plotting parameters (`xco`, `yco`, `width`, `height`, `nrow`).
#'
#' @example inst/extdata/examples/prnVol_.R
#' @seealso
#' *Metadata* \cr
#' [load_expts()] for metadata preparation and a reduced working example in
#' data normalization \cr
#'
#' *Data normalization* \cr
#' [normPSM()] for extended examples in PSM data normalization \cr
#' [PSM2Pep()] for extended examples in PSM to peptide summarization \cr
#' [mergePep()] for extended examples in peptide data merging \cr
#' [standPep()] for extended examples in peptide data normalization \cr
#' [Pep2Prn()] for extended examples in peptide to protein summarization \cr
#' [standPrn()] for extended examples in protein data normalization \cr
#' [purgePSM()] and [purgePep()] for extended examples in data purging \cr
#' [pepHist()] and [prnHist()] for extended examples in histogram visualization
#' \cr
#' [extract_raws()] and [extract_psm_raws()] for extracting MS file names \cr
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
#' [pepSig()] and [prnSig()] for significance tests \cr
#' [pepVol()] and [prnVol()] for volcano plot visualization \cr
#' [prnGSPA()] for gene set enrichment analysis by protein significance pVals \cr
#' [prnGSPAMap()] for mapping GSPA to volcano plot visualization \cr
#' [prnGSPAHM()] for heat map and network visualization of GSPA results \cr
#' [prnGSVA()] for gene set variance analysis \cr
#' [prnGSEA()] for data preparation for online GSEA \cr
#' [pepMDS()] and [prnMDS()] for MDS visualization \cr
#' [pepPCA()] and [prnPCA()] for PCA visualization \cr
#' [pepLDA()] and [prnLDA()] for LDA visualization \cr
#' [pepHM()] and [prnHM()] for heat map visualization \cr
#' [pepCorr_logFC()], [prnCorr_logFC()], [pepCorr_logInt()], and
#' [prnCorr_logInt()] for correlation plots \cr
#' [anal_prnTrend()] and [plot_prnTrend()] for trend analysis and visualization
#' \cr
#' [anal_pepNMF()], [anal_prnNMF()], [plot_pepNMFCon()], [plot_prnNMFCon()],
#' [plot_pepNMFCoef()], [plot_prnNMFCoef()], and [plot_metaNMF()] for NMF
#' analysis and visualization \cr
#'
#' *Custom databases* \cr
#' [Uni2Entrez()] for lookups between UniProt accessions and Entrez IDs \cr
#' [Ref2Entrez()] for lookups among RefSeq accessions, gene names, and Entrez
#' IDs \cr
#' [prepGO()] for gene ontology downloads \cr
#' [prepMSig()] for molecular signatures \cr
#' [prepString()] and [anal_prnString()] for STRING-DB \cr
#'
#' *Column keys in PSM, peptide, and protein outputs* \cr
#' `system.file("extdata", "psm_keys.txt", package = "proteoQ")` \cr
#' `system.file("extdata", "peptide_keys.txt", package = "proteoQ")` \cr
#' `system.file("extdata", "protein_keys.txt", package = "proteoQ")`
#'
#' @import dplyr ggplot2
#' @export
prnGSPAMap <- function(
    dat_dir = NULL,
    gset_nms = c("go_sets", "c2_msig", "kinsub"),
    gset_ids = NULL,
    grids = NULL,
    id_gspa = "entrez",
    is_subcellular = FALSE,
    scale_log2r = TRUE,
    complete_cases = FALSE,
    impute_na = FALSE,
    df = NULL,
    df2 = NULL,
    filepath = NULL,
    filename = NULL,
    fml_nms = NULL,
    adjP = FALSE,
    topn_labels = 20L,
    add_id_table = TRUE,
    show_sig = "none",
    show_passed_only = TRUE,
    gspval_cutoff = 1e-2,
    gslogFC_cutoff = log2(1.2),
    show_gspa_cutoff_lines = TRUE,
    topn_gsets = .Machine$integer.max,
    use_gl_bg = FALSE,
    theme = NULL,
    ...) {
  if (is.null(dat_dir)) {
    dat_dir <- get_gl_dat_dir()
  }
  
  if (is.null(filepath)) {
    filepath <- file.path(dat_dir, "Protein", "GSPA")
  }
  
  check_dots(c("id", "anal_type"), ...)
  
  check_deprecated_args(
    list(
      c("pval_cutoff", "gspval_cutoff"),
      c("logFC_cutoff", "gslogFC_cutoff"),
      c("show_labels", "topn_labels")
    ),
    ...
  )
  
  scale_log2r <- match_prnSig_scale_log2r(
    scale_log2r = scale_log2r,
    impute_na = impute_na
  )
  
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
    stop(
      "'id' must be a single value of 'prot_acc' or 'gene'.",
      call. = FALSE
    )
  }
  
  show_sig <- match.arg(show_sig, choices = c("none", "pVal", "qVal"))
  if (!identical(length(show_sig), 1L)) {
    stop("'show_sig' must be a single character string.", call. = FALSE)
  }
  
  if (!is.numeric(topn_labels) || length(topn_labels) != 1L || is.na(topn_labels) || topn_labels < 0) {
    stop(
      "'topn_labels' must be a single non-negative number.",
      call. = FALSE
    )
  }
  
  check_gset_nms(gset_nms)
  
  dir.create(
    file.path(filepath, "log"),
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  reload_expts()
  
  runner <- info_anal(
    df = df,
    df2 = df2,
    id = id,
    id_gspa = id_gspa,
    filepath = filepath,
    filename = filename,
    scale_log2r = scale_log2r,
    complete_cases = complete_cases,
    impute_na = impute_na,
    anal_type = "mapGSPA"
  )
  
  runner(
    fml_nms = fml_nms,
    gset_ids = gset_ids,
    grids = grids,
    adjP = adjP,
    topn_labels = topn_labels,
    add_id_table = add_id_table,
    gspval_cutoff = gspval_cutoff,
    gslogFC_cutoff = gslogFC_cutoff,
    show_gspa_cutoff_lines = show_gspa_cutoff_lines,
    topn_gsets = topn_gsets,
    show_sig = show_sig,
    show_passed_only = show_passed_only,
    gset_nms = gset_nms,
    use_gl_bg = use_gl_bg,
    theme = theme,
    is_subcellular = is_subcellular,
    ...
  )
}



#' Custom `ggproto` Geometry for Embedding Tables Inside Plot Panels
#'
#' Renders a compact table grob centered on `(x, y)` within a `grid::viewport`
#' scaled by `widthx` and `widthy`.
#'
#' @noRd
GeomTable <- ggplot2::ggproto(
  "GeomTable",
  ggplot2::Geom,
  required_aes = c("x", "y", "table"),
  default_aes = ggplot2::aes(widthx = 10, widthy = 10, rownames = NA),
  draw_key = ggplot2::draw_key_blank,
  draw_panel = function(data, panel_scales, coord) {
    if (!identical(nrow(data), 1L)) {
      stop(
        sprintf(
          "Only one table per panel is allowed; got %d rows.",
          nrow(data)
        ),
        call. = FALSE
      )
    }
    
    wx <- data$widthx / 2
    wy <- data$widthy / 2
    
    corners <- data.frame(
      x = c(data$x - wx, data$x + wx),
      y = c(data$y - wy, data$y + wy)
    )
    
    d <- coord$transform(corners, panel_scales)
    
    tbl <- utils::read.csv(text = as.character(data$table)[1L], header = TRUE)
    
    rnames_raw <- as.character(data$rownames)
    if (length(rnames_raw) == 1L && !is.na(rnames_raw) && nzchar(rnames_raw)) {
      rnames <- unlist(strsplit(rnames_raw, "|", fixed = TRUE), use.names = FALSE)
      if (length(rnames) == nrow(tbl)) {
        rownames(tbl) <- rnames
      }
    }
    
    x_rng <- range(d$x, na.rm = TRUE)
    y_rng <- range(d$y, na.rm = TRUE)
    
    vp <- grid::viewport(
      x = mean(x_rng),
      y = mean(y_rng),
      width = diff(x_rng),
      height = diff(y_rng),
      just = c("center", "center")
    )
    
    grob <- gridExtra::tableGrob(
      tbl,
      rows = NULL,
      cols = NULL,
      theme = gridExtra::ttheme_minimal(
        core = list(fg_params = list(cex = 0.7)),
        colhead = list(fg_params = list(cex = 0.7), parse = TRUE),
        rowhead = list(fg_params = list(cex = 0.7))
      )
    )
    
    grob$heights <- grob$heights * 0.6
    
    grid::editGrob(
      grob,
      vp = vp,
      name = paste0(grob$name, "_", facet_id())
    )
  }
)

#' Generates Unique Suffixes for Panel Table Grobs
#'
#' @return Integer counter incremented on each call, starting at `1L`.
#' @noRd
facet_id <- local({
  idx <- 0L
  function() {
    if (idx >= .Machine$integer.max - 1L) {
      idx <<- 0L
    }
    idx <<- idx + 1L
    idx
  }
})


#' Prints table in ggplot2 images
#' 
#' @param mapping The same as ggplot2.
#' @param data same as ggplot2.
#' @param stat The same as ggplot2.
#' @param position same as ggplot2.
#' @param na.rm The same as ggplot2.
#' @param show.legend same as ggplot2.
#' @param inherit.aes The same as ggplot2.
#' @param ... same as ggplot2.
#' @export
geom_table <- function(mapping = NULL, data = NULL, stat = "identity",
                       position = "identity", na.rm = FALSE, show.legend = NA,
                       inherit.aes = TRUE, ...) 
{
  layer(geom = GeomTable, 
        mapping = mapping, 
        data = data, 
        stat = stat, 
        position = position,
        show.legend = show.legend, 
        inherit.aes = inherit.aes, 
        params = list(na.rm = na.rm, ...)
  )
}


#' Format a data frame or table as a CSV string
#'
#' Serializes a data frame, tibble, or vector to a single newline-delimited
#' CSV string without row names.
#'
#' @param x A data frame, tibble, or vector to format as CSV text.
#'
#' @return A character scalar containing the serialized CSV lines separated by
#'   `"\n"`.
#' @noRd
to_csv_ <- function(x) {
  if (is.null(x)) {
    return("")
  }
  
  if (!is.data.frame(x) && !is.matrix(x)) {
    x <- data.frame(value = x, check.names = FALSE, stringsAsFactors = FALSE)
  }
  
  con <- textConnection("out_lines", open = "w", local = TRUE)
  on.exit(close(con), add = TRUE)
  
  utils::write.csv(x, file = con, row.names = FALSE)
  paste(out_lines, collapse = "\n")
}
