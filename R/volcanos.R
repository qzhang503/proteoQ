#' Volcano plots
#' 
#' @inheritParams info_anal
#' @inheritParams prnVol
#' @inheritParams prnGSPAMap
#' @import limma stringr purrr dplyr   
#' @importFrom magrittr %>% %T>% %$% %<>% 
plotVolcano <- function(
    df = NULL, df2 = NULL, id = "gene", id_gspa = "entrez", 
    adjP = FALSE, topn_labels = 20, add_id_table = TRUE, anal_type = "Volcano", 
    gspval_cutoff = 5E-2, gslogFC_cutoff = log2(1.2), 
    show_gspa_cutoff_lines = TRUE, topn_gsets = Inf, show_sig = "none", 
    show_passed_only = TRUE, fml_nms = NULL, gset_nms = "go_sets", 
    gset_ids = NULL, scale_log2r = TRUE, complete_cases = FALSE, 
    impute_na = FALSE, is_subcellular = FALSE, filepath = NULL, 
    filename = NULL, use_gl_bg = FALSE, theme = NULL, highlights = NULL, 
    grids = NULL, ...) 
{
  options(warn = 1L)
  
  if (!requireNamespace("ggrepel", quietly = TRUE)) {
    stop("\n================================================================", 
         "\nNeed package \"ggrepel\" for this function to work.",
         "\n================================================================")
  }
  
  stopifnot(vapply(c(scale_log2r, complete_cases, impute_na, adjP), 
                   rlang::is_logical, logical(1L)))
  
  stopifnot(vapply(c(gspval_cutoff, gslogFC_cutoff, topn_gsets), 
                   is.numeric, logical(1L)))
  
  stopifnot(is.numeric(topn_labels), topn_labels >= 0L)
  
  rownames(df) <- df[[id]]
  df <- df |>
    dplyr::select(
      !dplyr::matches("I[0-9]{3}|log2_R[0-9]{3}|^.*\\.FC \\(.*\\)$"))
  
  dots <- rlang::enexprs(...)
  
  dots <- concat_fml_dots(
    fmls = dots[grepl("^\\s*~", dots)], 
    fml_nms = fml_nms, 
    dots = dots[!grepl("^\\s*~", dots)], 
  )
  
  lang_dots    <- dots[unlist(lapply(dots, is.language))]
  filter_dots  <- lang_dots[grepl("^filter_", names(lang_dots))]
  arrange_dots <- lang_dots[grepl("^arrange_", names(lang_dots))]
  select_dots  <- lang_dots[grepl("^select_", names(lang_dots))]
  dots         <- dots[!dots %in% c(filter_dots, arrange_dots, select_dots)]
  
  df <- df |>
    filters_in_call(!!!filter_dots) |>
    arrangers_in_call(!!!arrange_dots)
  
  rm(list = c("filter_dots", "arrange_dots", "select_dots"))
  
  if (adjP) {
    df <- df %>%
      dplyr::select(-contains("pVal")) %>%
      `names<-`(gsub("adjP", "pVal", names(.)))
  } else {
    df <- df |>
      dplyr::select(-contains("adjP"))
  }
  
  fmls <- dots[grepl("^\\s*~", dots)]
  dots <- dots[!names(dots) %in% names(fmls)]
  
  fml_nms <- names(df) %>% 
    .[grepl("pVal", .)] %>% 
    gsub("(.*)\\.pVal.*", "\\1", .) %>% 
    unique() %>% 
    .[. %in% names(fmls)]
  
  fmls <- fmls[names(fmls) %in% fml_nms]
  fml_nms <- fml_nms[map_dbl(fml_nms, function (x) which(x == names(fmls)))]
  
  if (!length(fml_nms)) {
    stop("No formula (names) matched to those in 'pepSig' or 'prnSig'.")
  }
  
  purrr::walk(
    file.path(filepath, fml_nms), 
    function (x) dir.create(x, recursive = TRUE, showWarnings = FALSE))
  
  col_ind <- fml_nms %>% 
    purrr::map(function (x) grepl(paste0("^", x, "\\."), names(df))) %>%
    `names<-`(paste0("nm_", seq_along(.))) %>% 
    dplyr::bind_cols() %>%
    rowSums() %>%
    magrittr::is_greater_than(0)
  
  species <- unique(df$species) %>% 
    .[!is.na(.)] %>% 
    as.character()
  
  if (!length(species)) {
    stop("Species information not found from input data.")
  }
  
  if (is.null(gset_nms)) {
    gsets <- NULL
  } else {
    gsets <- load_dbs(gset_nms = gset_nms, species = species, id = id_gspa)
  }
  
  if (!is.null(gset_ids)) {
    gsets <-gsets[grepl(gset_ids, names(gsets))]
    
    if (!length(gsets)) {
      stop("No matched 'gset_ids' from the current gene sets.")
    }
  }
  
  proteoq_volcano_theme <- theme_bw() +
    theme(
      axis.text.x = element_text(angle = 0, vjust = 0.5, size = 24),
      axis.ticks.x = element_blank(),
      axis.text.y = element_text(angle = 0, vjust = 0.5, size = 24),
      axis.title.x = element_text(colour = "black", size = 24),
      axis.title.y = element_text(colour="black", size = 24),
      plot.title = element_text(face = "bold", colour = "black", 
                                size = 14, hjust = .5, vjust = .5),
      
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      panel.grid.major.y = element_blank(),
      panel.grid.minor.y = element_blank(),
      
      strip.text.x = element_text(size = 16, colour = "black", angle = 0),
      strip.text.y = element_text(size = 16, colour = "black", angle = 90),
      
      legend.key = element_rect(colour = NA, fill = 'transparent'),
      legend.background = element_rect(colour = NA,  fill = "transparent"),
      legend.position = "none",
      legend.title = element_text(colour="black", size = 18),
      legend.text = element_text(colour="black", size = 18),
      legend.text.align = 0,
      legend.box = NULL
    )
  
  if (is.null(theme)) {
    theme <- proteoq_volcano_theme
  }
  
  if (length(fml_nms)) {
    purrr::pwalk(list(fml_nms, 
                      gspval_cutoff, 
                      gslogFC_cutoff, 
                      topn_gsets), 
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
                 # gset_nms = gset_nms, 
                 gsets = gsets, 
                 gset_ids = gset_ids, # an indictor of using custom entries
                 is_subcellular = is_subcellular, 
                 scale_log2r = scale_log2r, 
                 complete_cases = complete_cases, 
                 impute_na = impute_na, 
                 highlights = highlights, 
                 add_id_table = add_id_table, 
                 grids = grids, 
                 use_gl_bg = use_gl_bg, 
                 theme = theme, 
                 !!!dots)
  }
}


#' Helper of comeplet cases.
#' 
#' @param df A data frame.
pval_complete_cases <- function (df) 
{
  rows <- df %>% 
    dplyr::select(grep("^pVal\\s+", names(.))) %>% 
    complete.cases()
  
  if (sum(rows) == 0) 
    stop("None of the cases are complete.")
  
  df[rows, ]
}  


#' Formula specific volcano plots
#' 
#' @inheritParams info_anal
#' @inheritParams prnVol
#' @inheritParams prnGSPAMap
#' @inheritParams fml_gspa
#' @import purrr dplyr 
#' @importFrom magrittr %>% %T>% %$% %<>% 
byfml_volcano <- function (
    fml_nm = NULL, gspval_cutoff, gslogFC_cutoff, topn_gsets, 
    df, df2, col_ind, id, id_gspa = "entrez", filepath, filename, adjP = TRUE, 
    topn_labels, add_id_table = TRUE, anal_type = "Volcano", show_sig = FALSE, 
    show_passed_only = TRUE, show_gspa_cutoff_lines = TRUE, 
    gsets = NULL, gset_ids = NULL, is_subcellular = FALSE, scale_log2r = TRUE, 
    complete_cases = FALSE, impute_na = FALSE, highlights = NULL, 
    grids = NULL, use_gl_bg = FALSE, theme = NULL, ...) 
{
  pat <- paste0("^", fml_nm, "\\.")
  
  df <- df |>
    dplyr::select(dplyr::matches(pat)) |>
    dplyr::rename_with(\(x) gsub(pat, "", x)) |>
    dplyr::bind_cols(df[, !col_ind, drop = FALSE], x = _)
  
  if (complete_cases) {
    df <- pval_complete_cases(df)
  }
  
  byfile_plotVolcano(
    df = df, df2 = df2, id = id, id_gspa = id_gspa, 
    fml_nm = fml_nm, filepath = filepath, filename = filename, 
    adjP = adjP, topn_labels = topn_labels, 
    anal_type = anal_type, gsets = gsets, gset_ids = gset_ids, 
    is_subcellular = is_subcellular, 
    scale_log2r = scale_log2r, 
    impute_na = impute_na)(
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
      theme = theme, ...)
}


#' Plot volcanos
#' 
#' @inheritParams info_anal
#' @inheritParams prnVol
#' @inheritParams prnGSPAMap
#' @inheritParams fml_gspa
#' @import limma stringr purrr dplyr   
#' @importFrom magrittr %>% %T>% %$% %<>% 
byfile_plotVolcano <- function(
    df = NULL, df2 = NULL, id = "gene", id_gspa = "entrez", fml_nm = NULL, 
    filepath = NULL, filename = NULL, adjP = FALSE, topn_labels = 20,
    add_id_table = TRUE, anal_type = "Volcano", gsets = NULL, gset_ids = NULL, 
    is_subcellular = FALSE, show_gspa_cutoff_lines = TRUE, scale_log2r = TRUE, 
    impute_na = FALSE, highlights = NULL, use_gl_bg = FALSE, theme = NULL, 
    ...) 
{
  contrast_groups <- names(df[grep("^log2Ratio\\s+\\(", names(df))]) %>%
    gsub("^log2Ratio\\s+\\(|\\)$", "", .)
  
  if (anal_type %in% c("Volcano")) {
    function(gspval_cutoff = 1, gslogFC_cutoff = 0, topn_gsets = 0, 
             show_gspa_cutoff_lines = TRUE, 
             show_sig = "none", show_passed_only = FALSE, highlights = NULL, 
             add_id_table = TRUE, grids = NULL, use_gl_bg = FALSE, 
             theme = NULL, ...) {
      
      rm(list = c("gspval_cutoff", "gslogFC_cutoff", "show_sig", 
                  "show_gspa_cutoff_lines", "use_gl_bg"))
      
      fullVolcano(df = df, 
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
                  ...)
    }
  } else if (anal_type == "mapGSPA") 
    function(gspval_cutoff = 5E-2, gslogFC_cutoff = log2(1.2), topn_gsets = Inf, 
             show_gspa_cutoff_lines = TRUE, 
             show_sig = "none", show_passed_only = TRUE, highlights = NULL, 
             add_id_table = TRUE, grids = NULL, use_gl_bg = FALSE, 
             theme = NULL, ...) {

      if (is.null(fml_nm)) {
        stop("`fml_nm` is required for `mapGSPA` volcano plots.")
      }
      
      filepath_fml <- file.path(filepath, fml_nm)
      in_names <- list.files(path = filepath_fml, pattern = "_GSPA_[ONZ].*\\.txt$")
      
      if (!length(in_names)) {
        warning("No GSPA inputs under ", filepath_fml)
        return(NULL)
      }
      
      if (length(df2)) {
        local({
          if (grepl("_essmap|_essmeta|_resgreedy", df2)) {
            stop("Do not use `_essmap`, `_essmeta` or `_resgreedy` for `df2`.")
          }
          
          if (length(non_exists <- df2[df2 %in% in_names])) {
            stop("Missing file(s): ", paste(non_exists, collapse = ", "))
          }
        })
        
        if (!length(df2)) {
          stop("File(s) not found under \"", filepath_fml, "\".")
        }
      } else {
        in_names <- in_names %>% 
          .[!grepl("_essmap|_essmeta|_resgreedy", .)] %>% 
          {if (impute_na) .[grepl("_impNA", .)] else .[!grepl("_impNA", .)]}
        
        if (is.na(scale_log2r)) {
          in_names <- in_names[grepl("_GSPA_O", in_names)]
        } else if (scale_log2r) {
          in_names <- in_names[grepl("_GSPA_Z", in_names)]
        } else {
          in_names <- in_names[grepl("_GSPA_N", in_names)]
        }
        
        if (!length(in_names)) {
          stop("No inputs correspond to impute_na = ", impute_na, 
               ", scale_log2r = ", scale_log2r, 
               " at fml_nms = ", fml_nm)
        }
        
        df2 <- in_names
      }
      
      if (!is.null(grids)) {
        contrast_groups <- contrast_groups[grids]
      }
      
      ## plot data
      purrr::walk(df2, gsVolcano, 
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
                  ...)
    }
}


#' Sets data for volcano plots.
#' 
#' @param x A contrast
#' @param df A data frame
#' @param keys Column keys.
subset_volcano_df <- function (x, df, keys = c("pVal", "adjP", "log2Ratio"))
{
  nms <- names(df)
  pat <- paste0(" (", x, ")")
  
  cols <- lapply(keys, function (key) 
    grepl(paste0(key, pat), nms, fixed = TRUE) & grepl(paste0("^", key), nms)
  )
  
  dfa <- df[, purrr::reduce(cols, `|`)] %>%
    `colnames<-`(gsub("\\s+\\(.*\\)$", "", names(.))) %>%
    dplyr::mutate(Contrast = x)
  
  pat_i <- lapply(keys, function (key) paste0("^", key, " "))
  dfb <- df[, !grepl(paste(pat_i, collapse = "|"), nms), drop = FALSE]
  
  dplyr::bind_cols(dfb, dfa)
}


#' Volcano plots for all proteins or peptides in a data set
#' 
#' @param contrast_groups The contrast groups defined under a formula at \code{fml_nm}.
#' @inheritParams info_anal
#' @inheritParams prnVol
#' @inheritParams prnGSPAMap
#' @inheritParams fml_gspa
#' @import dplyr purrr ggplot2
#' @importFrom magrittr %>% %T>% %$% %<>% 
#' @importFrom limma vennDiagram
fullVolcano <- function(df = NULL, id = "gene", contrast_groups = NULL, 
                        theme = NULL, fml_nm = NULL, filepath = NULL, 
                        filename = NULL, adjP = FALSE, topn_labels = 20, 
                        add_id_table = TRUE, 
                        highlights = NULL, grids = NULL, is_subcellular = FALSE, 
                        scale_log2r = TRUE, impute_na = FALSE, ...)
{
  dat_dir <- get_gl_dat_dir()
  load(file = file.path(dat_dir, "label_scheme.rda"))
  
  if (is_subcellular) {
    df <- local({
      res_subcell <- add_subcell(
        df= df, dat_dir = dat_dir, group_pep_by = id, 
        is_subcellular = is_subcellular, scale_log2r = scale_log2r, 
        impute_na = impute_na)
      
      df <- res_subcell[["df"]]
      col_fraction <- res_subcell[["col_fraction"]]
      col_subtype <- res_subcell[["col_subtype"]]
      col_subgroup <- res_subcell[["col_group"]]
      rm(list = "res_subcell")
      
      ans_fr <- check_gspa_subcellular(
        fml_nm = fml_nm, dat_dir = dat_dir, label_scheme_sub = label_scheme, 
        col_fraction = col_fraction, col_group = col_subgroup)
      subcell_frac <- ans_fr[["frac"]]
      subcell_grps <- ans_fr[["grp"]]
      rm(list = "ans_fr")
      
      subcell_grps <- subcell_grps[subcell_grps %in% colnames(df)]
      
      # len == 1L -> single subcellular; any score > 0 -> TRUE, present
      if (length(subcell_frac) == 1L && length(subcell_grps)) {
        df <- df[purrr::reduce(df[, subcell_grps, drop = FALSE], `|`), ]
      }
      
      df
    })
  }

  dots  <- rlang::enexprs(...)
  xco   <- if (is.null(dots[["xco"]])) 1.2 else dots[["xco"]]
  yco   <- if (is.null(dots[["yco"]])) .05 else dots[["yco"]]
  title <- dots[["title"]]
  
  x_label <- if (is.null(dots[["x_label"]])) {
    expression("Ratio ("*log[2]*")")
  }
  else {
    dots[["x_label"]]
  }

  y_label <- if (is.null(dots[["y_label"]])) {
    if (adjP) 
      expression("adjP ("*-log[10]*")") 
    else 
      expression("pVal ("*-log[10]*")")
  } 
  else {
    dots[["y_label"]]
  }
  
  if (!length(contrast_groups)) {
    stop("No constrasts available.")
  }

  if (!is.null(grids)) {
    contrast_groups <- contrast_groups[grids]
  }

  dfw <- lapply(contrast_groups, subset_volcano_df, df = df, 
                keys = c("pVal", "adjP", "log2Ratio"))
  
  local({
    if (length(dfw) > 1L) {
      ncols <- unlist(lapply(dfw, ncol))
      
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
  })
  
  dfw <- do.call(rbind, dfw) %>%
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
    data.frame (check.names = FALSE)
  
  if (!nrow(dfw_sub)) {
    warning("No data for visualizaiton.")
    return(NULL)
  }
  
  if(is.null(highlights)) {
    dfw_high <- dfw_sub[0, ]
  }
  else {
    if (!is.list(highlights)) {
      highlights <- list(highlights)
    }

    if (length(highlights) > 1L) {
      stop("Single expression for `highlights`.")
    }

    # rows <- eval(highlights[[1]], dfw_sub)
    # dfw_high <- dfw_sub[rows, ] # possible that no highlights in dfw_sub
    rows <- eval(highlights[[1]], dfw)
    dfw_high <- dfw[rows, ] |>
      # highlighters may not be in the data
      dplyr::filter(!is.na(.data[[id]]))
  }
  
  dfw_sub_top20 <- if (nrow(dfw_high)) dfw_high else dfw_sub
  dfw_sub_top20 <- dfw_sub_top20 |>
    dplyr::group_by(Contrast) |>
    dplyr::top_n(n = -topn_labels, wt = pVal) |>
    data.frame (check.names = FALSE)

  # data table for labels
  dt <- split(dfw_sub_top20, dfw_sub_top20[["Contrast"]])
  dt <- dt |>
    lapply(`[`, c("Index", id)) |>
    lapply(to_csv_) |>
    lapply(function (x) {
      if(!grepl("\n", x)) x <- paste0(x,"\n1,\"NA\"") else x
    })
  dt <- do.call(rbind, dt)
  dt <- data.frame(Contrast = contrast_groups, id = dt, 
                   stringsAsFactors = FALSE) |>
    dplyr::rename(!!rlang::sym(id) := id) |>
    dplyr::mutate(Contrast = factor(Contrast, levels = contrast_groups))

  fn_prefix <- tools::file_path_sans_ext(filename)
  myPalette <- c("#377EB8", "#E41A1C")
  
  tempdata <- if (nrow(dfw_high)) dfw_high else dfw_sub
  dfw_greater <- tempdata[tempdata[["valence"]] == "pos", ]
  dfw_less    <- tempdata[tempdata[["valence"]] == "neg", ]
  rm(list = "tempdata")

  ucont  <- unique(dfw$Contrast)
  nucont <- length(ucont)
  
  nrow <- if (is.null(dots$nrow)) {
    if (nucont > 3L) 2L else 1L
  }
  else {
    dots$nrow
  }
  stopifnot(nrow >= 1L)

  if (is.null(dots$xmax)) {
    xmax <- ceiling(pmax(abs(min(dfw$log2Ratio, na.rm = TRUE)), 
                         max(dfw$log2Ratio, na.rm = TRUE)))
  } 
  else {
    xmax <- eval(dots$xmax)
  }
  
  if (xmax <= 0) {
    warning("No data for visualizaiton.")
    return(NULL)
  }

  if (is.null(dots$xmin)) { xmin <- -xmax } else { xmin <- eval(dots$xmin) }
  stopifnot(xmin < 0)
  
  if (is.null(dots$ymax)) {
    ymax <- ceiling(max(-log10(dfw$pVal), na.rm = TRUE)) * 1.1
  } 
  else {
    ymax <- eval(dots$ymax)
  }
  stopifnot(ymax > 0)
  
  if (is.null(dots$ymin)) { ymin <- 0 } else { ymin <- eval(dots$ymin) }
  stopifnot(ymin < ymax)
  
  if (FALSE) {
    p <- ggplot() +
      geom_point(data = dfw, mapping = aes(x = log2Ratio, y = -log10(pVal)), 
                 size = 3, colour = "#252525", shape = 20, alpha = .5) +
      geom_point(data = dfw_greater, mapping = aes(x = log2Ratio, y = -log10(pVal)), 
                 size = 3, color = myPalette[2], shape = 20, alpha = .8) +
      geom_point(data = dfw_less, mapping = aes(x = log2Ratio, y = -log10(pVal)), 
                 size = 3, color = myPalette[1], shape = 20, alpha = .8) +
      geom_hline(yintercept = -log10(yco), linetype = "longdash", linewidth = .5) +
      geom_vline(xintercept = -log2(xco), linetype = "longdash", linewidth = .5) +
      geom_vline(xintercept = log2(xco), linetype = "longdash", linewidth = .5) +
      scale_x_continuous(limits = c(xmin, xmax)) +
      scale_y_continuous(limits = c(ymin, ymax)) +
      labs(title = title, x = x_label, y = y_label) +
      theme
  }
  
  dfw[["uid"]] <- paste0(dfw[[id]], dfw[["Contrast"]])
  dfw_greater[["uid"]] <- paste0(dfw_greater[[id]], dfw_greater[["Contrast"]])
  dfw_less[["uid"]] <- paste0(dfw_less[[id]], dfw_less[["Contrast"]])
  
  dfw <- dfw |> 
    dplyr::filter(
      !.data[["uid"]] %in% c(dfw_greater[["uid"]], dfw_less[["uid"]]))
  
  p <- ggplot() +
    geom_point(data = dfw, mapping = aes(x = log2Ratio, y = -log10(pVal)), 
               size = 1.5, fill = "#252525", color = "#252525", shape = 21, 
               alpha = .2, stroke = .5)
  
  if (is.null(highlights)) {
    p <- p +
      geom_point(
        data = dfw_greater, 
        mapping = aes(x = log2Ratio, y = -log10(pVal)), 
        size = 2, fill = myPalette[2], color = "white", shape = 21, 
        alpha = .6, stroke = .5) +
      geom_point(
        data = dfw_less, 
        mapping = aes(x = log2Ratio, y = -log10(pVal)), 
        size = 2, fill = myPalette[1], color = "white", shape = 21, 
        alpha = .6, stroke = .5)
  }
  else {
    p <- p +
      geom_point(
        data = dfw_greater, 
        mapping = aes(x = log2Ratio, y = -log10(pVal), size = mean_lint), 
        fill = myPalette[2], color = "white", shape = 21, 
        alpha = .6, stroke = .5) +
      geom_point(
        data = dfw_less, 
        mapping = aes(x = log2Ratio, y = -log10(pVal), size = mean_lint), 
        fill = myPalette[1], color = "white", shape = 21, 
        alpha = .6, stroke = .5)
  }

  p <- p +
    geom_hline(yintercept = -log10(yco), linetype = "longdash", linewidth = .5) +
    geom_vline(xintercept = -log2(xco), linetype = "longdash", linewidth = .5) +
    geom_vline(xintercept = log2(xco), linetype = "longdash", linewidth = .5) +
    scale_x_continuous(limits = c(xmin, xmax)) +
    scale_y_continuous(limits = c(ymin, ymax)) +
    labs(title = title, x = x_label, y = y_label) +
    theme
  
  key_label <- if (add_id_table) "Index" else id

  if (nrow(dfw_sub_top20) & topn_labels) {
    if (FALSE) {
      p <- p + 
        geom_text(
          data = dfw_sub_top20, 
          mapping = aes(x = log2Ratio, y = -log10(pVal), 
                        label = !!rlang::sym(key_label), 
                        color = !!rlang::sym(key_label)),
          size = 3, alpha = .5, hjust = 0, nudge_x = 0.05, vjust = 0, 
          nudge_y = 0.05, na.rm = TRUE)
    }

    p <- p + 
      geom_text_repel(
        data = dfw_sub_top20, 
        mapping = aes(
          x = log2Ratio, 
          y = -log10(pVal), 
          label = !!rlang::sym(key_label), 
          color = !!rlang::sym(key_label)
        ),
        size = 3, 
        alpha = .5, 
        na.rm = TRUE,
        
        box.padding = 0.35,      # Padding around text box
        point.padding = 0.5,     # Distance from data point
        max.overlaps = Inf,      # Force all labels to show (default drops overlapping ones)
        min.segment.length = 0   # Always draw connecting lines (set >0 to hide lines for close labels)
      )
    
    p <- p + facet_wrap(~ Contrast, nrow = nrow, labeller = label_value)
    
    if (add_id_table) {
      p <- p + geom_table(data = dt, aes(table = !!rlang::sym(id)), 
                          x = -xmax*.85, y = ymax/2)
    }
  } 
  else {
    p <- p + facet_wrap(~ Contrast, nrow = nrow, labeller = label_value)
  }
  
  if(is.null(dots$width)) {
    width <- if (nrow > 1L) 6 * nucont/nrow + 1 else 6 * nucont/nrow
  } 
  else {
    width <- eval(dots$width)
  }
  
  height <- if(is.null(dots$height)) 6 * nrow else eval(dots$height)

  ggsave_dots <- set_ggsave_dots(dots, c("filename", "plot", "width", "height"))
  
  rlang::eval_tidy(
    rlang::quo(ggsave(filename = file.path(filepath, fml_nm, filename),
                      plot = p, width = width, height = height, 
                      !!!ggsave_dots)))

  summ_venn(df = dfw_greater, id = id, contrast_groups = contrast_groups, 
            filepath = filepath, direction = paste0(fn_prefix, "_greater"), 
            fml_nm = fml_nm)
  summ_venn(df = dfw_less, id = id, contrast_groups = contrast_groups, 
            filepath = filepath, direction = paste0(fn_prefix, "_less"), 
            fml_nm = fml_nm)
  
  saveRDS(
    list(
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
    ), 
    file.path(filepath, fml_nm, paste0(fn_prefix, ".rds"))
  )
}


#' Venn counts.
#' 
#' @param df A data frame.
#' @param id ID.
#' @param contrast_groups Contrast groups
#' @param max_size The maximum number of contrast groups.
#' @inheritParams plot_venn
summ_venn <- function(df, id, contrast_groups, filepath, direction, fml_nm, 
                      max_size = 20L) 
{
  len <- length(contrast_groups)
  
  if (len > max_size) {
    message("The number of contrasts is more than ", max_size, ".")
    return(NULL)
  }
  
  universe <- sort(unique(df[[id]]))

  Counts <- matrix(0, nrow = length(universe), ncol = len) %>%
    `rownames<-`(universe) %>%
    `colnames<-`(contrast_groups)
  
  others <- vector("list", len)
  names(others) <- contrast_groups
  
  for (Group in contrast_groups) {
    df2 <- dplyr::filter(df, Contrast == Group)
    ids <- df2[[id]]
    Counts[, Group] <- rownames(Counts) %in% ids
    
    nm_p <- paste0(fml_nm, ".", "pVal (", Group, ")")
    nm_r <- paste0(fml_nm, ".", "log2Ratio (", Group, ")")
    
    others[[Group]] <- df2[, c(id, "pVal", "log2Ratio")] %>% 
      dplyr::rename(!!nm_p := pVal, !!nm_r := log2Ratio)
  }
  
  plot_venn(Counts, filepath, direction, fml_nm)
  
  ans <- local({
    a <- Counts %>% 
      data.frame(check.names = FALSE) %>% 
      tibble::rownames_to_column(id)
    
    b <- others %>% 
      purrr::reduce(dplyr::full_join, by = id)
    
    dplyr::left_join(a, b, by = id) %T>% 
      readr::write_tsv(file.path(filepath, fml_nm, paste0(direction, "_venn.txt")))
  })
  
  invisible(ans)
}


#' Plots Venn.
#' 
#' @param Counts Counts from \link{summ_venn}.
#' @param filepath A file path.
#' @param direction A direction of up or down.
#' @param fml_nm Formula name.
plot_venn <- function(Counts, filepath, direction, fml_nm) 
{
  if (is.null(Counts))
    return(NULL)

  myPalette <- brewer.pal(n = 9, name = "Set1")
  Width <- 3
  Height <- 3
  fn_prefix <- paste0(direction, "_venn")
  
  if (FALSE) {
    write.table(Counts, file.path(filepath, fml_nm, paste0(fn_prefix, ".txt")), 
                sep = "\t", col.names = TRUE, row.names = TRUE, quote = FALSE)
  }

  if (ncol(Counts) > 5L) {
    warning("No Venn diagrams with more than 5 groups.")
    return(NULL)
  }
  
  png(file.path(filepath, fml_nm, paste0(fn_prefix, ".png")), 
      width = Width, height = Height, units = "in", res = 300)
  limma::vennDiagram(limma::vennCounts(Counts), circle.col = myPalette, cex = .5)
  dev.off()
}

#' Helper of volcano plots of protein \code{log2FC} under given gene sets
#'
#' @param gsea_key Character string; the column key indicating the terms of gene
#'   sets.
#' @param gsets The gene sets.
#' @param show_passed_only Logical; if TRUE, only visualize pathways that have
#'   passed a significant threshold.
#' @inheritParams info_anal
#' @inheritParams prnVol
#' @inheritParams prnGSPAMap
#' @inheritParams fml_gspa
#' @inheritParams fullVolcano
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
    ...) 
{
  options(warn = 1L)
  
  dat_dir <- get_gl_dat_dir()
  load(file = file.path(dat_dir, "label_scheme.rda"))
  
  par_filepath <- 
    file.path(dat_dir, "Calls", 
              gsub("\\.txt$", "@", df2) %>% paste0(fml_nm, ".rda"))
  
  if (file.exists(par_filepath)) {
    load(par_filepath)
  } else {
    call_pars <- NULL
  }
  
  df <- local({
    par_filter_dots <- call_pars %>% 
      .[purrr::map_lgl(., is.language)] %>% 
      .[grepl("^filter_", names(.))]
    
    if (length(par_filter_dots)) {
      message(
        "\nApply the following vararg(s) from matching 'prnGSPA to: ", 
        fml_nm, ".", 
        paste(par_filter_dots, "\n"))
      
      df <- filters_in_call(df, !!!par_filter_dots)
    }
    
    df
  })
  
  if (is_subcellular) {
    df <- local({
      res_subcell <- add_subcell(
        df= df, dat_dir = dat_dir, group_pep_by = "gene", 
        is_subcellular = is_subcellular, scale_log2r = scale_log2r, 
        impute_na = impute_na)
      
      df <- res_subcell[["df"]]
      col_fraction  <- res_subcell[["col_fraction"]]
      col_subtype   <- res_subcell[["col_subtype"]]
      col_subgroup  <- res_subcell[["col_group"]]
      # df_trend_long <- res_subcell[["df_trend_long"]]
      # path_trend  <- res_subcell[["path_trend"]]
      rm(list = "res_subcell")
      
      ans_fr <- check_gspa_subcellular(
        fml_nm = fml_nm, dat_dir = dat_dir, label_scheme_sub = label_scheme, 
        col_fraction = col_fraction, col_group = col_subgroup)
      subcell_frac <- ans_fr[["frac"]]
      subcell_grps <- ans_fr[["grp"]]
      rm(list = "ans_fr")
      
      # e.g., "Veh_CP"  "TG_CP"   "Veh_NP"  "TG_NP"   "Veh_ChA" "TG_ChA" 
      subcell_grps <- subcell_grps[subcell_grps %in% colnames(df)]
      
      # len == 1L -> single subcellular; any score > 0 -> TRUE, present
      if (length(subcell_frac) == 1L && length(subcell_grps)) {
        df <- df[purrr::reduce(df[, subcell_grps, drop = FALSE], `|`), ]
      }
      
      df
    })
  }
  
  local({
    use_adjP <- call_pars$use_adjP
    
    if (use_adjP != adjP) {
      warning("\n", 
              "Current analysis: `adjP = ", adjP, "`.\n", 
              "Data `", df2, "@", fml_nm, 
              "`: based on `prnGSPA(use_adjP = ", use_adjP, ")`\n", 
              "May consider `prnGSPAMap(adjP = ", use_adjP, ")` for ", 
              df2, "@", fml_nm, ".\n", 
              "  See also `?prnGSPAMap` for analyses against a specific ", 
              "file and and formula.\n\n")
    }
  })
  
  pval_cutoff <- local({
    par_pval_cutoff <- call_pars$pval_cutoff
    if (length(par_pval_cutoff)) par_pval_cutoff else 0.05
  })
  
  logFC_cutoff <- local({
    par_logFC_cutoff <- call_pars$logFC_cutoff
    if (length(par_logFC_cutoff)) par_logFC_cutoff else log2(1.2)
  })
  
  custom_prefix <- gsub("(.*_{0,1})(Protein|Peptide)_GSPA.*", "\\1", df2)
  
  dir.create(path = file.path(filepath, fml_nm, custom_prefix), 
             recursive = TRUE, showWarnings = FALSE)
  
  fn_suffix <- tools::file_ext(filename)
  fn_prefix <- tools::file_path_sans_ext(filename)
  filename  <- paste0(custom_prefix, filename)
  
  dots <- rlang::enexprs(...)
  
  xco <- if (is.null(dots$xco)) {
    1.2
  } else {
    dots$xco
  }
  
  yco <- if (is.null(dots$yco)) {
    .05
  } else {
    dots$yco
  }
  
  x_label <- if (is.null(dots$x_label)) {
    expression("Ratio ("*log[2]*")")
  } else {
    dots$x_label
  }
  
  y_label <- if (is.null(dots$y_label)) {
    if (adjP) {
      expression("adjP ("*-log[10]*")")
    } else {
      expression("pVal ("*-log[10]*")")
    }
  }
  else {
    dots$y_label
  }
  
  gsea_res <- tryCatch(
    readr::read_tsv(file.path(filepath, fml_nm, df2), 
                    col_types = cols(term = col_character(),
                                     is_essential = col_logical(),
                                     size = col_double(),
                                     ess_size = col_double(),
                                     contrast = col_character(),
                                     p_val = col_double(),
                                     q_val = col_double(),
                                     log2fc = col_double())), 
    error = function(e) NA)
  
  # filtered by ...
  if (is.null(gset_ids)) {
    if ("pass" %in% names(gsea_res)) {
      if (show_passed_only) {
        gsea_res <- gsea_res |> dplyr::filter(pass)
      }
    }
  } else {
    rows <- gset_ids |> 
      lapply(grep, gsea_res$term) |>
      unlist(recursive = FALSE, use.names = FALSE) |>
      unique()
    gsea_res <- gsea_res[rows, ]
  }
  
  if (!nrow(gsea_res)) {
    warning("No GSPA data remained after filtration.")
    
    # Currently handle only a singular custom gene set 
    if (length(gset_ids) == 1L) {
      gsea_res <- dplyr::bind_rows(
        gsea_res, 
        data.frame(term = names(gsets[grepl(gset_ids, names(gsets))])))
    }
    
    if (!nrow(gsea_res)) {
      return(NULL)
    }
  }
  
  message("Secondary file loaded: ", file.path(filepath, fml_nm, df2))
  
  lang_dots     <- dots[unlist(lapply(dots, is.language))]
  filter2_dots  <- lang_dots[grepl("^filter2_", names(lang_dots))]
  arrange2_dots <- lang_dots[grepl("^arrange2_", names(lang_dots))]
  select2_dots  <- lang_dots[grepl("^select2_", names(lang_dots))]
  dots <- dots[!dots %in% c(filter2_dots, arrange2_dots, select2_dots)]
  
  gsea_res <- gsea_res |>
    dplyr::mutate(score = abs(score)) |>
    dplyr::arrange(score, abs(log2Ratio)) |>
    filters_in_call(!!!filter2_dots) |>
    arrangers_in_call(!!!arrange2_dots)
  
  rm(list = c("filter2_dots", "arrange2_dots", "select2_dots"))
  
  if (!nrow(gsea_res)) {
    stop("No GSPA terms available after data filtration.")
  }
  
  topn_gsets <- pmin(dplyr::n_distinct(gsea_res[[gsea_key]]), topn_gsets)
  
  terms <- gsea_res |>
    dplyr::arrange(-score) |>
    dplyr::slice(1:(topn_gsets * length(contrast_groups))) |>
    dplyr::select(gsea_key) |>
    unique() |>
    unlist() %>%
    .[. %in% names(gsets)]
  
  gsea_res <- gsea_res |>
    dplyr::mutate(score = round(score, digits = 1L), 
                  log2Ratio = round(log2Ratio, digits = 2L), ) |>
    dplyr::rename(log2Ratio_gs = log2Ratio)
  
  if (length(terms)) {
    dfw <- do.call(
      rbind,
      purrr::map(contrast_groups, function (x) {
        df[, grepl(paste0(" (", x, ")"), names(df), fixed = TRUE)] %>%
          `colnames<-`(gsub("\\s+\\(.*\\)$", "", names(.))) %>%
          dplyr::mutate(Contrast = x) %>%
          dplyr::bind_cols(
            df[, !grepl("^pVal\\s+|^adjP\\s+|^log2Ratio\\s+", names(df))], .)
      })) |>
      dplyr::mutate(
        Contrast = factor(Contrast, levels = contrast_groups),
        pVal = as.numeric(pVal),
        valence = ifelse(log2Ratio > 0, "pos", "neg")) |>
      dplyr::filter(!is.na(pVal))
    
    lapply(terms, 
           plot_gspa_volcano, 
           gsets = gsets, gsea_res = gsea_res, dfw = dfw, 
           is_subcellular = is_subcellular, 
           id = id, id_gspa = id_gspa, show_sig = show_sig, 
           show_gspa_cutoff_lines = show_gspa_cutoff_lines, 
           topn_labels = topn_labels, add_id_table = add_id_table, 
           xco = xco, yco = yco, 
           pval_cutoff = pval_cutoff, logFC_cutoff = logFC_cutoff, 
           filepath = filepath, fml_nm = fml_nm, 
           custom_prefix = custom_prefix, fn_suffix = fn_suffix, 
           x_label = x_label, y_label = y_label, theme = theme, 
           # myPalette = c("#377EB8", "#E41A1C"), 
           use_gl_bg = use_gl_bg, 
           dots = dots)
  }
}


#' Volcano plots of protein \code{log2FC} under given gene sets
#'
#' @param gsets The gene sets.
#' @inheritParams info_anal
#' @inheritParams prnVol
#' @inheritParams prnGSPAMap
#' @inheritParams fml_gspa
#' @inheritParams fullVolcano
#' @import dplyr ggplot2
#' @importFrom magrittr %>% %T>% %$% %<>% 
plot_gspa_volcano <- function (
    gt, gsets = "go_sets", gsea_res = NULL, dfw = NULL, is_subcellular = FALSE, 
    id = "gene", id_gspa = "entrez", show_sig = "none", topn_labels = 20L, 
    show_gspa_cutoff_lines = TRUE, add_id_table = TRUE, xco = 1.2, yco = .05, 
    pval_cutoff = .05, logFC_cutoff = log2(1.2),filepath = NULL, fml_nm = NULL, 
    custom_prefix = NULL, fn_suffix = NULL, x_label = NULL, y_label = NULL, 
    theme = NULL, use_gl_bg = FALSE, myPalette = c("#377EB8", "#E41A1C"), 
    dots)
{
  # some results may be based on gene sets from an older database, 
  # which become missing terms in the current
  gsets_sub <- gsets[names(gsets) == gt]
  
  print(nm_gset <- names(gsets_sub))
  
  n_gsets <- length(gsets_sub)
  
  if (!n_gsets) {
    message("No data found for gene set: ", gt)
    return(NULL)
  }
  
  if (n_gsets > 1L) {
    warning("Multiple gene sets matched; use the first one.")
    gsets_sub <- gsets_sub[[1]]
    nm_gset <- nm_gset[[1]]
  } else {
    gsets_sub <- gsets_sub[[1]]
  }
  
  fn <- gsub(":", "~", gsub("/", "or", nm_gset), fixed = TRUE)
  
  res_sub <- gsea_res[as.character(gsea_res$term) == gt, ] |>
    data.frame(check.names = FALSE)
  
  dfw_sub <- dfw[as.character(dfw[[id_gspa]]) %in% gsets_sub, ]
  
  if (!nrow(dfw_sub)) {
    return(NULL) 
  }
  
  if (is.null(dots$xmax)) {
    xmax <- ceiling(pmax(abs(min(dfw_sub$log2Ratio, na.rm = TRUE)), 
                         max(dfw_sub$log2Ratio, na.rm = TRUE)))
  } else {
    xmax <- eval(dots$xmax)
    stopifnot(xmax > 0)
  }
  
  if (is.null(dots$xmin)) {
    xmin <- -xmax
  } else {
    xmin <- eval(dots$xmin)
    stopifnot(xmin < 0)
  }
  
  if (is.null(dots$ymax)) {
    ymax <- ceiling(max(-log10(dfw_sub$pVal))) * 1.1
  } else {
    ymax <- eval(dots$ymax)
    stopifnot(ymax > 0)
  }
  
  if (is.null(dots$ymin)) {
    ymin <- 0
  } else {
    ymin <- eval(dots$ymin)
    stopifnot(ymin < ymax)
  }
  
  if (is.null(dots$size)) {
    size <- 3
  } else {
    size <- eval(dots$size)
    stopifnot(size > 0)
  }
  
  # ensure the same levels between "Levels" and "newLevels"
  Levels <- levels(dfw_sub$Contrast)
  
  if (is_subcellular) {
    dfw_sub <- local({
      sub_contrs <- regmatches(
        dfw_sub$Contrast, 
        gregexpr("(?<=\\().*?(?=\\))", dfw_sub$Contrast, perl = TRUE))
      
      if (!any(lengths(sub_contrs))) {
        sub_contrs <- NULL
        contrs_elements <- 
          do.call(rbind, strsplit(as.character(dfw_sub$Contrast), "-"))
      } else {
        contrs_elements <- 
          lapply(sub_contrs, function (x) unique(unlist(strsplit(x, "-"))))
        contrs_elements <- do.call(rbind, contrs_elements)
      }
      
      nas <- sapply(1:nrow(dfw_sub), function(i) {
        vals <- dfw_sub[i, contrs_elements[i, ]]
        # any(is.na(vals) | vals == 0)
        all(is.na(vals) | vals == 0)
      })
      
      # [x] Nullify pVal and log2Ratio if not any of the proteins belong to 
      #  the sample groups defined by `Contrast`
      # [x] For example, a protein can have significant pVal under a contrast 
      #  simply due to random association to a fraction 
      dfw_sub[["pVal"]][nas] <- NA_real_
      dfw_sub[["log2Ratio"]][nas] <- NA_real_
      
      dfw_sub
    })
  }
  
  dfw_sub <- dfw_sub |>
    dplyr::arrange(Contrast, pVal) |>
    dplyr::group_by(Contrast) |>
    dplyr::mutate(Index = dplyr::row_number()) %>%
    data.frame(check.names = FALSE) |>
    dplyr::mutate(Contrast = as.character(Contrast)) |>
    dplyr::left_join(res_sub, by = c("Contrast" = "contrast")) |>
    dplyr::mutate(Contrast = factor(Contrast, levels = Levels)) |>
    dplyr::arrange(Contrast) |>
    # dplyr::mutate(p_val = format(p_val, scientific = TRUE, digits = 2)) %>%
    # dplyr::mutate(p_val = as.numeric(p_val)) %>%
    # dplyr::mutate(q_val = format(q_val, scientific = TRUE, digits = 2)) %>%
    # dplyr::mutate(q_val = as.numeric(q_val)) %>%
    # dplyr::mutate(sig_level = ifelse(.$q.val > 0.05, "n.s.", ifelse(.$q.val > 0.005, "*", "**"))) %>%
    # dplyr::mutate(newContrast = paste0(Contrast, " (", sig_level, ")"))
    dplyr::mutate(newContrast = Contrast)
  
  # some contrasts may have no data in dfw_sub
  if (length(u_contrs <- unique(dfw_sub$newContrast)) < length(Levels)) {
    Levels <- Levels[Levels %in% u_contrs]
  }
  
  if (show_sig != "none") {
    if (grepl("^p", show_sig)) {
      dfw_sub <- dfw_sub |>
        dplyr::mutate(newContrast = paste0(Contrast, " (S = ", score, ")"))
    } else if (grepl("^q", show_sig)) {
      dfw_sub <- dfw_sub |>
        dplyr::mutate(newContrast = paste0(Contrast, " (S = ", score, ")"))
    }
  }
  
  newLevels <- unique(dfw_sub$newContrast)
  lg2xco    <- log2(xco)
  
  dfw_sub <- dfw_sub |>
    dplyr::mutate(newContrast = factor(newContrast, levels = newLevels)) |>
    dplyr::arrange(newContrast)
  
  dfw_sub_top20 <- dfw_sub |>
    dplyr::group_by(newContrast) |>
    dplyr::top_n(n = -topn_labels, wt = pVal) |> 
    dplyr::filter(pVal <= yco, abs(log2Ratio) >= lg2xco)
  
  dt <- purrr::map(newLevels, function (x) {
    dfw_sub_top20 |>
      dplyr::filter(as.character(newContrast) == x) |>
      data.frame(check.names = FALSE) |>
      dplyr::select(c("Index", id)) |>
      to_csv_() %>%
      {if(!grepl("\n", .)) . <- paste0(.,"\n1,\"NA\"") else .}
  }) %>%
    do.call(rbind, .) %>%
    data.frame(newContrast = newLevels, 
               Contrast = Levels, 
               Gene = ., 
               stringsAsFactors = FALSE) |>
    dplyr::mutate(Contrast = factor(Contrast, levels = Levels)) |>
    dplyr::mutate(newContrast = factor(newContrast, levels = newLevels))
  
  dfw_greater <- dfw_sub |> 
    dplyr::filter(pVal < yco & log2Ratio > lg2xco)
  dfw_less <- dfw_sub |>
    dplyr::filter(pVal < yco & log2Ratio < -lg2xco)
  
  dt_pos <- if (nrow(dfw_greater) > nrow(dfw_less)) -xmax*.85 else xmax*.6
  
  nrow <- if(is.null(dots$nrow)) {
    if (length(unique(dfw_sub$Contrast)) > 3L) 2L else 1L
  } else {
    dots$nrow
  }
  
  nrow <- if(is.null(dots$nrow)) {
    if (length(unique(dfw_sub$Contrast)) > 3L) 2L else 1L
  } else {
    dots$nrow
  }
  
  # Avoid double-plot of dots
  dfw_sub[["uid"]] <- paste0(dfw_sub[[id]], dfw_sub[["newContrast"]])
  dfw_greater[["uid"]] <- paste0(dfw_greater[[id]], dfw_greater[["newContrast"]])
  dfw_less[["uid"]] <- paste0(dfw_less[[id]], dfw_less[["newContrast"]])
  
  dfw_sub <- dfw_sub |> 
    dplyr::filter(
      !.data[["uid"]] %in% c(dfw_greater[["uid"]], dfw_less[["uid"]]))
  
  if (use_gl_bg) {
    dfw_sub <- local({
      if (file.exists(fi_gl <- file.path(dat_dir, "Protein", "Volcano", fml_nm, 
                                         "Protein_Volcano_Z.rds"))) {
        res <- readRDS(fi_gl)
        
        dfw_sub <- dplyr::bind_rows(
          res[["data"]], 
          res[["greater"]], 
          res[["less"]])
      } else {
        warning("Global background file not found: ", fi_gl)
      }
      
      dfw_sub
    })
  }
  
  p <- ggplot() +
    geom_point(data = dfw_sub, mapping = aes(x = log2Ratio, y = -log10(pVal)), 
               size = size, fill = "#252525", color = "#252525", shape = 21, 
               alpha = .1, stroke = .5)
  
  p <- p +
    geom_point(
      data = dfw_greater, 
      mapping = aes(x = log2Ratio, y = -log10(pVal), ), # size = mean_lint
      size = size, fill = myPalette[2], color = "white", shape = 21, 
      alpha = .6, stroke = .5) +
    geom_point(
      data = dfw_less, 
      mapping = aes(x = log2Ratio, y = -log10(pVal), ), # size = mean_lint
      size = size, 
      fill = myPalette[1], color = "white", shape = 21, 
      alpha = .6, stroke = .5)
  
  p <- p +
    labs(title = nm_gset, x = x_label, y = y_label) +
    scale_x_continuous(limits = c(xmin, xmax)) +
    scale_y_continuous(limits = c(ymin, ymax)) +
    theme
  
  p <- p +
    geom_hline(yintercept = -log10(yco), linetype = "longdash", linewidth = .5) +
    geom_vline(xintercept = -lg2xco, linetype = "longdash", linewidth = .5) +
    geom_vline(xintercept = lg2xco, linetype = "longdash", linewidth =.5)
  
  if (show_gspa_cutoff_lines) {
    p <- p +
      geom_hline(yintercept = -log10(pval_cutoff), 
                 linetype = "longdash", linewidth = .5, color = "#fc9272") +
      geom_vline(xintercept = -logFC_cutoff, 
                 linetype = "longdash", linewidth = .5, color = "#fc9272") +
      geom_vline(xintercept = logFC_cutoff, 
                 linetype = "longdash", linewidth =.5, color = "#fc9272")
  }
  
  p <- p + facet_wrap(~ newContrast, nrow = nrow, labeller = label_value)
  
  key_label <- if (add_id_table) "Index" else id
  
  if (nrow(dfw_sub_top20)) {
    if (FALSE) {
      p <- p + geom_text(data = dfw_sub_top20, 
                         mapping = aes(x = log2Ratio, y = -log10(pVal),
                                       label = !!rlang::sym(key_label), 
                                       color = !!rlang::sym(key_label)), 
                         size = 2, hjust = 0, nudge_x = 0.05, vjust = 0, 
                         nudge_y = 0.05) +
        geom_table(data = dt, aes(table = Gene), x = dt_pos, y = ymax/2)
    }
    
    p <- p + 
      geom_text_repel(
        data = dfw_sub_top20, 
        mapping = aes(
          x = log2Ratio, 
          y = -log10(pVal), 
          label = !!rlang::sym(key_label), 
          color = !!rlang::sym(key_label)
        ),
        size = 3, 
        alpha = .5, 
        na.rm = TRUE,
        
        box.padding = 0.35, 
        point.padding = 0.5, 
        max.overlaps = Inf, 
        min.segment.length = 0
      )
    
    if (add_id_table) {
      p <- p + geom_table(data = dt, aes(table = Gene), x = dt_pos, y = ymax/2)
    }
  }
  
  if (nchar(fn) > 50) {
    fn <- str_sub(fn, 1, 50)
  }
  
  width <- if (is.null(dots$width)) {
    if (nrow > 1L) {
      6 * length(unique(dfw_sub$newContrast))/nrow + 1
    } else {
      6 * length(unique(dfw$Contrast)) / nrow
    }
  } else {
    dots$width
  }
  
  height <- if (is.null(dots$height)) 6 * nrow else dots$height
  
  ggsave_dots <- set_ggsave_dots(dots, c("filename", "plot", "width", "height"))
  
  # WikiPathways contains % in the pathway name and not compatible...
  # fn <- gsub("\\%", "_", fn)
  rlang::eval_tidy(
    rlang::quo(
      ggsave(filename = file.path(filepath, fml_nm, custom_prefix, 
                                  paste0(fn, ".", fn_suffix)),
             plot = p, 
             width = width, 
             height = height, 
             !!!ggsave_dots)
    )
  )
  
  write.table(dfw_sub, 
              file = file.path(filepath, fml_nm, custom_prefix, paste0(fn, ".txt")), 
              sep = "\t", col.names = TRUE, row.names = FALSE, quote = FALSE)	
}


#' Rank plot of protein iBAQ.
#' 
#' @param outname The output file name.
#' @param highlights The protein names to be highlighted.
#' @param subcellular A list defining subcellular protein markers.
#' @param show_subcelluar Logical; show subcellular proteins or not.
#' @param ... Additional arguments passed to \code{ggsave}.
#' @inheritParams normPSM
#' @inheritParams info_anal
#' @import dplyr purrr ggplot2 ggrepel
#' @importFrom magrittr %>% %T>%
#' @export
plot_ibaq <- function(outname = NULL, highlights = NULL, group_pep_by = "gene", 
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
                      ...) 
{
  if (!requireNamespace("ggrepel", quietly = TRUE)) {
    stop("\n================================================================", 
         "\nNeed package \"ggrepel\" for this function to work.",
         "\n================================================================")
  }
  
  dots <- rlang::enexprs(...)
  
  col_group <- rlang::enexpr(col_group)
  
  col_group <- if (is.null(col_group)) {
    rlang::expr(Group)
  } else {
    rlang::sym(col_group)
  }

  # Need species information later for case sensitivity or ignore case
  
  nms_sub <- names(subcellular)
  prot_all <- unique(unlist(subcellular, recursive = FALSE))
  
  if (show_subcelluar) {
    list2env(subcellular, envir = environment())
    highlights <- highlights[!highlights %in% prot_all]
  } else {
    list2env(
      setNames(as.list(rep(list(NULL), length(nms_sub))), nms_sub),
      envir = environment()
    )
    
    prot_all <- NULL
  }

  dat_dir <- get_gl_dat_dir()
  df <- readr::read_tsv(file.path(dat_dir, 'iBAQ.txt'))
  
  load(file = file.path(dat_dir, "label_scheme.rda"))
  grps  <- label_scheme[["Group"]]
  ugrps <- unique(grps)
  ugrps <- ugrps[!is.na(ugrps)]
  sids  <- label_scheme$Sample_ID
  
  nms <- names(df)
  cols <- grepl("^iBAQ \\(", nms)
  names(df)[cols] <- gsub("^iBAQ \\((.*)\\)$", "\\1", nms[cols])
  
  if (!all(is.na(label_scheme$Fold_dilute))) {
    mts <- match(sids, names(df)[cols])
    df[, cols] <- mapply(`*`, df[, cols], label_scheme$Fold_dilute[mts])
  }
  
  if (is.null(col_group)) {
    dfx <- 
      dplyr::bind_cols(df[, "gene"], y = rowMeans(df[, cols], na.rm = TRUE))
  } else {
    if (all(is.na(grps))) {
      dfx <- df
    } else {
      cnms  <- colnames(df)
      
      dfx <- lapply(ugrps, function (g) {
        label_scheme_sub <- label_scheme |>
          dplyr::filter(Group == g)
        
        df_sub <- df[, cnms %in% label_scheme_sub[["Sample_ID"]], drop = FALSE]
        df_sub <- tibble::tibble(!!g := rowMeans(df_sub, na.rm = TRUE))
      }) |>
        dplyr::bind_cols()
      dfx <- dplyr::bind_cols(df[, group_pep_by, drop = FALSE], dfx)
    }
  }
  
  dfx <- dfx |>
    tidyr::pivot_longer(
      cols = -all_of(group_pep_by),
      names_to = "group",
      values_to = "y"
    )

  dfx <- dfx |>
    dplyr::group_by(group) |>
    dplyr::mutate(!!group_pep_by := reorder(.data[[group_pep_by]], log10(y), FUN = desc)) |>
    dplyr::arrange(desc(y)) |>
    dplyr::mutate(rank = dplyr::row_number())
  fnx <- tools::file_path_sans_ext(basename(outname))
  ext  <- tools::file_ext(outname)
  
  readr::write_tsv(dfx, file.path(dat_dir, "Protein", 
                                  paste0(fnx, "_iBAQ.tsv")))

  dfx_high <- dplyr::bind_rows(
    dfx[dfx$gene %in% highlights, ],
    dfx[dfx$gene %in% prot_all, ], 
  )

  dfx_high <- dfx_high |>
    dplyr::mutate(
      label_group = case_when(
        gene %in% nuclear ~ "Nuclear", 
        gene %in% cytosol ~ "Cytosol", 
        gene %in% pm ~ "PM", 
        gene %in% er ~ "ER", 
        gene %in% golgi ~ "Golgi", 
        gene %in% mito ~ "Mitochondrial", 
        gene %in% lyso ~ "Lysosome", 
        gene %in% endosome ~ "Endosome", 
        # gene %in% highlights ~ "", 
        TRUE                   ~ "Other"
      )
    )
  
  readr::write_tsv(dfx_high, file.path(dat_dir, "Protein", 
                                  paste0(fnx, "_highlight_iBAQ.tsv")))
  
  nrow <- 1L
  if(is.null(dots$width)) {
    width <- if (nrow > 1L) 
      6*length(ugrps)/nrow + 1 
    else 
      6*length(ugrps)/nrow
  } 
  else {
    width <- eval(dots$width)
  }
  
  height <- if(is.null(dots$height))
    6*nrow
  else
    eval(dots$height)
  
  p <- ggplot(data = dfx, mapping = aes(x = rank, y = log10(y))) +
    geom_point(size = .5, fill = "gray", color = "#252525", shape = 21, 
               alpha = .2, stroke = .25) +
    geom_point(
      data = dfx_high,
      aes(x = rank, y = log10(y)),
      size = 2, fill = "#D55E00", color = "white", shape = 21, 
      alpha = .6, stroke = .5
    ) 
  
  p <- p +
    ggrepel::geom_text_repel(
      data = dfx_high,
      aes(label = gene, color = label_group),
      size = 3,
      box.padding = 0.3,
      point.padding = 0.2,
      max.overlaps = Inf,
      segment.size = 0.25,
      segment.color = "grey70"
    ) 
  
  p <- p +
    scale_color_manual(values = c(
      Mitochondrial = "#4C72B0",   # muted blue
      Golgi = "#DD8452",   # soft orange
      ER    = "#55A868",   # muted green
      Lysosome = "#bcbddc",
      Nuclear = "#756bb1", 
      Other    = "red"
      # Other    = "grey30"
    )) +
    guides(color = "none") + 
    facet_wrap(~ group) + 
    # scale_x_continuous(breaks = scales::breaks_width(1000)) + 
    # scale_x_continuous(limits = c(xmin, xmax)) +
    # scale_y_continuous(limits = c(ymin, ymax)) +
    labs(title = NULL, x = "Rank", y = expression("iBAQ ("*log[10]*")") ) +
    theme_bw() + theme(
      # axis.text.x  = element_blank(),
      # axis.ticks.x = element_blank(),
      # axis.title.x = element_blank(), 
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      panel.grid.major.y = element_blank(),
      panel.grid.minor.y = element_blank(),
    )
  
  ggsave(file.path(dat_dir, "Protein", outname), 
         dpi = 600, width = width, height = height)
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
  check_depreciated_args(list(c("show_labels", "topn_labels")), ...)
  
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
  check_depreciated_args(list(c("show_labels", "topn_labels")), ...)
  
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


#' Volcano plots of peptides \code{log2FC} under proteins.
#'
#'\code{pepGSPAMap} visualizes the volcano plots of peptides under the
#'same protein.
#'
#'@rdname prnGSPAMap
#'
#'@import purrr dplyr
#'@export
pepGSPAMap <- function (gset_nms = c("go_sets", "c2_msig", "kinsub"), 
                        gset_ids = NULL, grids = NULL, id_gspa = "pep_seq_mod", 
                        scale_log2r = TRUE, complete_cases = FALSE, 
                        impute_na = FALSE, df = NULL, df2 = NULL, 
                        filepath = NULL, filename = NULL, fml_nms = NULL, 
                        adjP = FALSE, topn_labels = 20, add_id_table = TRUE, 
                        show_sig = "none", show_passed_only = TRUE, 
                        gspval_cutoff = 5E-2, gslogFC_cutoff = log2(1.2), 
                        topn_gsets = Inf, theme = NULL, use_gl_bg = FALSE, 
                        is_subcellular = FALSE, show_gspa_cutoff_lines = TRUE, 
                        ...) 
{
  check_dots(c("id", "anal_type"), ...)
  
  check_depreciated_args(
    list(c("pval_cutoff", "gspval_cutoff"), 
         c("logFC_cutoff", "gslogFC_cutoff"), 
         c("show_labels", "topn_labels")), ...)
  
  id <- tryCatch(
    match_call_arg("normPSM", "group_psm_by"), 
    error = function(e) NA)
  
  if (is.na(id)) {
    id <- tryCatch(
      match_call_arg("makePepDIANN", "group_psm_by"), 
      error = function(e) NA)
  }
  
  if (is.na(id)) {
    id <- "pep_seq_mod"
  }

  stopifnot(id %in% c("pep_seq", "pep_seq_mod"), length(id) == 1L)
  
  scale_log2r <- match_prnSig_scale_log2r(
    scale_log2r = scale_log2r, impute_na = impute_na)
  
  stopifnot(show_sig %in% c("none", "pVal", "qVal"), 
            length(show_sig) == 1L)
  
  check_gset_nms(gset_nms)
  
  reload_expts()
  
  info_anal(df = df, 
            df2 = df2, 
            id = id, 
            id_gspa = id_gspa,
            filepath = filepath, 
            filename = filename, 
            scale_log2r = scale_log2r, 
            complete_cases = complete_cases, 
            impute_na = impute_na, 
            anal_type = "mapGSPA")(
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
              gset_nms = gset_nms, 
              use_gl_bg = use_gl_bg, 
              theme = theme, 
              is_subcellular = is_subcellular, 
              ...)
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
  
  check_depreciated_args(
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
    
    tbl <- utils::read.csv(text = data$table, header = TRUE)
    
    rnames_raw <- data$rownames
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
#' @return Integer counter incremented on each call.
#' @noRd
facet_id <- local({
  idx <- 1L
  function() {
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


#' Converts a data frame column to a csv vector
#' 
#' @param x A data frame column.
to_csv_ <- function(x) 
{
  paste(capture.output(write.csv(x, stdout(), row.names = F)), collapse = "\n")
}

