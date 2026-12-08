#' Lower-panel scatter and label helper for `GGally::ggpairs()`
#'
#' Draws a scatter layer with `ggplot2::geom_point()` and optionally overlays
#' feature labels from `data$Label` using `ggplot2::geom_text()`.
#'
#' @param data Data frame or tibble for the current panel.
#' @param mapping Aesthetic mapping object (`aes`) supplied by `GGally::ggpairs()`.
#' @param params Optional list of additional arguments passed to
#'   `ggplot2::geom_point()` (default `list()`).
#' @param show_ids Logical; if `TRUE`, draws text labels from the `Label`
#'   column of `data`.
#' @param ... Additional arguments passed to `ggplot2::geom_text()`.
#'
#' @inheritParams prnPCA
#'
#' @return A `ggplot` object representing the lower-panel layer stack.
#' @import dplyr ggplot2
#' @importFrom magrittr %>% %T>% %$% %<>%
#' @noRd
geom_lower_text <- function(data, mapping, params = list(), show_ids = FALSE, ...) {
  if (missing(data) || !is.data.frame(data)) {
    stop("'data' must be a data frame or tibble.", call. = FALSE)
  }
  
  if (missing(mapping)) {
    stop("'mapping' is required.", call. = FALSE)
  }
  
  if (is.null(params)) {
    params <- list()
  }
  
  xy_names <- intersect(names(mapping), c("x", "y"))
  mapping_xy <- mapping[xy_names]
  
  p <- ggplot2::ggplot() +
    rlang::eval_tidy(
      rlang::quo(
        ggplot2::geom_point(
          data = data,
          mapping = mapping,
          !!!params
        )
      )
    )
  
  if (isTRUE(show_ids)) {
    if (!"Label" %in% names(data)) {
      stop("Column 'Label' must be present in 'data' when 'show_ids = TRUE'.", call. = FALSE)
    }
    
    txt_aes <- do.call(
      ggplot2::aes,
      c(as.list(mapping_xy), list(label = rlang::expr(.data[["Label"]])))
    )
    
    p <- p +
      rlang::eval_tidy(
        rlang::quo(
          ggplot2::geom_text(
            data = data,
            mapping = txt_aes,
            color = "gray",
            ...
          )
        )
      )
  }
  
  p
}


#' Plot Multidimensional Scaling (MDS) Coordinates
#'
#' Computes MDS coordinates via `scoreMDS()` and renders either a 2D scatter
#' plot (`dimension == 2L`) or a lower-triangle pairs matrix via
#' `GGally::ggpairs()` (`dimension > 2L`), with optional manual/brewer scales,
#' ellipses, and feature/sample labels.
#'
#' @param choice Character scalar selecting the MDS method (`"cmdscale"` or
#'   `"isoMDS"`).
#' @param dist_co Numeric distance cutoff passed to `scoreMDS()` (default
#'   `log2(1)`).
#' @param adjEucDist Logical; if `TRUE`, adjusts Euclidean distances in
#'   `scoreMDS()` (default `FALSE`).
#' @param method Character scalar specifying the distance metric passed to
#'   `scoreMDS()` (default `"euclidean"`).
#' @param p Numeric power parameter for Minkowski distance (default `2`).
#' @param k Integer number of MDS dimensions to compute in `scoreMDS()`
#'   (default `3`).
#' @param dimension Integer number of dimensions to plot (`2` or higher;
#'   default `2`).
#' @param folds Integer number of cross-validation/resampling folds passed to
#'   `scoreMDS()` (default `1`).
#' @param show_ids Logical; if `TRUE`, displays point labels (`Label`) on the
#'   plot (default `FALSE`).
#' @param show_ellipses Logical; if `TRUE`, adds group ellipses via
#'   `ggplot2::stat_ellipse()` (default `FALSE`).
#' @param col_group Optional column name in `df` / `label_scheme_sub` defining
#'   sample groups.
#' @param col_order Optional column name used to order rows and factor levels.
#' @param col_color Optional column name mapped to `colour`.
#' @param col_fill Optional column name mapped to `fill`.
#' @param col_shape Optional column name mapped to `shape`.
#' @param col_size Optional column name mapped to `size`.
#' @param col_alpha Optional column name mapped to `alpha`.
#' @param color_brewer Optional `RColorBrewer` palette name for `colour`.
#' @param fill_brewer Optional `RColorBrewer` palette name for `fill`.
#' @param size_manual Optional vector of manual point sizes.
#' @param shape_manual Optional vector of manual point shapes.
#' @param alpha_manual Optional vector of manual alpha values.
#' @param center_features Logical; if `TRUE`, centers features prior to MDS
#'   (default `TRUE`).
#' @param scale_features Logical; if `TRUE`, scales features prior to MDS
#'   (default `TRUE`).
#' @param anal_type Character scalar identifying the analysis type (default
#'   `"MDS"`).
#' @param ... Additional arguments including `filter_*` / `arrange_*`
#'   expressions, `scoreMDS()` / `dist()` / `cmdscale()` / `isoMDS()`
#'   arguments, and `ggplot2::ggsave()` options.
#'
#' @inheritParams prnMDS
#' @inheritParams info_anal
#' @inheritParams gspaTest
#'
#' @return Invisibly returns the data frame `df` containing computed MDS
#'   coordinates and plot annotations.
#' @import dplyr ggplot2
#' @importFrom magrittr %>% %T>% %$% %<>%
#' @noRd
plotMDS <- function(
    df = NULL, id = NULL, label_scheme_sub = NULL,
    choice = "cmdscale",
    dist_co = log2(1), adjEucDist = FALSE,
    method = "euclidean", p = 2,
    k = 3, dimension = 2, folds = 1, show_ids = FALSE,
    show_ellipses = FALSE,
    col_group = NULL, col_order = NULL,
    col_color = NULL, col_fill = NULL, col_shape = NULL,
    col_size = NULL,
    col_alpha = NULL,
    color_brewer = NULL, fill_brewer = NULL,
    size_manual = NULL, shape_manual = NULL, alpha_manual = NULL,
    scale_log2r = TRUE, complete_cases = FALSE,
    filepath = NULL, filename = NULL,
    center_features = TRUE, scale_features = TRUE,
    theme = NULL, anal_type = "MDS",
    ...) {
  stopifnot(vapply(
    list(
      scale_log2r, complete_cases, adjEucDist,
      show_ids, show_ellipses,
      center_features, scale_features
    ),
    function(x) is.logical(x) && length(x) == 1L && !is.na(x),
    logical(1L)
  ))
  
  stopifnot(
    is.numeric(p), length(p) == 1L, !is.na(p),
    is.numeric(k), length(k) == 1L, !is.na(k),
    is.numeric(dimension), length(dimension) == 1L, !is.na(dimension)
  )
  
  if (is.null(label_scheme_sub) || !nrow(label_scheme_sub)) {
    stop("Empty metadata.", call. = FALSE)
  }
  
  if (is.null(df) || !is.data.frame(df)) {
    stop("'df' must be a non-null data frame or tibble.", call. = FALSE)
  }
  
  if (is.null(filename) || !nzchar(filename)) {
    stop("'filename' is required for plotMDS().", call. = FALSE)
  }
  
  if (isTRUE(complete_cases)) {
    df <- my_complete_cases(df, scale_log2r, label_scheme_sub)
  }
  
  dots <- rlang::enexprs(...)
  dot_names <- names(dots) %||% rep("", length(dots))
  is_lang <- vapply(dots, is.language, logical(1L))
  
  filter_dots <- dots[is_lang & grepl("^filter_", dot_names)]
  arrange_dots <- dots[is_lang & grepl("^arrange_", dot_names)]
  drop_expr_names <- unique(c(names(filter_dots), names(arrange_dots)))
  drop_expr_names <- drop_expr_names[nzchar(drop_expr_names)]
  if (length(drop_expr_names)) {
    dots <- dots[!names(dots) %in% drop_expr_names]
  }
  
  anal_arg_names <- c(
    "d", "k", "eig", "add", "x.ret", "list.", # cmdscale
    "y", "maxit", "trace", "tol", # isoMDS
    "x", "method", "diag", "upper", "p", "m" # dist
  )
  anal_dots <- dots[names(dots) %in% anal_arg_names]
  
  if (length(anal_dots)) {
    dots <- dots[!names(dots) %in% names(anal_dots)]
  }
  
  automated_warnings <- c(
    x = "Argument `x` in `dist()` automated.",
    diag = "Argument `diag` in `dist()` automated.",
    upper = "Argument `upper` in `dist()` automated.",
    m = "Argument `m` in `dist()` not used.",
    d = "Distance object `d` automated.",
    eig = "Argument `eig` in `cmdscale()` automated.",
    x.ret = "Argument `x.ret` in `cmdscale()` automated.",
    list. = "Argument `list.` in `cmdscale()` automated.",
    y = "Argument `y` in `isoMDS()` automated."
  )
  
  for (nm in names(automated_warnings)) {
    if (!is.null(anal_dots[[nm]])) {
      warning(automated_warnings[[nm]], call. = FALSE)
    }
  }
  
  reserved_anal_args <- c("x", "method", "diag", "upper", "p", "m", "d", "k", "eig", "x.ret", "list.", "y")
  anal_dots <- anal_dots[!names(anal_dots) %in% reserved_anal_args]
  
  fn_prefix <- tools::file_path_sans_ext(filename)
  
  df <- df |>
    filters_in_call(!!!filter_dots) |>
    arrangers_in_call(!!!arrange_dots) |>
    scoreMDS(
      id = id,
      label_scheme_sub = label_scheme_sub,
      anal_type = anal_type,
      scale_log2r = scale_log2r,
      center_features = center_features,
      scale_features = scale_features,
      dist_co = dist_co,
      adjEucDist = adjEucDist,
      choice = choice,
      method = method,
      p = p,
      k = k,
      col_group = col_group,
      folds = folds,
      out_file = file.path(filepath, paste0(fn_prefix, "_res.txt")),
      !!!anal_dots
    )
  
  has_col <- function(col_nm) {
    is.character(col_nm) && length(col_nm) == 1L && !is.na(col_nm) &&
      nzchar(col_nm) && col_nm != "." && col_nm %in% names(df)
  }
  
  ok_col_group <- has_col(col_group)
  ok_col_color <- has_col(col_color)
  ok_col_fill <- has_col(col_fill)
  ok_col_shape <- has_col(col_shape)
  ok_col_alpha <- has_col(col_alpha)
  ok_col_size <- has_col(col_size)
  ok_col_order <- has_col(col_order)
  
  if (ok_col_order) {
    df <- df |> dplyr::arrange(.data[[col_order]])
    
    for (col_nm in c(col_group, col_color, col_fill, col_shape, col_size, col_alpha)) {
      if (has_col(col_nm)) {
        lvls <- unique(df[[col_nm]])
        df <- df |> dplyr::mutate(!!col_nm := factor(.data[[col_nm]], levels = lvls))
      }
    }
  }
  
  df$Label <- if ("Sample_ID" %in% names(df)) {
    df$Sample_ID
  } else if (!is.null(id) && id %in% names(df)) {
    df[[id]]
  } else {
    df[[1L]]
  }
  
  if (!ok_col_color) col_color <- NULL
  if (!ok_col_fill) col_fill <- NULL
  if (!ok_col_shape) col_shape <- NULL
  if (!ok_col_size) col_size <- NULL
  if (!ok_col_alpha) col_alpha <- NULL
  
  proteoq_mds_theme <- ggplot2::theme_bw() + ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 0, vjust = 0.5, size = 16),
    axis.text.y = ggplot2::element_text(angle = 0, vjust = 0.5, size = 16),
    axis.title.x = ggplot2::element_text(colour = "black", size = 18),
    axis.title.y = ggplot2::element_text(colour = "black", size = 18),
    plot.title = ggplot2::element_text(face = "bold", colour = "black", size = 20, hjust = 0.5, vjust = 0.5),
    panel.grid.major.x = ggplot2::element_blank(),
    panel.grid.minor.x = ggplot2::element_blank(),
    panel.grid.major.y = ggplot2::element_blank(),
    panel.grid.minor.y = ggplot2::element_blank(),
    legend.key = ggplot2::element_rect(colour = NA, fill = "transparent"),
    legend.background = ggplot2::element_rect(colour = NA, fill = "transparent"),
    legend.title = ggplot2::element_blank(),
    legend.text = ggplot2::element_text(colour = "black", size = 14),
    legend.text.align = 0,
    legend.box = NULL
  )
  
  if (is.null(theme)) {
    theme <- proteoq_mds_theme
  }
  
  if (dimension < 2L) {
    warning("The `dimension` increased from ", dimension, " to a minimum of 2.", call. = FALSE)
    dimension <- 2L
  }
  
  max_dim <- sum(grepl("^Coordinate\\.[0-9]+$", names(df)))
  if (max_dim < 2L) {
    stop("At least two 'Coordinate.<n>' columns are required to plot MDS.", call. = FALSE)
  }
  
  if (dimension > max_dim) {
    warning("The `dimension` decreased from ", dimension, " to a maximum of ", max_dim, ".", call. = FALSE)
    dimension <- max_dim
  }
  
  cols <- paste0("Coordinate.", seq_len(dimension))
  cols <- cols[cols %in% names(df)]
  col_labs <- gsub("\\.", " ", cols)
  
  aes_list <- list()
  if (dimension <= 2L) {
    aes_list$x <- rlang::expr(.data[["Coordinate.1"]])
    aes_list$y <- rlang::expr(.data[["Coordinate.2"]])
  }
  if (!is.null(col_color)) aes_list$colour <- rlang::expr(.data[[col_color]])
  if (!is.null(col_shape)) aes_list$shape <- rlang::expr(.data[[col_shape]])
  if (!is.null(col_fill)) aes_list$fill <- rlang::expr(.data[[col_fill]])
  if (!is.null(col_size)) aes_list$size <- rlang::expr(.data[[col_size]])
  if (!is.null(col_alpha)) aes_list$alpha <- rlang::expr(.data[[col_alpha]])
  
  mapping_var <- do.call(ggplot2::aes, aes_list)
  mapped_names <- names(mapping_var)
  
  for (col_nm in c(col_color, col_fill, col_shape, col_size, col_alpha)) {
    if (!is.null(col_nm) && anyNA(df[[col_nm]])) {
      warning("NA/incomplete aesthetics in column `", col_nm, "`.\n", call. = FALSE)
    }
  }
  
  fix_args <- list(colour = NA, fill = NA, shape = 21, size = 4, alpha = 0.9)
  fix_args <- fix_args[!names(fix_args) %in% mapped_names]
  fix_args$stroke <- 0.5
  
  if (dimension > 2L) {
    p <- GGally::ggpairs(
      df,
      axisLabels = "internal",
      columns = cols,
      mapping = mapping_var,
      columnLabels = col_labs,
      labeller = ggplot2::label_wrap_gen(10),
      title = "",
      lower = list(
        continuous = GGally::wrap(
          geom_lower_text,
          params = fix_args,
          show_ids = show_ids,
          size = 3
        )
      ),
      upper = "blank"
    )
    
    p <- p + theme
    
    for (x in 2:dimension) {
      for (y in 1:(x - 1)) {
        if (!is.null(fill_brewer)) {
          p[x, y] <- p[x, y] + ggplot2::scale_fill_brewer(palette = fill_brewer)
        }
        if (!is.null(color_brewer)) {
          p[x, y] <- p[x, y] + ggplot2::scale_color_brewer(palette = color_brewer)
        }
        if (!is.null(col_size) && !is.null(size_manual)) {
          check_aes_length(label_scheme_sub, col_size, "size_manual", size_manual)
          p[x, y] <- p[x, y] + ggplot2::scale_size_manual(values = size_manual)
        }
        if (!is.null(col_shape) && !is.null(shape_manual)) {
          check_aes_length(label_scheme_sub, col_shape, "shape_manual", shape_manual)
          p[x, y] <- p[x, y] + ggplot2::scale_shape_manual(values = shape_manual)
        }
        if (!is.null(col_alpha) && !is.null(alpha_manual)) {
          check_aes_length(label_scheme_sub, col_alpha, "alpha_manual", alpha_manual)
          p[x, y] <- p[x, y] + ggplot2::scale_alpha_manual(values = alpha_manual)
        }
        if (isTRUE(show_ellipses) && ok_col_group) {
          if (anyNA(label_scheme_sub[[col_group]])) {
            warning("(Partial) NA aesthetics under column `", col_group, "` in expt_smry.xlsx", call. = FALSE)
          }
          p[x, y] <- p[x, y] + ggplot2::stat_ellipse(
            data = df,
            mapping = ggplot2::aes(
              x = .data[[paste0("Coordinate.", y)]],
              y = .data[[paste0("Coordinate.", x)]],
              fill = .data[[col_group]]
            ),
            geom = "polygon",
            alpha = 0.4,
            show.legend = FALSE
          )
        }
      }
    }
  } else {
    p <- ggplot2::ggplot() +
      rlang::eval_tidy(
        rlang::quo(
          ggplot2::geom_point(
            data = df,
            mapping = mapping_var,
            !!!fix_args
          )
        )
      ) +
      ggplot2::coord_fixed()
    
    check_ggplot_aes(p)
    
    if (isTRUE(show_ellipses) && ok_col_group) {
      if (anyNA(label_scheme_sub[[col_group]])) {
        warning("(Partial) NA aesthetics under column `", col_group, "` in expt_smry.xlsx", call. = FALSE)
      }
      
      p <- p + ggplot2::stat_ellipse(
        data = df,
        mapping = ggplot2::aes(
          x = .data[["Coordinate.1"]],
          y = .data[["Coordinate.2"]],
          fill = .data[[col_group]]
        ),
        geom = "polygon",
        alpha = 0.4,
        show.legend = FALSE
      )
    }
    
    if (isTRUE(show_ids)) {
      p <- p + ggplot2::geom_text(
        data = df,
        mapping = ggplot2::aes(
          x = .data[["Coordinate.1"]],
          y = .data[["Coordinate.2"]],
          label = .data[["Label"]]
        ),
        color = "gray",
        size = 3
      )
    }
    
    p <- p + ggplot2::labs(title = "", x = col_labs[1], y = col_labs[2]) + theme
    
    if (length(fill_brewer)) p <- p + ggplot2::scale_fill_brewer(palette = fill_brewer)
    if (length(color_brewer)) p <- p + ggplot2::scale_color_brewer(palette = color_brewer)
    
    if (!is.null(col_size) && length(size_manual)) {
      check_aes_length(label_scheme_sub, col_size, "size_manual", size_manual)
      p <- p + ggplot2::scale_size_manual(values = size_manual)
    }
    
    if (!is.null(col_shape) && length(shape_manual)) {
      check_aes_length(label_scheme_sub, col_shape, "shape_manual", shape_manual)
      p <- p + ggplot2::scale_shape_manual(values = shape_manual)
    }
    
    if (!is.null(col_alpha) && length(alpha_manual)) {
      check_aes_length(label_scheme_sub, col_alpha, "alpha_manual", alpha_manual)
      p <- p + ggplot2::scale_alpha_manual(values = alpha_manual)
    }
  }
  
  ggsave_dots <- set_ggsave_dots(dots, c("filename", "plot"))
  rlang::eval_tidy(
    rlang::quo(
      ggplot2::ggsave(
        filename = file.path(filepath, gg_imgname(filename)),
        plot = p,
        !!!ggsave_dots
      )
    )
  )
  
  invisible(df)
}


#' Plot Sample-to-Sample Euclidean Distance Heatmap
#'
#' Computes pairwise sample distances via `scoreEucDist()` and renders a
#' clustered distance heatmap with optional column annotations using
#' `my_pheatmap()`.
#'
#' @param adjEucDist Logical; if `TRUE`, adjusts Euclidean distances in
#'   `scoreEucDist()` (default `FALSE`).
#' @param annot_cols Optional character vector of column names in metadata used
#'   to build column annotations via `colAnnot()`.
#' @param annot_colnames Optional character vector of display names replacing
#'   `colnames(annotation_col)` when matching `annot_cols`.
#' @param anal_type Character scalar identifying the analysis type (default
#'   `"EucDist"`).
#' @param ... Additional arguments including `filter_*` / `arrange_*`
#'   expressions and `my_pheatmap()` / `pheatmap::pheatmap()` options.
#'
#' @inheritParams prnEucDist
#' @inheritParams info_anal
#' @inheritParams gspaTest
#'
#' @return Invisibly returns the result of `my_pheatmap()`.
#' @import dplyr ggplot2 pheatmap
#' @importFrom magrittr %>% %T>% %$% %<>%
#' @noRd
plotEucDist <- function(
    df = NULL, id = NULL, label_scheme_sub = NULL, adjEucDist = FALSE,
    scale_log2r = TRUE, complete_cases = FALSE,
    annot_cols = NULL, annot_colnames = NULL,
    filepath = NULL, filename = NULL, anal_type = "EucDist",
    ...) {
  stopifnot(vapply(
    list(scale_log2r, complete_cases, adjEucDist),
    function(x) is.logical(x) && length(x) == 1L && !is.na(x),
    logical(1L)
  ))
  
  if (is.null(label_scheme_sub) || !nrow(label_scheme_sub)) {
    stop("Empty metadata.", call. = FALSE)
  }
  
  if (is.null(df) || !is.data.frame(df)) {
    stop("'df' must be a non-null data frame or tibble.", call. = FALSE)
  }
  
  if (is.null(filename) || !nzchar(filename)) {
    stop("'filename' is required for plotEucDist().", call. = FALSE)
  }
  
  if (isTRUE(complete_cases)) {
    df <- my_complete_cases(df, scale_log2r, label_scheme_sub)
  }
  
  id_expr <- rlang::enexpr(id)
  dots <- rlang::enexprs(...)
  dot_names <- names(dots) %||% rep("", length(dots))
  is_lang <- vapply(dots, is.language, logical(1L))
  
  filter_dots <- dots[is_lang & grepl("^filter_", dot_names)]
  arrange_dots <- dots[is_lang & grepl("^arrange_", dot_names)]
  
  drop_names <- unique(c(names(filter_dots), names(arrange_dots)))
  drop_names <- drop_names[nzchar(drop_names)]
  if (length(drop_names)) {
    dots <- dots[!names(dots) %in% drop_names]
  }
  
  D <- df %>%
    filters_in_call(!!!filter_dots) %>%
    arrangers_in_call(!!!arrange_dots) %>%
    scoreEucDist(
      id = !!id_expr,
      label_scheme_sub = label_scheme_sub,
      anal_type = anal_type,
      scale_log2r = scale_log2r,
      adjEucDist = adjEucDist
    )
  
  stopifnot(is.matrix(D))
  
  n_color <- 500L
  xmin <- 0
  xmax <- ceiling(max(as.vector(D), na.rm = TRUE))
  x_margin <- xmax / 10
  color_breaks <- c(
    seq(xmin, x_margin, length.out = n_color / 2)[seq_len(n_color / 2 - 1L)],
    seq(x_margin, xmax, length.out = n_color / 2)[2:(n_color / 2)]
  )
  
  mypalette <- if (is.null(dots$color)) {
    grDevices::colorRampPalette(c("blue", "white", "red"))(n_color)
  } else {
    rlang::eval_tidy(dots$color, env = rlang::caller_env())
  }
  
  if (is.null(annot_cols)) {
    annotation_col <- NA
  } else {
    annotation_col <- colAnnot(annot_cols = annot_cols, sample_ids = rownames(D))
    if (is.data.frame(annotation_col) || is.matrix(annotation_col)) {
      idx <- which(annot_cols %in% colnames(annotation_col))
      annot_cols <- annot_cols[idx]
      if (!is.null(annot_colnames) && length(annot_colnames) >= max(c(idx, 0L))) {
        annot_colnames <- annot_colnames[idx]
      }
      if (!is.null(annot_colnames) && length(annot_colnames) == ncol(annotation_col)) {
        colnames(annotation_col) <- annot_colnames
      }
    }
  }
  
  annotation_colors <- if (is.null(dots$annotation_colors)) {
    setHMColor(annotation_col)
  } else if (length(dots$annotation_colors) == 1L && is.na(dots$annotation_colors)) {
    NA
  } else {
    rlang::eval_tidy(dots$annotation_colors, env = rlang::caller_env())
  }
  
  reserved_dot_names <- c(
    "mat", "filename", "annotation_col", "color",
    "annotation_colors", "breaks"
  )
  dots <- dots[!names(dots) %in% reserved_dot_names]
  
  n_TMT_sets <- n_TMT_sets(label_scheme_sub)
  max_width <- 77
  
  width_val <- if (is.null(dots$width)) {
    min(10 * n_TMT_sets * 1.2, max_width)
  } else {
    rlang::eval_tidy(dots$width, env = rlang::caller_env())
  }
  
  dots$width <- width_val
  
  if (is.numeric(width_val) && width_val >= max_width) {
    message("The width for the graphic device is ", width_val, " inches or more.")
    stop("Please consider a smaller `cellwidth`.", call. = FALSE)
  }
  
  out_file <- file.path(filepath, gg_imgname(filename))
  
  rlang::eval_tidy(
    rlang::quo(
      my_pheatmap(
        mat = D,
        filename = out_file,
        annotation_col = annotation_col,
        annotation_row = NA,
        color = mypalette,
        annotation_colors = annotation_colors,
        breaks = color_breaks,
        !!!dots
      )
    )
  )
}


#' Compute Multidimensional Scaling (MDS) Coordinates
#'
#' Prepares feature matrices via `prepDM()` and `prep_folded_tdata()`, computes
#' sample distance matrices, runs classical (`stats::cmdscale()`) or Kruskal
#' non-metric (`MASS::isoMDS()`) MDS, merges metadata, and writes the
#' coordinate table to `out_file`.
#'
#' @param out_file Character path to the output tab-delimited file written via
#'   `readr::write_tsv()`.
#' @param dist_co Numeric distance threshold; pairwise feature differences
#'   smaller than `dist_co` are masked before computing distances (default
#'   `log2(1)`).
#' @param adjEucDist Logical; if `TRUE` and `method == "euclidean"`, scales
#'   cross-`TMT_Set` distances by `1 / sqrt(2)` (default `FALSE`).
#' @param choice Character scalar selecting `"cmdscale"` or `"isoMDS"`
#'   (default `"cmdscale"`).
#' @param method Character scalar distance metric passed to `stats::dist()`
#'   (default `"euclidean"`).
#' @param p Numeric power parameter for Minkowski distance and `MASS::isoMDS()`
#'   (default `2L`).
#' @param k Integer number of MDS coordinates to retain (default `3L`).
#' @param col_group Optional column name in metadata/data frame used for
#'   grouping during folded data preparation.
#' @param folds Integer number of folds passed to `prep_folded_tdata()`.
#' @param ... Additional arguments forwarded to `stats::cmdscale()` or
#'   `MASS::isoMDS()`.
#'
#' @inheritParams prnMDS
#' @inheritParams info_anal
#' @inheritParams gspaTest
#'
#' @return A data frame of MDS coordinates combined with metadata via
#'   `cmbn_meta()`, invisibly written to `out_file`.
#' @import dplyr
#' @importFrom MASS isoMDS
#' @importFrom magrittr %>% %T>% %$% %<>%
scoreMDS <- function(
    df, id, label_scheme_sub, anal_type, scale_log2r,
    center_features, scale_features,
    dist_co = log2(1), adjEucDist = FALSE,
    choice = "cmdscale",
    method = "euclidean",
    p = 2L, k = 3L, col_group = NULL, folds = 1L, out_file = NULL, ...) {
  dots <- rlang::enexprs(...)
  
  if (is.null(df) || !is.data.frame(df) || nrow(df) <= 50L) {
    stop("Need more than 50 entries for MDS.", call. = FALSE)
  }
  
  if (is.null(label_scheme_sub) || !nrow(label_scheme_sub)) {
    stop("Empty metadata.", call. = FALSE)
  }
  
  if (!is.numeric(dist_co) || length(dist_co) != 1L || is.na(dist_co) || dist_co < 0) {
    stop("`dist_co` must be a single non-negative number.", call. = FALSE)
  }
  
  choice <- match.arg(choice, choices = c("cmdscale", "isoMDS"))
  
  df <- prepDM(
    df = df,
    id = id,
    scale_log2r = scale_log2r,
    sub_grp = label_scheme_sub$Sample_ID,
    anal_type = anal_type,
    rm_allna = TRUE
  ) %>%
    .$log2R
  
  nms <- names(df)
  
  label_scheme_sub <- label_scheme_sub %>%
    dplyr::filter(.data[["Sample_ID"]] %in% nms)
  
  res <- prep_folded_tdata(df, folds, label_scheme_sub, col_group)
  df_t <- res$df_t
  ls_sub <- res$ls_sub
  rm(list = "res")
  
  has_col_group <- is.character(col_group) &&
    length(col_group) == 1L &&
    !is.na(col_group) &&
    nzchar(col_group) &&
    col_group %in% names(df_t)
  
  if (has_col_group) {
    df_t <- df_t %>% dplyr::select(-dplyr::all_of(col_group))
  }
  
  stopifnot(vapply(df_t, is.numeric, logical(1L)))
  
  if (isTRUE(scale_features)) {
    df_t <- df_t %>% scale(center = isTRUE(center_features), scale = TRUE)
  } else if (isTRUE(center_features)) {
    message("Distance measures not affected by data centering.")
    df_t <- df_t %>% sweep(2L, colMeans(., na.rm = TRUE), "-")
  }
  
  if (dist_co > 0) {
    D <- local({
      len <- nrow(df_t)
      D_mat <- matrix(NA_real_, ncol = len, nrow = len)
      colnames(D_mat) <- rownames(D_mat) <- rownames(df_t)
      
      for (i in seq_len(len)) {
        for (j in seq_len(i)) {
          x_i <- df_t[i, ]
          x_j <- df_t[j, ]
          oks <- !is.na(x_i) & !is.na(x_j) & (abs(x_i - x_j) < dist_co)
          
          x_i[oks] <- NA_real_
          x_j[oks] <- NA_real_
          
          if (any(!is.na(x_i) & !is.na(x_j))) {
            x <- rbind(x_i, x_j)
            val <- stats::dist(
              x = x,
              method = method,
              diag = TRUE,
              upper = TRUE,
              p = p
            )[1L]
            D_mat[j, i] <- D_mat[i, j] <- val
          }
        }
        
        D_mat[i, i] <- 0
      }
      
      D_mat
    })
  } else if (identical(dist_co, 0)) {
    D <- as.matrix(stats::dist(
      x = df_t,
      method = method,
      diag = TRUE,
      upper = TRUE,
      p = p
    ))
  }
  
  if (anyNA(D)) {
    stop(
      "Distance cannot be calculated between one or more sample pairs.\n",
      "Check entries under the column corresponding to `col_select` in metadata.",
      call. = FALSE
    )
  }
  
  if (isTRUE(adjEucDist) && identical(method, "euclidean")) {
    D <- local({
      annot_df <- colAnnot(annot_cols = "TMT_Set", sample_ids = nms)
      if (is.data.frame(annot_df) && "TMT_Set" %in% names(annot_df) && nrow(annot_df) > 0L) {
        expanded_annot <- annot_df[rep(seq_len(nrow(annot_df)), length.out = ncol(D)), , drop = FALSE]
        tmt_sets <- expanded_annot[["TMT_Set"]]
        for (i in seq_len(ncol(D))) {
          for (j in seq_len(ncol(D))) {
            if (!is.na(tmt_sets[i]) && !is.na(tmt_sets[j]) && !identical(tmt_sets[i], tmt_sets[j])) {
              D[i, j] <- D[i, j] / sqrt(2)
            }
          }
        }
      }
      D
    })
  }
  
  if (identical(choice, "cmdscale")) {
    cmdscale_dots <- dots[names(dots) %in% c("eig", "add", "x.ret", "list.")]
    cmdscale_dots$list. <- TRUE
    
    mds_res <- rlang::eval_tidy(
      rlang::quo(stats::cmdscale(d = D, k = k, !!!cmdscale_dots))
    )
    df_mds <- as.data.frame(mds_res$points)
  } else {
    isomds_dots <- dots[names(dots) %in% c("y", "maxit", "trace", "tol")]
    isomds_dots$y <- NULL
    
    mds_res <- rlang::eval_tidy(
      rlang::quo(MASS::isoMDS(d = D, k = k, p = p, !!!isomds_dots))
    )
    df_mds <- as.data.frame(mds_res$points)
  }
  
  out_df <- df_mds %>%
    `colnames<-`(paste0("Coordinate.", seq_len(ncol(.)))) %>%
    tibble::rownames_to_column("Sample_ID") %>%
    dplyr::select(which(not_all_zero(.))) %>%
    `rownames<-`(NULL) %>%
    tibble::column_to_rownames(var = "Sample_ID") %>%
    cmbn_meta(ls_sub)
  
  if (!is.null(out_file) && nzchar(out_file)) {
    dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
    readr::write_tsv(out_df, out_file)
  }
  
  out_df
}


#' Prepares Folded, Transposed Feature Matrices
#'
#' Transposes feature-by-sample matrices into sample-by-feature tables,
#' optionally splitting features across `folds` resampling folds and attaching
#' group metadata for downstream ordination (such as MDS or LDA).
#'
#' @param df Input data frame or matrix with features in rows and samples in
#'   columns.
#' @param label_scheme_sub Metadata data frame containing `Sample_ID` and the
#'   grouping column specified by `col_group`.
#' @param col_group Optional single column name in `label_scheme_sub` used to
#'   attach group labels to the transposed table.
#' @param folds Positive integer number of folds (default `1L`).
#'
#' @inheritParams prnPCA
#' @inheritParams anal_pepNMF
#'
#' @return Invisibly returns a list with elements `df_t` (transposed data
#'   frame with optional group column and row names `nms_smpl`) and `ls_sub`
#'   (aligned metadata subset).
#' @import dplyr
#' @importFrom magrittr %>% %T>% %$% %<>%
#' @noRd
prep_folded_tdata <- function(df, folds = 1L, label_scheme_sub, col_group = NULL) {
  if (is.null(df) || (!is.data.frame(df) && !is.matrix(df))) {
    stop("'df' must be a data frame or matrix.", call. = FALSE)
  }
  
  if (!is.numeric(folds) || length(folds) != 1L || is.na(folds) || folds < 1) {
    stop("'folds' must be a single number greater than or equal to 1.", call. = FALSE)
  }
  folds <- as.integer(folds)
  
  if (is.null(label_scheme_sub) || !is.data.frame(label_scheme_sub) || !nrow(label_scheme_sub)) {
    stop("'label_scheme_sub' must be a non-empty data frame.", call. = FALSE)
  }
  
  if (!"Sample_ID" %in% names(label_scheme_sub)) {
    stop("'label_scheme_sub' must contain a 'Sample_ID' column.", call. = FALSE)
  }
  
  nms <- colnames(df)
  if (is.null(nms) || !length(nms)) {
    nms <- names(df)
  }
  n_rows <- nrow(df)
  
  if (folds == 1L) {
    nms_smpl <- nms
    ls_sub <- label_scheme_sub
    df_t <- t(df)
  } else {
    n_feats <- floor(n_rows / folds)
    if (n_feats < 1L) {
      stop("Not enough rows in 'df' (", n_rows, ") for ", folds, " folds.", call. = FALSE)
    }
    
    nms_feat <- paste0("x.", seq_len(n_feats))
    nms_smpl <- paste(
      rep(nms, times = folds),
      rep(seq_len(folds), each = length(nms)),
      sep = "."
    )
    
    ls_sub <- label_scheme_sub[rep(seq_len(nrow(label_scheme_sub)), times = folds), , drop = FALSE]
    ls_sub$Sample_ID <- nms_smpl
    
    df_t <- purrr::map(seq_len(folds), function(fold_idx) {
      sampled_idx <- sample.int(n_rows, size = n_feats, replace = FALSE)
      sub_mat <- df[sampled_idx, , drop = FALSE]
      rownames(sub_mat) <- nms_feat
      t(sub_mat)
    }) %>%
      do.call(rbind, .)
  }
  
  out_df <- as.data.frame(df_t, check.names = FALSE)
  out_df$Sample_ID <- rep(nms, times = folds)
  
  has_col_group <- is.character(col_group) &&
    length(col_group) == 1L &&
    !is.na(col_group) &&
    nzchar(col_group) &&
    col_group != "." &&
    col_group %in% names(label_scheme_sub)
  
  if (has_col_group) {
    meta_grp <- label_scheme_sub %>%
      dplyr::select(dplyr::all_of(c("Sample_ID", col_group))) %>%
      dplyr::distinct(.data[["Sample_ID"]], .keep_all = TRUE)
    
    out_df <- out_df %>%
      dplyr::left_join(meta_grp, by = "Sample_ID")
  }
  
  out_df <- out_df %>%
    dplyr::select(-dplyr::all_of("Sample_ID"))
  
  if (length(nms_smpl) == nrow(out_df)) {
    rownames(out_df) <- nms_smpl
  }
  
  invisible(list(df_t = out_df, ls_sub = ls_sub))
}


#' Scores Pairwise Euclidean Distances Across Samples
#'
#' Prepares feature intensities via `prepDM()`, computes pairwise Euclidean
#' distances across samples with `stats::dist()`, and optionally adjusts
#' cross-`TMT_Set` distances when `adjEucDist = TRUE`.
#'
#' @param df Input data frame containing quantitative feature columns and
#'   identifier columns.
#' @param id Feature identifier column name or symbol passed to `prepDM()`.
#' @param label_scheme_sub Sample metadata data frame containing `Sample_ID`
#'   (and `TMT_Set` when `adjEucDist = TRUE`).
#' @param anal_type Character scalar identifying the analysis type passed to
#'   `prepDM()`.
#' @param scale_log2r Logical; controls `log2` ratio scaling in `prepDM()`.
#' @param adjEucDist Logical; if `TRUE`, scales distances between samples from
#'   different `TMT_Set` groups by `1 / sqrt(2)` (default `FALSE`).
#' @param ... Additional arguments reserved for callers.
#'
#' @inheritParams prnEucDist
#' @inheritParams info_anal
#' @inheritParams gspaTest
#'
#' @return Invisibly returns a square numeric `matrix` of pairwise sample
#'   Euclidean distances.
#' @import dplyr
#' @importFrom magrittr %>% %T>% %$% %<>%
#' @noRd
scoreEucDist <- function(
    df, id, label_scheme_sub, anal_type,
    scale_log2r, adjEucDist = FALSE, ...) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) <= 50L) {
    stop("Need more than 50 entries for distance calculations.", call. = FALSE)
  }
  
  if (is.null(label_scheme_sub) || !is.data.frame(label_scheme_sub) || !nrow(label_scheme_sub)) {
    stop("Empty metadata.", call. = FALSE)
  }
  
  if (!"Sample_ID" %in% names(label_scheme_sub)) {
    stop("Metadata must contain a 'Sample_ID' column.", call. = FALSE)
  }
  
  id_expr <- rlang::enexpr(id)
  id_val <- if (is.null(id_expr)) {
    NULL
  } else if (is.character(id_expr) && length(id_expr) == 1L) {
    id_expr
  } else if (is.symbol(id_expr)) {
    rlang::as_string(id_expr)
  } else {
    rlang::as_string(rlang::eval_tidy(id_expr))
  }
  
  dm_out <- prepDM(
    df = df,
    id = id_val,
    scale_log2r = scale_log2r,
    sub_grp = label_scheme_sub$Sample_ID,
    anal_type = anal_type,
    rm_allna = TRUE
  )
  
  mat_log2r <- dm_out$log2R
  if (is.null(mat_log2r) || ncol(mat_log2r) < 2L) {
    stop("At least two samples are required for distance calculations.", call. = FALSE)
  }
  
  d_obj <- stats::dist(t(mat_log2r), method = "euclidean", diag = TRUE, upper = TRUE)
  
  if (anyNA(d_obj)) {
    stop("Distance cannot be calculated for one or more sample pairs.", call. = FALSE)
  }
  
  D <- as.matrix(d_obj)
  
  if (isTRUE(adjEucDist)) {
    D <- local({
      annot_df <- colAnnot(annot_cols = "TMT_Set", sample_ids = colnames(D))
      if (
        is.data.frame(annot_df) &&
        "TMT_Set" %in% names(annot_df) &&
        nrow(annot_df) == ncol(D)
      ) {
        tmt_sets <- annot_df[["TMT_Set"]]
        for (i in seq_len(ncol(D))) {
          for (j in seq_len(ncol(D))) {
            if (!is.na(tmt_sets[i]) && !is.na(tmt_sets[j]) && !identical(tmt_sets[i], tmt_sets[j])) {
              D[i, j] <- D[i, j] / sqrt(2)
            }
          }
        }
      }
      D
    })
  }
  
  invisible(D)
}


#' MDS Plots for Peptide Log2 Fold Changes
#'
#' `pepMDS` visualizes the multidimensional scaling (MDS) of peptide
#' `log2FC` / log2 ratios via `info_anal()` and `plotMDS()`.
#'
#' @rdname prnMDS
#'
#' @import purrr
#' @export
pepMDS <- function(
    dat_dir = NULL,
    col_select = NULL, col_group = NULL, col_order = NULL,
    col_color = NULL, col_fill = NULL, col_shape = NULL,
    col_size = NULL, col_alpha = NULL, color_brewer = NULL,
    fill_brewer = NULL, size_manual = NULL, shape_manual = NULL,
    alpha_manual = NULL, choice = c("cmdscale", "isoMDS"),
    scale_log2r = TRUE, complete_cases = FALSE, impute_na = FALSE,
    dist_co = log2(1), adjEucDist = FALSE,
    method = "euclidean", p = 2, k = 3, dimension = 2, folds = 1,
    center_features = TRUE, scale_features = TRUE,
    show_ids = TRUE, show_ellipses = FALSE,
    df = NULL, filepath = NULL, filename = NULL,
    theme = NULL, ...) {
  if (is.null(dat_dir)) {
    dat_dir <- get_gl_dat_dir()
  }
  
  if (is.null(filepath)) {
    filepath <- file.path(dat_dir, "Peptide", "MDS")
  }
  
  old_warn <- getOption("warn")
  old_partial <- getOption("warnPartialMatchArgs")
  options(warn = 1L, warnPartialMatchArgs = TRUE)
  on.exit(options(warn = old_warn, warnPartialMatchArgs = old_partial), add = TRUE)
  
  check_dots(c("id", "df2", "anal_type"), ...)
  check_deprecated_args(list(c("classical", "choice")), ...)
  
  purrr::walk2(
    eval(formals(pepMDS)[["choice"]]),
    list(c("d", "k"), c("d", "k", "p")),
    ~ check_formalArgs("pepMDS", .x, .y)
  )
  
  check_formalArgs("pepMDS", "dist", c("method", "p"))
  
  choice <- match.arg(choice)
  
  id <- tryCatch(
    match_call_arg("normPSM", "group_psm_by"),
    error = function(e) "pep_seq_mod"
  )
  stopifnot(length(id) == 1L, id %in% c("pep_seq", "pep_seq_mod"))
  scale_log2r <- match_logi_gv("scale_log2r", scale_log2r)
  
  dir.create(file.path(filepath, "log"), recursive = TRUE, showWarnings = FALSE)
  
  reload_expts()
  
  runner <- info_anal(
    id = id,
    col_select = col_select,
    col_group = col_group,
    col_order = col_order,
    col_color = col_color,
    col_fill = col_fill,
    col_shape = col_shape,
    col_size = col_size,
    col_alpha = col_alpha,
    color_brewer = color_brewer,
    fill_brewer = fill_brewer,
    size_manual = size_manual,
    shape_manual = shape_manual,
    alpha_manual = alpha_manual,
    scale_log2r = scale_log2r,
    complete_cases = complete_cases,
    impute_na = impute_na,
    df = df,
    df2 = NULL,
    filepath = filepath,
    filename = filename,
    anal_type = "MDS"
  )
  
  if (!is.function(runner)) {
    return(invisible(runner))
  }
  
  runner(
    choice = choice,
    dist_co = dist_co,
    adjEucDist = adjEucDist,
    method = method,
    p = p,
    k = k,
    dimension = dimension,
    folds = folds,
    show_ids = show_ids,
    show_ellipses = show_ellipses,
    center_features = center_features,
    scale_features = scale_features,
    theme = theme,
    ...
  )
}


#' MDS Plots for Protein Log2 Fold Changes
#'
#' `prnMDS` computes and visualizes multidimensional scaling (MDS) of protein
#' `log2FC` / log2 ratios via `info_anal()` and `plotMDS()`.
#'
#' A distance matrix of feature intensities or fold changes is computed via
#' `stats::dist()`, followed by metric (`stats::cmdscale()`) or non-metric
#' (`MASS::isoMDS()`) MDS. Note that `center_features` alone does not alter
#' `stats::dist()` distances; together with `scale_features`, it controls
#' `base::scale()` preprocessing.
#'
#' @param adjEucDist Logical; if `TRUE`, scales inter-plex Euclidean distances
#'   by `1 / sqrt(2)` when `method = "euclidean"`. Default is `FALSE`.
#' @param method Character string specifying the distance metric for
#'   `stats::dist()`, one of `"euclidean"`, `"maximum"`, `"manhattan"`,
#'   `"canberra"`, or `"binary"`. Default is `"euclidean"`.
#' @param p Numeric power parameter for Minkowski distance in `stats::dist()`.
#'   Default is `2`.
#' @param k Numeric dimension count passed to `stats::cmdscale()` or
#'   `MASS::isoMDS()`. Default is `3`.
#' @param dimension Numeric dimension count for pairwise plotting. Default is
#'   `2`.
#' @param dist_co Numeric distance cutoff; feature pairs with absolute difference
#'   less than `dist_co` are excluded prior to distance calculation. Default is
#'   `log2(1)`.
#' @param show_ids Logical; if `TRUE`, displays sample IDs on MDS plots.
#'   Default is `TRUE`.
#' @param show_ellipses Logical; if `TRUE`, draws group ellipses according to
#'   `col_group`. Default is `FALSE`.
#' @param choice Character string selecting `"cmdscale"` or `"isoMDS"`.
#'   Default is `"cmdscale"`.
#' @param ... `filter_` expressions for row filtering against primary data, plus
#'   `ggplot2::ggsave()` parameters such as `width` and `height`.
#'
#' @inheritParams prnHist
#' @inheritParams prnHM
#' @inheritParams anal_prnNMF
#' @inheritParams prnPCA
#'
#' @return Invisibly returns the result of the `MDS` plotting runner from
#'   `info_anal()`.
#' @example inst/extdata/examples/prnMDS_.R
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
#' @importFrom magrittr %>% %T>% %$% %<>%
#' @export
prnMDS <- function(
    dat_dir = NULL,
    col_select = NULL, col_group = NULL, col_order = NULL,
    col_color = NULL, col_fill = NULL, col_shape = NULL,
    col_size = NULL, col_alpha = NULL, color_brewer = NULL,
    fill_brewer = NULL, size_manual = NULL, shape_manual = NULL,
    alpha_manual = NULL, choice = c("cmdscale", "isoMDS"),
    scale_log2r = TRUE, complete_cases = FALSE, impute_na = FALSE,
    dist_co = log2(1), adjEucDist = FALSE,
    method = "euclidean", p = 2, k = 3, dimension = 2, folds = 1,
    center_features = TRUE, scale_features = TRUE,
    show_ids = TRUE, show_ellipses = FALSE,
    df = NULL, filepath = NULL, filename = NULL,
    theme = NULL, ...) {
  if (is.null(dat_dir)) {
    dat_dir <- get_gl_dat_dir()
  }
  
  if (is.null(filepath)) {
    filepath <- file.path(dat_dir, "Protein", "MDS")
  }
  
  old_warn <- getOption("warn")
  old_partial <- getOption("warnPartialMatchArgs")
  options(warn = 1L, warnPartialMatchArgs = TRUE)
  on.exit(options(warn = old_warn, warnPartialMatchArgs = old_partial), add = TRUE)
  
  check_dots(c("id", "df2", "anal_type"), ...)
  check_deprecated_args(list(c("classical", "choice")), ...)
  
  purrr::walk2(
    eval(formals(prnMDS)[["choice"]]),
    list(c("d", "k"), c("d", "k", "p")),
    ~ check_formalArgs("prnMDS", .x, .y)
  )
  
  check_formalArgs("prnMDS", "dist", c("method", "p"))
  
  caller_env <- parent.frame()
  
  resolve_q_expr <- function(q_expr, env = caller_env) {
    if (is.null(q_expr)) {
      return(NULL)
    }
    if (is.character(q_expr) || is.numeric(q_expr) || is.logical(q_expr)) {
      return(q_expr)
    }
    if (is.symbol(q_expr)) {
      nm <- rlang::as_string(q_expr)
      if (exists(nm, envir = env, inherits = TRUE)) {
        val <- rlang::eval_tidy(q_expr, env = env)
        if (is.character(val) || is.numeric(val) || is.logical(val) || is.data.frame(val) || is.null(val)) {
          return(val)
        }
      }
      return(nm)
    }
    rlang::eval_tidy(q_expr, env = env)
  }
  
  choice_q <- rlang::enexpr(choice)
  choice_val <- if (is.character(choice_q) && length(choice_q) == 1L) {
    choice_q
  } else if (is.symbol(choice_q)) {
    rlang::as_string(choice_q)
  } else {
    resolved <- resolve_q_expr(choice_q, caller_env)
    if (is.character(resolved) && length(resolved) >= 1L) resolved[1L] else "cmdscale"
  }
  choice_val <- match.arg(choice_val, choices = c("cmdscale", "isoMDS"))
  
  method_q <- rlang::enexpr(method)
  method_val <- if (is.character(method_q) && length(method_q) == 1L) {
    method_q
  } else if (is.symbol(method_q)) {
    rlang::as_string(method_q)
  } else {
    resolved <- resolve_q_expr(method_q, caller_env)
    if (is.character(resolved) && length(resolved) >= 1L) resolved[1L] else "euclidean"
  }
  
  id <- tryCatch(
    match_call_arg("normPSM", "group_pep_by"),
    error = function(e) "gene"
  )
  stopifnot(length(id) == 1L, id %in% c("prot_acc", "gene"))
  scale_log2r <- match_logi_gv("scale_log2r", scale_log2r)
  
  col_select_val <- resolve_q_expr(rlang::enexpr(col_select), caller_env)
  col_group_val <- resolve_q_expr(rlang::enexpr(col_group), caller_env)
  col_order_val <- resolve_q_expr(rlang::enexpr(col_order), caller_env)
  col_color_val <- resolve_q_expr(rlang::enexpr(col_color), caller_env)
  col_fill_val <- resolve_q_expr(rlang::enexpr(col_fill), caller_env)
  col_shape_val <- resolve_q_expr(rlang::enexpr(col_shape), caller_env)
  col_size_val <- resolve_q_expr(rlang::enexpr(col_size), caller_env)
  col_alpha_val <- resolve_q_expr(rlang::enexpr(col_alpha), caller_env)
  color_brewer_val <- resolve_q_expr(rlang::enexpr(color_brewer), caller_env)
  fill_brewer_val <- resolve_q_expr(rlang::enexpr(fill_brewer), caller_env)
  size_manual_val <- resolve_q_expr(rlang::enexpr(size_manual), caller_env)
  shape_manual_val <- resolve_q_expr(rlang::enexpr(shape_manual), caller_env)
  alpha_manual_val <- resolve_q_expr(rlang::enexpr(alpha_manual), caller_env)
  df_val <- resolve_q_expr(rlang::enexpr(df), caller_env)
  filepath_val <- resolve_q_expr(rlang::enexpr(filepath), caller_env) %||% file.path(dat_dir, "Protein", "MDS")
  filename_val <- resolve_q_expr(rlang::enexpr(filename), caller_env)
  
  dir.create(file.path(filepath_val, "log"), recursive = TRUE, showWarnings = FALSE)
  
  reload_expts()
  
  runner <- info_anal(
    id = id,
    col_select = col_select_val,
    col_group = col_group_val,
    col_order = col_order_val,
    col_color = col_color_val,
    col_fill = col_fill_val,
    col_shape = col_shape_val,
    col_size = col_size_val,
    col_alpha = col_alpha_val,
    color_brewer = color_brewer_val,
    fill_brewer = fill_brewer_val,
    size_manual = size_manual_val,
    shape_manual = shape_manual_val,
    alpha_manual = alpha_manual_val,
    scale_log2r = scale_log2r,
    complete_cases = complete_cases,
    impute_na = impute_na,
    df = df_val,
    df2 = NULL,
    filepath = filepath_val,
    filename = filename_val,
    anal_type = "MDS"
  )
  
  if (!is.function(runner)) {
    return(invisible(runner))
  }
  
  runner(
    choice = choice_val,
    dist_co = dist_co,
    adjEucDist = adjEucDist,
    method = method_val,
    p = p,
    k = k,
    dimension = dimension,
    folds = folds,
    show_ids = show_ids,
    show_ellipses = show_ellipses,
    center_features = center_features,
    scale_features = scale_features,
    theme = theme,
    ...
  )
}


#' Euclidean Distance Heat Maps for Peptide and Protein Data
#'
#' `pepEucDist()` and `prnEucDist()` compute sample-to-sample Euclidean
#' distance matrices via `scoreEucDist()` and render clustered heat maps via
#' `plotEucDist()` for peptide and protein quantification tables.
#'
#' A distance matrix is computed via `stats::dist()` and visualized as a
#' heat map through `info_anal()` and `plotEucDist()`.
#'
#' @param annot_cols Character vector of column keys in `expt_smry.xlsx` used
#'   to add column annotations at the top of the heat map. Default is `NULL`.
#' @param annot_colnames Character vector of replacement column names for
#'   `annot_cols`. Default is `NULL`.
#' @param ... `filter_` and `arrange_` expressions for row filtering and
#'   ordering against primary data, plus `ggplot2::ggsave()` /
#'   `pheatmap::pheatmap()` parameters such as `width`, `height`,
#'   `cluster_rows`, `clustering_method`, and `clustering_distance_rows`.
#'   Note that `annotation_col` and `annotation_row` are managed internally;
#'   pass column keys via `annot_cols` instead.
#'
#' @inheritParams prnHist
#' @inheritParams prnMDS
#' @inheritParams prnHM
#'
#' @return Invisibly returns the result of the `EucDist` plotting runner from
#'   `info_anal()`.
#' @example inst/extdata/examples/prnEucDist_.R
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
#' @importFrom magrittr %>% %T>% %$% %<>%
#' @export
prnEucDist <- function(
    col_select = NULL,
    scale_log2r = TRUE, complete_cases = FALSE, impute_na = FALSE,
    adjEucDist = FALSE, annot_cols = NULL, annot_colnames = NULL,
    df = NULL, filepath = NULL, filename = NULL, ...) {
  old_warn <- getOption("warn")
  old_partial <- getOption("warnPartialMatchArgs")
  options(warn = 1L, warnPartialMatchArgs = TRUE)
  on.exit(options(warn = old_warn, warnPartialMatchArgs = old_partial), add = TRUE)
  
  check_dots(c("id", "col_group", "col_color", "col_fill",
               "col_shape", "col_size", "col_alpha", "anal_type", "df2"), ...)
  check_formalArgs("prnEucDist", "dist")
  
  id <- tryCatch(
    match_call_arg("normPSM", "group_pep_by"),
    error = function(e) "gene"
  )
  stopifnot(length(id) == 1L, rlang::as_string(id) %in% c("prot_acc", "gene"))
  
  scale_log2r <- match_logi_gv("scale_log2r", scale_log2r)
  
  col_select_q <- rlang::enexpr(col_select)
  df_q <- rlang::enexpr(df)
  filepath_q <- rlang::enexpr(filepath)
  filename_q <- rlang::enexpr(filename)
  
  reload_expts()
  
  runner <- info_anal(
    id = !!id,
    col_select = !!col_select_q,
    col_group = NULL,
    col_color = NULL,
    col_fill = NULL,
    col_shape = NULL,
    col_size = NULL,
    col_alpha = NULL,
    scale_log2r = scale_log2r,
    complete_cases = complete_cases,
    impute_na = impute_na,
    df = !!df_q,
    df2 = NULL,
    filepath = !!filepath_q,
    filename = !!filename_q,
    anal_type = "EucDist"
  )
  
  if (!is.function(runner)) {
    return(invisible(runner))
  }
  
  runner(
    adjEucDist = adjEucDist,
    annot_cols = annot_cols,
    annot_colnames = annot_colnames,
    ...
  )
}

#' @rdname prnEucDist
#' @import purrr
#' @export
pepEucDist <- function(
    col_select = NULL,
    scale_log2r = TRUE, complete_cases = FALSE, impute_na = FALSE,
    adjEucDist = FALSE, annot_cols = NULL, annot_colnames = NULL,
    df = NULL, filepath = NULL, filename = NULL, ...) {
  old_warn <- getOption("warn")
  old_partial <- getOption("warnPartialMatchArgs")
  options(warn = 1L, warnPartialMatchArgs = TRUE)
  on.exit(options(warn = old_warn, warnPartialMatchArgs = old_partial), add = TRUE)
  
  check_dots(c("id", "col_group", "col_color", "col_fill",
               "col_shape", "col_size", "col_alpha", "anal_type", "df2"), ...)
  check_formalArgs("prnEucDist", "dist")
  
  id <- tryCatch(
    match_call_arg("normPSM", "group_psm_by"),
    error = function(e) "pep_seq_mod"
  )
  stopifnot(length(id) == 1L, rlang::as_string(id) %in% c("pep_seq", "pep_seq_mod"))
  
  scale_log2r <- match_logi_gv("scale_log2r", scale_log2r)
  
  col_select_q <- rlang::enexpr(col_select)
  df_q <- rlang::enexpr(df)
  filepath_q <- rlang::enexpr(filepath)
  filename_q <- rlang::enexpr(filename)
  
  reload_expts()
  
  runner <- info_anal(
    id = !!id,
    col_select = !!col_select_q,
    col_group = NULL,
    col_color = NULL,
    col_fill = NULL,
    col_shape = NULL,
    col_size = NULL,
    col_alpha = NULL,
    scale_log2r = scale_log2r,
    complete_cases = complete_cases,
    impute_na = impute_na,
    df = !!df_q,
    df2 = NULL,
    filepath = !!filepath_q,
    filename = !!filename_q,
    anal_type = "EucDist"
  )
  
  if (!is.function(runner)) {
    return(invisible(runner))
  }
  
  runner(
    adjEucDist = adjEucDist,
    annot_cols = annot_cols,
    annot_colnames = annot_colnames,
    ...
  )
}


