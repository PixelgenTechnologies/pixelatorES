#' Find pixelator stage of file
#'
#' Determine which pixelator stage a file comes from
#'
#' The stage is taken from the file suffix (such as `.layout.pxl`) or, failing
#' that, from the parent directory name. Stage names in `stages` are snake_case,
#' but a suffix or directory name may use kebab-case instead, as nf-core/pixelator
#' publishes it (for example `graph-collapse`). Hyphens are read as underscores,
#' so both spellings resolve to the same stage. The returned name is always the
#' snake_case name from `stages`.
#'
#' @param filepath A file path
#' @param allow_unknown Whether to allow unknown stages (default: FALSE). When
#'   `TRUE`, an unmatched parent directory name is returned unchanged.
#' @param stages A character vector of legal stage names, required. Inside a
#'   build pass `es_data$stages$all`; elsewhere use
#'   `get_es_workflow_stages(workflow)$all`.
#'
#' @return The name of the stage it comes from
#'
#' @export
#'
find_stage <-
  function(filepath, allow_unknown = FALSE, stages) {
    pixelatorR:::assert_single_value(filepath, type = "string")
    pixelatorR:::assert_single_value(allow_unknown, type = "bool")
    pixelatorR:::assert_vector(stages, "character", n = 1)

    suffix <-
      basename(filepath) %>%
      str_extract("\\..*\\.") %>%
      str_remove("\\.dataset") %>%
      str_remove_all("\\.")

    filedir <-
      dirname(filepath) %>%
      str_remove(".*/")

    suffix_stage <- .match_stage_name(suffix, stages)
    if (!is.na(suffix_stage)) {
      return(suffix_stage)
    }

    dir_stage <- .match_stage_name(filedir, stages)
    if (!is.na(dir_stage)) {
      return(dir_stage)
    } else if (allow_unknown) {
      return(filedir)
    } else {
      cli_abort(
        c(
          "x" = "Could not determine stage for file: {.val {filepath}}"
        )
      )
    }
  }

#' Match a file suffix or directory name to a stage
#'
#' Reads hyphens as underscores, so kebab-case (`graph-collapse`) and snake_case
#' (`graph_collapse`) both match the same stage. Only an exact match against
#' `stages` counts.
#'
#' @param name A file suffix or directory name. May be `NA`.
#' @param stages A character vector of legal stage names.
#'
#' @return The matching snake_case stage name from `stages`, or `NA_character_`
#'   when none matches.
#'
#' @noRd
.match_stage_name <- function(name, stages) {
  snake <- str_replace_all(name, "-", "_")

  if (!is.na(snake) && snake %in% stages) {
    return(snake)
  }

  return(NA_character_)
}

#' One reported count, or `NA` when the report does not carry it
#'
#' @param value A report field.
#'
#' @return A single numeric.
#'
#' @noRd
.scalar_qc_count <- function(value) {
  if (length(value) != 1) {
    return(NA_real_)
  }

  return(as.numeric(value))
}

#' Total the reads across the `edgelist` reports belonging to one pool or sample
#'
#' A pool or sample sequenced more than once has one `edgelist` report per
#' fastq. When multiple `edgelist` reports are combined for a single group,
#' `input_reads` and `output_reads` are summed, and `q30_statistics$total` is
#' the mean Q30 fraction of the reports, weighted by `input_reads`. Let `r_i` be
#' the `input_reads` of report `i` and `q_i` its `q30_statistics$total`. The
#' combined value is `sum(r_i * q_i) / sum(r_i)` over the reports with
#' `r_i > 0` and a present `q_i`. It is `NA` when the reads sum to 0, or when no
#' report has both a positive `r_i` and a `q_i`. Other `q30_statistics` fields,
#' such as the per-segment fractions, are dropped. When a single `edgelist`
#' report is present, the full report is kept unchanged.
#'
#' @param reports A list of parsed `edgelist` reports for a single pool or
#'   sample.
#'
#' @return A list of the summed `input_reads` and `output_reads`, and
#'   `q30_statistics$total`, when `reports` has multiple elements, or the single
#'   parsed report when it has one.
#'
#' @noRd
.total_edgelist_reads <- function(reports) {
  scalars <- function(field) {
    return(vapply(
      reports,
      function(report) {
        return(.scalar_qc_count(report[[field]]))
      },
      numeric(1)
    ))
  }

  total <- function(field) {
    counts <- scalars(field)

    if (all(is.na(counts))) {
      return(NA_real_)
    }

    return(sum(counts, na.rm = TRUE))
  }

  weights <- scalars("input_reads")
  fractions <- vapply(
    reports,
    function(report) {
      return(.scalar_qc_count(report[["q30_statistics"]][["total"]]))
    },
    numeric(1)
  )
  usable <- !is.na(weights) & weights > 0 & !is.na(fractions)

  q30_total <- NA_real_
  if (any(usable)) {
    q30_total <- sum(weights[usable] * fractions[usable]) / sum(weights[usable])
  }

  return(list(
    input_reads = total("input_reads"),
    output_reads = total("output_reads"),
    q30_statistics = list(total = q30_total)
  ))
}

#' Load and combine stage QC files for one sample or pool
#'
#' Reads every QC report for a single sample or pool, keyed by stage. If a
#' stage has multiple reports (such as `edgelist` across multiple fastqs), its
#' reports are combined with `.total_edgelist_reads()`.
#'
#' @param sample_files A data frame with columns `stage` and `filename`.
#'
#' @return A named list of parsed QC reports keyed by stage.
#'
#' @noRd
.load_stage_qc_files <- function(sample_files) {
  stages <- unique(sample_files$stage)

  result <-
    stages %>%
    set_names() %>%
    lapply(function(st) {
      stage_filenames <- sample_files$filename[sample_files$stage == st]
      reports <- lapply(stage_filenames, fload)

      if (length(reports) == 1 && st != "edgelist") {
        return(reports[[1]])
      }
      if (st == "edgelist" && length(reports) > 1) {
        return(.total_edgelist_reads(reports))
      }

      return(reports[[1]])
    })

  return(result)
}

#' Resolve `sample_id` from an `edgelist` QC report file
#'
#' `edgelist` report files are named after their fastq basename rather than the
#' pool or sample id, and carry the pool/sample id in their `sample_id` JSON
#' field. When the file exists on disk, reads `sample_id`; otherwise falls back
#' to `default_alias` so synthetic paths in unit tests continue to work.
#'
#' @param filepath Path to an `edgelist` `.report.json` file.
#' @param default_alias Fallback alias derived from the filename basename.
#'
#' @return A single character string (`NA_character_` if the file exists on
#'   disk and lacks a scalar `sample_id`).
#'
#' @noRd
.resolve_edgelist_report_alias <- function(filepath, default_alias) {
  if (!file.exists(filepath)) {
    return(default_alias)
  }

  sample_id <- tryCatch(
    fload(filepath)[["sample_id"]],
    error = function(error) {
      return(NULL)
    }
  )

  if (length(sample_id) != 1 || is.na(sample_id) || !nzchar(as.character(sample_id))) {
    return(NA_character_)
  }

  return(as.character(sample_id))
}

#' Get file paths for data and QC files
#'
#' Retrieve file paths for data and QC files from a specified data folder.
#'
#' @param data_folder A character string specifying the path to the data folder.
#' @param file_paths A character vector with file paths including all data files.
#' @param sample_sheet A sample sheet [tibble::tibble()] including `sample`, `sample_alias`, and
#'   `pool` for hashed technologies.
#' @param allow_unknown A logical indicating whether to allow files from unknown stages (default: FALSE).
#'   When `TRUE`, the parent directory name is used as the stage. When `FALSE`, unknown stages
#'   are handled by `on_unknown_stage`.
#' @param on_duplicate_samples How to handle samples that still match multiple PXL files after
#'   stage selection: `"error"` aborts (default), `"omit"` drops those samples and records them
#'   in attribute `duplicate_data_samples` on the returned list.
#' @param on_unknown_stage How to handle files whose stage cannot be determined when
#'   `allow_unknown` is `FALSE`: `"error"` aborts (default), `"omit"` skips those files and
#'   records them in attribute `unknown_stage_files` on the returned list.
#' @param stages A stage vocabulary list with `all`, `pool`, and `pxl_preference`, as returned by
#'   [get_es_workflow_stages()], required. `all` decides which stages are recognised, and
#'   `pxl_preference` picks the PXL file when a sample has several. Inside a build pass
#'   `es_data$stages`.
#' @param technology A technology name, required. See [validate_es_technology()]. A hashed technology
#'   reads pool files for the `pool` ids in `sample_sheet`. An unhashed technology looks for sample files
#'   only. Hashing is never inferred from the samplesheet columns or the files in the data folder.
#'
#' @return A list with `data_files`, `qc_files`, and `pool_qc_files` (the last is `NULL` for an unhashed technology).
#'   When `on_duplicate_samples = "omit"`, attribute `duplicate_data_samples` is a character
#'   vector of omitted sample aliases. When `on_unknown_stage = "omit"`, attribute
#'   `unknown_stage_files` is a character vector of skipped file paths. When `edgelist` QC
#'   reports on disk carry a missing or unrecognised `sample_id`, attribute
#'   `unattributed_qc_files` is a tibble of those skipped reports (`filename` and `sample_id`).
#'
#' @export
#'
get_file_paths <-
  function(
    data_folder = NULL,
    file_paths = NULL,
    sample_sheet = NULL,
    allow_unknown = FALSE,
    on_duplicate_samples = c("error", "omit"),
    on_unknown_stage = c("error", "omit"),
    stages,
    technology
  ) {
    pixelatorR:::assert_single_value(data_folder, type = "string", allow_null = TRUE)
    pixelatorR:::assert_vector(file_paths, "character", allow_null = TRUE)
    pixelatorR:::assert_single_value(allow_unknown, type = "bool")
    on_duplicate_samples <- match.arg(on_duplicate_samples)
    on_unknown_stage <- match.arg(on_unknown_stage)
    .validate_es_workflow_stages(stages)
    hashed <- is_hashed_technology(technology)

    if (is.null(file_paths)) {
      file_paths <- list.files(data_folder, recursive = TRUE, full.names = TRUE)
    }

    pixelatorR:::assert_class(sample_sheet, "tbl_df", allow_null = TRUE)
    if (!is.null(sample_sheet)) {
      sample_sheet <- apply_es_technology(sample_sheet, technology)
    }

    all_files <-
      file_paths %>%
      enframe("i", "filename") %>%
      mutate(file_ext = str_remove(filename, ".*\\.")) %>%
      filter(file_ext %in% c("json", "pxl")) %>%
      filter(!str_detect(filename, "pipeline_info")) %>%
      mutate(
        file_basename = basename(filename),
        stage = sapply(
          filename,
          function(filepath) {
            tryCatch(
              find_stage(
                filepath,
                allow_unknown = allow_unknown,
                stages = stages$all
              ),
              error = function(error) {
                return(NA_character_)
              }
            )
          }
        ),
        file_alias = str_remove(file_basename, "\\..*")
      )

    unknown_stage_files <-
      all_files %>%
      filter(is.na(stage)) %>%
      pull(filename) %>%
      sort()

    if (length(unknown_stage_files) > 0) {
      if (on_unknown_stage == "error") {
        cli_abort(
          c(
            "x" = "Could not determine stage for file: {.val {unknown_stage_files}}"
          )
        )
      }

      all_files <-
        all_files %>%
        filter(!is.na(stage))
    }

    is_edgelist_report <-
      !is.na(all_files$stage) &
        all_files$stage == "edgelist" &
        str_detect(all_files$file_basename, "\\.report\\.json$")

    if (any(is_edgelist_report)) {
      all_files$file_alias[is_edgelist_report] <- mapply(
        .resolve_edgelist_report_alias,
        all_files$filename[is_edgelist_report],
        all_files$file_alias[is_edgelist_report],
        USE.NAMES = FALSE
      )
    }

    if (hashed && !is.null(sample_sheet)) {
      pool_ids <- unique(as.character(sample_sheet$pool))
    } else {
      pool_ids <- character()
    }

    all_files <-
      all_files %>%
      left_join(select(sample_sheet, sample, sample_alias),
        by = c("file_alias" = "sample")
      ) %>%
      # `%in%` stays FALSE when pool_ids is empty. ifelse() would turn a
      # comparison against NA pool ids into NA and drop every file.
      mutate(is_pool = file_alias %in% pool_ids)

    unattributed_qc_files <-
      all_files %>%
      filter(
        stage == "edgelist",
        str_detect(file_basename, "\\.report\\.json$"),
        !is_pool,
        is.na(sample_alias)
      ) %>%
      select(filename, sample_id = file_alias)

    all_files <-
      all_files %>%
      filter(is_pool | !is.na(sample_alias))

    data_files <-
      all_files %>%
      filter(!is_pool) %>%
      filter(
        str_detect(file_basename, "\\.pxl$"),
        stage %in% stages$pxl_preference
      ) %>%
      mutate(stage_i = unclass(factor(stage, stages$pxl_preference))) %>%
      group_by(sample_alias) %>%
      top_n(1, stage_i) %>%
      ungroup() %>%
      arrange(match(sample_alias, sample_sheet$sample_alias)) %>%
      select(sample_alias, filename)

    duplicate_data_samples <- character()
    if (nrow(data_files) > length(unique(data_files$sample_alias))) {
      duplicate_data_samples <-
        unique(data_files$sample_alias[duplicated(data_files$sample_alias)])

      if (on_duplicate_samples == "error") {
        cli_abort(
          c(
            "x" = "Some samples match multiple data files: {.val {duplicate_data_samples}}"
          )
        )
      }

      data_files <-
        data_files %>%
        filter(!sample_alias %in% duplicate_data_samples)
    }

    all_qc_files <-
      all_files %>%
      filter(str_detect(file_basename, "\\.report.json$"))

    if ("collapse" %in% stages$all) {
      all_qc_files <-
        all_qc_files %>%
        filter(!(str_detect(filename, "\\.part_\\d{3}\\.") & stage == "collapse"))
    }

    qc_files <-
      all_qc_files %>%
      filter(!is_pool) %>%
      select(sample_alias, filename, stage)

    if (hashed) {
      pool_qc_files <-
        all_qc_files %>%
        filter(is_pool) %>%
        select(pool_alias = file_alias, filename, stage)
    } else {
      pool_qc_files <- NULL
    }

    result <- list(
      data_files = data_files,
      qc_files = qc_files,
      pool_qc_files = pool_qc_files
    )
    if (on_duplicate_samples == "omit") {
      attr(result, "duplicate_data_samples") <- duplicate_data_samples
    }
    if (on_unknown_stage == "omit") {
      attr(result, "unknown_stage_files") <- unknown_stage_files
    }
    if (nrow(unattributed_qc_files) > 0) {
      attr(result, "unattributed_qc_files") <- unattributed_qc_files
    }

    return(result)
  }


#' Merge data from multiple samples into a single Seurat object
#'
#' Merges data from list of multiple samples into a single Seurat object, adding metadata and ranks based on UMI counts.
#'
#' @param pg_data A list of Seurat objects, each representing a sample. The list must be
#'   named by sample alias, since the names are used to prefix component IDs.
#' @param sample_sheet A data frame containing sample metadata, including `sample_alias` and
#'   `condition`, and `pool` for hashed technologies.
#' @param technology A technology name, required. See [validate_es_technology()]. A hashed technology
#'   adds a `pool` metadata column from the samplesheet.
#'
#' @return A merged Seurat object with added metadata.
#'
#' @export
#'
merge_data <-
  function(pg_data,
           sample_sheet,
           technology) {
    hashed <- is_hashed_technology(technology)
    sample_aliases <- names(pg_data)
    if (is.null(sample_aliases) || !all(nzchar(sample_aliases))) {
      cli_abort("{.arg pg_data} must be named by sample alias.")
    }

    pg_data <- pg_data[order(match(sample_aliases, sample_sheet$sample_alias))]
    sample_aliases <- names(pg_data)

    pg_data <-
      pg_data %>%
      map(. %>%
        AddMetaData(
          FetchData(., "n_umi") %>%
            mutate(rank = rank(-n_umi, ties.method = "random"))
        ))


    if (length(pg_data) == 1) {
      pg_data <- RenameCells(pg_data[[1]], add.cell.id = sample_aliases[[1]])
    } else {
      pg_data <-
        merge(
          pg_data[[1]],
          y = pg_data[-1],
          add.cell.ids = sample_aliases
        ) %>%
        JoinLayers()
    }

    metadata <-
      sample_sheet %>%
      select(sample_alias, all_of(if (hashed) "pool"), condition)

    metadata_to_join <-
      tibble(comp_id = colnames(pg_data)) %>%
      mutate(
        sample_alias = str_extract(comp_id, ".*_") %>%
          str_remove("_$")
      ) %>%
      left_join(
        metadata,
        by = "sample_alias"
      ) %>%
      mutate(
        sample_alias = factor(sample_alias, metadata$sample_alias),
        condition = factor(condition, unique(metadata$condition))
      )

    if (hashed) {
      metadata_to_join <-
        metadata_to_join %>%
        mutate(pool = factor(pool, unique(metadata$pool)))
    }


    pg_data <-
      pg_data %>%
      AddMetaData(column_to_rownames(metadata_to_join, "comp_id"))

    return(pg_data)
  }

#' Downsample data to a specified number of cells and markers
#'
#' Downsamples the data to a specified number of cells and markers,
#' ensuring that control markers are always included.
#' If a sample has fewer than `n_cells`, all available cells are kept for that sample.
#' If fewer non-control markers are available than requested, all available non-control markers are kept.
#' `control_markers` are always kept.
#' If `control_markers` is `NULL`, they are detected from the panel metadata
#' with [get_control_markers()]. An empty vector means that there are no control markers.
#' In these cases, the function warns and proceeds instead of failing.
#'
#' @param pg_data A Seurat object containing the data to be downsampled.
#' @param control_markers A character vector of control markers to always include in the downsampled data.
#'   If `NULL` (default), control markers are detected from the panel metadata of `pg_data`.
#'   An empty vector means that there are no control markers.
#' @param n_cells An integer specifying the number of cells to keep in each sample.
#' @param n_markers An integer specifying the total number of markers to keep in the downsampled data.
#'
#' @return A downsampled Seurat object with selected cells and markers.
#'
#' @export
#'
downsample_data <-
  function(pg_data,
           control_markers = NULL,
           n_cells = 50,
           n_markers = 20) {
    set.seed(37)

    pixelatorR:::assert_class(pg_data, "Seurat")
    if (length(control_markers) > 0) {
      pixelatorR:::assert_vector(control_markers, "character", n = 1)
    }
    pixelatorR:::assert_single_value(n_cells, "integer")
    pixelatorR:::assert_single_value(n_markers, "integer")

    if (is.null(control_markers)) {
      control_markers <- get_control_markers(pg_data)
    }
    control_markers <- unique(control_markers)
    missing_control <- setdiff(control_markers, rownames(pg_data))
    if (length(missing_control) > 0) {
      cli::cli_warn(
        c(
          "Some requested {.arg control_markers} are not present in {.arg pg_data}: {.val {missing_control}}.",
          "i" = "Keeping only control markers present in the data."
        )
      )
      control_markers <- intersect(control_markers, rownames(pg_data))
    }

    # Downsample cells
    cell_data <-
      FetchData(pg_data, "sample_alias") %>%
      as_tibble(rownames = "cell_id")

    available_cells <-
      cell_data %>%
      count(sample_alias, name = "n_available")

    low_cell_samples <-
      available_cells %>%
      filter(n_available < n_cells)

    if (nrow(low_cell_samples) > 0) {
      cli::cli_warn(
        c(
          "Requested {.val {n_cells}} cells per sample, but some samples have fewer cells.",
          "i" = "Using all available cells for those samples."
        )
      )
    }

    keep_cells <-
      cell_data %>%
      group_by(sample_alias) %>%
      dplyr::group_modify(~ slice_sample(.x, n = min(nrow(.x), n_cells))) %>%
      ungroup() %>%
      pull(cell_id)


    # Downsample markers
    markers <- rownames(pg_data)
    non_control_markers <-
      setdiff(markers, control_markers)

    target_non_control <- max(n_markers - length(control_markers), 0)
    available_non_control <- length(non_control_markers)


    if (target_non_control > available_non_control) {
      cli::cli_warn(
        c(
          "Requested {.val {target_non_control}} non-control markers,",
          "but only {.val {available_non_control}} are available.",
          "i" = "Using all available non-control markers."
        )
      )
    }

    n_non_control <- min(target_non_control, available_non_control)

    sampled_non_control <-
      if (n_non_control > 0) {
        sample(non_control_markers, size = n_non_control, replace = FALSE)
      } else {
        character(0)
      }

    keep_markers <-
      c(control_markers, sampled_non_control) %>%
      unique()

    pg_data <-
      pg_data[keep_markers, keep_cells]

    return(pg_data)
  }


#' Utility function to add percentage of pool to the sample sheet
#'
#' Adds a column to the sample sheet indicating how much of the
#' pool each sample makes up.
#'
#' @param sample_sheet A data frame containing sample metadata,
#' including `sample_alias` and `pool` for a hashed sample.
#' @param object A Seurat object containing the sample metadata
#' in its `meta.data` slot.
#'
#' @return A modified sample sheet with an additional column `pool_fraction`.
#'
#' @export
add_pct_of_pool_to_samplesheet <-
  function(sample_sheet, object) {
    sample_sheet <- sample_sheet %>%
      left_join(
        object[[]] %>%
          select(sample_alias) %>%
          group_by(sample_alias) %>%
          count(),
        by = "sample_alias"
      ) %>%
      group_by(pool) %>%
      mutate(
        pool_fraction = round((n / sum(n, na.rm = TRUE)) * 100, 2)
      ) %>%
      select(-n) %>%
      ungroup()
    return(sample_sheet)
  }

#' Select the QC reports that carry the experiment-level metrics
#'
#' A hashed technology reports on pools, so its experiment-level metrics come
#' from the pool QC reports. An unhashed technology reports on samples. The
#' choice depends only on `technology`, never on which reports were loaded.
#'
#' @param sample_qc_metrics A nested QC list (`qc_files`, `pool_qc_files`).
#' @param technology A technology name. See [validate_es_technology()].
#'
#' @return A list with `qc_data` (the selected reports) and `id_column` (`"pool"`
#'   or `"sample_alias"`).
#'
#' @noRd
.select_qc_groups <- function(sample_qc_metrics, technology) {
  if (is_hashed_technology(technology)) {
    pool_qc <- sample_qc_metrics$pool_qc_files
    if (length(pool_qc) == 0) {
      cli_abort(c(
        "Technology {.val {technology}} requires pool QC reports, but none were loaded.",
        "i" = "Check that the pool {.file .report.json} files are present in the data folder."
      ))
    }
    return(list(qc_data = pool_qc, id_column = "pool"))
  }

  return(list(qc_data = sample_qc_metrics$qc_files, id_column = "sample_alias"))
}

#' Extract scalar QC metrics for one stage
#'
#' Pulls scalar fields from one QC stage into a tibble with one row per sample
#' or pool. A nested `es_data$qc_raw` list is read from `pool_qc_files` when
#' `stage` is a pool stage and `technology` is hashed, and from `qc_files`
#' otherwise.
#'
#' @param sample_qc_metrics Either the nested QC list stored in `es_data$qc_raw`
#'   (`qc_files` and optionally `pool_qc_files`), or a named list of per-sample
#'   stage reports.
#' @param vars A character vector of variable names to extract. A named vector
#'   renames the extracted columns.
#' @param stage Stage to read. Must be one of `stages$all`.
#' @param stages A stage vocabulary list with `all`, `pool`, and `pxl_preference`,
#'   as returned by [get_es_workflow_stages()]. `all` decides which stages are
#'   legal, and `pool` decides whether `stage` is read from pool-level QC.
#'   Inside a build pass `es_data$stages`.
#' @param technology A technology name. Required when `sample_qc_metrics` is the
#'   nested QC list; unused for a named list of per-sample stage reports.
#'
#' @return A tibble with `sample_alias` and the requested metrics.
#'
#' @noRd
#'
.extract_sample_qc_metrics <-
  function(sample_qc_metrics, vars, stage = "graph", stages, technology) {
    pixelatorR:::assert_vector(vars, "character", n = 1)
    pixelatorR:::assert_single_value(stage, type = "string")
    pixelatorR:::assert_class(sample_qc_metrics, "list")
    .validate_es_workflow_stages(stages)

    stage <- match.arg(stage, stages$all)

    # Check if the sample_qc_metrics a sample qc list, if so extract the correct sample/pool type
    if ("qc_files" %in% names(sample_qc_metrics)) {
      if (stage %in% stages$pool) {
        sample_qc_metrics <- .select_qc_groups(sample_qc_metrics, technology)$qc_data
      } else {
        sample_qc_metrics <- sample_qc_metrics$qc_files
      }
    }

    extracted_data <-
      sample_qc_metrics %>%
      lapply(function(sample_qc_data) {
        if (any(sapply(sample_qc_data[[stage]][vars], length) > 1)) {
          cli_abort("The following variables contain multiple values for a
                    single sample:
                    {.val {vars[sapply(sample_qc_data[[stage]][vars],
                    length) > 1]}}.")
        }

        sample_qc_data[[stage]][vars] %>%
          map(. %>%
            {
              ifelse(is.null(.), NA, .)
            }) %>%
          enframe() %>%
          unnest(value) %>%
          pivot_wider(names_from = name, values_from = value)
      }) %>%
      bind_rows(.id = "sample_alias")

    if (!is.null(names(vars))) {
      extracted_data <-
        extracted_data %>%
        rename(!!!vars)
    }

    return(extracted_data)
  }

#' Read a sample sheet from a CSV file
#'
#' Reads a sample sheet from a CSV file and returns it as a tibble.
#'
#' @param filepath A character string specifying the path to the sample sheet CSV file.
#'
#' @return A tibble with columns `sample`, `sample_alias`, `condition`. Columns `pool`, `lot_role`, and `kit_lot_id` are
#' included if present in the CSV file. Whether `pool` is used is decided later
#' by [apply_es_technology()].
#'
#' @export
#'
read_samplesheet <-
  function(filepath) {
    pixelatorR:::assert_single_value(filepath, type = "string")
    pixelatorR:::assert_file_exists(filepath)

    sample_sheet <-
      read_csv(filepath,
        col_types = cols(
          sample = col_character(),
          sample_alias = col_character(),
          condition = col_character()
        )
      )

    if (!"sample_alias" %in% names(sample_sheet)) {
      sample_sheet$sample_alias <- NA
    }
    if (!"condition" %in% names(sample_sheet)) {
      sample_sheet$condition <- NA
    }

    sample_sheet <-
      sample_sheet %>%
      select(sample, sample_alias, condition, any_of(c("pool", "lot_role", "kit_lot_id"))) %>%
      mutate(
        sample_alias = ifelse(is.na(sample_alias), sample, sample_alias),
        condition = ifelse(is.na(condition), sample_alias, condition)
      ) %>%
      distinct()

    return(sample_sheet)
  }


#' Get the path to the test samplesheet
#'
#' Returns the path to the test samplesheet CSV file included in the package.
#'
#' @param type A character string specifying the type of test samplesheet to return. Options are `"default"`
#' (the standard test samplesheet), `"hashing"` (a test samplesheet for hashing experiments), and
#' `"edgelist_aggregate"` (a test samplesheet for `edgelist_aggregate` runs). Default is `"default"`.
#' @param package A character string specifying the name of the package where the test samplesheet is located.
#' Default is "pixelatorES".
#' @return A character string with the path to the test samplesheet CSV file.
#'
#' @export
#'
test_samplesheet <-
  function(type = c("default", "hashing", "edgelist_aggregate"),
           package = "pixelatorES") {
    pixelatorR:::assert_vector(type, type = "character", n = 1)
    pixelatorR:::assert_single_value(package, type = "string")
    type <- match.arg(type, c("default", "hashing", "edgelist_aggregate"))

    csv_file <- switch(type,
      "default" = "test_samplesheet.csv",
      "hashing" = "test_samplesheet_hashing.csv",
      "edgelist_aggregate" = "test_samplesheet_edgelist_aggregate.csv"
    )

    system.file(
      "extdata", csv_file,
      package = package
    )
  }

#' Get the technology of a test dataset
#'
#' @param type A character string specifying the type of test data. Options are `"default"`,
#' `"hashing"`, and `"edgelist_aggregate"`.
#'
#' @return `"proxiome-v1"` for `"default"` and `"proxiome-v2"` for `"hashing"` and
#' `"edgelist_aggregate"`, the technologies the bundled test data was produced with.
#'
#' @export
#'
test_technology <-
  function(type = c("default", "hashing", "edgelist_aggregate")) {
    pixelatorR:::assert_vector(type, type = "character", n = 1)
    type <- match.arg(type, c("default", "hashing", "edgelist_aggregate"))

    technology <- switch(type,
      "default" = "proxiome-v1",
      "hashing" = "proxiome-v2",
      "edgelist_aggregate" = "proxiome-v2"
    )

    return(technology)
  }

#' Get the path to the test data folder
#'
#' Returns the path to the test data folder containing QC JSON files included in the package.
#'
#' @param type A character string specifying the type of test data folder to return. Options are `"default"`
#' (the standard test data folder), `"hashing"` (a test data folder for hashing experiments), and
#' `"edgelist_aggregate"` (a test data folder for `edgelist_aggregate` runs). Default is `"default"`.
#' @param package A character string specifying the name of the package where the test data folder is located.
#' Default is "pixelatorES".
#' @return A character string with the path to the test data folder.
#'
#' @export
#'
test_data_folder <-
  function(type = c("default", "hashing", "edgelist_aggregate"),
           package = "pixelatorES") {
    pixelatorR:::assert_vector(type, type = "character", n = 1)
    pixelatorR:::assert_single_value(package, type = "string")
    type <- match.arg(type, c("default", "hashing", "edgelist_aggregate"))

    foldr <- switch(type,
      "default" = "qc_jsons",
      "hashing" = "qc_jsons_hashing",
      "edgelist_aggregate" = "qc_jsons_edgelist_aggregate"
    )

    system.file(
      "extdata", foldr,
      package = package
    )
  }

#' Get test data
#'
#' Generates a minimal Seurat object for testing purposes.
#'
#' @param type A character string specifying the type of test data to generate. Options are `"default"`
#' (the standard test data), `"hashing"` (test data for hashing experiments), and
#' `"edgelist_aggregate"` (test data for `edgelist_aggregate` runs).
#' @param package A character string specifying the name of the package where the test data is located.
#' Default is "pixelatorES".
#'
#' @return A Seurat object containing test data with normalized and scaled data, PCA results, and merged layers.
#'
#' @export
#'
get_test_data <-
  function(
    type = c("default", "hashing", "edgelist_aggregate"),
    package = "pixelatorES"
  ) {
    pixelatorR:::assert_vector(type, type = "character", n = 1)
    type <- match.arg(type, c("default", "hashing", "edgelist_aggregate"))

    samplesheet <-
      read_samplesheet(test_samplesheet(type = type, package = package))

    data_folder <- test_data_folder(type = type, package = package)

    workflow <- switch(type,
      "default" = "amplicon_demux",
      "hashing" = "amplicon_demux",
      "edgelist_aggregate" = "edgelist_aggregate"
    )

    data_files <- get_file_paths(
      data_folder,
      sample_sheet = samplesheet,
      stages = get_es_workflow_stages(workflow),
      technology = test_technology(type)
    )$data_files

    # Copy PXL files to a unique tempdir to avoid duckdb
    # "blocked by another connection" errors when get_test_data() is called
    # multiple times (each call gets fresh paths so connections never collide)
    # and to ensure duckdb can write its sidecar files in a writable location.
    tmp_dir <- tempfile("pixelatorES_test_data_")
    dir.create(tmp_dir)
    data_files <- data_files %>%
      mutate(
        filename = vapply(filename, function(f) {
          dest <- file.path(tmp_dir, basename(f))
          copied <- file.copy(f, dest, overwrite = TRUE)
          if (!isTRUE(copied)) {
            stop(
              sprintf(
                "Failed to copy PXL file from '%s' to temporary location '%s'.",
                f, dest
              ),
              call. = FALSE
            )
          }
          dest
        }, character(1))
      )

    seur <-
      data_files %>%
      select(sample_alias, filename) %>%
      deframe() %>%
      lapply(
        ReadPNA_Seurat,
        load_proximity_scores = FALSE,
        # k-core, denoising, and sample-hashing columns sit outside
        # pixelatorR's default cell-metadata subset.
        detailed_meta_data = TRUE
      ) %>%
      merge_data(
        sample_sheet = samplesheet,
        technology = test_technology(type)
      )

    seur <-
      seur %>%
      NormalizeData(verbose = FALSE) %>%
      ScaleData(verbose = FALSE) %>%
      RunPCA(
        features = rownames(.)[1:10],
        npcs = 2,
        verbose = FALSE,
        approx = TRUE
      )

    set.seed(37)
    seur[["seurat_clusters"]] <-
      sample(1:3, ncol(seur), replace = TRUE) %>%
      factor()
    seur[["condition"]] <-
      sample(paste("Cond", 1:3), ncol(seur), replace = TRUE) %>%
      factor()

    return(seur)
  }
