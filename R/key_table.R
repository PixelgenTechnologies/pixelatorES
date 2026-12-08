#' Get top markers for each group in the object
#'
#' Calculate the top abundant markers for each group in the object and report the fraction of counts of the top markers
#' across all cells in the group.
#'
#' @param object A Seurat object.
#' @param group A character string specifying the group variable in the object.
#' @param n_markers A numeric vector specifying the number of top markers to report for each group.
#'
#' @return A tibble with the group ID, top markers, and their fractions.
#'
#' @export
get_top_markers <-
  function(object,
           group,
           n_markers = c(3, 5)) {
    pixelatorR:::assert_class(object, "Seurat")
    pixelatorR:::assert_single_value(group, type = "string")
    pixelatorR:::assert_vector(n_markers, "numeric", n = 1)

    sample_cells <-
      FetchData(object, group) %>%
      as_tibble(rownames = "cell_id") %>%
      rename(group_id = !!sym(group)) %>%
      group_by(group_id)

    cts <- LayerData(object, "counts")


    sample_cells %>%
      group_split() %>%
      set_names(group_keys(sample_cells)$group_id) %>%
      lapply(function(cells) {
        prop_table <-
          cts[, cells$cell_id] %>%
          as.matrix() %>%
          rowSums() %>%
          prop.table() %>%
          enframe() %>%
          arrange(desc(value))

        n_markers %>%
          set_names(paste0("top", ., "_fraction")) %>%
          lapply(function(n) {
            sum(prop_table$value[1:n])
          }) %>%
          as_tibble() %>%
          mutate(top_markers = paste(prop_table$name[1:max(n_markers)], collapse = ", "))
      }) %>%
      bind_rows(.id = group)
  }

#' Get sequencing saturation metrics
#'
#' This function calculates sequencing saturation metrics for each sample based on the provided quality control metrics.
#'
#' @details
#' Graph edge saturation and graph node saturation are defined as:
#' \deqn{S_{\text{edge}} = 100 \times \left(1 - \frac{E}{R}\right)}
#' \deqn{S_{\text{node}} = 100 \times \left(1 - \frac{N}{2R}\right)}
#' where \eqn{S_{\text{edge}}} is the graph edge saturation (in percent),
#' \eqn{S_{\text{node}}} is the graph node saturation (in percent), \eqn{E} is
#' the number of unique graph edges, \eqn{N} is the number of unique graph
#' nodes/proteins, and \eqn{R} is the number of supporting graph reads. Each
#' read connects two UMIs and can therefore contribute up to two nodes, so node
#' saturation scales \eqn{R} by 2. When `final_stage` is supplied and `graph`
#' stage counts are available, node saturation is computed from
#' `node_count_post_recovery` and `reads_output` in the `graph` report rather
#' than reading pre-computed `node_saturation`, ensuring consistent use of the
#' `2R` denominator across pipeline versions.
#'
#' @param object A Seurat object.
#' @param sample_qc_metrics A list containing quality control metrics for each sample.
#' @param technology A technology name, required. See [validate_es_technology()]. A hashed technology
#'   reports per pool from the pool QC reports. An unhashed technology reports per sample.
#' @param read_stage Name of the stage reporting raw input reads (default is `"amplicon"`).
#' @param collapse_stage Name of the stage reporting molecule collapse counts (default is `"collapse"`).
#' @param final_stage Optional name of the final stage reporting retained output reads
#'   (e.g. `"sample_calling"`). When supplied, `graph_reads` and pre-calculated
#'   `graph` summary counts are read from the QC reports for `final_stage` and
#'   `graph`, falling back to summing from `object` when absent.
#'
#' @return A tibble containing sequencing saturation metrics for each sample.
#'
#' @export
#'
get_seq_saturation <-
  function(
    object,
    sample_qc_metrics,
    technology,
    read_stage = "amplicon",
    collapse_stage = "collapse",
    final_stage = NULL
  ) {
    pixelatorR:::assert_class(sample_qc_metrics, "list")
    pixelatorR:::assert_single_value(read_stage, type = "string")
    pixelatorR:::assert_single_value(collapse_stage, type = "string")
    pixelatorR:::assert_single_value(final_stage, type = "string", allow_null = TRUE)

    .read_final_stage_reads <- function(sample_qc_data) {
      if (is.null(final_stage)) {
        return(NA_real_)
      }
      stage_report <- sample_qc_data[[final_stage]]
      count <- .scalar_qc_count(stage_report$output_reads)
      if (is.na(count)) {
        count <- .scalar_qc_count(stage_report$reads_output)
      }
      return(count)
    }

    .read_reported_node_saturation <- function(sample_qc_data) {
      node_count <- .scalar_qc_count(sample_qc_data$graph$node_count_post_recovery)
      graph_reads_output <- .scalar_qc_count(sample_qc_data$graph$reads_output)
      if (is.na(node_count) || is.na(graph_reads_output)) {
        return(NA_real_)
      }
      if (graph_reads_output == 0) {
        return(0)
      }
      return(sequencing_saturation(node_count, 2 * graph_reads_output))
    }

    if (is_hashed_technology(technology)) {
      group_col <- "pool"

      fetched_data <-
        .select_qc_groups(sample_qc_metrics, technology)$qc_data %>%
        lapply(function(sample_qc_data) {
          return(tibble(
            total_reads = .scalar_qc_count(sample_qc_data[[read_stage]]$input_reads),
            deduped_valid_reads = .scalar_qc_count(sample_qc_data[[collapse_stage]]$output_molecules),
            valid_reads = .scalar_qc_count(sample_qc_data[[collapse_stage]]$input_reads),
            reported_graph_edges = .scalar_qc_count(sample_qc_data$graph$edge_count_post_recovery),
            reported_graph_proteins = .scalar_qc_count(sample_qc_data$graph$node_count_post_recovery),
            reported_graph_reads = .read_final_stage_reads(sample_qc_data),
            reported_edge_saturation = .scalar_qc_count(sample_qc_data$graph$edge_saturation),
            reported_node_saturation = .read_reported_node_saturation(sample_qc_data)
          ))
        })
    } else {
      group_col <- "sample_alias"

      fetched_data <-
        sample_qc_metrics$qc_files %>%
        lapply(function(sample_qc_data) {
          row <- tibble(
            total_reads = .scalar_qc_count(sample_qc_data[[read_stage]]$input_reads),
            deduped_valid_reads = .scalar_qc_count(sample_qc_data[[collapse_stage]]$output_molecules),
            valid_reads = .scalar_qc_count(sample_qc_data[[collapse_stage]]$input_reads),
            reported_graph_edges = .scalar_qc_count(sample_qc_data$graph$edge_count_post_recovery),
            reported_graph_proteins = .scalar_qc_count(sample_qc_data$graph$node_count_post_recovery),
            reported_graph_reads = .read_final_stage_reads(sample_qc_data),
            reported_edge_saturation = .scalar_qc_count(sample_qc_data$graph$edge_saturation),
            reported_node_saturation = .read_reported_node_saturation(sample_qc_data)
          )
          q30_val <- sample_qc_data[[read_stage]]$q30_statistics$total
          if (!is.null(q30_val)) {
            row <- mutate(row, Q30 = q30_val, .before = 1)
          }
          return(row)
        })
    }

    fetched_df <- bind_rows(fetched_data, .id = group_col)

    summarised_object_counts <-
      object[[]] %>%
      as_tibble() %>%
      group_by(!!sym(group_col)) %>%
      summarise(
        pxl_graph_edges = sum(n_edges),
        pxl_graph_proteins = sum(n_umi),
        pxl_graph_reads = sum(reads_in_component)
      )
    fetched_df <- inner_join(fetched_df, summarised_object_counts, by = group_col)

    use_reported_summary <- !is.null(final_stage)

    result <-
      fetched_df %>%
      mutate(
        graph_edges = ifelse(
          use_reported_summary & !is.na(reported_graph_edges),
          reported_graph_edges,
          pxl_graph_edges
        ),
        graph_proteins = ifelse(
          use_reported_summary & !is.na(reported_graph_proteins),
          reported_graph_proteins,
          pxl_graph_proteins
        ),
        graph_reads = ifelse(
          use_reported_summary & !is.na(reported_graph_reads),
          reported_graph_reads,
          pxl_graph_reads
        ),
        valid_reads_saturation = sequencing_saturation(
          deduped_valid_reads,
          valid_reads
        ),
        graph_edge_saturation = ifelse(
          use_reported_summary & !is.na(reported_edge_saturation),
          100 * reported_edge_saturation,
          sequencing_saturation(graph_edges, graph_reads)
        ),
        graph_node_saturation = ifelse(
          use_reported_summary & !is.na(reported_node_saturation),
          reported_node_saturation,
          sequencing_saturation(graph_proteins, 2 * graph_reads)
        ),
        fraction_valid_reads = 100 * valid_reads / total_reads,
        fraction_graph_reads = 100 * graph_reads / total_reads
      ) %>%
      select(
        -reported_graph_edges,
        -reported_graph_proteins,
        -reported_graph_reads,
        -reported_edge_saturation,
        -reported_node_saturation,
        -pxl_graph_edges,
        -pxl_graph_proteins,
        -pxl_graph_reads
      )

    return(result)
  }


#' Get crossing edges data
#'
#' This function retrieves the crossing edges data from the sample quality control metrics.
#'
#' @param sample_qc_metrics A list containing quality control metrics for each sample.
#' @param technology A technology name, required. See [validate_es_technology()].
#'
#' @return A tibble containing the crossing edges data for each sample.
#'
#' @export
#'
get_crossing_edges <-
  function(sample_qc_metrics, technology) {
    pixelatorR:::assert_class(sample_qc_metrics, "list")

    if (is_hashed_technology(technology)) {
      group_col <- "pool"

      fetched_data <-
        .select_qc_groups(sample_qc_metrics, technology)$qc_data %>%
        lapply(function(sample_qc_data) {
          tibble(
            `Initial stage` =
              sample_qc_data$graph$crossing_edges_removed_initial_stage,
            `Refinement stage` = sample_qc_data$graph$crossing_edges_removed -
              sample_qc_data$graph$crossing_edges_removed_initial_stage,
            removed_total = sample_qc_data$graph$crossing_edges_removed,
            total_edges_in = sample_qc_data$graph$edge_count_pre_recovery
          )
        })
    } else {
      group_col <- "sample_alias"

      fetched_data <-
        sample_qc_metrics$qc_files %>%
        lapply(function(sample_qc_data) {
          tibble(
            `Initial stage` =
              sample_qc_data$graph$crossing_edges_removed_initial_stage,
            `Refinement stage` = sample_qc_data$graph$crossing_edges_removed -
              sample_qc_data$graph$crossing_edges_removed_initial_stage,
            removed_total = sample_qc_data$graph$crossing_edges_removed,
            total_edges_in = sample_qc_data$graph$edge_count_pre_recovery
          )
        })
    }

    fetched_data %>%
      bind_rows(.id = group_col) %>%
      pivot_longer(
        cols = c("Initial stage", "Refinement stage"),
        names_to = "type", values_to = "edges"
      ) %>%
      mutate(
        percent = edges / total_edges_in * 100
      )
  }

#' Get denoising data
#'
#' This function retrieves the denoising data from the sample quality control metrics.
#'
#' @param sample_qc_metrics A list containing quality control metrics for each sample.
#'
#' @return A tibble containing the denoising data for each sample.
#'
#' @export
#'
get_denoising_data <-
  function(sample_qc_metrics) {
    pixelatorR:::assert_class(sample_qc_metrics, "list")

    # Access denoise data from all slots
    denoise_res <-
      names(sample_qc_metrics) %>%
      lapply(function(slot) {
        # Determine the appropriate id column name based on the slot
        id_name <-
          c(
            qc_files = "sample_alias",
            pool_qc_files = "pool"
          )[slot]

        if (length(sample_qc_metrics[[slot]]) == 0) {
          return(NULL)
        }

        # Get denoising data for the current slot and format it into a tibble
        res <-
          lapply(names(sample_qc_metrics[[slot]]), function(nm) {
            return(tibble(
              id = nm,
              percent_umis_denoised =
                .scalar_qc_count(sample_qc_metrics[[slot]][[nm]]$denoise$ratio_of_umis_removed) * 100,
              number_of_umis_removed =
                .scalar_qc_count(sample_qc_metrics[[slot]][[nm]]$denoise$number_of_umis_removed)
            ))
          }) %>%
          bind_rows() %>%
          filter(!is.na(percent_umis_denoised) | !is.na(number_of_umis_removed))

        if (nrow(res) == 0) {
          return(NULL)
        }
        # Rename the id column to either sample_alias or pool depending on the slot
        return(
          res %>%
            rename(!!sym(id_name) := id)
        )
      })

    null_res <- sapply(denoise_res, is.null)
    if (sum(!null_res) == 0) {
      # Return NULL if all slots contain NULL or empty data
      return(NULL)
    } else {
      # Return the denoising data from the first slot that contains non-empty data
      return(denoise_res[!null_res][[1]])
    }
  }

#' Get denoising detail data
#'
#' This function retrieves per-component denoising detail from a Seurat object's
#' metadata, including UMIs removed by denoising method and isotype control marker fraction reduction.
#'
#' @param object A Seurat object containing denoising metadata columns.
#'
#' @return A list with `by_method` and `isotype_reduction` tibbles, or `NULL` when
#'   both are empty. Individual slots are `NULL` when required columns are absent.
#'
#' @export
#'
get_denoising_detail_data <-
  function(object) {
    pixelatorR:::assert_class(object, "Seurat")

    meta <-
      object[[]] %>%
      as_tibble(rownames = "sample_component")

    marked_cols <-
      grep("denoised_nodes_marked", names(meta), value = TRUE)
    marked_cols <- marked_cols[!grepl("stranded", marked_cols)]

    by_method <- NULL
    if (length(marked_cols) > 0) {
      by_method <-
        meta %>%
        select(sample_component, sample_alias, n_umi, all_of(marked_cols)) %>%
        pivot_longer(
          -c(sample_component, sample_alias, n_umi),
          names_to = "type",
          values_to = "umis_denoised"
        ) %>%
        mutate(
          type = str_remove(type, ".*_marked_") %>%
            str_remove("only_by_")
        ) %>%
        group_by(sample_alias, type) %>%
        summarise(
          umis_denoised = sum(umis_denoised),
          n_umi = sum(n_umi),
          .groups = "drop"
        ) %>%
        filter(umis_denoised > 0)

      if (nrow(by_method) == 0) {
        by_method <- NULL
      }
    }

    isotype_reduction <- NULL
    if (all(c("isotype_fraction", "pre_denoise_isotype_fraction") %in% names(meta))) {
      isotype_reduction <-
        meta %>%
        select(
          sample_component, sample_alias,
          isotype_fraction, pre_denoise_isotype_fraction
        ) %>%
        mutate(
          isotype_reduction = 1 - (isotype_fraction / pre_denoise_isotype_fraction),
          isotype_reduction = ifelse(isotype_reduction == 0, 1, isotype_reduction),
          isotype_reduction = ifelse(isotype_reduction < -1, -1, isotype_reduction)
        )

      if (nrow(isotype_reduction) == 0) {
        isotype_reduction <- NULL
      }
    }

    if (is.null(by_method) && is.null(isotype_reduction)) {
      return(NULL)
    }

    list(
      by_method = by_method,
      isotype_reduction = isotype_reduction
    )
  }

#' Get coreness data
#'
#' This function retrieves coreness data from a Seurat object and summarizes it by sample and component.
#'
#' @param object A Seurat object containing the coreness data.'
#'
#' @return A list containing the coreness data, component summary, and sample summary.
#'
#' @export
#'
get_coreness_data <-
  function(object) {
    pixelatorR:::assert_class(object, "Seurat")

    # Get k coreness data
    k_coreness_data <-
      object[[]] %>%
      as_tibble(rownames = "sample_component") %>%
      select(1, sample_alias, molecules = n_umi, matches("^k_core")) %>%
      pivot_longer(
        cols = matches("k_core"),
        names_to = "k_core", values_to = "nodes"
      ) %>%
      mutate(
        nodes = ifelse(!is.finite(nodes), 0, nodes),
        percent_nodes = 100 * nodes / molecules,
        coreness = as.numeric(str_extract(k_core, "[0-9]+"))
      )

    k_coreness_summary <-
      k_coreness_data %>%
      group_by(sample_component, sample_alias) %>%
      summarise(
        mean_coreness = weighted.mean(coreness, nodes),
        percent_dangling_nodes = percent_nodes[coreness == 1],
        percent_well_connected_nodes = sum(percent_nodes[coreness >= 3])
      )

    k_coreness_summary_sample <-
      k_coreness_summary %>%
      group_by(sample_alias) %>%
      summarise(
        median_mean_coreness = median(mean_coreness),
        median_percent_dangling_nodes = median(percent_dangling_nodes),
        median_percent_well_connected_nodes = median(percent_well_connected_nodes)
      )

    return_list <-
      list(
        data = k_coreness_data,
        component_summary = k_coreness_summary,
        sample_summary = k_coreness_summary_sample
      )

    return(return_list)
  }

#' Get degree distribution data
#'
#' This function retrieves degree distribution data from the sample quality control metrics.
#'
#' @param sample_qc_metrics A list containing quality control metrics for each sample.
#' @param technology A technology name, required. See [validate_es_technology()].
#' @param stage Name of the stage reporting UMI degree distributions (default is `"collapse"`).
#'
#' @return A tibble containing the degree distribution data for each sample.
#'
#' @export
#'
get_degree_distribution <-
  function(sample_qc_metrics, technology, stage = "collapse") {
    pixelatorR:::assert_class(sample_qc_metrics, "list")
    pixelatorR:::assert_single_value(stage, type = "string")

    qc_groups <- .select_qc_groups(sample_qc_metrics, technology)
    group_col <- qc_groups$id_column
    qc_data <- qc_groups$qc_data

    result <-
      qc_data %>%
      lapply(function(sample_qc_data) {
        return(
          list(
            umi1 = sample_qc_data[[stage]]$umi1_degree_distribution,
            umi2 = sample_qc_data[[stage]]$umi2_degree_distribution
          ) %>%
            map(
              . %>%
                unlist() %>%
                enframe("degree", "n")
            ) %>%
            bind_rows(.id = "umi_type")
        )
      }) %>%
      bind_rows(.id = group_col) %>%
      group_by(!!sym(group_col)) %>%
      mutate(
        degree = as.integer(degree),
        percent_nodes = 100 * n / sum(n)
      ) %>%
      ungroup()

    return(result)
  }

#' Get read statistics for each sample
#'
#' This function retrieves read statistics for each sample from a Seurat object.
#'
#' @param object A Seurat object containing the data.
#'
#' @return A tibble summarizing read statistics for each sample.
#'
#' @export
#'
get_read_stats <-
  function(object) {
    pixelatorR:::assert_class(object, "Seurat")

    FetchData(object, c(
      "sample_alias", "reads_in_component", "n_umi",
      "isotype_fraction"
    )) %>%
      group_by(sample_alias) %>%
      summarise(
        # Number of cells
        n_cells = n(),
        n_cells_over10k = sum(n_umi > 10000),

        # Reads per cell
        median_reads_per_cell = median(reads_in_component),

        # Abs per cell
        median_abs_per_cell = median(n_umi),

        # Isotype control marker fraction
        median_isotype_count_pct = 100 * median(isotype_fraction),
      )
  }


#' Get sample hashing statistics for each sample
#'
#' @param object A Seurat object containing the data.
#' @param sample_qc_metrics A list containing quality control metrics for each sample, including pool QC
#' reports for hashed technologies.
#' @param technology A technology name, required. See [validate_es_technology()].
#'
#' @return `NULL` for an unhashed technology, otherwise a list of summary tables.
#'
#' @export
#'
get_hash_stats <- function(object, sample_qc_metrics, technology) {
  pixelatorR:::assert_class(object, "Seurat")
  pixelatorR:::assert_class(sample_qc_metrics, "list")

  if (!is_hashed_technology(technology)) {
    return(NULL)
  }

  hash_counts <- object[[]] %>%
    select(matches("hash_counts"))

  if (ncol(hash_counts) == 0) {
    cli_abort(
      "Technology {.val {technology}} requires hash count columns in the PXL data, but none were found."
    )
  }

  sample_hash_counts <- tibble(
    sample_alias = object$sample_alias,
    hash_counts = rowSums(hash_counts),
    total_counts = object$n_umi
  ) %>%
    group_by(sample_alias) %>%
    summarise(
      total_hash_counts = sum(hash_counts),
      total_counts = sum(total_counts),
      .groups = "drop"
    ) %>%
    mutate(hash_pct = total_hash_counts / total_counts)

  id_part <- str_extract(colnames(hash_counts)[seq_len(ncol(hash_counts))], "(?<=_)[[:alnum:]]+(?=\\.)")
  version_part <- str_extract(colnames(hash_counts)[seq_len(ncol(hash_counts))], "(?<=\\.)\\d+$") %>% as.integer()

  component_hash_counts <- lapply(unique(id_part), function(id) {
    hash_counts_subset <- hash_counts[, id_part == id, drop = FALSE]
    hash_counts_subset <- hash_counts_subset[, order(version_part[id_part == id]), drop = FALSE]
    colnames(hash_counts_subset) <- paste0(id, "-", seq_len(ncol(hash_counts_subset)))
    hash_counts_subset <- cbind(hash_counts_subset, sample_alias = object$sample_alias) %>%
      rownames_to_column("component") %>%
      pivot_longer(cols = -all_of(c("component", "sample_alias")), names_to = "hash", values_to = "count") %>%
      separate(hash, into = c("id", "version"), sep = "-")
    return(hash_counts_subset)
  }) %>%
    bind_rows()

  component_stats <- component_hash_counts %>%
    group_by(component, sample_alias, id) %>%
    mutate(purity = count / sum(count)) %>%
    mutate(purity = ifelse(is.na(purity), 0, purity))

  n_ids <- id_part %>%
    unique() %>%
    length()
  n_hashes <- version_part %>%
    unique() %>%
    length()
  id_hash_order <- paste0(rep(unique(id_part), n_hashes), "-", rep(1:n_hashes, each = n_ids))

  .create_heatmap_df <- function(component_stats, var = "purity", sample_levels) {
    component_stats %>%
      unite("hash", id, version, sep = "-") %>%
      select(component, sample_alias, hash, !!sym(var)) %>%
      pivot_wider(names_from = hash, values_from = !!sym(var)) %>%
      ungroup() %>%
      mutate(sample_alias = factor(sample_alias, levels = sample_levels)) %>%
      rename(sample_component = component)
  }


  component_stats_heatmap_purity <- .create_heatmap_df(
    component_stats,
    "purity",
    levels(object$sample_alias)
  ) %>%
    left_join(
      object[[]] %>%
        select(n_umi) %>%
        rownames_to_column("sample_component"),
      by = "sample_component"
    ) %>%
    rename(molecules = n_umi)
  attr(component_stats_heatmap_purity, "id_hash_order") <- id_hash_order

  component_stats_heatmap_fraction <- .create_heatmap_df(
    component_stats,
    "count",
    levels(object$sample_alias)
  )

  numeric_cols <- names(component_stats_heatmap_fraction)[
    sapply(component_stats_heatmap_fraction, is.numeric)
  ]

  # Heatmap data with fractions of counts per component
  component_stats_heatmap_fraction <- component_stats_heatmap_fraction %>%
    rowwise() %>%
    mutate(
      r_sum = sum(dplyr::c_across(tidyselect::all_of(numeric_cols)), na.rm = TRUE)
    ) %>%
    mutate(dplyr::across(tidyselect::all_of(numeric_cols), ~ .x / r_sum)) %>%
    select(-r_sum)
  attr(component_stats_heatmap_fraction, "id_hash_order") <- id_hash_order

  sample_stats <- component_stats %>%
    group_by(component, id) %>%
    dplyr::slice_max(order_by = purity, n = 1, with_ties = FALSE) %>%
    group_by(sample_alias, id) %>%
    summarise(
      mean_purity = mean(purity),
      .groups = "drop"
    ) %>%
    mutate(sample_alias = factor(sample_alias, levels = unique(object$sample_alias))) %>%
    pivot_wider(names_from = id, values_from = mean_purity, names_prefix = "mean_purity_") %>%
    left_join(sample_hash_counts %>% select(sample_alias, hash_pct), by = "sample_alias")

  pool_qc_files <- .select_qc_groups(sample_qc_metrics, technology)$qc_data

  # Sample confidence per component and sample
  component_sample_confidence <-
    pool_qc_files %>%
    lapply(function(pool) {
      sample_confidence <-
        pool$sample_calling$sample_confidences_per_sample

      hash_enrichment_factor <-
        pool$sample_calling$hash_enrichment_factors_per_sample

      if (!is.null(sample_confidence)) {
        sample_confidence %>%
          lapply(tibble) %>%
          bind_rows(.id = "sample") %>%
          rename(sample_confidence = 2) %>%
          return()
      } else {
        hash_enrichment_factor %>%
          lapply(tibble) %>%
          bind_rows(.id = "sample") %>%
          rename(hash_enrichment_factor = 2) %>%
          return()
      }
    }) %>%
    bind_rows(.id = "pool") %>%
    mutate(
      sample =
        ifelse(str_detect(sample, "undetermined$"),
          str_remove(sample, paste0(pool, "_")),
          sample
        )
    )

  # Pool Stats
  pool_stats <-
    pool_qc_files %>%
    lapply(function(pool) {
      tibble(
        cells_in_pool = pool$sample_calling$number_of_components,
        percent_called_cells = 100 * pool$sample_calling$percentage_of_components_successfully_called
      )
    }) %>%
    bind_rows(.id = "pool")


  list(
    pool_stats = pool_stats,
    component_stats = component_stats,
    component_stats_heatmap_purity = component_stats_heatmap_purity,
    component_stats_heatmap_fraction = component_stats_heatmap_fraction,
    sample_stats = sample_stats,
    component_sample_confidence = component_sample_confidence
  )
}


#' Format a quality control metric
#'
#' Applies samplesheet aliases and factor ordering to one quality control
#' metric table or a nested list of metric tables.
#'
#' @param metric A data frame, nested list of data frames, or `NULL`.
#' @param sample_sheet A samplesheet containing sample and optional pool
#'   metadata.
#'
#' @return The formatted metric, or `NULL` when the input is empty.
#'
#' @noRd
.format_qc_metric <- function(metric, sample_sheet) {
  if (is.null(metric)) {
    return(NULL)
  }

  if (inherits(metric, "list")) {
    metric <- lapply(
      metric,
      .format_qc_metric,
      sample_sheet = sample_sheet
    )
  } else if (nrow(metric) == 0) {
    return(NULL)
  }

  if ("sample" %in% names(metric) && !"sample_alias" %in% names(metric)) {
    metric <-
      metric %>%
      left_join(
        select(sample_sheet, sample_alias, sample),
        by = "sample"
      ) %>%
      mutate(
        sample_alias = ifelse(
          sample == "undetermined",
          "undetermined",
          sample_alias
        )
      ) %>%
      filter(!is.na(sample_alias)) %>%
      select(-sample)
  }

  if ("sample_alias" %in% names(metric)) {
    sample_levels <-
      sample_sheet$sample_alias[
        sample_sheet$sample_alias %in% unique(metric$sample_alias)
      ]

    if (length(sample_levels) == 0) {
      cli_abort(
        "None of the sample_alias values in the table are present in the sample sheet."
      )
    }

    if ("undetermined" %in% metric$sample_alias) {
      sample_levels <- c(sample_levels, "undetermined")
    }
    metric <- order_sample_alias_factors(metric, levels = sample_levels)
  }

  if ("pool" %in% names(metric)) {
    pool_levels <-
      unique(sample_sheet$pool[!is.na(sample_sheet$pool)])
    pool_levels <- pool_levels[pool_levels %in% unique(metric$pool)]

    if (length(pool_levels) == 0) {
      cli_abort(
        "None of the pool values in the table are present in the sample sheet."
      )
    }

    metric <- order_sample_alias_factors(
      metric,
      levels = pool_levels,
      column_name = "pool"
    )
  }

  return(metric)
}

#' Get quality control metrics for samples
#'
#' This function retrieves quality control metrics for samples from the provided sample QC metrics and sample sheet.
#'
#' @param object A Seurat object containing the data.
#' @param sample_qc_metrics A list containing quality control metrics for each sample.
#' @param sample_sheet A data frame containing sample metadata, including `sample_alias`.
#' @param technology A technology name, required. See [validate_es_technology()].
#'
#' @return A list containing various quality control metrics for each sample.
#'
#' @export
#'
get_qc_metrics <-
  function(object, sample_qc_metrics, sample_sheet, technology) {
    outdata <-
      list(
        read_stats = get_read_stats(object),
        sample_hash_stats = get_hash_stats(object, sample_qc_metrics, technology),
        seq_saturation = get_seq_saturation(object, sample_qc_metrics, technology),
        crossing_edges = get_crossing_edges(sample_qc_metrics, technology),
        degree_distribution = get_degree_distribution(sample_qc_metrics, technology),
        denoising = get_denoising_data(sample_qc_metrics),
        denoising_detail = get_denoising_detail_data(object),
        coreness = get_coreness_data(object),
        top_markers = get_top_markers(object, "sample_alias",
          n_markers = c(3, 5)
        )
      )

    formatted_data <-
      outdata %>%
      names() %>%
      set_names() %>%
      lapply(function(nm) {
        metric <- tryCatch(
          expr = {
            .format_qc_metric(outdata[[nm]], sample_sheet)
          },
          error = function(e) {
            cli_abort(c(
              "Error encountered in element: '{nm}'",
              "x" = "Original error: {e$message}"
            ))
          }
        )

        return(metric)
      })

    return(formatted_data)
  }

#' Process metrics table content
#'
#' @param table_content_list List of metric tables to join.
#' @param detailed Whether to restrict to a short set of columns.
#'
#' @noRd
#'
.process_metrics_table_content <-
  function(table_content_list, detailed = TRUE) {
    table_content_list <-
      table_content_list %>%
      keep(function(table) {
        return(!is.null(table) && nrow(table) > 0)
      })

    if (length(table_content_list) == 0) {
      return(NULL)
    }

    join_by <- ifelse(
      "sample_alias" %in% names(table_content_list[[1]]),
      "sample_alias",
      "pool"
    )

    table_content <-
      table_content_list %>%
      reduce(dplyr::full_join, by = join_by) %>%
      select(1, any_of(key_metric_definitions$var))

    if (!detailed) {
      table_content <-
        table_content %>%
        select(1, any_of(c(
          "n_cells",
          "cells_in_pool",
          "percent_called_cells",
          "median_isotype_count_pct",
          "median_abs_per_cell",
          "median_reads_per_cell",
          "total_reads",
          "fraction_graph_reads",
          "percent_umis_denoised",
          "graph_node_saturation",
          "graph_edge_saturation",
          "median_mean_coreness",
          "nodes_collapsed_fraction"
        )))
    }

    if (ncol(table_content) > 1) {
      for (i in seq(from = 2, to = ncol(table_content))) {
        definitions_i <- which(
          key_metric_definitions$var == colnames(table_content)[i]
        )

        if (is.numeric(table_content[[i]])) {
          table_content[, i] <-
            table_content[, i] / key_metric_definitions$scale[definitions_i]
        }
        colnames(table_content)[i] <-
          key_metric_definitions$display_name[definitions_i]
      }
    }

    table_content <-
      table_content %>%
      mutate(across(where(is.numeric), ~ round(.x, 2))) %>%
      mutate_all(as.character)

    return(table_content)
  }


#' Create a key metric table for samples
#'
#' This function creates a key metric table for samples by combining various
#' quality control metrics and formatting them for display.
#'
#' @param es_data An `es_data` object containing quality control metrics.
#' @param detailed A logical value indicating whether to include all metrics.
#' @param return_data A logical value indicating whether to return the data instead of the formatted table.
#'
#' @return A named list with elements `sample` and `pool` (the latter may be `NULL`). With
#'   `return_data = TRUE`, returns pre-styled tibbles in the same structure.
#'
#' @export
#'
key_metric_table <-
  function(es_data, detailed = TRUE, return_data = FALSE) {
    pixelatorR:::assert_class(es_data, "es_data")
    qc_metrics_tables <- es_data$qc

    crossing_edges <- qc_metrics_tables$crossing_edges
    if (
      is.null(crossing_edges) ||
        !all(c("type", "percent") %in% names(crossing_edges)) ||
        !any(c("sample_alias", "pool") %in% names(crossing_edges))
    ) {
      crossing_edges <- NULL
    } else {
      crossing_edges <-
        crossing_edges %>%
        select(
          any_of(c("sample_alias", "pool")),
          type,
          percent
        ) %>%
        pivot_wider(names_from = "type", values_from = "percent")
    }

    table_content_list <-
      list(
        qc_metrics_tables$read_stats,
        qc_metrics_tables$seq_saturation,
        qc_metrics_tables$denoising,
        qc_metrics_tables$sample_hash_stats$pool_stats,
        qc_metrics_tables$coreness$sample_summary,
        qc_metrics_tables$top_markers,
        crossing_edges,
        qc_metrics_tables$graph_collapse
      )

    if ("sample_hash_stats" %in% names(qc_metrics_tables) && !is.null(qc_metrics_tables$sample_hash_stats)) {
      table_content_list <- c(table_content_list, list(qc_metrics_tables$sample_hash_stats$sample_stats))
    }

    table_content_list <-
      table_content_list %>%
      keep(function(table) {
        return(!is.null(table) && nrow(table) > 0)
      })

    pool_content <- vapply(
      table_content_list,
      function(table) {
        return("pool" %in% names(table))
      },
      logical(1)
    )

    table_content <-
      list(
        sample = .process_metrics_table_content(
          table_content_list[!pool_content],
          detailed = detailed
        ),
        pool = .process_metrics_table_content(
          table_content_list[pool_content],
          detailed = detailed
        )
      )

    if (!is.null(table_content$sample)) {
      table_content$sample <-
        table_content$sample %>%
        rename(
          `Sample ID` = sample_alias
        )
    }

    if (!is.null(table_content$pool)) {
      table_content$pool <-
        table_content$pool %>%
        rename(
          `Pool ID` = pool
        )
    }

    if (return_data) {
      return(table_content)
    }

    .add_tooltips_to_colnames <- function(tb) {
      colnames(tb) <- vapply(
        colnames(tb),
        function(col) {
          desc <- key_metric_definitions$description[
            key_metric_definitions$display_name == col
          ]
          if (length(desc) == 1) {
            format_with_info_bootstrap(col, desc)
          } else {
            col
          }
        },
        character(1)
      )
      return(tb)
    }

    if (!is.null(table_content$pool)) {
      pool_table <-
        table_content$pool %>%
        .add_tooltips_to_colnames() %>%
        style_table(
          escape = FALSE,
          tooltips = TRUE
        )
    } else {
      pool_table <- NULL
    }

    if (!is.null(table_content$sample)) {
      sample_table <-
        table_content$sample %>%
        .add_tooltips_to_colnames() %>%
        style_table(
          escape = FALSE,
          tooltips = TRUE
        )
    } else {
      sample_table <- NULL
    }

    result <- list(
      pool = pool_table,
      sample = sample_table
    )

    return(result)
  }


#' Format content with an info icon and tooltip
#'
#' This function formats content with an info icon that displays a tooltip
#' with additional information when hovered over.
#'
#' @param content A string containing the content to be formatted.
#' @param description A string containing the description to be displayed in the tooltip.
#'
#' @return A formatted string with an info icon and tooltip.
#'
#' @export
#'
format_with_info_bootstrap <-
  function(content, description) {
    # Use Bootstrap info icon with tooltip
    sprintf(
      '%s <i class="bi bi-info-circle-fill text-primary"
        data-bs-toggle="tooltip"
        data-bs-title="%s"
        style="cursor:help;"></i>',
      content,
      description
    )
  }

#' Key metric definitions
#'
#' This tibble contains definitions for key metrics.
#'
#' @noRd
#'
key_metric_definitions <-
  tibble::tribble(
    ~var, ~display_name, ~scale,
    ~description,
    "n_cells", "Number of cells in sample", 1,
    "Total number of cells in the sample.",
    "n_cells_over10k", "Number of cells >10k nodes", 1,
    "Number of cells with more than 10,000 nodes (proteins).",
    "median_isotype_count_pct", "Isotype control marker fraction [%]", 1,
    "Median percentage of counts attributed to isotype control markers across all cells in the sample.",
    "median_abs_per_cell", "Median proteins per cell [k]", 1e3,
    "Median number of proteins (nodes) per cell, scaled to thousands.",
    "median_reads_per_cell", "Median reads per cell [k]", 1e3,
    "Median number of reads per cell, scaled to thousands.",
    "Q30", "Q30 [%]", 1e-2,
    "Percentage of bases with a Q30 Phred score of at least 30. Q30 indicates a 99.9% base call accuracy.",
    "total_reads", "Total reads [M]", 1e6,
    "Total number of reads in the sample, scaled to millions.",
    "valid_reads", "Valid reads [M]", 1e6,
    "Total number of valid reads in the sample, excluding reads that do not map to any panel protein,
    scaled to millions.",
    "graph_proteins", "Graph Nodes [M]", 1e6,
    "Total number of graph nodes (proteins) in the sample, excluding nodes that don't belong to any cell,
    scaled to millions.",
    "graph_edges", "Graph Edges [M]", 1e6,
    "Total number of graph edges in the sample, excluding edges that don't belong to any cell, scaled to millions.",
    "graph_node_saturation", "Graph node saturation [%]", 1,
    "Percentage of graph nodes that are saturated, indicating the proportion of nodes that have been fully sampled.",
    "graph_edge_saturation", "Graph edge saturation [%]", 1,
    "Percentage of graph edges that are saturated, indicating the proportion of edges that have been fully sampled.",
    "valid_reads_saturation", "Valid reads saturation [%]", 1,
    "Percentage of valid reads that are saturated, indicating the proportion of reads that have been fully sampled.",
    "fraction_valid_reads", "% Valid reads", 1,
    "Percentage of total reads that are valid reads.",
    "fraction_graph_reads", "% Graph reads", 1,
    "Percentage of total reads that contribute to a final cell graph.",
    "percent_umis_denoised", "% Denoised UMIs", 1,
    "Percentage of unique molecular identifiers (UMIs) that have been removed in denoising.",
    "number_of_umis_removed", "Total denoised UMIs [M]", 1e6,
    "Total number of unique molecular identifiers (UMIs) that have been removed during the denoising process,
    scaled to millions.",
    "median_mean_coreness", "Median mean coreness", 1,
    "Median mean coreness across all components in the sample,
    indicating the average connectivity of nodes in cell graphs.",
    "median_percent_dangling_nodes", "Median % dangling nodes", 1,
    "Median percentage of dangling nodes in the sample,
    indicating the proportion of nodes that have a coreness of 1.",
    "median_percent_well_connected_nodes", "Median % well connected nodes", 1,
    "Median percentage of well-connected nodes in the sample,
    indicating the proportion of nodes that have a coreness of 3 or higher.",
    "top3_fraction", "Top 3 % counts", 1e-2,
    "Percentage of counts attributed to the top 3 abundant markers in the sample.",
    "top5_fraction", "Top 5 % counts", 1e-2,
    "Percentage of counts attributed to the top 5 abundant markers in the sample.",
    "top_markers", "Top 5 markers", 1,
    "The top 5 abundant markers in the sample.",
    "Initial stage", "% Crossing edges (Initial)", 1,
    "Percentage of edges that were crossing edges in the initial stage of graph refinement.",
    "Refinement stage", "% Crossing edges (Refinement)", 1,
    "Percentage of edges that were crossing edges in the refinement stage of graph refinement.",
    "mean_purity_B2M", "% B2M hash purity", 1e-2,
    "Mean purity of the B2M hash across components in the sample.",
    "mean_purity_CD298", "% CD298 hash purity", 1e-2,
    "Mean purity of the CD298 hash across components in the sample.",
    "mean_purity_CD98", "% CD98 hash purity", 1e-2,
    "Mean purity of the CD98 hash across components in the sample.",
    "hash_pct", "% hash counts", 1e-2,
    "Percentage of total UMI counts that are attributed to hashing antibodies.",
    "cells_in_pool", "Number of cells in pool", 1,
    "Number of cells in the pool.",
    "percent_called_cells", "% Sample called cells", 1,
    "Percentage of cells in the pool that were successfully called in sample calling.",
    "nodes_collapsed_fraction", "% Nodes collapsed", 1e-2,
    paste(
      "Percentage of the nodes considered by graph-collapse that were merged",
      "into a nearby node with a near-identical sequence."
    )
  )
