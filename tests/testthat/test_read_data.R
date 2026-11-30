test_that("File location works as expected", {
  file_paths <-
    c(
      "run_folder/pixelator/amplicon/A_sample_S1.report.json",
      "run_folder/pixelator/analysis/A_sample_S1.report.json",
      "run_folder/pixelator/collapse/A_sample_S1.collapse.m1.part_000.report.json",
      "run_folder/pixelator/collapse/A_sample_S1.collapse.m1.part_001.report.json",
      "run_folder/pixelator/collapse/A_sample_S1.collapse.m2.part_000.report.json",
      "run_folder/pixelator/collapse/A_sample_S1.collapse.m2.part_001.report.json",
      "run_folder/pixelator/collapse/A_sample_S1.report.json",
      "run_folder/pixelator/demux/A_sample_S1.report.json",
      "run_folder/pixelator/denoise/A_sample_S1.report.json",
      "run_folder/pixelator/graph/A_sample_S1.report.json",
      "run_folder/pixelator/layout/A_sample_S1.report.json",
      "run_folder/pixelator/A_sample_S1.layout.pxl",
      "run_folder/pixelator/post_analysis/A_sample_S1.report.json",
      "run_folder/pixelator/amplicon/A_sample_S2.report.json",
      "run_folder/pixelator/analysis/A_sample_S2.report.json",
      "run_folder/pixelator/collapse/A_sample_S2.collapse.m1.part_000.report.json",
      "run_folder/pixelator/collapse/A_sample_S2.collapse.m1.part_001.report.json",
      "run_folder/pixelator/collapse/A_sample_S2.collapse.m2.part_000.report.json",
      "run_folder/pixelator/collapse/A_sample_S2.collapse.m2.part_001.report.json",
      "run_folder/pixelator/collapse/A_sample_S2.report.json",
      "run_folder/pixelator/demux/A_sample_S2.report.json",
      "run_folder/pixelator/denoise/A_sample_S2.report.json",
      "run_folder/pixelator/graph/A_sample_S2.report.json",
      "run_folder/pixelator/layout/A_sample_S2.report.json",
      "run_folder/pixelator/A_sample_S2.layout.pxl",
      "run_folder/pixelator/post_analysis/A_sample_S2.report.json"
    )

  sample_sheet <-
    structure(list(sample = c("A_sample_S1", "A_sample_S2"), sample_alias = c("S1", "S2"), condition = c("PBMC", "PHA")), row.names = c(
      NA,
      -2L
    ), class = c("tbl_df", "tbl", "data.frame"))

  c(
    "run_folder/pixelator/A_sample_S1.amplicon.pxl",
    "run_folder/pixelator/A_sample_S1.demux.pxl",
    "run_folder/pixelator/A_sample_S1.graph.pxl",
    "run_folder/pixelator/A_sample_S1.denoise.pxl",
    "run_folder/pixelator/A_sample_S1.analysis.pxl",
    "run_folder/pixelator/A_sample_S1.post_analysis.pxl",
    "run_folder/pixelator/A_sample_S1.layout.pxl"
  ) %>%
    sapply(find_stage, stages = get_es_workflow_stages("amplicon_demux")$all) %>%
    expect_equal(c(
      "run_folder/pixelator/A_sample_S1.amplicon.pxl" = "amplicon",
      "run_folder/pixelator/A_sample_S1.demux.pxl" = "demux",
      "run_folder/pixelator/A_sample_S1.graph.pxl" = "graph",
      "run_folder/pixelator/A_sample_S1.denoise.pxl" = "denoise",
      "run_folder/pixelator/A_sample_S1.analysis.pxl" = "analysis",
      "run_folder/pixelator/A_sample_S1.post_analysis.pxl" = "post_analysis",
      "run_folder/pixelator/A_sample_S1.layout.pxl" = "layout"
    ))

  expect_error(find_stage(
    "run_folder/pixelator/A_sample_S1.notastage.pxl",
    stages = get_es_workflow_stages("amplicon_demux")$all
  ))
  expect_error(find_stage("run_folder/pixelator/A_sample_S1.graph.pxl"))

  expect_no_error(res <- get_file_paths(
    file_paths = file_paths,
    sample_sheet = sample_sheet,
    stages = get_es_workflow_stages("amplicon_demux"),
    technology = "proxiome-v1"
  ))

  expect_equal(
    res,
    list(
      data_files = structure(
        list(
          sample_alias = c(
            "S1",
            "S2"
          ),
          filename = c(
            "run_folder/pixelator/A_sample_S1.layout.pxl",
            "run_folder/pixelator/A_sample_S2.layout.pxl"
          )
        ),
        row.names = c(
          NA,
          -2L
        ),
        class = c("tbl_df", "tbl", "data.frame")
      ),
      qc_files = structure(
        list(
          sample_alias = c(
            "S1", "S1",
            "S1", "S1", "S1",
            "S1", "S1", "S1",
            "S2", "S2", "S2",
            "S2", "S2", "S2",
            "S2", "S2"
          ),
          filename = c(
            "run_folder/pixelator/amplicon/A_sample_S1.report.json",
            "run_folder/pixelator/analysis/A_sample_S1.report.json",
            "run_folder/pixelator/collapse/A_sample_S1.report.json",
            "run_folder/pixelator/demux/A_sample_S1.report.json",
            "run_folder/pixelator/denoise/A_sample_S1.report.json",
            "run_folder/pixelator/graph/A_sample_S1.report.json",
            "run_folder/pixelator/layout/A_sample_S1.report.json",
            "run_folder/pixelator/post_analysis/A_sample_S1.report.json",
            "run_folder/pixelator/amplicon/A_sample_S2.report.json",
            "run_folder/pixelator/analysis/A_sample_S2.report.json",
            "run_folder/pixelator/collapse/A_sample_S2.report.json",
            "run_folder/pixelator/demux/A_sample_S2.report.json",
            "run_folder/pixelator/denoise/A_sample_S2.report.json",
            "run_folder/pixelator/graph/A_sample_S2.report.json",
            "run_folder/pixelator/layout/A_sample_S2.report.json",
            "run_folder/pixelator/post_analysis/A_sample_S2.report.json"
          ),
          stage = c(
            `run_folder/pixelator/amplicon/A_sample_S1.report.json` =
              "amplicon",
            `run_folder/pixelator/analysis/A_sample_S1.report.json` =
              "analysis",
            `run_folder/pixelator/collapse/A_sample_S1.report.json` =
              "collapse",
            `run_folder/pixelator/demux/A_sample_S1.report.json` =
              "demux",
            `run_folder/pixelator/denoise/A_sample_S1.report.json` =
              "denoise",
            `run_folder/pixelator/graph/A_sample_S1.report.json` =
              "graph",
            `run_folder/pixelator/layout/A_sample_S1.report.json` =
              "layout",
            `run_folder/pixelator/post_analysis/A_sample_S1.report.json` =
              "post_analysis",
            `run_folder/pixelator/amplicon/A_sample_S2.report.json` =
              "amplicon",
            `run_folder/pixelator/analysis/A_sample_S2.report.json` =
              "analysis",
            `run_folder/pixelator/collapse/A_sample_S2.report.json` =
              "collapse",
            `run_folder/pixelator/demux/A_sample_S2.report.json` =
              "demux",
            `run_folder/pixelator/denoise/A_sample_S2.report.json` =
              "denoise",
            `run_folder/pixelator/graph/A_sample_S2.report.json` =
              "graph",
            `run_folder/pixelator/layout/A_sample_S2.report.json` =
              "layout",
            `run_folder/pixelator/post_analysis/A_sample_S2.report.json` =
              "post_analysis"
          )
        ),
        row.names = c(NA, -16L), class = c("tbl_df", "tbl", "data.frame")
      ),
      pool_qc_files = NULL
    )
  )
})

test_that("kebab-case stage directories resolve to snake_case stages", {
  edgelist_stages <- get_es_workflow_stages("edgelist_aggregate")$all

  expect_equal(
    c(
      kebab = find_stage(
        "run/pixelator/graph-collapse/pool1.report.json",
        stages = edgelist_stages
      ),
      snake = find_stage(
        "run/pixelator/graph_collapse/pool1.report.json",
        stages = edgelist_stages
      ),
      meta = find_stage(
        "run/pixelator/graph-collapse/pool1.meta.json",
        stages = edgelist_stages
      ),
      other_stage = find_stage(
        "run/pixelator/sample-calling/pool1.report.json",
        stages = edgelist_stages
      )
    ),
    c(
      kebab = "graph_collapse", snake = "graph_collapse",
      meta = "graph_collapse", other_stage = "sample_calling"
    )
  )

  # A kebab-case directory that is not a stage stays unknown
  expect_equal(
    find_stage(
      "run/pixelator/not-a-stage/pool1.report.json",
      allow_unknown = TRUE,
      stages = edgelist_stages
    ),
    "not-a-stage"
  )
  expect_error(find_stage(
    "run/pixelator/not-a-stage/pool1.report.json",
    stages = edgelist_stages
  ))

  # A vocabulary without the stage does not match it
  expect_error(find_stage(
    "run/pixelator/graph-collapse/pool1.report.json",
    stages = get_es_workflow_stages("amplicon_demux")$all
  ))

  # Stage vocabularies must be snake_case, so a kebab-case name cannot clash
  # with its snake_case spelling
  hyphenated_stages <- get_es_workflow_stages("edgelist_aggregate")
  hyphenated_stages$all[hyphenated_stages$all == "graph_collapse"] <- "graph-collapse"
  expect_error(
    pixelatorES:::.validate_es_workflow_stages(hyphenated_stages),
    "snake_case"
  )

  # Reports from a raw pipeline output land on pool_qc_files$graph_collapse
  run_dir <- tempfile("pixelatorES_graph_collapse_test_")
  dir.create(file.path(run_dir, "pixelator", "graph-collapse"), recursive = TRUE)
  on.exit(unlink(run_dir, recursive = TRUE), add = TRUE)
  writeLines(
    '{"sample_id": "pool1", "report_type": "graph-collapse", "nodes_collapsed_fraction": 0.1}',
    file.path(run_dir, "pixelator", "graph-collapse", "pool1.report.json")
  )
  writeLines(
    '{"command": "pixelator single-cell-pna graph-collapse"}',
    file.path(run_dir, "pixelator", "graph-collapse", "pool1.meta.json")
  )

  paths <- get_file_paths(
    data_folder = run_dir,
    sample_sheet = tibble(
      sample = "sample1", sample_alias = "S1", condition = "A", pool = "pool1"
    ),
    stages = get_es_workflow_stages("edgelist_aggregate"),
    technology = "proxiome-v2"
  )
  expect_equal(
    list(
      stage = unname(paths$pool_qc_files$stage),
      file = basename(paths$pool_qc_files$filename)
    ),
    list(stage = "graph_collapse", file = "pool1.report.json")
  )
})

test_that("Custom stage vocabularies drive file discovery as expected", {
  custom_stages <- list(
    all = c("amplicon", "demux", "graph", "analysis"),
    pool = "amplicon",
    pxl_preference = c("analysis", "graph")
  )

  expect_equal(
    find_stage("run/A_sample_S1.graph.pxl", stages = custom_stages$all),
    "graph"
  )
  expect_error(
    find_stage("run/A_sample_S1.layout.pxl", stages = custom_stages$all)
  )
  expect_equal(
    find_stage("run/A_sample_S1.layout.pxl", stages = get_es_workflow_stages("amplicon_demux")$all),
    "layout"
  )

  file_paths <- c(
    "run/amplicon/A_sample_S1.report.json",
    "run/graph/A_sample_S1.report.json",
    "run/analysis/A_sample_S1.report.json",
    "run/A_sample_S1.graph.pxl",
    "run/A_sample_S1.analysis.pxl"
  )
  sample_sheet <- tibble(
    sample = "A_sample_S1",
    sample_alias = "S1",
    condition = "PBMC"
  )

  # pxl_preference decides the winner: the custom vocabulary ranks graph last.
  expect_equal(
    get_file_paths(
      file_paths = file_paths,
      sample_sheet = sample_sheet,
      stages = custom_stages,
      technology = "proxiome-v1"
    )$data_files$filename,
    "run/A_sample_S1.graph.pxl"
  )
  expect_equal(
    get_file_paths(
      file_paths = file_paths,
      sample_sheet = sample_sheet,
      stages = get_es_workflow_stages("amplicon_demux"),
      technology = "proxiome-v1"
    )$data_files$filename,
    "run/A_sample_S1.analysis.pxl"
  )

  expect_error(
    get_file_paths(
      file_paths = file_paths,
      sample_sheet = sample_sheet,
      stages = list(all = "graph"),
      technology = "proxiome-v1"
    )
  )

  # The collapse shard filter only applies to vocabularies that have the stage.
  shard_paths <- c(
    "run/collapse/A_sample_S1.collapse.m1.part_000.report.json",
    "run/collapse/A_sample_S1.report.json",
    "run/graph/A_sample_S1.report.json",
    "run/A_sample_S1.graph.pxl"
  )

  expect_equal(
    nrow(get_file_paths(
      file_paths = shard_paths,
      sample_sheet = sample_sheet,
      stages = get_es_workflow_stages("amplicon_demux"),
      technology = "proxiome-v1"
    )$qc_files),
    2
  )
  expect_equal(
    nrow(get_file_paths(
      file_paths = shard_paths,
      sample_sheet = sample_sheet,
      allow_unknown = TRUE,
      stages = custom_stages,
      technology = "proxiome-v1"
    )$qc_files),
    3
  )
})

test_that("Unknown stages can be omitted as expected", {
  file_paths <- c(
    "run/graph/A_sample_S1.report.json",
    "run/A_sample_S1.graph.pxl",
    "run/edgelist/A_sample_S1.report.json",
    "run/A_sample_S1.edgelist.pxl"
  )
  sample_sheet <- tibble(
    sample = "A_sample_S1",
    sample_alias = "S1",
    condition = "PBMC"
  )
  stages <- get_es_workflow_stages("amplicon_demux")

  expect_error(
    get_file_paths(
      file_paths = file_paths,
      sample_sheet = sample_sheet,
      stages = stages,
      technology = "proxiome-v1"
    ),
    "Could not determine stage for file"
  )

  omitted <- get_file_paths(
    file_paths = file_paths,
    sample_sheet = sample_sheet,
    on_unknown_stage = "omit",
    stages = stages,
    technology = "proxiome-v1"
  )

  expect_equal(
    list(
      data_files = omitted$data_files$filename,
      qc_files = omitted$qc_files$filename,
      unknown_stage_files = attr(omitted, "unknown_stage_files")
    ),
    list(
      data_files = "run/A_sample_S1.graph.pxl",
      qc_files = "run/graph/A_sample_S1.report.json",
      unknown_stage_files = c(
        "run/A_sample_S1.edgelist.pxl",
        "run/edgelist/A_sample_S1.report.json"
      )
    )
  )
})

test_that("Custom stage vocabularies drive QC extraction as expected", {
  qc_metrics <- list(
    qc_files = list(
      S1 = list(build = list(n = 1L), tally = list(n = 2L)),
      S2 = list(build = list(n = 3L), tally = list(n = 4L))
    ),
    pool_qc_files = list(
      P1 = list(build = list(n = 98L), tally = list(n = 99L))
    )
  )
  custom_stages <- list(
    all = c("build", "tally"),
    pool = "tally",
    pxl_preference = "build"
  )

  expect_equal(
    .extract_sample_qc_metrics(
      qc_metrics,
      vars = "n",
      stage = "build",
      stages = custom_stages
    ),
    tibble(sample_alias = c("S1", "S2"), n = c(1L, 3L))
  )

  # `pool` routes the stage to pool-level QC instead.
  expect_equal(
    .extract_sample_qc_metrics(
      qc_metrics,
      vars = "n",
      stage = "tally",
      stages = custom_stages,
      technology = "proxiome-v2"
    ),
    tibble(sample_alias = "P1", n = 99L)
  )

  expect_error(
    .extract_sample_qc_metrics(
      qc_metrics,
      vars = "n",
      stage = "graph",
      stages = custom_stages
    )
  )
  expect_error(
    .extract_sample_qc_metrics(
      qc_metrics,
      vars = "n",
      stage = "build",
      stages = get_es_workflow_stages("amplicon_demux")
    )
  )
  expect_error(.extract_sample_qc_metrics(qc_metrics, vars = "n", stage = "build"))
})


test_that("File reading works as expected", {
  data_files <-
    structure(
      list(
        sample_alias = c(
          S01_PBMC_unstimulated_S1 = "S1",
          S02_PHA_S2 = "S2"
        ),
        filename = c(
          minimal_pna_pxl_file(),
          minimal_pna_pxl_file()
        )
      ),
      row.names = c(NA, -2L), class = c("tbl_df", "tbl", "data.frame")
    )

  sample_sheet <-
    structure(list(
      sample = c("S01_PBMC_unstimulated_S1", "S02_PHA_S2"), design = c("pna-2", "pna-2"), panel = c(
        "pna-rnd-158plex-final",
        "pna-rnd-158plex-final"
      ), fastq_1 = c(
        "s3://fastq/PNA061_Sample1_S1_R1_001.fastq.gz",
        "s3://fastq/PNA061_Sample2_S2_R1_001.fastq.gz"
      ), fastq_2 = c(
        "s3://fastq/PNA061_Sample1_S1_R2_001.fastq.gz",
        "s3://fastq/PNA061_Sample2_S2_R2_001.fastq.gz"
      ), sample_alias = c("S1", "S2"), condition = c("PBMC", "PHA")
    ), row.names = c(NA, -2L), class = c(
      "tbl_df", "tbl",
      "data.frame"
    ))

  seur_list <-
    data_files %>%
    select(sample_alias, filename) %>%
    deframe() %>%
    lapply(
      ReadPNA_Seurat,
      load_proximity_scores = FALSE,
      detailed_meta_data = TRUE
    )
  expect_s4_class(seur_list[[1]], "Seurat")

  # Data merging
  expect_no_error(seur_comb <- merge_data(
    seur_list,
    sample_sheet,
    technology = "proxiome-v1"
  ))
  expect_s4_class(seur_comb, "Seurat")
  expect_equal(dim(seur_comb), dim(seur_list[[1]]) * c(1, 2))
  expect_equal(
    colnames(merge_data(rev(seur_list), sample_sheet, technology = "proxiome-v1")),
    colnames(seur_comb)
  )

  expect_error(merge_data(unname(seur_list), sample_sheet, technology = "proxiome-v1"))
  expect_error(merge_data(unname(seur_list[1]), sample_sheet, technology = "proxiome-v1"))

  # Single sample data keeps the file-sample map in sync with the cell IDs
  seur_single <- merge_data(seur_list[1], sample_sheet[1, ], technology = "proxiome-v1")
  expect_equal(colnames(seur_single), paste0("S1_", colnames(seur_list[[1]])))
  expect_equal(
    sort(unname(FSMap(seur_single)$id_map[[1]]$current_id)),
    sort(colnames(seur_single))
  )

  # Data downsampling
  expect_no_error(seur_down <- downsample_data(seur_comb,
    control_markers = c("mIgG1", "mIgG2a", "mIgG2b"),
    n_cells = 3, n_markers = 5
  ))
  expect_s4_class(seur_down, "Seurat")
  expect_equal(dim(seur_down), c(5, 6))

  # Edge case 1: fewer cells than requested in at least one sample
  expect_warning(
    seur_down_low_cells <- downsample_data(
      seur_comb,
      control_markers = c("mIgG1", "mIgG2a", "mIgG2b"),
      n_cells = 1000,
      n_markers = 5
    ),
    "fewer cells"
  )
  expect_equal(ncol(seur_down_low_cells), ncol(seur_comb))

  # Edge case 2: fewer non-control markers available than requested
  all_markers <- rownames(seur_comb)
  expect_gt(length(all_markers), 1)
  control_set <- all_markers[-length(all_markers)]
  expect_warning(
    seur_down_low_markers <- downsample_data(
      seur_comb,
      control_markers = control_set,
      n_cells = 3,
      n_markers = nrow(seur_comb) + 5
    ),
    "non-control markers"
  )
  expect_equal(nrow(seur_down_low_markers), nrow(seur_comb))

  # Sample sheet reading
  expect_no_error(sample_sheet <- read_samplesheet(test_samplesheet()))
  expect_equal(
    sample_sheet,
    structure(
      list(
        sample = c("S01_PBMC_unstimulated_S1", "S02_PHA_S2"),
        sample_alias = c("S1", "S2"),
        condition = c("PBMC", "PHA")
      ),
      row.names = c(NA, -2L),
      class = c(
        "tbl_df", "tbl",
        "data.frame"
      )
    )
  )


  expect_no_error(data_paths <-
    get_file_paths(
      data_folder = test_data_folder(),
      sample_sheet = sample_sheet,
      stages = get_es_workflow_stages("amplicon_demux"),
      technology = "proxiome-v1"
    ))
  expect_equal(
    data_paths$data_files %>%
      mutate(filename = str_remove(filename, ".*extdata/")),
    structure(
      list(
        sample_alias = c(
          "S1",
          "S2"
        ),
        filename = c(
          "qc_jsons/S01_PBMC_unstimulated_S1.layout.pxl",
          "qc_jsons/S02_PHA_S2.layout.pxl"
        )
      ),
      row.names = c(NA, -2L),
      class = c(
        "tbl_df",
        "tbl", "data.frame"
      )
    )
  )
  expect_equal(
    data_paths$qc_files %>%
      mutate(
        filename = str_remove(filename, ".*extdata/"),
        stage = unname(stage)
      ),
    structure(
      list(
        sample_alias = c(
          "S1",
          "S2", "S1", "S2",
          "S1", "S2", "S1",
          "S2", "S1", "S2",
          "S1", "S2", "S1",
          "S2", "S1", "S2"
        ), filename = c(
          "qc_jsons/amplicon/S01_PBMC_unstimulated_S1.report.json",
          "qc_jsons/amplicon/S02_PHA_S2.report.json", "qc_jsons/analysis/S01_PBMC_unstimulated_S1.report.json",
          "qc_jsons/analysis/S02_PHA_S2.report.json", "qc_jsons/collapse/S01_PBMC_unstimulated_S1.report.json",
          "qc_jsons/collapse/S02_PHA_S2.report.json", "qc_jsons/demux/S01_PBMC_unstimulated_S1.report.json",
          "qc_jsons/demux/S02_PHA_S2.report.json", "qc_jsons/denoise/S01_PBMC_unstimulated_S1.report.json",
          "qc_jsons/denoise/S02_PHA_S2.report.json", "qc_jsons/graph/S01_PBMC_unstimulated_S1.report.json",
          "qc_jsons/graph/S02_PHA_S2.report.json", "qc_jsons/layout/S01_PBMC_unstimulated_S1.report.json",
          "qc_jsons/layout/S02_PHA_S2.report.json", "qc_jsons/post_analysis/S01_PBMC_unstimulated_S1.report.json",
          "qc_jsons/post_analysis/S02_PHA_S2.report.json"
        ),
        stage = c(
          "amplicon",
          "amplicon", "analysis", "analysis", "collapse", "collapse", "demux",
          "demux", "denoise", "denoise", "graph", "graph", "layout", "layout",
          "post_analysis", "post_analysis"
        )
      ),
      row.names = c(NA, -16L),
      class = c(
        "tbl_df",
        "tbl", "data.frame"
      )
    )
  )

  # QC data reading
  expect_no_error(qc_metrics <- pixelatorES:::.extract_qc_raw(list(
    params = list(technology = "proxiome-v1"),
    file_paths = data_paths,
    samplesheet = sample_sheet
  ))$value)
  expect_equal(
    names(qc_metrics),
    c("qc_files", "pool_qc_files")
  )

  expect_equal(
    qc_metrics$qc_files$S1$amplicon,
    list(
      sample_id = "S01_PBMC_unstimulated_S1", product_id = "single-cell-pna",
      report_type = "amplicon", input_reads = 400745924L, output_reads = 365893238L,
      passed_missing_uei_reads = 54042998L, passed_partial_uei_reads = 6355010L,
      passed_missing_lbs1_anchor = 31309030L, failed_too_many_n_reads = 1077746L,
      failed_partial_upi1_umi1_reads = 0L, failed_partial_upi2_umi2_reads = 0L,
      failed_missing_upi1_umi1_reads = 22721440L, failed_missing_upi2_umi2_reads = 11053500L,
      total_failed_reads = 34852686L,
      q30_statistics = list(
        total = 0.957683900982373,
        umi1 = 0.972854977889167, pid1 = 0.976935098483564, lbs1 = 0.943076352015842,
        uei = 0.827510713020246, lbs2 = 0.884484284209117, pid2 = 0.970777786825347,
        umi2 = 0.97077052793588
      ),
      basepair_counts = list(
        input = 48891002728,
        input_read1 = 17632820656, input_read2 = 31258182072,
        quality_trimmed = 505928217L, quality_trimmed_read1 = 392817490L,
        quality_trimmed_read2 = 113110727L, output = 51956839796
      ),
      failed_invalid_amplicon_reads = 33774940L, fraction_discarded_reads = 0.0869695333445238
    )
  )

  expect_no_error(
    extracted_qc_metrics <-
      .extract_sample_qc_metrics(qc_metrics, "amplicon",
        vars = c("total_failed_reads", "failed_partial_upi1_umi1_reads"),
        stages = get_es_workflow_stages("amplicon_demux"),
        technology = "proxiome-v1"
      )
  )

  expect_equal(
    extracted_qc_metrics,
    structure(
      list(
        sample_alias = c("S1", "S2"),
        total_failed_reads = c(
          34852686L,
          18770743L
        ),
        failed_partial_upi1_umi1_reads = c(0L, 0L)
      ),
      class = c(
        "tbl_df",
        "tbl", "data.frame"
      ),
      row.names = c(NA, -2L)
    )
  )
  expect_error(.extract_sample_qc_metrics(qc_metrics, "amplicon",
    vars = c("q30_statistics"),
    stages = get_es_workflow_stages("amplicon_demux"),
    technology = "proxiome-v1"
  ))

  expect_no_error(
    extracted_qc_metrics <-
      .extract_sample_qc_metrics(qc_metrics, "amplicon",
        vars = c(
          "a" = "total_failed_reads",
          "b" = "failed_partial_upi1_umi1_reads"
        ),
        stages = get_es_workflow_stages("amplicon_demux"),
        technology = "proxiome-v1"
      )
  )
  expect_equal(
    names(extracted_qc_metrics),
    c("sample_alias", "a", "b")
  )


  # Hashing
  expect_no_error(sample_sheet_hashing <- read_samplesheet(test_samplesheet(type = "hashing")))

  expect_equal(
    sample_sheet_hashing,
    structure(
      list(
        sample = c("S1", "S2", "S11", "S12"),
        sample_alias = c("S1", "S2", "S11", "S12"),
        condition = c("PBMC", "Raji", "PBMC", "Raji"),
        pool = c("pool1", "pool1", "pool2", "pool2")
      ),
      row.names = c(NA, -4L),
      class = c("tbl_df", "tbl", "data.frame")
    )
  )

  # A pool id that matches a sample id is ignored for proxiome-v1 and
  # rejected for proxiome-v2, where it would hide that sample's files
  temp_file <- tempfile(fileext = ".csv")
  sample_sheet_hashing %>%
    mutate(pool = sample) %>%
    write.csv(temp_file, row.names = FALSE)
  colliding_sheet <- suppressMessages(read_samplesheet(temp_file))
  expect_false("pool" %in% names(apply_es_technology(colliding_sheet, "proxiome-v1")))
  expect_error(
    apply_es_technology(colliding_sheet, "proxiome-v2"),
    regexp = "pool"
  )

  expect_no_error(data_paths <-
    get_file_paths(
      data_folder = test_data_folder(type = "hashing"),
      sample_sheet = sample_sheet_hashing,
      stages = get_es_workflow_stages("amplicon_demux"),
      technology = "proxiome-v2"
    ))

  expect_equal(
    data_paths$data_files %>%
      mutate(filename = str_remove(filename, ".*extdata/")),
    structure(list(sample_alias = c("S1", "S2", "S11", "S12"), filename = c(
      "qc_jsons_hashing/S1.layout.pxl",
      "qc_jsons_hashing/S2.layout.pxl", "qc_jsons_hashing/S11.layout.pxl",
      "qc_jsons_hashing/S12.layout.pxl"
    )), row.names = c(NA, -4L), class = c(
      "tbl_df",
      "tbl", "data.frame"
    ))
  )
  expect_equal(
    data_paths$qc_files %>%
      mutate(
        filename = str_remove(filename, ".*extdata/"),
        stage = unname(stage)
      ),
    structure(list(sample_alias = c(
      "S1", "S11", "S12", "S2", "S1",
      "S11", "S12", "S2", "S1", "S11", "S12", "S2", "S1", "S11", "S12",
      "S2", "S1", "S11", "S12", "S2"
    ), filename = c(
      "qc_jsons_hashing/analysis/S1.report.json",
      "qc_jsons_hashing/analysis/S11.report.json", "qc_jsons_hashing/analysis/S12.report.json",
      "qc_jsons_hashing/analysis/S2.report.json", "qc_jsons_hashing/denoise/S1.report.json",
      "qc_jsons_hashing/denoise/S11.report.json", "qc_jsons_hashing/denoise/S12.report.json",
      "qc_jsons_hashing/denoise/S2.report.json", "qc_jsons_hashing/layout/S1.report.json",
      "qc_jsons_hashing/layout/S11.report.json", "qc_jsons_hashing/layout/S12.report.json",
      "qc_jsons_hashing/layout/S2.report.json", "qc_jsons_hashing/post_analysis/S1.report.json",
      "qc_jsons_hashing/post_analysis/S11.report.json", "qc_jsons_hashing/post_analysis/S12.report.json",
      "qc_jsons_hashing/post_analysis/S2.report.json", "qc_jsons_hashing/sample_calling/S1.report.json",
      "qc_jsons_hashing/sample_calling/S11.report.json", "qc_jsons_hashing/sample_calling/S12.report.json",
      "qc_jsons_hashing/sample_calling/S2.report.json"
    ), stage = c(
      "analysis",
      "analysis", "analysis", "analysis", "denoise", "denoise", "denoise",
      "denoise", "layout", "layout", "layout", "layout", "post_analysis",
      "post_analysis", "post_analysis", "post_analysis", "sample_calling",
      "sample_calling", "sample_calling", "sample_calling"
    )), row.names = c(
      NA,
      -20L
    ), class = c("tbl_df", "tbl", "data.frame"))
  )

  # QC data reading
  expect_no_error(qc_metrics <- pixelatorES:::.extract_qc_raw(list(
    params = list(technology = "proxiome-v2"),
    file_paths = data_paths,
    samplesheet = sample_sheet_hashing
  ))$value)
  expect_equal(
    names(qc_metrics),
    c("qc_files", "pool_qc_files")
  )

  expect_equal(
    qc_metrics$pool_qc_files$pool1$amplicon,
    list(
      sample_id = "pool1", product_id = "single-cell-pna", report_type = "amplicon",
      input_reads = 2240712L, output_reads = 1974950L, passed_missing_uei_reads = 102163L,
      passed_partial_uei_reads = 41185L, passed_missing_lbs1_anchor = 37884L,
      failed_too_many_n_reads = 70306L, failed_partial_upi1_umi1_reads = 0L,
      failed_partial_upi2_umi2_reads = 0L, failed_missing_upi1_umi1_reads = 124069L,
      failed_missing_upi2_umi2_reads = 69176L, failed_lbs_detected_in_umi_reads = 1868L,
      failed_low_complexity_umi_reads = 343L, total_failed_reads = 265762L,
      q30_statistics = list(
        total = 0.96389646747869, umi1 = 0.97554708437465,
        pid1 = 0.978029064026937, lbs1 = 0.950325084457053, uei = 0.915778762331536,
        lbs2 = 0.926549302757264, pid2 = 0.969809109091369, umi2 = 0.972393044308536
      ),
      basepair_counts = list(
        input = 273366864L, input_read1 = 98591328L,
        input_read2 = 174775536L, quality_trimmed = 2770353L,
        quality_trimmed_read1 = 2168472L, quality_trimmed_read2 = 601881L,
        output = 280442900L
      ), failed_invalid_amplicon_reads = 193245L,
      fraction_discarded_reads = 0.118606050219752
    )
  )

  expect_no_error(
    extracted_qc_metrics <-
      .extract_sample_qc_metrics(qc_metrics,
        stage = "amplicon",
        vars = c("total_failed_reads", "failed_partial_upi1_umi1_reads"),
        stages = get_es_workflow_stages("amplicon_demux"),
        technology = "proxiome-v2"
      )
  )

  expect_equal(
    extracted_qc_metrics,
    structure(list(sample_alias = c("pool1", "pool2"), total_failed_reads = c(
      265762L,
      265762L
    ), failed_partial_upi1_umi1_reads = c(0L, 0L)), row.names = c(
      NA,
      -2L
    ), class = c("tbl_df", "tbl", "data.frame"))
  )
  expect_error(.extract_sample_qc_metrics(qc_metrics, "amplicon",
    vars = c("q30_statistics"),
    stages = get_es_workflow_stages("amplicon_demux"),
    technology = "proxiome-v2"
  ))

  expect_no_error(
    extracted_qc_metrics <-
      .extract_sample_qc_metrics(qc_metrics, "amplicon",
        vars = c(
          "a" = "total_failed_reads",
          "b" = "failed_partial_upi1_umi1_reads"
        ),
        stages = get_es_workflow_stages("amplicon_demux"),
        technology = "proxiome-v2"
      )
  )
  expect_equal(
    names(extracted_qc_metrics),
    c("sample_alias", "a", "b")
  )
})

test_that("Edgelist discovery and multi-FASTQ QC aggregation work as expected", {
  edgelist_stages <- list(
    all = c("edgelist", "aggregate", "graph", "layout"),
    pool = c("edgelist", "aggregate", "graph"),
    pxl_preference = c("graph", "layout")
  )

  sample_sheet <- tibble(
    sample = c("sample1", "sample2"),
    sample_alias = c("S1", "S2"),
    condition = c("A", "B"),
    pool = c("pool1", "pool1")
  )

  run_dir <- tempfile("pixelatorES_edgelist_test_")
  dir.create(file.path(run_dir, "edgelist"), recursive = TRUE)
  dir.create(file.path(run_dir, "aggregate"), recursive = TRUE)
  on.exit(unlink(run_dir, recursive = TRUE), add = TRUE)

  writeLines(
    '{"sample_id": "pool1", "report_type": "edgelist", "input_reads": 154689, "output_reads": 150000, "q30_statistics": {"total": 0.9, "umi1": 0.8}}',
    file.path(run_dir, "edgelist", "pool1.report.json")
  )
  writeLines(
    '{"sample_id": "pool1", "report_type": "edgelist", "input_reads": 154908, "output_reads": 149000, "q30_statistics": {"total": 0.95, "umi1": 0.85}}',
    file.path(run_dir, "edgelist", "pool1_reseq.report.json")
  )
  writeLines(
    '{"sample_id": "pool9", "report_type": "edgelist", "input_reads": 100, "output_reads": 100}',
    file.path(run_dir, "edgelist", "stray.report.json")
  )
  writeLines(
    '{"report_type": "edgelist", "input_reads": 50, "output_reads": 50}',
    file.path(run_dir, "edgelist", "orphan.report.json")
  )
  writeLines(
    '{"sample_id": "pool1", "report_type": "aggregate", "input_reads": 309597, "output_molecules": 44400}',
    file.path(run_dir, "aggregate", "pool1.report.json")
  )

  paths <- get_file_paths(
    data_folder = run_dir,
    sample_sheet = sample_sheet,
    stages = edgelist_stages,
    technology = "proxiome-v2"
  )

  expect_equal(
    list(
      pool_stages = unname(paths$pool_qc_files$stage),
      pool_files = basename(paths$pool_qc_files$filename),
      unattributed_files = basename(attr(paths, "unattributed_qc_files")$filename),
      unattributed_ids = attr(paths, "unattributed_qc_files")$sample_id
    ),
    list(
      pool_stages = c("aggregate", "edgelist", "edgelist"),
      pool_files = c("pool1.report.json", "pool1.report.json", "pool1_reseq.report.json"),
      unattributed_files = c("orphan.report.json", "stray.report.json"),
      unattributed_ids = c(NA_character_, "pool9")
    )
  )

  # .read_qc_groups_soft combines multi-FASTQ edgelist reports by summing reads
  # and weighting Q30 by input reads
  pool_qc <- pixelatorES:::.read_qc_groups_soft(
    files = paths$pool_qc_files,
    aliases = "pool1",
    alias_column = "pool_alias",
    target_label = "pool"
  )

  expect_equal(
    pool_qc$value$pool1$edgelist,
    list(
      input_reads = 309597,
      output_reads = 299000,
      q30_statistics = list(
        total = (154689 * 0.9 + 154908 * 0.95) / (154689 + 154908)
      )
    )
  )

  # .fill_es_data_file_paths records qc_load diagnostics for unattributed edgelist reports
  object <- pixelatorES:::new_es_data(list(
    data_folder = run_dir,
    technology = "proxiome-v2"
  ))
  object$samplesheet <- sample_sheet
  object$stages <- edgelist_stages
  warnings <- capture_warnings(
    object <- pixelatorES:::.fill_es_data_file_paths(object)
  )
  expect_length(warnings, 2)
  expect_equal(
    lapply(object$diagnostics, function(d) d[c("type", "message")]),
    list(
      list(
        type = "qc_load",
        message = "its sample_id is missing."
      ),
      list(
        type = "qc_load",
        message = "its sample_id (pool9) is not a pool in the samplesheet."
      )
    )
  )
})

test_that("Combined edgelist reports carry a read-weighted Q30", {
  report <- function(input_reads, output_reads, q30 = NULL) {
    return(list(
      input_reads = input_reads,
      output_reads = output_reads,
      q30_statistics = if (is.null(q30)) NULL else list(total = q30, umi1 = 0.5)
    ))
  }
  combined <- function(...) {
    return(pixelatorES:::.total_edgelist_reads(list(...)))
  }

  expect_equal(
    list(
      weighted = combined(report(100, 90, 0.9), report(300, 270, 0.5)),
      # A report without a Q30 fraction does not contribute weight
      missing_q30 = combined(report(100, 90, 0.9), report(300, 270)),
      # A report without reads does not contribute weight
      zero_reads = combined(report(0, 0, 0.1), report(300, 270, 0.5)),
      no_q30 = combined(report(100, 90), report(300, 270)),
      no_reads = combined(report(0, 0, 0.9), report(0, 0, 0.5))
    ),
    list(
      weighted = list(
        input_reads = 400, output_reads = 360,
        q30_statistics = list(total = 0.6)
      ),
      missing_q30 = list(
        input_reads = 400, output_reads = 360,
        q30_statistics = list(total = 0.9)
      ),
      zero_reads = list(
        input_reads = 300, output_reads = 270,
        q30_statistics = list(total = 0.5)
      ),
      no_q30 = list(
        input_reads = 400, output_reads = 360,
        q30_statistics = list(total = NA_real_)
      ),
      no_reads = list(
        input_reads = 0, output_reads = 0,
        q30_statistics = list(total = NA_real_)
      )
    )
  )

  # A single report is kept unchanged, including per-segment fractions
  tmp <- tempfile(fileext = ".report.json")
  on.exit(unlink(tmp), add = TRUE)
  writeLines(
    '{"input_reads": 100, "output_reads": 90, "q30_statistics": {"total": 0.9, "umi1": 0.5}}',
    tmp
  )
  expect_equal(
    pixelatorES:::.load_stage_qc_files(
      tibble(stage = "edgelist", filename = tmp)
    )$edgelist,
    list(
      input_reads = 100L, output_reads = 90L,
      q30_statistics = list(total = 0.9, umi1 = 0.5)
    )
  )
})

test_that("technology decides whether a samplesheet pool column is used", {
  expect_error(validate_es_technology(NULL), "technology")
  expect_error(validate_es_technology("proxiome-v3"), "technology")
  expect_false(is_hashed_technology("proxiome-v1"))
  expect_false(is_hashed_technology("nonhashed_samples"))
  expect_true(is_hashed_technology("proxiome-v2"))
  expect_true(is_hashed_technology("hashed_samples"))

  hashed_sheet <- read_samplesheet(test_samplesheet("hashing"))
  stages <- get_es_workflow_stages("amplicon_demux")
  v1_sheet <- apply_es_technology(hashed_sheet, "proxiome-v1")
  expect_false("pool" %in% names(v1_sheet))

  v1_paths <- get_file_paths(
    data_folder = test_data_folder("hashing"),
    sample_sheet = v1_sheet,
    stages = stages,
    technology = "proxiome-v1"
  )
  expect_null(v1_paths$pool_qc_files)
  expect_gt(nrow(v1_paths$qc_files), 0)
  expect_true(all(v1_paths$qc_files$sample_alias %in% v1_sheet$sample_alias))

  expect_error(
    apply_es_technology(
      read_samplesheet(test_samplesheet()),
      "proxiome-v2"
    ),
    "pool"
  )
  empty_pool <- hashed_sheet
  empty_pool$pool <- NA_character_
  expect_error(apply_es_technology(empty_pool, "proxiome-v2"), "pool")
  blank_pool <- hashed_sheet
  blank_pool$pool <- ""
  expect_error(apply_es_technology(blank_pool, "proxiome-v2"), "pool")
  colliding_pool <- hashed_sheet
  colliding_pool$pool <- colliding_pool$sample
  expect_false("pool" %in% names(apply_es_technology(colliding_pool, "proxiome-v1")))
  expect_error(apply_es_technology(colliding_pool, "proxiome-v2"), "pool")
  expect_error(
    get_file_paths(
      data_folder = test_data_folder("hashing"),
      sample_sheet = colliding_pool,
      stages = stages,
      technology = "proxiome-v2"
    ),
    "cannot contain values that are also present"
  )
  expect_error(
    get_file_paths(
      data_folder = test_data_folder("hashing"),
      sample_sheet = empty_pool,
      stages = stages,
      technology = "proxiome-v2"
    ),
    "pool"
  )

  v2_sheet <- apply_es_technology(hashed_sheet, "proxiome-v2")
  expect_equal(v2_sheet$pool, hashed_sheet$pool)
  expect_false(
    "pool" %in% names(apply_es_technology(hashed_sheet, "nonhashed_samples"))
  )
  expect_equal(
    apply_es_technology(hashed_sheet, "hashed_samples")$pool,
    hashed_sheet$pool
  )
  expect_error(apply_es_technology(empty_pool, "hashed_samples"), "pool")
  v2_paths <- get_file_paths(
    data_folder = test_data_folder("hashing"),
    sample_sheet = v2_sheet,
    stages = stages,
    technology = "proxiome-v2"
  )
  expect_gt(nrow(v2_paths$pool_qc_files), 0)

  sheet_path <- tempfile(fileext = ".csv")
  write.csv(hashed_sheet, sheet_path, row.names = FALSE)
  extracted_v1 <- pixelatorES:::.extract_samplesheet(list(
    params = list(sample_sheet = sheet_path, technology = "proxiome-v1")
  ))
  expect_false("pool" %in% names(extracted_v1))
  extracted_v2 <- pixelatorES:::.extract_samplesheet(list(
    params = list(sample_sheet = sheet_path, technology = "proxiome-v2")
  ))
  expect_equal(as.character(extracted_v2$pool), as.character(hashed_sheet$pool))
})

test_that("proxiome-v2 records a diagnostic when pool QC files are missing", {
  hashed_sheet <- read_samplesheet(test_samplesheet("hashing"))
  expect_warning(
    qc_result <- pixelatorES:::.extract_qc_raw(list(
      params = list(technology = "proxiome-v2"),
      file_paths = list(
        qc_files = NULL,
        pool_qc_files = NULL
      ),
      samplesheet = hashed_sheet
    )),
    "No QC files were found",
    all = TRUE
  )

  expect_null(qc_result$value$pool_qc_files)
  missing_pools <- vapply(
    Filter(
      function(diagnostic) {
        return(identical(diagnostic$message, "No QC files were found."))
      },
      qc_result$diagnostics
    ),
    function(diagnostic) diagnostic$target,
    character(1)
  )
  expect_true(all(unique(hashed_sheet$pool) %in% missing_pools))
})

test_that("unattributed edgelist QC names pools from the samplesheet", {
  stages <- list(
    all = c("edgelist", "aggregate"),
    pool = "edgelist",
    pxl_preference = "aggregate"
  )
  sheet <- tibble(
    sample = "S1",
    sample_alias = "S1",
    condition = "A",
    pool = "pool1"
  )
  run_dir <- tempfile("pixelatorES_unattributed_")
  dir.create(file.path(run_dir, "edgelist"), recursive = TRUE)
  writeLines(
    '{"sample_id": "pool9", "report_type": "edgelist", "input_reads": 1, "output_reads": 1}',
    file.path(run_dir, "edgelist", "stray.report.json")
  )

  object <- pixelatorES:::new_es_data(list(
    data_folder = run_dir,
    technology = "proxiome-v2"
  ))
  object$samplesheet <- sheet
  object$stages <- stages
  expect_warning(
    object <- pixelatorES:::.fill_es_data_file_paths(object),
    "not a pool"
  )
  expect_true(any(grepl(
    "not a pool in the samplesheet",
    vapply(object$diagnostics, function(diagnostic) diagnostic$message, character(1))
  )))
})

test_that("Unhashed data with a samplesheet pool column stays sample-level", {
  stages <- get_es_workflow_stages("amplicon_demux")
  plain_sheet <- read_samplesheet(test_samplesheet())
  plain_paths <- get_file_paths(
    data_folder = test_data_folder(),
    sample_sheet = plain_sheet,
    stages = stages,
    technology = "proxiome-v1"
  )

  named_sheet <- plain_sheet %>%
    mutate(pool = "not_a_real_pool")
  named_paths <- get_file_paths(
    data_folder = test_data_folder(),
    sample_sheet = named_sheet,
    stages = stages,
    technology = "proxiome-v1"
  )
  expect_null(named_paths$pool_qc_files)
  expect_equal(named_paths$qc_files, plain_paths$qc_files)
  expect_equal(named_paths$data_files, plain_paths$data_files)

  # An empty pool column used to make is_pool NA and drop every file
  empty_sheet <- plain_sheet %>%
    mutate(pool = NA_character_)
  expect_no_error(
    empty_paths <- get_file_paths(
      data_folder = test_data_folder(),
      sample_sheet = empty_sheet,
      stages = stages,
      technology = "proxiome-v1"
    )
  )
  expect_null(empty_paths$pool_qc_files)
  expect_equal(empty_paths$qc_files, plain_paths$qc_files)

  # The technology, not the samplesheet column, decides that no pool files
  # are expected.
  expect_no_warning(
    qc_result <- pixelatorES:::.extract_qc_raw(list(
      params = list(technology = "proxiome-v1"),
      file_paths = named_paths,
      samplesheet = named_sheet
    ))
  )
  expect_null(qc_result$value$pool_qc_files)
  expect_equal(qc_result$diagnostics, list())

  seur <- get_test_data()
  expect_no_error(seqsat <- get_seq_saturation(
    seur,
    qc_result$value,
    technology = "proxiome-v1"
  ))
  expect_true("sample_alias" %in% names(seqsat))
  expect_false("pool" %in% names(seqsat))

  expect_no_error(edges <- get_crossing_edges(
    qc_result$value,
    technology = "proxiome-v1"
  ))
  expect_true("sample_alias" %in% names(edges))

  expect_no_error(degree <- get_degree_distribution(
    qc_result$value,
    technology = "proxiome-v1"
  ))
  expect_true("sample_alias" %in% names(degree))

  expect_null(
    pixelatorES:::.extract_sample_hash_stats(list(
      params = list(technology = "proxiome-v1"),
      pxl_data = seur,
      qc_raw = qc_result$value,
      samplesheet = named_sheet
    ))
  )

  # An empty pool list is ignored by an unhashed technology
  empty_pool_qc <- qc_result$value
  empty_pool_qc$pool_qc_files <- list()
  expect_no_error(seqsat_empty <- get_seq_saturation(
    seur,
    empty_pool_qc,
    technology = "nonhashed_samples"
  ))
  expect_true("sample_alias" %in% names(seqsat_empty))

  es_data <- test_es_data(
    params = list(technology = "proxiome-v1"),
    samplesheet = named_sheet,
    qc_raw = empty_pool_qc,
    qc = list(sample_hash_stats = NULL, seq_saturation = seqsat_empty),
    pxl_data_processed = seur,
    stages = stages
  )
  expect_no_error(component_cell_recovery(es_data))
  expect_no_error(component_sequencing_reads_and_molecules(es_data))
})

test_that("Hashed technologies do not fall back to sample QC when pool QC is missing", {
  stages <- get_es_workflow_stages("amplicon_demux")
  sample_qc <- list(
    qc_files = list(S1 = list(graph = list(n = 1L))),
    pool_qc_files = NULL
  )

  expect_error(
    .extract_sample_qc_metrics(
      sample_qc,
      vars = "n",
      stage = "graph",
      stages = stages,
      technology = "proxiome-v2"
    ),
    "requires pool QC reports"
  )

  es_data <- test_es_data(
    params = list(technology = "proxiome-v2"),
    qc_raw = sample_qc,
    stages = stages
  )
  expect_error(component_cell_recovery(es_data), "requires pool QC reports")
  expect_error(
    component_sequencing_reads_and_molecules(es_data),
    "requires pool QC reports"
  )
})
