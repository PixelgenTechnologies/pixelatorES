extract_qmd_subtitle <- function(qmd_lines) {
  delimiters <- which(grepl("^(---|\\.\\.\\.)\\s*$", qmd_lines, perl = TRUE))
  if (length(delimiters) < 2L || delimiters[[1]] != 1L || delimiters[[2]] <= 2L) {
    return(NA_character_)
  }
  frontmatter <- qmd_lines[seq.int(2L, delimiters[[2]] - 1L)]
  subtitle_lines <- grep("^subtitle:\\s*", frontmatter, value = TRUE, perl = TRUE)
  if (length(subtitle_lines) != 1L) {
    return(NA_character_)
  }
  subtitle <- sub("^subtitle:\\s*", "", subtitle_lines, perl = TRUE)
  subtitle <- trimws(subtitle)
  subtitle <- sub('^"(.*)"$', "\\1", subtitle, perl = TRUE)
  subtitle <- sub("^'(.*)'$", "\\1", subtitle, perl = TRUE)
  return(subtitle)
}

extract_changelog_version <- function(changelog_lines) {
  headings <- grep("^## \\[[^\\]]+\\]", changelog_lines, value = TRUE, perl = TRUE)
  headings <- headings[!grepl("^## \\[unreleased\\]", headings, ignore.case = TRUE, perl = TRUE)]
  if (length(headings) == 0L) {
    return(NA_character_)
  }
  version <- sub("^## \\[([^\\]]+)\\].*$", "\\1", headings[[1]], perl = TRUE)
  return(version)
}

test_that("Version strings match across package files", {
  desc_path <- system.file("DESCRIPTION", package = "pixelatorES", mustWork = TRUE)
  desc_version <- unname(read.dcf(desc_path, fields = "Version")[1, 1])

  qmd_path <- system.file("quarto", "pixelatorES.qmd", package = "pixelatorES", mustWork = TRUE)
  qmd_subtitle <- extract_qmd_subtitle(readLines(qmd_path, warn = FALSE))

  expect_equal(qmd_subtitle, paste0("v", desc_version))

  changelog_path <- test_path("..", "..", "CHANGELOG.md")
  if (file.exists(changelog_path)) {
    changelog_version <- extract_changelog_version(readLines(changelog_path, warn = FALSE))
    expect_equal(changelog_version, desc_version)
  }

  expect_equal(
    c(
      extract_qmd_subtitle(c("---", 'title: "Report"', 'subtitle: "v1.2.3"', "---")),
      extract_qmd_subtitle(c("---", "subtitle: 'v0.18.1' ", "---")),
      extract_qmd_subtitle(c("---", "---")),
      extract_qmd_subtitle(c("---", 'title: "Report"', "---", 'subtitle: "v9.9.9"')),
      extract_changelog_version(
        c("# Changelog", "## [Unreleased]", "## [1.2.3] 2026-12-01", "## [1.2.2] 2026-11-01")
      )
    ),
    c("v1.2.3", "v0.18.1", NA_character_, NA_character_, "1.2.3")
  )
})
