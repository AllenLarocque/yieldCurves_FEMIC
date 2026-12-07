# Make the module's helpers available to unit tests (SpaDES sources R/ itself in a run).
local({
  root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
  for (f in list.files(file.path(root, "R"), pattern = "[.]R$", full.names = TRUE))
    source(f, local = FALSE)
})

moduleRoot <- function() normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
moduleParent <- function() {
  root <- moduleRoot()
  stopifnot(file.exists(file.path(root, "yieldCurves_FEMIC.R")))
  dirname(root)
}

# The trimmed TSA 40 bundle in fixtures/tsa40 (see fixtures/README.md).
fixtureBundle <- function() readFemicBundle(testthat::test_path("fixtures", "tsa40"))
fixtureSource <- "FEMIC femic-tsa40-instance@d6c2f50"
