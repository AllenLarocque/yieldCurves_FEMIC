# Test isolation (run before every test file): no test may read, link or write the
# container's shared input folder, or fetch a URL from outside.
# - reproducible's shared-folder options are cleared (reproducible.inputPaths is the old name
#   of reproducible.destinationPathShared and is consulted when the new one is unset);
# - reproducible's cache path and temporary path are temporary folders (the container points
#   reproducible.tempPath into the shared folder);
# - reproducible.urlRemap serves the FEMIC bundle URLs (raw.githubusercontent.com/UBC-FRESH/
#   .../data/model_input_bundle/<file>) from the checked-in fixture folder by file://, and
#   maps every other http(s) URL to a closed loopback port, so nothing is downloaded.
# The previous values are restored when the test run ends. A test that needs other values
# sets them with withr::local_options() (e.g. test-prep.R).
local({
  fixtureDir <- normalizePath(testthat::test_path("fixtures", "tsa40"), mustWork = TRUE)
  remap <- function(url, filename = NULL) {
    if (!is.character(url) || length(url) != 1L || !grepl("^https?://", url)) return(url)
    if (grepl("^https://raw[.]githubusercontent[.]com/UBC-FRESH/[^/]+/[^/]+/data/model_input_bundle/", url))
      return(paste0("file://", fixtureDir, "/", basename(url)))
    if (startsWith(url, "http://127.0.0.1:9/")) return(url)   # test-prep's closed origin
    paste0("http://127.0.0.1:9/blocked/", basename(url))
  }
  old <- options(reproducible.inputPaths = NULL,
                 reproducible.destinationPathShared = NULL,
                 reproducible.cachePath = tempfile("femicTestCache_"),
                 reproducible.tempPath = tempfile("femicTestTmp_"),
                 reproducible.urlRemap = remap)
  withr::defer(options(old), envir = testthat::teardown_env())
})

# A temporary input path holding the fixture bundle where prepFemicBundle() looks for unit
# `unit`'s pinned files (femicPrepArgs()), so prepInputs() finds them and fetches nothing.
fixtureInputPath <- function(unit = "40") {
  inp <- tempfile("in_")
  units <- readFemicUnits(file.path(moduleRoot(), "data", "femicUnits.csv"))
  args <- femicPrepArgs(femicUnitInfo(unit, units), inp)
  for (nm in names(args)) {
    dir.create(args[[nm]]$destinationPath, recursive = TRUE, showWarnings = FALSE)
    file.copy(file.path(testthat::test_path("fixtures", "tsa40"), femicBundleFiles()[[nm]]),
              file.path(args[[nm]]$destinationPath, args[[nm]]$targetFile))
  }
  inp
}
