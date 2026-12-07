library(data.table)

pinA <- list(unit = "40", repo = "femic-tsa40-instance", commit = strrep("a", 40))
pinB <- list(unit = "40", repo = "femic-tsa40-instance", commit = strrep("b", 40))

test_that("each pin's files are stored under their own folder and file name", {
  a <- femicPrepArgs(pinA, "/in")
  b <- femicPrepArgs(pinB, "/in")
  c41 <- femicPrepArgs(list(unit = "41", repo = "femic-tsa41-instance", commit = strrep("a", 40)), "/in")
  expect_named(a, c("au", "curves", "points"))
  expect_identical(a$au$destinationPath,
                   file.path("/in", "yieldCurves_FEMIC", "femic-tsa40-instance", strrep("a", 40)))
  expect_identical(a$au$targetFile, paste0("femic-tsa40-instance_", strrep("a", 40), "_au_table.csv"))
  for (nm in names(a)) {
    expect_false(a[[nm]]$targetFile == b[[nm]]$targetFile)
    expect_false(a[[nm]]$destinationPath == b[[nm]]$destinationPath)
    expect_false(a[[nm]]$targetFile == c41[[nm]]$targetFile)
    expect_identical(a[[nm]]$url, femicBundleUrls(pinA)[[nm]])
  }
  expect_identical(anyDuplicated(vapply(a, `[[`, "", "targetFile")), 0L)
})

test_that("prepFemicBundle: a second pin never reads the first pin's files, also via a shared folder (offline)", {
  skip_if_not_installed("reproducible")
  root <- tempfile("prep_")
  srv <- file.path(root, "srv")
  fx <- testthat::test_path("fixtures", "tsa40")
  for (pin in c("a", "b")) {
    dir.create(file.path(srv, pin), recursive = TRUE)
    file.copy(file.path(fx, femicBundleFiles()), file.path(srv, pin))
  }
  # pin b: the first point of every curve is 7 instead of 0
  pts <- readLines(file.path(srv, "b", "curve_points_table.csv"))
  first <- !duplicated(vapply(strsplit(pts, ","), `[`, "", 2L))
  first[1L] <- FALSE
  pts[first] <- sub(",[^,]*$", ",7.0", pts[first])
  writeLines(pts, file.path(srv, "b", "curve_points_table.csv"))
  shared <- file.path(root, "shared")
  dir.create(shared)
  withr::local_options(list(reproducible.destinationPathShared = shared,
                            reproducible.inputPaths = shared,
                            reproducible.cachePath = file.path(root, "cache"),
                            reproducible.useCache = FALSE,
                            reproducible.verbose = -1))
  # serve each pin's files from a local folder instead of raw.githubusercontent.com
  realUrls <- femicBundleUrls
  on.exit(assign("femicBundleUrls", realUrls, envir = globalenv()), add = TRUE)
  assign("femicBundleUrls", function(info) {
    f <- femicBundleFiles()
    stats::setNames(paste0("file://", normalizePath(file.path(srv, substr(info$commit, 1, 1))),
                           "/", f), names(f))
  }, envir = globalenv())
  ba <- suppressMessages(prepFemicBundle(pinA, file.path(root, "p1")))
  bb <- suppressMessages(prepFemicBundle(pinB, file.path(root, "p2")))
  ba2 <- suppressMessages(prepFemicBundle(pinA, file.path(root, "p2")))
  ref <- fixtureBundle()
  expect_equal(ba$points$y, ref$points$y)
  expect_equal(ba2$points$y, ref$points$y)
  expect_equal(sum(bb$points$y == 7), uniqueN(ref$points$curve_id))  # first point of each curve
  ya <- femicYieldCurves(ba, "40", source = "A")
  expect_true(all(ya[age == 1L, volume] == 0))
  expect_true(all(file.exists(file.path(shared, vapply(femicPrepArgs(pinB, "x"), `[[`, "", "targetFile")))))
})

# Serves the fixture bundle from file:// as the mirror of an origin that is down
# (a closed loopback port), and runs prepFemicBundle() with or without the remap.
withDownOrigin <- function(remap, code) {
  root <- tempfile("mirror_")
  dir.create(file.path(root, "mirror"), recursive = TRUE)
  file.copy(file.path(testthat::test_path("fixtures", "tsa40"), femicBundleFiles()),
            file.path(root, "mirror"))
  mirror <- normalizePath(file.path(root, "mirror"))
  realUrls <- femicBundleUrls
  on.exit(assign("femicBundleUrls", realUrls, envir = globalenv()), add = TRUE)
  assign("femicBundleUrls", function(info) {
    f <- femicBundleFiles()
    stats::setNames(paste0("http://127.0.0.1:9/origin/", f), names(f))
  }, envir = globalenv())
  opts <- list(reproducible.cachePath = file.path(root, "cache"), reproducible.useCache = FALSE,
               reproducible.verbose = -1, reproducible.destinationPathShared = NULL,
               reproducible.inputPaths = NULL,
               reproducible.urlRemap = if (remap) function(url, filename) {
                 if (startsWith(url, "http://127.0.0.1:9/origin/"))
                   paste0("file://", mirror, "/", basename(url)) else url
               })
  withr::with_options(opts, code(file.path(root, "project")))
}

test_that("femicDownload uses the reproducible.urlRemap mirror when the origin is down", {
  withDownOrigin(TRUE, function(inputPath) {
    expect_identical(femicResolveUrl("http://127.0.0.1:9/origin/au_table.csv"),
                     paste0("file://", normalizePath(file.path(dirname(inputPath), "mirror")),
                            "/au_table.csv"))
    b <- suppressMessages(prepFemicBundle(pinA, inputPath))
    expect_equal(b$points$y, fixtureBundle()$points$y)
    left <- list.files(file.path(inputPath, "yieldCurves_FEMIC"), recursive = TRUE)
    expect_false(any(grepl("[.]part$", left)))
  })
})

test_that("a failed download names the URL and the download error, and leaves no file", {
  withDownOrigin(FALSE, function(inputPath) {
    expect_identical(femicResolveUrl("http://127.0.0.1:9/origin/au_table.csv"),
                     "http://127.0.0.1:9/origin/au_table.csv")
    d <- tempfile("dl_"); dir.create(d)
    expect_error(suppressMessages(femicDownload("http://127.0.0.1:9/origin/au_table.csv",
                                                file.path(d, "x.csv"))),
                 "download of http://127.0.0.1:9/origin/au_table.csv failed: .+")
    expect_length(list.files(d), 0L)
    # through prepInputs(): the final error is the download's own, not reproducible's re-try error
    withr::local_envvar(NOT_CRAN = "true")  # reproducible skips instead of failing on CRAN
    err <- tryCatch(suppressWarnings(suppressMessages(prepFemicBundle(pinA, inputPath))),
                    error = function(e) conditionMessage(e))
    expect_match(err, "^yieldCurves_FEMIC: download of http://127.0.0.1:9/origin/au_table.csv failed: .+")
  })
})
