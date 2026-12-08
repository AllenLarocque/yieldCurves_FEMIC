library(data.table)

fixtureIDs <- function() unique(femicYieldCurves(fixtureBundle(), "40", source = fixtureSource)$curveID)

## the 30 curve IDs of TSA 40 (femic-tsa40-instance@d6c2f50: 10 strata at L, M, H)
tsa40IDs <- function() {
  strata <- c("BWBS_AT", "BWBS_AT+PL", "BWBS_AT+SW", "BWBS_PL", "BWBS_PL+AT", "BWBS_SB",
              "BWBS_SW", "BWBS_SX", "ESSF_SW", "SWB_SX")
  paste0("40|", rep(strata, each = 3L), "|", c("L", "M", "H"))
}

fb <- function(id, av, crosswalk = moduleCrosswalk()) curveFallbacksFEMIC(id, av, crosswalk = crosswalk)
firstUsed <- function(id, av) {
  r <- integrationSchemas::resolveCurves(id, 1, av, fallbacks = makeCurveFallbacksFEMIC(moduleCrosswalk()))
  list(used = r$usedCurveID, reason = r$reason)
}

test_that("ESSF_BL|M goes to ESSF_SW|M: no fir genus in the zone, so the conifer group", {
  av <- tsa40IDs()
  cand <- fb("40|ESSF_BL|M", av)
  expect_identical(as.character(cand)[1:5],
                   c("40|ESSF_BL|L", "40|ESSF_BL|H", "40|ESSF_SW|M", "40|ESSF_SW|L", "40|ESSF_SW|H"))
  expect_identical(attr(cand, "reason")[1:5], c("site index", "site index", rep("species group", 3L)))
  expect_identical(firstUsed("40|ESSF_BL|M", av), list(used = "40|ESSF_SW|M", reason = "species group"))
  ## a pure stratum has no zone step of its own species here (no BL anywhere), so nothing after
  expect_length(cand, 5L)
})

test_that("SWB_PL|L goes to SWB_SX|L (same zone, conifer), not BWBS_PL", {
  av <- tsa40IDs()
  cand <- fb("40|SWB_PL|L", av)
  expect_identical(firstUsed("40|SWB_PL|L", av), list(used = "40|SWB_SX|L", reason = "species group"))
  ## the same species in another zone only after the same zone's candidates
  expect_lt(match("40|SWB_SX|H", cand), match("40|BWBS_PL|L", cand))
  expect_identical(attr(cand, "reason")[match("40|BWBS_PL|L", cand)], "zone")
  ## other zones: own level, then M, then H
  expect_identical(as.character(cand)[attr(cand, "reason") == "zone"],
                   c("40|BWBS_PL|L", "40|BWBS_PL|M", "40|BWBS_PL|H"))
})

test_that("a mixed stratum without a unit goes to its leading species alone, same zone, same level", {
  av <- tsa40IDs()
  ## BWBS_AT+SB is not a unit: AT alone in BWBS, own level H first
  cand <- fb("40|BWBS_AT+SB|H", av)
  expect_identical(as.character(cand)[1:5],
                   c("40|BWBS_AT+SB|M", "40|BWBS_AT+SB|L", "40|BWBS_AT|H", "40|BWBS_AT|M", "40|BWBS_AT|L"))
  expect_identical(attr(cand, "reason")[3:5], rep("leading species", 3L))
  expect_identical(firstUsed("40|BWBS_AT+SB|H", av), list(used = "40|BWBS_AT|H", reason = "leading species"))
  ## BWBS_AT+SW|H with no AT+SW curve at all: BWBS_AT|H
  noATSW <- av[!grepl("AT+SW", av, fixed = TRUE)]
  expect_identical(firstUsed("40|BWBS_AT+SW|H", noATSW),
                   list(used = "40|BWBS_AT|H", reason = "leading species"))
  ## present: no fallback
  expect_equal(nrow(integrationSchemas::resolveCurves("40|BWBS_AT+SW|H", 1, av,
                                                      fallbacks = makeCurveFallbacksFEMIC(moduleCrosswalk()))), 0L)
})

test_that("BWBS_BL|M: the zone's conifers in crosswalk order (spruces before pine), own level first", {
  av <- tsa40IDs()
  cand <- fb("40|BWBS_BL|M", av)
  grp <- as.character(cand)[attr(cand, "reason") == "species group"]
  ## level M first, species in crosswalk order: SX (Pice_eng, Pice_eng_gla), SW, SB, then PL
  expect_identical(grp[1:4], c("40|BWBS_SX|M", "40|BWBS_SW|M", "40|BWBS_SB|M", "40|BWBS_PL|M"))
  expect_identical(grp[5:8], c("40|BWBS_SX|L", "40|BWBS_SW|L", "40|BWBS_SB|L", "40|BWBS_PL|L"))
  expect_length(grp, 12L)
  ## mixed strata and broadleaves are not group candidates
  expect_false(any(grepl("+", grp, fixed = TRUE)))
  expect_false(any(grepl("_AT\\|", grp)))
  expect_identical(firstUsed("40|BWBS_BL|M", av), list(used = "40|BWBS_SX|M", reason = "species group"))
  ## without SX in the zone: SW
  expect_identical(firstUsed("40|BWBS_BL|M", av[!grepl("BWBS_SX", av)])$used, "40|BWBS_SW|M")
})

test_that("same genus before same species group (a spruce goes to the zone's other spruces first)", {
  av <- tsa40IDs()[!grepl("BWBS_SB", tsa40IDs())]
  cand <- fb("40|BWBS_SB|L", av)
  expect_identical(as.character(cand)[3:4], c("40|BWBS_SX|L", "40|BWBS_SW|L"))
  expect_identical(attr(cand, "reason")[3:4], rep("genus", 2L))
  expect_identical(attr(cand, "reason")[match("40|BWBS_PL|L", cand)], "species group")
  expect_lt(match("40|BWBS_SW|H", cand), match("40|BWBS_PL|L", cand))   # genus step before group step
  ## a code the crosswalk does not produce (SE) has no group: genus only
  se <- fb("40|BWBS_SE|L", tsa40IDs())
  expect_identical(as.character(se)[3:5], c("40|BWBS_SX|L", "40|BWBS_SW|L", "40|BWBS_SB|L"))
  expect_false("species group" %in% attr(se, "reason"))
  ## a broadleaf: the zone's broadleaves (EP -> AT), not its conifers
  ep <- fb("40|BWBS_EP|M", av)
  expect_identical(as.character(ep)[attr(ep, "reason") == "species group"],
                   c("40|BWBS_AT|M", "40|BWBS_AT|L", "40|BWBS_AT|H"))
  expect_false("genus" %in% attr(ep, "reason"))
})

test_that("an unknown zone: the species in another zone, then (mixed) the leading species", {
  av <- tsa40IDs()
  cand <- fb("40|IDF_SW|M", av)
  expect_identical(as.character(cand),
                   c("40|IDF_SW|L", "40|IDF_SW|H", "40|BWBS_SW|M", "40|ESSF_SW|M",
                     "40|BWBS_SW|L", "40|ESSF_SW|L", "40|BWBS_SW|H", "40|ESSF_SW|H"))
  expect_identical(attr(cand, "reason")[3:8], rep("zone", 6L))
  expect_identical(firstUsed("40|IDF_SW|M", av), list(used = "40|BWBS_SW|M", reason = "zone"))
  mix <- fb("40|IDF_SX+AT|H", av)
  r <- attr(mix, "reason")
  expect_identical(unique(r), c("site index", "leading species", "leading species, zone"))
  expect_identical(as.character(mix)[r == "leading species, zone"][1:2], c("40|BWBS_SX|H", "40|SWB_SX|H"))
})

test_that("a stratum with no candidate in the unit gets the generic curve, reported", {
  av <- fixtureIDs()
  r <- integrationSchemas::resolveCurves(c("40|IDF_FD|M", "40|BWBS_AT|L"), c(5, 100), av,
                                         fallbacks = makeCurveFallbacksFEMIC(moduleCrosswalk()))
  ## IDF is not a zone of the unit and the unit has no FD curve: generic
  expect_equal(nrow(r), 1L)
  expect_identical(r$curveID, "40|IDF_FD|M")
  expect_identical(r$reason, "generic")
  expect_identical(r$usedCurveID, "40|BWBS_AT|L")  # the requested curve with most area
})

test_that("the order is deterministic: the same whatever the order of `available`", {
  av <- tsa40IDs()
  set.seed(3)
  for (id in c("40|BWBS_BL|M", "40|SWB_PL|L", "40|IDF_SX+AT|H", "40|ESSF_PL+AT|L")) {
    ref <- fb(id, av)
    for (k in 1:5) expect_identical(fb(id, sample(av)), ref)
  }
})

test_that("without a crosswalk the group step is skipped; genus and zones still apply", {
  av <- tsa40IDs()
  cand <- curveFallbacksFEMIC("40|ESSF_BL|M", av)
  expect_identical(as.character(cand), c("40|ESSF_BL|L", "40|ESSF_BL|H"))
  g <- curveFallbacksFEMIC("40|BWBS_SE|L", av)
  ## genus, species alphabetical without a crosswalk
  expect_identical(as.character(g)[3:5], c("40|BWBS_SB|L", "40|BWBS_SW|L", "40|BWBS_SX|L"))
})

test_that("other units' curves are never candidates; non-FEMIC IDs have none", {
  av <- c(fixtureIDs(), "41|ESSF_SW|M", "41|BWBS_AT+SW|L", "41|BWBS_SB|M", "Pice_gla|med|1_01")
  cand <- fb("40|BWBS_SW|H", av)
  expect_false(any(startsWith(cand, "41|")))
  expect_false(any(startsWith(fb("40|BWBS_BL|M", av), "41|")))
  expect_length(fb("Pice_gla|med|1_01", av), 0L)
  expect_length(fb("40|BWBS|M", av), 0L)
  expect_length(fb("40|BWBS_SW|H", character()), 2L)
  expect_identical(attr(fb("40|x", av), "reason"), character())
})

test_that("makeCurveFallbacksFEMIC(): two-argument function carrying only the crosswalk", {
  f <- makeCurveFallbacksFEMIC(moduleCrosswalk())
  expect_identical(names(formals(f)), c("curveID", "available"))
  expect_identical(environment(f), globalenv())
  impl <- body(f)[[1L]]
  expect_true(is.function(impl))
  expect_identical(parent.env(environment(impl)), globalenv())
  expect_identical(ls(environment(impl)), "parseFemicCurveID")
  expect_identical(f("40|BWBS_BL|M", tsa40IDs()), fb("40|BWBS_BL|M", tsa40IDs()))
})

test_that("femicUnproducibleAUs() lists AUs whose species codes the crosswalk cannot give", {
  b <- fixtureBundle()
  cw <- moduleCrosswalk()
  expect_identical(nrow(femicUnproducibleAUs(b, cw)), 0L)
  b2 <- b
  b2$au <- data.table::copy(b$au)[1:2, stratum_code := c("SBS_PLI", "BWBS_AT+FDI")]
  bad <- femicUnproducibleAUs(b2, cw)
  expect_identical(bad$stratum_code, c("SBS_PLI", "BWBS_AT+FDI"))
  expect_identical(bad$codes, c("PLI", "FDI"))
  expect_identical(bad$au_id, b$au$au_id[1:2])
  ## the module crosswalk no longer produces SE (Pice_eng -> SX)
  b3 <- b
  b3$au <- data.table::copy(b$au)[1L, stratum_code := "ESSF_SE"]
  expect_identical(femicUnproducibleAUs(b3, cw)$codes, "SE")
})

test_that("the crosswalk maps Pice_eng and Pice_eng_gla to SX", {
  cw <- moduleCrosswalk()
  expect_identical(cw$vriCode[match(c("Pice_eng", "Pice_eng_gla"), cw$speciesCode)], c("SX", "SX"))
})
