library(data.table)

cohorts <- function(pg, sp, B, age = 50L) {
  data.table(pixelGroup = as.integer(pg), speciesCode = factor(sp), age = as.integer(age),
             B = as.integer(B))
}

test_that("crosswalk: the species named in the plan, with VRI codes and types", {
  cw <- moduleCrosswalk()
  want <- c(Pice_mar = "SB", Popu_tre = "AT", Pinu_con = "PL", Pice_gla = "SW", Abie_las = "BL",
            Pice_eng_gla = "SX", Pice_eng = "SX", Betu_pap = "EP", Popu_bal = "AC",
            Lari_lar = "LT", Pseu_men = "FD", Thuj_pli = "CW", Tsug_het = "HW", Pinu_ban = "PJ")
  expect_identical(cw$vriCode[match(names(want), cw$speciesCode)], unname(want))
  expect_setequal(cw[type == "broadleaf", speciesCode],
                  c("Popu_tre", "Betu_pap", "Popu_bal", "Popu_tri"))
})

test_that("stratum: pure, conifer- or broadleaf-dominated and treed-mixed stands", {
  cd <- rbind(
    cohorts(1, "Pinu_con", 5000),                                  # pure
    cohorts(2, c("Pinu_con", "Popu_tre"), c(8000, 2000)),           # conifer 80 %
    cohorts(3, c("Popu_tre", "Pice_gla", "Pice_gla"), c(6000, 2000, 2000)),  # broadleaf 60 %: mixed
    cohorts(4, c("Popu_tre", "Betu_pap", "Pice_gla"), c(5000, 3000, 2000)),  # broadleaf 80 %
    cohorts(5, c("Pice_gla", "Popu_tre"), c(7400, 2600)),           # conifer 74 %: mixed
    cohorts(6, c("Pice_gla", "Popu_tre"), c(7500, 2500)),           # conifer 75 %: not mixed
    cohorts(7, c("Pice_mar", "Pinu_con"), c(0, 0)))                 # no biomass
  st <- femicStratum(cd, moduleCrosswalk())
  expect_identical(st$pixelGroup, 1:7)
  expect_identical(st$speciesCombo, c("PL", "PL", "AT+SW", "AT", "SW+AT", "SW", NA))
})

test_that("stratum: B is summed over cohorts by species; ties go to the first VRI code", {
  cd <- cohorts(c(1, 1, 1, 2, 2), c("Pice_gla", "Pice_gla", "Popu_tre", "Popu_tre", "Pice_gla"),
                c(3000, 3000, 5000, 5000, 5000), age = c(20, 80, 60, 30, 30))
  st <- femicStratum(cd, moduleCrosswalk())
  expect_identical(st$speciesCombo, c("SW+AT", "AT+SW"))
})

test_that("stratum: a LandR species missing from the crosswalk stops, naming it", {
  cd <- cohorts(c(1, 1, 2), c("Pinu_con", "Fake_sp", "Other_sp"), c(100, 100, 100))
  expect_error(femicStratum(cd, moduleCrosswalk()), "not in the species crosswalk.*Fake_sp, Other_sp")
})

test_that("stratum: crosswalk checks", {
  cw <- moduleCrosswalk()
  expect_error(checkSpeciesCrosswalk(cw[, !"type"]), "type")
  expect_error(checkSpeciesCrosswalk(rbind(cw, cw[1])), "twice")
  bad <- copy(cw)[1, type := "shrub"]
  expect_error(checkSpeciesCrosswalk(bad), "conifer")
})
