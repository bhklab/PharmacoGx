build_longtable_subset_pset <- function() {
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(
      expr = matrix(
        1,
        nrow = 1,
        ncol = 2,
        dimnames = list("gene1", c("c1", "c2"))
      )
    ),
    colData = S4Vectors::DataFrame(
      sampleid = c("cell1", "cell2"),
      batchid = c("b1", "b1"),
      row.names = c("c1", "c2")
    ),
    rowData = S4Vectors::DataFrame(row.names = "gene1")
  )
  S4Vectors::metadata(se)$annotation <- "rna"

  tre <- CoreGx::TreatmentResponseExperiment(
    rowData = data.frame(
      treatment1id = c("drugA", "drugB"),
      stringsAsFactors = FALSE
    ),
    rowIDs = "treatment1id",
    colData = data.frame(
      sampleid = c("cell1", "cell2"),
      stringsAsFactors = FALSE
    ),
    colIDs = "sampleid",
    assays = list(
      profiles = data.frame(
        treatment1id = c("drugA", "drugA", "drugB", "drugB"),
        sampleid = c("cell1", "cell2", "cell1", "cell2"),
        SCORE = c(1, 2, 3, 4),
        stringsAsFactors = FALSE
      )
    ),
    assayIDs = list(
      profiles = c("treatment1id", "sampleid")
    )
  )

  PharmacoSet2(
    name = "toyLongTable",
    treatment = data.frame(row.names = c("drugA", "drugB")),
    sample = data.frame(
      tissueid = c("t1", "t2"),
      row.names = c("cell1", "cell2")
    ),
    molecularProfiles = MultiAssayExperiment::MultiAssayExperiment(
      experiments = list(rna = se),
      colData = S4Vectors::DataFrame(row.names = c("cell1", "cell2")),
      sampleMap = S4Vectors::DataFrame(
        assay = factor(c("rna", "rna")),
        primary = c("cell1", "cell2"),
        colname = c("c1", "c2")
      )
    ),
    treatmentResponse = tre,
    curation = list(
      sample = data.frame(),
      treatment = data.frame(),
      tissue = data.frame()
    )
  )
}

test_that("LongTable identifiers retain profile values and MAE mapping", {
  pset <- build_longtable_subset_pset()
  expect_error(subsetTo(pset, exps = "unlabelled"), "Experiment-level")
  p <- subsetTo(pset, cells = "cell2", drugs = "drugA")
  expect_true(validObject(p))
  expect_identical(sampleNames(p), "cell2")
  expect_identical(treatmentNames(p), "drugA")
  score <- CoreGx::assay(treatmentResponse(p), "profiles", key = FALSE)$SCORE
  expect_equal(score, 2)
  profiles <- molecularProfilesSlot(p)
  expect_s4_class(profiles, "MultiAssayExperiment")
  expect_identical(
    as.character(MultiAssayExperiment::sampleMap(profiles)$primary),
    "cell2"
  )
})

test_that("LongTable intersection is explicit about matching levels", {
  pset <- build_longtable_subset_pset()
  psets <- list(a = pset, b = pset)
  expect_error(intersectPSet(psets, verbose = FALSE), "concentration")
  expect_error(
    intersectPSet(
      psets,
      c("drugs", "cell.lines"),
      strictIntersect = TRUE,
      verbose = FALSE
    ),
    "Strict"
  )
  actual <- intersectPSet(
    psets,
    c("drugs", "cell.lines"),
    cells = "cell2",
    drugs = "drugA",
    verbose = FALSE
  )
  expect_true(all(vapply(actual, validObject, logical(1))))
  expect_identical(sampleNames(actual$a), "cell2")
})

test_that("legacy cell and drug selection still retains source data", {
  data(CCLEsmall)
  info <- sensitivityInfo(CCLEsmall)
  cell <- info$sampleid[1L]
  drug <- info$treatmentid[1L]
  keep <- info$sampleid == cell & info$treatmentid == drug
  actual <- subsetTo(CCLEsmall, cells = cell, drugs = drug)
  expect_equal(
    sensitivityProfiles(actual),
    sensitivityProfiles(CCLEsmall)[keep, , drop = FALSE]
  )
  result <- intersectPSet(
    list(a = CCLEsmall, b = CCLEsmall),
    c("drugs", "cell.lines"),
    cells = cell,
    drugs = drug,
    verbose = FALSE
  )
  expect_identical(sensitivityProfiles(result$a), sensitivityProfiles(actual))
})

test_that("mapped intersections keep different source keys and reject ambiguity", {
  pset <- build_longtable_subset_pset()
  sets <- list(a=pset,b=pset)
  maps <- list(
    a=list(samples=c(cell1="shared-cell"),treatments=c(drugA="shared-drug")),
    b=list(samples=c(cell2="shared-cell"),treatments=c(drugB="shared-drug"))
  )
  expect_error(intersectPSet(sets,idMaps=maps), "explicit")
  ans <- intersectPSet(sets,c("drugs","cell.lines"),idMaps=maps)
  expect_identical(sampleNames(ans$a),"cell1")
  expect_identical(sampleNames(ans$b),"cell2")
  expect_identical(treatmentNames(ans$a),"drugA")
  expect_identical(treatmentNames(ans$b),"drugB")
  expect_equal(CoreGx::assay(treatmentResponse(ans$a),"profiles")$SCORE,1)
  expect_equal(CoreGx::assay(treatmentResponse(ans$b),"profiles")$SCORE,4)
  expect_error(intersectPSet(sets,"cell.lines",cells="other",idMaps=maps),"No shared")
  maps$b$treatments <- c(drugA="shared-drug",drugB="shared-drug")
  expect_error(intersectPSet(sets,"drugs",idMaps=maps),"unique")
})

test_that("drug-only and unfiltered calls retain molecular samples", {
  pset <- build_longtable_subset_pset()
  drug_only <- subsetTo(pset, drugs = "drugA")
  expect_identical(treatmentNames(drug_only), "drugA")
  expect_identical(sampleNames(drug_only), sampleNames(pset))
  expect_equal(
    MultiAssayExperiment::sampleMap(molecularProfilesSlot(drug_only)),
    MultiAssayExperiment::sampleMap(molecularProfilesSlot(pset))
  )
  all <- subsetTo(pset)
  expect_identical(treatmentNames(all), treatmentNames(pset))
  expect_identical(sampleNames(all), sampleNames(pset))
  expect_equal(
    CoreGx::assay(treatmentResponse(all), "profiles", key = FALSE),
    CoreGx::assay(treatmentResponse(pset), "profiles", key = FALSE)
  )
})

test_that("mapped cell intersections preserve molecular groups and response IDs", {
  with_rna <- function(i) {
    p <- build_longtable_subset_pset()
    mae <- molecularProfilesSlot(p)
    MultiAssayExperiment::experiments(mae) <- MultiAssayExperiment::ExperimentList(
      list(rna = mae[[1]][, i])
    )
    molecularProfilesSlot(p) <- mae
    p
  }
  sets <- list(a = with_rna(1L), b = with_rna(2L))
  identity <- c(cell1 = "cell1", cell2 = "cell2")
  result <- intersectPSet(
    sets, "cell.lines",
    idMaps = list(a = list(samples = identity), b = list(samples = identity))
  )
  for (p in result) {
    expect_identical(sampleNames(p), c("cell1", "cell2"))
    expect_equal(nrow(MultiAssayExperiment::sampleMap(molecularProfilesSlot(p))), 0)
    expect_setequal(
      CoreGx::assay(treatmentResponse(p), "profiles", key = FALSE)$sampleid,
      c("cell1", "cell2")
    )
  }
  result <- intersectPSet(
    sets, "cell.lines",
    idMaps = list(
      a = list(samples = c(cell1 = "shared1", cell2 = "shared2")),
      b = list(samples = c(cell2 = "shared1", cell1 = "shared2"))
    )
  )
  expect_identical(
    as.character(MultiAssayExperiment::sampleMap(molecularProfilesSlot(result$a))$primary),
    "cell1"
  )
  expect_identical(
    as.character(MultiAssayExperiment::sampleMap(molecularProfilesSlot(result$b))$primary),
    "cell2"
  )
})

test_that("retained missing response records keep their identifiers", {
  p <- build_longtable_subset_pset()
  ti <- treatmentInfo(p)
  ti <- ti[c("drugA", "drugB", "drugB"), , drop = FALSE]
  rownames(ti) <- c("drugA", "drugB", "drugC")
  treatmentInfo(p) <- ti
  si <- sampleInfo(p)
  si["cell3", "tissueid"] <- "t3"
  sampleInfo(p) <- si
  tr <- treatmentResponse(p)
  S4Vectors::metadata(tr)$sensitivityInfo_NA <- data.frame(
    treatmentid = c("drugC", "drugA"), sampleid = c("cell1", "cell3")
  )
  treatmentResponse(p) <- tr
  retained <- subsetTo(p, cells = "cell1")
  expect_setequal(treatmentNames(retained), c("drugA", "drugB", "drugC"))
  expect_identical(
    S4Vectors::metadata(treatmentResponse(retained))$sensitivityInfo_NA$treatmentid,
    "drugC"
  )
  drug_only <- subsetTo(p, drugs = "drugA")
  expect_setequal(sampleNames(drug_only), c("cell1", "cell2", "cell3"))
  expect_identical(
    S4Vectors::metadata(treatmentResponse(drug_only))$sensitivityInfo_NA$sampleid,
    "cell3"
  )
  filtered <- subsetTo(p, cells = "cell1", drugs = "drugA")
  expect_identical(treatmentNames(filtered), "drugA")
  expect_equal(
    nrow(S4Vectors::metadata(treatmentResponse(filtered))$sensitivityInfo_NA),
    0
  )
})

test_that("both-type PSets never keep drug-only columns for an unmatched cell", {
  p <- build_longtable_subset_pset()
  datasetType(p) <- "both"
  pertNumber(p) <- array(
    1L, dim = c(2L, 2L, 1L),
    dimnames = list(sampleNames(p), treatmentNames(p), "rna")
  )
  mae <- molecularProfilesSlot(p)
  se <- mae[[1]][, 1L]
  SummarizedExperiment::colData(se)$treatmentid <- "drugA"
  MultiAssayExperiment::experiments(mae) <- MultiAssayExperiment::ExperimentList(
    list(rna = se)
  )
  molecularProfilesSlot(p) <- mae

  absent <- subsetTo(p, cells = "cell2", drugs = "drugA")
  expect_identical(sampleNames(absent), "cell2")
  expect_equal(nrow(MultiAssayExperiment::sampleMap(molecularProfilesSlot(absent))), 0)
  expect_equal(
    CoreGx::assay(treatmentResponse(absent), "profiles", key = FALSE)$SCORE,
    2
  )

  present <- subsetTo(p, cells = "cell1", drugs = "drugA")
  expect_identical(
    as.character(MultiAssayExperiment::sampleMap(molecularProfilesSlot(present))$primary),
    "cell1"
  )
})
