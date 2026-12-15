test_that("availablePSets selects and formats the requested catalogue", {
  fixture <- data.frame(
    name = c("PSetA_2026", "PSetB_2026"),
    dateCreated = c("2026-01-01", "2026-01-02"),
    doi = c("10.0000/example-a", "10.0000/example-b"),
    downloadLink = c("https://example.org/a", "https://example.org/b")
  )
  fixture$dataset <- data.frame(name = c("Dataset A", "Dataset B"))
  fixture$dataset$versionInfo <- data.frame(version = c("1", "2"))
  requested <- character()
  local_mocked_bindings(.fetchPSetCatalog = function(endpoint) {
    requested <<- c(requested, endpoint)
    if (endpoint == "canonical") fixture[1L, , drop = FALSE] else fixture
  })

  canonical <- availablePSets(canonical = TRUE)
  available <- availablePSets(canonical = FALSE)

  expect_identical(requested, c("canonical", "available"))
  expect_named(
    canonical,
    c("Dataset Name", "Date Created", "PSet Name", "version", "DOI", "Download")
  )
  expect_identical(canonical[["PSet Name"]], "PSetA_2026")
  expect_identical(available[["PSet Name"]], fixture$name)
  expect_identical(available[["version"]], c("1", "2"))
  expect_identical(available[["Download"]], fixture$downloadLink)
})

test_that("live ORCESTRA catalogue returns both listing types", {
  skip_if_not(
    identical(Sys.getenv("PHARMACOGX_TEST_LIVE_ORCESTRA"), "true"),
    "Set PHARMACOGX_TEST_LIVE_ORCESTRA=true to check the live ORCESTRA catalogue."
  )

  canonical <- tryCatch(
    availablePSets(canonical = TRUE),
    error = function(err) {
      stop("Live ORCESTRA canonical catalogue failed: ", conditionMessage(err))
    }
  )
  available <- tryCatch(
    availablePSets(canonical = FALSE),
    error = function(err) {
      stop("Live ORCESTRA full catalogue failed: ", conditionMessage(err))
    }
  )

  expect_true(nrow(canonical) > 0L)
  expect_true(nrow(available) >= nrow(canonical))
})
