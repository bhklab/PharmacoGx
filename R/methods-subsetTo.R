# ==== PharmacoSet Class

## FIXED? TODO:: Subset function breaks if it doesnt find cell line in sensitivity info
#' A function to subset a PharmacoSet to data containing only specified drugs, cells and genes
#'
#' Subset a PharmacoSet by drug and cell identifiers. This function allows
#' abstraction of the data to the level of biologically relevant objects: drugs
#' and cells. The function will automatically go through all of the
#' combined data in the PharmacoSet and ensure only the requested drugs
#' and cell lines are found in any of the slots. This allows quickly picking out
#' all the experiments for a drug or cell of interest, as well removes the need
#' to keep track of all the metadata conventions between different datasets.
#'
#' @details
#' For PSets that store treatment responses in a LongTable or
#' TreatmentResponseExperiment, cell filtering and monotherapy drug filtering
#' use native indexing. Combination drug selection, explicit empty selections,
#' and experiment-level selection are not supported. To inspect recorded combination profiles or observed wells,
#' inspect the stored names with `CoreGx::assayNames(treatmentResponse(object))`.
#' For example, use `CoreGx::assay(treatmentResponse(object), "raw", key = FALSE)`
#' if the object stores observed wells in a `raw` assay. Filter the returned
#' rows on the treatment columns (for example `treatment1id` and
#' `treatment2id`) and `sampleid`. This returns rows, not a new PharmacoSet.
#'
#' @examples
#' data(CCLEsmall)
#' CCLEdrugs  <- treatmentNames(CCLEsmall)
#' CCLEcells <- sampleNames(CCLEsmall)
#' pSet <- subsetTo(CCLEsmall, drugs = CCLEdrugs[1], cells = CCLEcells[1])
#' pSet
#'
#' @param object A \code{PharmacoSet} to be subsetted
#' @param cells A list or vector of cell names as used in the dataset to which
#'   the object will be subsetted. If left blank, then all cells will be left in
#'   the dataset.
#' @param drugs A list or vector of drug names as used in the dataset to which
#'   the object will be subsetted. If left blank, then all drugs will be left in
#'   the dataset.
#' @param molecular.data.cells A list or vector of cell names to keep in the
#'   molecular data. Named lists may use exact molecular profile keys, which
#'   take precedence over legacy biological type keys (such as `rna`).
#' @param keep.controls If the dataset has perturbation type experiments, should
#'   the controls be kept in the dataset? Defaults to true.
#' @param ... Other arguments passed by other function within the package
#'
#' @return A PharmacoSet with only the selected drugs and cells
#'
#' @importMethodsFrom CoreGx subsetTo
#' @export
setMethod(
  'subsetTo',
  signature(object = 'PharmacoSet'),
  function(
    object,
    cells = NULL,
    drugs = NULL,
    molecular.data.cells = NULL,
    keep.controls = TRUE,
    ...
  ) {
    .subsetToPharmacoSet(
      object,
      cells = cells,
      drugs = drugs,
      molecular.data.cells = molecular.data.cells,
      keep.controls = keep.controls,
      ...
    )
  }
)


#' @importFrom CoreGx .intersectList
#' @keywords internal
.subsetToPharmacoSet <- function(
  object,
  cells = NULL,
  drugs = NULL,
  molecular.data.cells = NULL,
  keep.controls = TRUE,
  allow.empty.cells = FALSE,
  allow.empty.drugs = FALSE,
  ...
) {
  drop <- FALSE
  adArgs <- list(...)
  response <- treatmentResponse(object)
  is_longtable <- is(response, "LongTable")
  has_sensitivity <- datasetType(object) %in% c("sensitivity", "both")
  if (is_longtable && has_sensitivity && length(adArgs[["exps"]])) {
    stop(
      "Experiment-level (exps) subsetting is not implemented for LongTable PSets."
    )
  }
  if ("exps" %in% names(adArgs)) {
    exps <- adArgs[["exps"]]
    if (is(exps, "data.frame")) {
      exps2 <- exps[[name(object)]]
      names(exps2) <- rownames(exps)
      exps <- exps2
    } else {
      exps <- exps[[name(object)]]
    }
  } else {
    exps <- NULL
  }
  if (!missing(cells)) {
    cells <- unique(cells)
  }
  if (!missing(drugs)) {
    drugs <- unique(drugs)
  }
  if (!missing(molecular.data.cells)) {
    molecular.data.cells <- if (is.list(molecular.data.cells)) {
      lapply(molecular.data.cells, unique)
    } else {
      unique(molecular.data.cells)
    }
  }

  if (is_longtable && has_sensitivity) {
    if (!all(cells %in% sampleNames(object))) {
      stop(
        "Some of the cell names passed did not match the PharmacoSet. Please use sampleNames(object)."
      )
    }
    if (!all(drugs %in% treatmentNames(object))) {
      stop(
        "Some of the drug names passed did not match the PharmacoSet. Please use treatmentNames(object)."
      )
    }
    if (
      (allow.empty.cells && !length(cells)) ||
        (allow.empty.drugs && !length(drugs))
    ) {
      stop("Explicit empty selections are not implemented for LongTable PSets.")
    }
  }

  # Original molecular filtering logic, with MAE preservation below.
  profiles <- molecularProfilesSlot(object)
  subset_profiles <- lapply(
    stats::setNames(names(profiles), names(profiles)),
    function(profile_name, cells, drugs, molecular.data.cells) {
      SE <- profiles[[profile_name]]
      molecular.data.type <- .molecularAnnotationGroup(
        S4Vectors::metadata(SE)$annotation
      )
      has_override <- TRUE
      if (profile_name %in% names(molecular.data.cells)) {
        cells <- molecular.data.cells[[profile_name]]
      } else if (molecular.data.type %in% names(molecular.data.cells)) {
        cells <- molecular.data.cells[[molecular.data.type]]
      } else {
        has_override <- FALSE
      }
      column_indices <- NULL
      if (
        !allow.empty.cells &&
          !allow.empty.drugs &&
          length(cells) == 0 &&
          length(drugs) == 0
      ) {
        column_indices <- seq_len(ncol(SE))
      }
      if (
        !allow.empty.cells &&
          length(cells) == 0 &&
          datasetType(object) == "sensitivity"
      ) {
        column_indices <- seq_len(ncol(SE))
      }
      cell_line_index <- NULL
      if (length(cells) != 0) {
        if (!all(cells %in% sampleNames(object))) {
          stop(
            "Some of the cell names passed did not match the PharmacoSet. Please use sampleNames(object)."
          )
        }
        cell_line_index <- which(
          SummarizedExperiment::colData(SE)[["sampleid"]] %in% cells
        )
      }
      drugs_index <- NULL
      if (
        datasetType(object) == "perturbation" || datasetType(object) == "both"
      ) {
        if (length(drugs) != 0) {
          if (!all(drugs %in% treatmentNames(object))) {
            stop(
              "Some of the drug names passed did not match the PharmacoSet. Please use treatmentNames(object)."
            )
          }
          drugs_index <- which(
            SummarizedExperiment::colData(SE)[["treatmentid"]] %in% drugs
          )
          if (keep.controls) {
            control_indices <- which(
              SummarizedExperiment::colData(SE)[["xptype"]] == "control"
            )
            drugs_index <- c(drugs_index, control_indices)
          }
        }
      }
      if (
        (has_override || (is_longtable && length(cells))) &&
          !length(cell_line_index)
      ) {
        column_indices <- integer(0)
      } else if (allow.empty.cells && length(cells) == 0) {
        column_indices <- integer(0)
      } else if (allow.empty.drugs && length(drugs) == 0) {
        column_indices <- integer(0)
      } else if (length(drugs_index) != 0 && length(cell_line_index) != 0) {
        if (length(intersect(drugs_index, cell_line_index)) == 0) {
          stop("This Drug - Cell Line combination was not tested together.")
        }
        column_indices <- intersect(drugs_index, cell_line_index)
      } else {
        if (length(drugs_index) != 0) {
          column_indices <- drugs_index
        }
        if (length(cell_line_index) != 0) column_indices <- cell_line_index
      }
      row_indices <- seq_len(nrow(SE))
      SE[row_indices, column_indices]
    },
    cells = cells,
    drugs = drugs,
    molecular.data.cells = molecular.data.cells
  )

  # Keep the original mapping for retained experiments. MAE drops
  # zero-column experiments; handle an entirely empty result explicitly.
  if (is_longtable && is(profiles, "MultiAssayExperiment")) {
    subset_profiles <- Filter(function(profile) ncol(profile) > 0L, subset_profiles)
    if (length(subset_profiles)) {
      MultiAssayExperiment::experiments(profiles) <-
        MultiAssayExperiment::ExperimentList(subset_profiles)
    } else {
      profiles <- MultiAssayExperiment::MultiAssayExperiment(
        colData = SummarizedExperiment::colData(profiles)[0L, , drop = FALSE],
        metadata = S4Vectors::metadata(profiles)
      )
    }
    molecularProfilesSlot(object) <- profiles
  } else {
    molecularProfilesSlot(object) <- subset_profiles
  }

  # NEW: native LongTable / TreatmentResponseExperiment branch.
  if (has_sensitivity && is_longtable) {
    row_info <- SummarizedExperiment::rowData(response)
    col_info <- SummarizedExperiment::colData(response)
    drug_columns <- grep("^treatment[0-9]*id$", names(row_info), value = TRUE)
    # Do not guess the meaning of drugs for combination experiments.
    if (!length(drug_columns) || !"sampleid" %in% names(col_info)) {
      stop(
        "Unsupported LongTable layout: expected treatment IDs in rowData and sampleid in colData."
      )
    }
    if (length(drugs) && length(drug_columns) != 1L) {
      stop(
        "Drug selection is not supported for LongTables with multiple treatment ID columns."
      )
    }
    drug_column <- drug_columns[[1L]]
    row_indices <- if (length(drugs)) {
      which(row_info[[drug_column]] %in% drugs)
    } else {
      seq_len(nrow(row_info))
    }
    col_indices <- if (length(cells)) {
      which(col_info[["sampleid"]] %in% cells)
    } else {
      seq_len(nrow(col_info))
    }

    if (length(cells) || length(drugs)) {
      if (!length(row_indices) || !length(col_indices)) {
        stop("No matching treatment-response observations.")
      }
      # Native indexing keeps all assays and updates their internal keys.
      response <- response[row_indices, col_indices]
      if (any(dim(response) == 0L)) {
        stop("No matching treatment-response observations.")
      }
      # A converted legacy PSet can retain missing-record metadata outside
      # the indexed assays. Filter those sidecar records explicitly.
      response_meta <- S4Vectors::metadata(response)
      for (meta_name in intersect(
        names(response_meta),
        c("sensitivityInfo_NA", "sensitiivtyInfo_NA")
      )) {
        missing_info <- response_meta[[meta_name]]
        if (!NROW(missing_info)) {
          next
        }
        if (!all(c("sampleid", "treatmentid") %in% names(missing_info))) {
          stop("Cannot safely subset sensitivityInfo_NA metadata.")
        }
        keep <- rep(TRUE, NROW(missing_info))
        if (length(cells)) {
          keep <- keep & missing_info[["sampleid"]] %in% cells
        }
        if (length(drugs)) {
          keep <- keep & missing_info[["treatmentid"]] %in% drugs
        }
        response_meta[[meta_name]] <- missing_info[which(keep), , drop = FALSE]
      }
      if (NROW(as.data.frame(response_meta[["experiment_metadata"]])) > 1L) {
        stop("Cannot safely subset non-global experiment_metadata.")
      }
      S4Vectors::metadata(response) <- response_meta
      methods::validObject(response)
      treatmentResponse(object) <- response
    }
    # Use native dimension metadata rather than rebuilding sensitivityInfo.
    response_drugs <- if (length(drug_columns) == 1L) {
      unique(SummarizedExperiment::rowData(response)[[drug_column]])
    } else {
      # Keep the established treatment namespace for cell-only selections.
      treatmentNames(object)
    }
    response_cells <- unique(SummarizedExperiment::colData(response)[[
      "sampleid"
    ]])

    # Retained missing observations still reference public identifiers.
    response_meta <- S4Vectors::metadata(response)
    for (meta_name in intersect(
      names(response_meta),
      c("sensitivityInfo_NA", "sensitiivtyInfo_NA")
    )) {
      missing_info <- response_meta[[meta_name]]
      response_drugs <- union(
        response_drugs,
        intersect(missing_info[["treatmentid"]], treatmentNames(object))
      )
      response_cells <- union(
        response_cells,
        intersect(missing_info[["sampleid"]], sampleNames(object))
      )
    }

    # Original list-based sensitivity paths (unchanged).
  } else if (
    (datasetType(object) == "sensitivity" | datasetType(object) == "both") &
      length(exps) != 0
  ) {
    sensitivityInfo(object) <- sensitivityInfo(object)[exps, , drop = drop]
    rownames(sensitivityInfo(object)) <- names(exps)
    if (length(sensitivityRaw(object)) > 0) {
      sensitivityRaw(object) <- sensitivityRaw(object)[exps, , , drop = drop]
      dimnames(sensitivityRaw(object))[[1]] <- names(exps)
    }
    sensitivityProfiles(object) <- sensitivityProfiles(object)[
      exps,
      ,
      drop = drop
    ]
    rownames(sensitivityProfiles(object)) <- names(exps)
    sensNumber(object) <- .summarizeSensitivityNumbers(object)
  } else if (
    (datasetType(object) == "sensitivity" | datasetType(object) == "both") &
      (length(drugs) != 0 | length(cells) != 0)
  ) {
    drugs_index <- which(sensitivityInfo(object)[, "treatmentid"] %in% drugs)
    cell_line_index <- which(sensitivityInfo(object)[, "sampleid"] %in% cells)
    if (length(drugs_index) != 0 & length(cell_line_index) != 0) {
      if (length(intersect(drugs_index, cell_line_index)) == 0) {
        stop("This Drug - Cell Line combination was not tested together.")
      }
      row_indices <- intersect(drugs_index, cell_line_index)
    } else {
      if (length(drugs_index) != 0 & length(cells) == 0) {
        row_indices <- drugs_index
      } else {
        if (length(cell_line_index) != 0 & length(drugs) == 0) {
          row_indices <- cell_line_index
        } else {
          row_indices <- vector()
        }
      }
    }
    treatmentResponse(object)[names(treatmentResponse(object))[
      names(treatmentResponse(object)) != "n"
    ]] <-
      lapply(
        treatmentResponse(object)[names(treatmentResponse(object))[
          names(treatmentResponse(object)) != "n"
        ]],
        function(x, i, drop) {
          if (length(dim(x)) == 2) {
            return(x[i, , drop = drop])
          }
          if (length(dim(x)) == 3) return(x[i, , , drop = drop])
        },
        i = row_indices,
        drop = drop
      )
  }

  # Access molecular experiments without coercing the S4 container
  profiles <- molecularProfilesSlot(object)

  profile_list <- lapply(names(profiles), function(profile_name) {
    profiles[[profile_name]]
  })

  if (length(drugs) == 0 && !allow.empty.drugs) {
    if (has_sensitivity) {
      drugs <- if (is_longtable) {
        response_drugs
      } else {
        unique(sensitivityInfo(object)[["treatmentid"]])
      }
    }

    if (datasetType(object) %in% c("perturbation", "both")) {
      drugs <- union(
        drugs,
        na.omit(CoreGx::.unionList(
          lapply(profile_list, function(SE) {
            unique(colData(SE)[["treatmentid"]])
          })
        ))
      )
    }
  }

  if (length(cells) == 0 && !allow.empty.cells) {
    cells <- union(
      cells,
      na.omit(CoreGx::.unionList(
        lapply(profile_list, function(SE) {
          unique(colData(SE)[["sampleid"]])
        })
      ))
    )

    if (has_sensitivity) {
      cells <- union(
        cells,
        if (is_longtable) {
          response_cells
        } else {
          sensitivityInfo(object)[["sampleid"]]
        }
      )
    }
  }

  treatmentInfo(object) <- treatmentInfo(object)[drugs, , drop = drop]
  sampleInfo(object) <- sampleInfo(object)[cells, , drop = drop]
  curation(object)$treatment <- curation(object)$treatment[drugs, , drop = drop]
  curation(object)$sample <- curation(object)$sample[cells, , drop = drop]
  curation(object)$tissue <- curation(object)$tissue[cells, , drop = drop]

  # NEW: LongTable counts are computed dynamically; only subset legacy $n.
  if (
    !is_longtable &&
      (datasetType(object) == "sensitivity" |
        datasetType(object) == "both" & length(exps) == 0)
  ) {
    sensNumber(object) <- sensNumber(object)[cells, drugs, drop = drop]
  }
  if (datasetType(object) == "perturbation" | datasetType(object) == "both") {
    pertNumber(object) <- pertNumber(object)[cells, drugs, , drop = drop]
  }
  if (is_longtable) {
    methods::validObject(object)
  }
  return(object)
}
