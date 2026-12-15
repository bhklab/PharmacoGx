#' Intersects objects of the PharmacoSet class, subsetting them to the common
#' drugs and/or cell lines as selected by the user.
#'
#' Given a list of PharmacoSets, the function will find the common drugs,
#' and/or cell lines, and return PharmacoSets that contain data only pertaining
#' to the common drugs, and/or cell lines. The mapping between dataset
#' drug and cell names is done using annotations found in the
#' PharmacoSet object's public sample and treatment IDs unless explicit
#' one-to-one identity maps are supplied.
#'
#' @details LongTable PSets support identifier intersections. Set
#'   `intersectOn = c("drugs", "cell.lines")` and leave
#'   `strictIntersect = FALSE` for matching by drug and cell identifiers.
#'   Strict experiment and concentration intersections are not supported for
#'   LongTable PSets.
#'
#' @examples
#' data(GDSCsmall)
#' data(CCLEsmall)
#' common <- intersectPSet(list('GDSC'=GDSCsmall,'CCLE'=CCLEsmall),
#'                         intersectOn = c("drugs", "cell.lines"))
#' common$CGP
#' common$CCLE
#'
#' @param pSets \code{list} a list of PharmacoSet objects, of which the function
#'   should find the intersection
#' @param intersectOn \code{character} which identifiers to intersect on,
#'   drugs, cell lines, or concentrations
#' @param drugs a \code{character} vector of common drugs between pSets.
#' In case user is interested on getting intersection on certain drugs,
#' they can provide their list of drugs.
#' @param cells a \code{character}vector of common cell lines between pSets.
#' In case user is interested on getting intersection on certain cell lines,
#' they can provide their list of cell lines
#' @param strictIntersect \code{boolean} Should the intersection keep only the drugs
#'   and cell lines that have been tested on together?
#' @param verbose \code{boolean} Should the function announce its key steps?
#' @param nthread \code{numeric} The number of cores to use to run intersection on
#'   concentrations
#' @param idMaps Optional named list matching the names of `pSets`. Each
#'   entry contains named character vectors in `samples` and/or `treatments`:
#'   names are native PSet IDs, and values are verified shared IDs. When
#'   using maps, `cells` and `drugs` filter shared IDs. Returned PSets
#'   retain their original IDs. Molecular samples are matched by biological
#'   group separately from the public sample list. Only non-strict identifier
#'   matching is supported.
#'
#' @return A \code{list} of pSets, contatining only the intersection
#'
#' @importFrom S4Vectors metadata
#' @importFrom SummarizedExperiment colData
#' @importFrom CoreGx .intersectList
#'
#' @export
intersectPSet <- function(
  pSets,
  intersectOn = c("drugs", "cell.lines", "concentrations"),
  cells,
  drugs,
  strictIntersect = FALSE,
  verbose = TRUE,
  nthread = 1,
  idMaps = NULL
) {
  if (!is.null(idMaps)) {
    if (
      strictIntersect || !length(intersectOn) ||
        !all(intersectOn %in% c("drugs", "cell.lines"))
    ) {
      stop("idMaps require explicit, non-strict drug or cell identifier matching.")
    }
    return(.intersectMappedPSets(
      pSets, idMaps, intersectOn,
      cells = if (missing(cells)) NULL else cells,
      drugs = if (missing(drugs)) NULL else drugs
    ))
  }
  if (
    length(pSets) > 1L &&
      ("concentrations" %in%
        intersectOn ||
        (strictIntersect && all(c("drugs", "cell.lines") %in% intersectOn))) &&
      any(vapply(
        pSets,
        function(pSet) {
          methods::is(treatmentResponse(pSet), "LongTable")
        },
        logical(1)
      ))
  ) {
    stop(
      "Strict experiment or concentration intersection is not supported for ",
      "LongTable PSets. For identifier intersection, use ",
      "intersectOn = c('drugs', 'cell.lines'), strictIntersect = FALSE."
    )
  }
  if (verbose) {
    message("Intersecting large PSets may take a long time ...")
  }

  if (
    "concentrations" %in%
      intersectOn &&
      any(vapply(pSets, function(x) is.null(sensitivityRaw(x)), logical(1)))
  ) {
    stop(
      "Intersecting on concentrations requires all PSets to have raw data included."
    )
  }
  ## TODO: Fix the strict intersection!!!!!!
  if (length(pSets) == 1) {
    return(pSets)
  }
  if (length(pSets) > 1) {
    if (is.null(names(pSets))) {
      names(pSets) <- vapply(pSets, name, character(1))
    }
    if ("drugs" %in% intersectOn) {
      common.drugs <- .intersectList(lapply(pSets, function(x) {
        return(treatmentNames(x))
      }))
      if (!missing(drugs)) {
        common.drugs <- intersect(common.drugs, drugs)
      }
      if (length(common.drugs) == 0) {
        stop("No drugs is in common between pSets!")
      }
    }
    if ("cell.lines" %in% intersectOn) {
      common.cells <- .intersectList(lapply(pSets, function(x) {
        return(sampleNames(x))
      }))
      if (!missing(cells)) {
        common.cells <- intersect(common.cells, cells)
      }
      if (length(common.cells) == 0) {
        stop("No cell lines is in common between pSets!")
      }
    }
    if (
      all(c("drugs", "cell.lines") %in% intersectOn) &&
        (strictIntersect || "concentrations" %in% intersectOn)
    ) {
      common.exps <- .intersectList(lapply(pSets, function(x) {
        if (
          "sampleid" %in%
            colnames(sensitivityInfo(x)) &
            "treatmentid" %in% colnames(sensitivityInfo(x))
        ) {
          paste(
            sensitivityInfo(x)$sampleid,
            sensitivityInfo(x)$treatmentid,
            sep = "_"
          )
        } else {
          NULL
        }
      }))
      # expMatch <- data.frame(lapply(pSets,
      #   function (x, common.exps){
      #     if ("sampleid" %in% colnames(sensitivityInfo(x)) & "treatmentid" %in% colnames(sensitivityInfo(x))){

      #       myx <- match(paste(sensitivityInfo(x)$sampleid, sensitivityInfo(x)$treatmentid, sep = "_") ,common.exps)

      #       res <- rownames(sensitivityInfo(x))[!is.na(myx)]

      #       names(res) <- common.exps[na.omit(myx)]

      #       res <- res[common.exps]

      #       return(res)

      #     } else { NULL }
      #   }, common.exps=common.exps))
      expMatch <- lapply(
        pSets,
        function(x, common.exps) {
          if (
            "sampleid" %in%
              colnames(sensitivityInfo(x)) &
              "treatmentid" %in% colnames(sensitivityInfo(x))
          ) {
            myx <- match(
              paste(
                sensitivityInfo(x)$sampleid,
                sensitivityInfo(x)$treatmentid,
                sep = "_"
              ),
              common.exps
            )

            res <- rownames(sensitivityInfo(x))[!is.na(myx)]

            names(res) <- common.exps[na.omit(myx)]

            res <- res[common.exps]

            return(res)
          } else {
            NULL
          }
        },
        common.exps = common.exps
      )
      # }, common.exps=common.exps)

      if (strictIntersect) {
        if (length(unique(vapply(expMatch, length, integer(1)))) > 1) {
          stop(
            "Strict Intersecting works only when each PSet has 1 replicate per cell-drug pair. Use collapseSensitvityReplicates to reduce the sensitivity data as required"
          )
        }
        expMatch <- data.frame(expMatch, stringsAsFactors = FALSE)
        # expMatch2 <- as.matrix(expMatch2)
        rownames(expMatch) <- common.exps
        colnames(expMatch) <- names(pSets)
      } else {
        expMatch <- lapply(expMatch, function(x) {
          names(x) <- x
          return(x)
        })
      }
    }
    if (
      ("drugs" %in% intersectOn) &
        ("cell.lines" %in% intersectOn) &
        ("concentrations" %in% intersectOn)
    ) {
      if (length(unique(vapply(expMatch, length, integer(1)))) > 1) {
        stop(
          "Intersecting on concentrations works only when each PSet has 1 replicate per cell-drug pair. Use collapseSensitvityReplicates to reduce the sensitivity data as required"
        )
      }

      expMatch <- data.frame(expMatch, stringsAsFactors = FALSE)
      # expMatch2 <- as.matrix(expMatch2)
      rownames(expMatch) <- common.exps
      colnames(expMatch) <- names(pSets)

      pSets <- .calculateSensitivitiesStar(
        pSets,
        exps = expMatch,
        cap = 100,
        nthread = nthread
      )
    }
    if ("cell.lines" %in% intersectOn) {
      molecular.types <- NULL
      for (pSet in pSets) {
        for (SE in .molecularExperiments(pSet)) {
          molecular.types <- union(
            molecular.types,
            .molecularAnnotationGroup(S4Vectors::metadata(SE)$annotation)
          )
        }
      }
      common.molecular.cells <- list()
      for (molecular.type in molecular.types[!is.na(molecular.types)]) {
        if (strictIntersect) {
          common.molecular.cells[[molecular.type]] <-
            .intersectList(lapply(pSets, function(pSet) {
              SEs <- names(.molecularExperiments(pSet))[vapply(
                .molecularExperiments(pSet),
                function(SE) {
                  identical(
                    molecular.type,
                    .molecularAnnotationGroup(
                      S4Vectors::metadata(SE)$annotation
                    )
                  )
                },
                logical(1)
              )]
              if (length(SEs) > 0) {
                return(.intersectList(lapply(SEs, function(SE) {
                  intersect(
                    colData(.molecularExperiments(pSet)[[SE]])$sampleid,
                    common.cells
                  )
                })))
              }
            }))
        } else {
          common.molecular.cells[[molecular.type]] <-
            .intersectList(lapply(pSets, function(pSet) {
              SEs <- names(.molecularExperiments(pSet))[vapply(
                .molecularExperiments(pSet),
                function(SE) {
                  identical(
                    molecular.type,
                    .molecularAnnotationGroup(
                      S4Vectors::metadata(SE)$annotation
                    )
                  )
                },
                logical(1)
              )]
              return(CoreGx::.unionList(lapply(SEs, function(SE) {
                intersect(
                  SummarizedExperiment::colData(.molecularExperiments(pSet)[[
                    SE
                  ]])$sampleid,
                  common.cells
                )
              })))
            }))
        }
      }
    }

    for (i in seq_along(pSets)) {
      if (("drugs" %in% intersectOn) & ("cell.lines" %in% intersectOn)) {
        if (strictIntersect) {
          pSets[[i]] <- subsetTo(
            pSets[[i]],
            drugs = common.drugs,
            cells = common.cells,
            exps = expMatch,
            molecular.data.cells = common.molecular.cells
          )
        } else {
          pSets[[i]] <- subsetTo(
            pSets[[i]],
            drugs = common.drugs,
            cells = common.cells,
            molecular.data.cells = common.molecular.cells
          )
        }
      } else if (("cell.lines" %in% intersectOn)) {
        pSets[[i]] <- subsetTo(
          pSets[[i]],
          cells = common.cells,
          molecular.data.cells = common.molecular.cells
        )
      } else if (("drugs" %in% intersectOn)) {
        pSets[[i]] <- subsetTo(pSets[[i]], drugs = common.drugs)
      }
    }
    return(pSets)
  }
}


# Normalize legacy lists and MultiAssayExperiment containers for iteration.
.molecularExperiments <- function(pSet) {
  profiles <- molecularProfilesSlot(pSet)
  if (methods::is(profiles, "MultiAssayExperiment")) {
    profiles <- MultiAssayExperiment::experiments(profiles)
  }
  stats::setNames(
    lapply(seq_along(profiles), function(i) profiles[[i]]),
    names(profiles)
  )
}

# Match identity without rekeying source records or guessing from display names.
.intersectMappedPSets <- function(pSets, idMaps, intersectOn, cells, drugs) {
  ids <- names(pSets)
  if (
    !is.list(idMaps) || !length(ids) || anyNA(ids) || any(!nzchar(ids)) ||
      anyDuplicated(ids) || anyDuplicated(names(idMaps)) ||
      !setequal(ids, names(idMaps))
  ) {
    stop("idMaps must contain exactly one entry per named PSet.")
  }
  idMaps <- idMaps[ids]
  select <- function(axis, getter, requested) {
    maps <- Map(function(pset, m) {
      if (!is.list(m)) stop("Each idMaps entry must be a list.")
      v <- m[[axis]]
      k <- names(v)
      if (
        !is.character(v) || !length(v) || is.null(k) || anyNA(v) ||
          anyNA(k) || any(!nzchar(v)) || any(!nzchar(k)) ||
          anyDuplicated(k) || anyDuplicated(v) || !all(k %in% getter(pset))
      ) {
        stop("Each ", axis, " map must pair unique known native IDs with unique shared IDs.")
      }
      v
    }, pSets, idMaps)
    shared <- Reduce(intersect, lapply(maps, unname))
    if (!is.null(requested)) shared <- intersect(shared, requested)
    if (!length(shared)) stop("No shared ", axis, " IDs in idMaps.")
    lapply(maps, function(v) names(v)[match(shared, v)])
  }
  sample_ids <- if ("cell.lines" %in% intersectOn) {
    select("samples", sampleNames, cells)
  } else rep(list(NULL), length(ids))
  drug_ids <- if ("drugs" %in% intersectOn) {
    select("treatments", treatmentNames, drugs)
  } else rep(list(NULL), length(ids))
  molecular_ids <- rep(list(NULL), length(ids))
  if ("cell.lines" %in% intersectOn) {
    by_group <- Map(function(pset, map, sample) {
      groups <- list()
      for (profile in .molecularExperiments(pset)) {
        group <- .molecularAnnotationGroup(S4Vectors::metadata(profile)$annotation)
        if (length(group) != 1L || is.na(group)) next
        native <- intersect(
          SummarizedExperiment::colData(profile)[["sampleid"]],
          sample
        )
        groups[[group]] <- union(groups[[group]], unname(map[native]))
      }
      groups
    }, pSets, lapply(idMaps, "[[", "samples"), sample_ids)
    groups <- Reduce(union, lapply(by_group, names))
    shared <- stats::setNames(lapply(groups, function(group) {
      .intersectList(lapply(by_group, function(x) x[[group]]))
    }), groups)
    molecular_ids <- lapply(idMaps, function(m) {
      lapply(shared, function(v) names(m$samples)[match(v, m$samples)])
    })
  }
  stats::setNames(Map(function(pset, sample, drug, molecular) {
    args <- list(object = pset)
    if (!is.null(sample)) args$cells <- sample
    if (!is.null(drug)) args$drugs <- drug
    if (length(molecular)) args$molecular.data.cells <- molecular
    do.call(subsetTo, args)
  }, pSets, sample_ids, drug_ids, molecular_ids), ids)
}
