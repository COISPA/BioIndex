#' Merge TA and TB tables (haul-level catches)
#'
#' @description
#' Combines haul-level operational data (TA) with species catch data (TB),
#' providing the essential foundation for calculating stratified abundance (N)
#' and biomass (kg) indices.
#' The function keeps only valid hauls, optionally performs quality checks
#' (times, positions, wing opening, haul/date consistency) using internal
#' validation functions based on \code{RoME} version 0.2.3, computes spatial
#' means, swept area, depth stratum, biomass/density indicators, and optionally
#' writes the merged data to disk.
#'
#' @param ta A \code{data.frame} or \code{data.table} containing a full TA
#'   dataset.
#' @param tb A \code{data.frame} or \code{data.table} containing a full TB
#'   dataset.
#' @param species Character. Either a MEDITS 7-letter code, e.g.
#'   \code{"ARISFOL"}, or \code{"all"}. If a species code is supplied, the first
#'   4 characters are interpreted as \code{GENUS} and the last 3 as
#'   \code{SPECIES}. If \code{species = "all"}, no species filter is applied to
#'   TB and abundance/biomass indicators are returned by haul and species.
#' @param country Character vector of ISO-3 country codes to keep; use
#'   \code{"all"} to keep every country present in \code{ta}.
#' @param strata Depth-stratum reference table; default is
#'   \code{BioIndex::strata_scheme}.
#' @param wd Working directory. If \code{NA}, a temporary directory is used.
#' @param save Logical. If \code{TRUE}, writes the merged table to
#'   \code{file.path(wd, "output")}.
#' @param verbose Logical; if \code{TRUE}, prints progress messages.
#' @param rome_checks Logical; if \code{TRUE}, default, runs the internal
#'   syntactic validation checks based on \code{RoME} version 0.2.3 logic. If
#'   \code{FALSE}, skips these checks.
#'
#' @details
#' The function follows the original BioIndex TA-TB merge workflow.
#'
#' When \code{species = "all"}, all species records in TB are retained. The
#' output may therefore contain multiple rows for the same haul, one for each
#' species recorded in TB.
#'
#' Setting \code{rome_checks = FALSE} only skips the RoME-like syntactic
#' validation block. The remaining merge logic is unchanged.
#'
#' @return A \code{data.frame} with TA metadata, TB catch totals and calculated
#' fields including mean position, swept area, depth stratum, \code{N_h},
#' \code{N_km2}, \code{kg_h} and \code{kg_km2}.
#'
#' @importFrom hms hms
#' @importFrom utils write.table
#'
#' @examples
#' data("TA", package = "BioIndex")
#' data("TB", package = "BioIndex")
#'
#' m_tb <- merge_TATB(
#'   ta = TA,
#'   tb = TB,
#'   species = "ARISFOL",
#'   country = "ITA",
#'   wd = tempdir(),
#'   save = FALSE
#' )
#'
#' m_tb_all <- merge_TATB(
#'   ta = TA,
#'   tb = TB,
#'   species = "all",
#'   country = "all",
#'   wd = tempdir(),
#'   save = FALSE,
#'   rome_checks = FALSE
#' )
#'
#' @export
merge_TATB <- function(
        ta,
        tb,
        species,
        country = "all",
        strata = BioIndex::strata_scheme,
        wd = NA,
        save = FALSE,
        verbose = TRUE,
        rome_checks = FALSE
) {
    if (is.na(wd)) {
        wd <- tempdir()
    }

    if (is.na(wd) & save) {
        save <- FALSE
        if (verbose) {
            message("Missing working directory. Results will not be saved locally.")
        }
    }

    strata_scheme <- strata

    TA_cols <- BioIndex::TA_cols
    TB_cols <- BioIndex::TB_cols

    all_species <- any(tolower(as.character(species)) == "all")

    if (!all_species) {
        species[2] <- substr(species, 5, 7)
        species[1] <- substr(species[1], 1, 4)
        species_label <- paste0(species[1], species[2])
    } else {
        species_label <- "all_species"
    }

    TA <- ta
    TB <- tb

    TA_country <- sort(unique(TA$COUNTRY))
    TB_country <- sort(unique(TB$COUNTRY))

    for (cn in TA_country) {
        if (!(cn %in% TB_country)) {
            warning("Country ", cn, " not present in TB file.")
        }
    }

    country_analysis <- if (length(TA_country) == 1) {
        TA_country
    } else if (any(country %in% "all")) {
        TA_country
    } else {
        country
    }

    TA <- TA[TA$COUNTRY %in% country_analysis, ]
    TB <- TB[TB$COUNTRY %in% country_analysis, ]

    uid <- function(df) {
        if (nrow(df) == 0) {
            return(character(0))
        }

        paste(
            df$AREA,
            df$COUNTRY,
            df$YEAR,
            "_",
            df$VESSEL,
            df$MONTH,
            df$DAY,
            "_",
            df$HAUL_NUMBER,
            sep = ""
        )
    }

    TA$id <- uid(TA)
    TB$id <- uid(TB)

    invalid_ids <- TA$id[TA$VALIDITY == "I"]

    suffix <- paste(
        Sys.Date(),
        format(Sys.time(), "_time_h%Hm%Ms%OS0"),
        sep = ""
    )

    if (rome_checks) {
        for (yy in sort(unique(TA$YEAR))) {
            TAy <- TA[TA$YEAR == yy, ]
            TBy <- TB[TB$YEAR == yy, ]

            if (!check_dictionary(TAy, "SHOOTING_TIME", 0:2400, yy, paste0(wd, "/output/"), suffix)) {
                stop("SHOOTING_TIME out of range.")
            }

            if (!check_dictionary(TAy, "HAULING_TIME", 0:2400, yy, paste0(wd, "/output/"), suffix)) {
                stop("HAULING_TIME out of range.")
            }

            if (!check_dictionary(TAy, "WING_OPENING", c(30, 50:250), yy, paste0(wd, "/output/"), suffix)) {
                stop("WING_OPENING out of range.")
            }

            if (!check_numeric_range(TAy, "SHOOTING_LATITUDE", c(3020, 4730), yy, paste0(wd, "/output/"), suffix)) {
                stop("SHOOTING_LATITUDE out of range.")
            }

            if (!check_numeric_range(TAy, "HAULING_LATITUDE", c(3020, 4730), yy, paste0(wd, "/output/"), suffix)) {
                stop("HAULING_LATITUDE out of range.")
            }

            if (!check_numeric_range(TAy, "SHOOTING_LONGITUDE", c(0, 4200), yy, paste0(wd, "/output/"), suffix)) {
                stop("SHOOTING_LONGITUDE out of range.")
            }

            if (!check_numeric_range(TAy, "HAULING_LONGITUDE", c(0, 4200), yy, paste0(wd, "/output/"), suffix)) {
                stop("HAULING_LONGITUDE out of range.")
            }

            if (!check_date_haul(TAy, TBy, yy, paste0(wd, "/output/"), suffix)) {
                stop("Date in TB not consistent with TA.")
            }

            if (!check_hauls_TBTA(TAy, TBy, yy, paste0(wd, "/output/"), suffix)) {
                stop("Hauls in TB not consistent with TA.")
            }
        }
    } else if (verbose) {
        message("- RoME syntactic checks skipped by user")
    }

    names(TA)[names(TA) == "AREA"] <- "GSA"
    names(TB)[names(TB) == "AREA"] <- "GSA"

    TA_ <- TA[!TA$id %in% invalid_ids, TA_cols]

    if (all_species) {
        TB_ <- TB[!TB$id %in% invalid_ids, TB_cols]
    } else {
        TB_ <- TB[
            !TB$id %in% invalid_ids &
                TB$GENUS == species[1] &
                TB$SPECIES == species[2],
            TB_cols
        ]
    }

    if (verbose) {
        message("- Merging TA-TB files")
    }

    merge_TATB <- merge(TA_, TB_, by = "id", all.x = TRUE)

    merge_TATB$MEDITS_CODE <- paste(merge_TATB$GENUS, merge_TATB$SPECIES)

    bad <- merge_TATB$MEDITS_CODE == "NA NA"

    if (any(bad)) {
        merge_TATB$MEDITS_CODE[bad] <- "NA"
        merge_TATB$GENUS[bad] <- -1
        merge_TATB$SPECIES[bad] <- -1
        merge_TATB$TOTAL_WEIGHT_IN_THE_HAUL[bad] <- 0
        merge_TATB$TOTAL_NUMBER_IN_THE_HAUL[bad] <- 0
        merge_TATB$NB_OF_FEMALES[bad] <- 0
        merge_TATB$NB_OF_MALES[bad] <- 0
        merge_TATB$NB_OF_UNDETERMINED[bad] <- 0
    }

    coord <- convert_coordinates(merge_TATB)

    merge_TATB$MEAN_LATITUDE <-
        (merge_TATB$SHOOTING_LATITUDE + merge_TATB$HAULING_LATITUDE) / 2

    merge_TATB$MEAN_LATITUDE_DEC <-
        (coord$lat_start + coord$lat_end) / 2

    merge_TATB$MEAN_LONGITUDE <-
        (merge_TATB$SHOOTING_LONGITUDE + merge_TATB$HAULING_LONGITUDE) / 2

    merge_TATB$MEAN_LONGITUDE_DEC <-
        (coord$lon_start + coord$lon_end) / 2

    merge_TATB$MEAN_DEPTH <-
        (merge_TATB$SHOOTING_DEPTH + merge_TATB$HAULING_DEPTH) / 2

    merge_TATB$SWEPT_AREA <-
        merge_TATB$DISTANCE * merge_TATB$WING_OPENING / 1e+07

    subset_strata <- strata_scheme[
        strata_scheme$GSA == unique(merge_TATB$GSA) &
            strata_scheme$COUNTRY %in% as.character(unique(merge_TATB$COUNTRY)),
    ]

    merge_TATB$STRATUM_CODE <- NA

    for (j in seq_len(nrow(subset_strata))) {
        low <- subset_strata[j, 4]
        up <- subset_strata[j, 5]
        co <- subset_strata[j, 3]

        if (co == 1) {
            idx <- floor(merge_TATB$MEAN_DEPTH) >= low &
                floor(merge_TATB$MEAN_DEPTH) <= up
        } else {
            idx <- floor(merge_TATB$MEAN_DEPTH) > low &
                floor(merge_TATB$MEAN_DEPTH) <= up
        }

        merge_TATB$STRATUM_CODE[idx] <- co
    }

    h_s <- ifelse(
        nchar(merge_TATB$SHOOTING_TIME) == 4,
        substr(merge_TATB$SHOOTING_TIME, 1, 2),
        substr(merge_TATB$SHOOTING_TIME, 1, 1)
    )

    m_s <- ifelse(
        nchar(merge_TATB$SHOOTING_TIME) == 4,
        substr(merge_TATB$SHOOTING_TIME, 3, 4),
        substr(merge_TATB$SHOOTING_TIME, 2, 3)
    )

    h_h <- ifelse(
        nchar(merge_TATB$HAULING_TIME) == 4,
        substr(merge_TATB$HAULING_TIME, 1, 2),
        substr(merge_TATB$HAULING_TIME, 1, 1)
    )

    m_h <- ifelse(
        nchar(merge_TATB$HAULING_TIME) == 4,
        substr(merge_TATB$HAULING_TIME, 3, 4),
        substr(merge_TATB$HAULING_TIME, 2, 3)
    )

    hms_s <- hms(rep(0, length(h_s)), as.numeric(m_s), as.numeric(h_s))
    hms_h <- hms(rep(0, length(h_h)), as.numeric(m_h), as.numeric(h_h))

    dur <- as.numeric(hms_h - hms_s) / 3600

    merge_TATB$SHOOTING_TIME <- hms_s
    merge_TATB$HAULING_TIME <- hms_h

    merge_TATB$N_h <-
        merge_TATB$TOTAL_NUMBER_IN_THE_HAUL / dur

    merge_TATB$N_km2 <-
        merge_TATB$TOTAL_NUMBER_IN_THE_HAUL / merge_TATB$SWEPT_AREA

    merge_TATB$kg_h <-
        (merge_TATB$TOTAL_WEIGHT_IN_THE_HAUL / 1000) / dur

    merge_TATB$kg_km2 <-
        (merge_TATB$TOTAL_WEIGHT_IN_THE_HAUL / 1000) / merge_TATB$SWEPT_AREA

    if (save) {
        if (!dir.exists(wd)) {
            dir.create(wd, recursive = TRUE)
        }

        out <- file.path(wd, "output")

        if (!dir.exists(out)) {
            dir.create(out, recursive = TRUE)
        }

        write.table(
            merge_TATB,
            file.path(out, paste0("mergeTATB_", species_label, ".csv")),
            sep = ";",
            row.names = FALSE
        )
    }

    return(merge_TATB)
}
