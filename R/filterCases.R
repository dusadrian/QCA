`filterCases` <- function(data, subset, outcome, incl.cut = 1) {

    if (!is.data.frame(data)) {
        admisc::stopError("The input data should be a data frame.")
    }
    data <- as.data.frame(data)
    keep <- rep(TRUE, nrow(data))

    if (!missing(outcome)) {
        outcome <- admisc::recreate(
            substitute(outcome), names(data), mode = "columns", envir = parent.frame()
        )
        if (
            !is.character(outcome) || length(outcome) != 1 ||
            !is.element(outcome, names(data))
        ) {
            admisc::stopError("The outcome should specify a single column from the data.")
        }
        if (
            !is.numeric(incl.cut) || length(incl.cut) != 1 || !is.finite(incl.cut) ||
            incl.cut < 0 || incl.cut > 1
        ) {
            admisc::stopError(
                "Argument <incl.cut> must be a single numeric value between 0 and 1."
            )
        }
        values <- data[[outcome]]
        if (
            !is.numeric(values) || any(!is.finite(values)) ||
            any(values < 0 | values > 1)
        ) {
            admisc::stopError(
                "The outcome should contain complete numeric memberships between 0 and 1."
            )
        }
        keep <- values >= incl.cut
    }

    if (!missing(subset)) {
        rows <- eval(substitute(subset), data, parent.frame())
        if (!is.logical(rows) || !is.null(dim(rows)) ||
            !is.element(length(rows), c(1L, nrow(data)))) {
            admisc::stopError("The subset should be a logical case selection.")
        }
        keep <- keep & !is.na(rows) & rows
    }

    result <- data[keep, , drop = FALSE]
    for (i in seq_along(data)) {
        values <- conditionLevels(data[[i]])
        if (length(values)) {
            attr(result[[i]], "QCA.levels") <- values
        }
    }
    return(result)
}
