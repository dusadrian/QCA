`[.QCA_cases` <- function(x, ...) {
    result <- NextMethod("[")
    if (inherits(result, "QCA_cases")) {
        for (field in c("expression", "relation", "solution", "model", "branch")) {
            attr(result, field) <- attr(x, field, exact = TRUE)
        }
    }
    return(result)
}


`caseMembershipDifference` <- function(x, y) {
    difference <- y - x
    # Complements can differ from equal decimal inputs by floating-point noise.
    same.side <- (x < 0.5 & y < 0.5) | (x > 0.5 & y > 0.5)
    near <- same.side & abs(difference) <= 8 * .Machine$double.eps * pmax(x, y)
    difference[which(near)] <- 0
    return(difference)
}

`caseQuadrant` <- function(x, y, difference = caseMembershipDifference(x, y)) {
    quadrant <- rep(NA_character_, length(x))
    quadrant[x < 0.5 & y > 0.5] <- "upper-left"
    quadrant[x > 0.5 & y > 0.5] <- "upper-right"
    quadrant[x < 0.5 & y < 0.5] <- "lower-left"
    quadrant[x > 0.5 & y < 0.5] <- "lower-right"
    quadrant[!is.na(x) & !is.na(y) & (x == 0.5 | y == 0.5)] <- "crossover"
    diagonal <- is.element(quadrant, c("upper-right", "lower-left"))
    above <- which(diagonal & difference > 0)
    below <- which(diagonal & difference < 0)
    quadrant[above] <- paste(quadrant[above], "(a)")
    quadrant[below] <- paste(quadrant[below], "(b)")
    return(quadrant)
}

`caseMembership` <- function(expression, data) {
    if (is.element(expression, names(data))) {
        column <- data[[expression]]
        if (is.numeric(column) && !is.object(column) && all(column >= 0 & column <= 1, na.rm = TRUE)) {
            return(column)
        }
    }
    values <- admisc::compute(expression, data = data)
    if (anyNA(data)) {
        variables <- sub("^1 *- *", "", expression)
        variables <- sub("^~\\((.*)\\)$", "\\1", variables)
        columns <- colnames(admisc::validateNames(variables, data = data))
        values[!stats::complete.cases(data[, columns, drop = FALSE])] <- NA_real_
    }
    return(values)
}


`inclH` <- function(subset, superset) {
    overlap <- fuzzyand(subset, superset)
    excess <- fuzzyor(subset - superset, 0)
    denominator <- sum(overlap + sqrt(excess * subset))
    if (denominator == 0) {
        return(NA_real_)
    }
    return(sum(overlap) / denominator)
}

`pof_add_functions` <- function(incl.cov, add, funargs_add, setms, outcome, relation, ...) {
    if (!is.list(add)) {
        if (!is.function(add)) {
            admisc::stopError(
                "The argument <add> should be a function or a list of functions.",
                ... = ...
            )
        }

        if (any(grepl("function", funargs_add))) {
            funargs_add <- "X"
        }

        add <- list(add)
        names(add) <- substr(funargs_add, 1, 5)
    }

    if (!all(unlist(lapply(add, is.function)))) {
        admisc::stopError(
            "Components from the list argument <add> should be functions.",
            ... = ...
        )
    }

    toadd <- matrix(nrow = nrow(incl.cov), ncol = length(add))
    if (is.null(names(add))) {
        names(add) <- paste0("X", seq(length(add)))
    }

    if (any(duplicated(substr(names(add), 1, 5)))) {
        names(add) <- paste0("X", seq(length(add)))
    }

    colnames(toadd) <- substr(names(add), 1, 5)

    for (i in seq(length(add))) {
        measure <- add[[i]]
        if (identical(measure, inclH) && nec(relation)) {
            measure <- function(x, y) inclH(y, x)
        }
        coltoadd <- apply(
            cbind(setms, fuzzyor(setms)),
            2,
            measure,
            outcome
        )
        toadd[, i] <- coltoadd[seq_len(nrow(incl.cov))]
    }

    return(list(incl.cov = cbind(incl.cov, toadd), add = add))
}
