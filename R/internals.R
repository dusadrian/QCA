`conditionLevels` <- function(x, infer = TRUE) {
    values <- attr(x, "QCA.levels", exact = TRUE)
    n <- attr(x, "QCA.noflevels", exact = TRUE)
    if (!infer && is.null(values) && is.null(n)) {
        return(NULL)
    }
    if ((!is.numeric(x) && !is.character(x)) || !is.null(dim(x))) {
        return(NULL)
    }

    observed <- unique(x[!is.na(x)])
    if (is.character(observed)) {
        observed <- setdiff(observed, c("-", "dc", "?"))
    }
    observed <- admisc::asNumeric(observed)
    if (any(!is.finite(observed) | observed != trunc(observed))) {
        return(NULL)
    }
    if (is.null(values) && !is.null(n)) {
        values <- seq_len(n) - 1L
    }
    values <- c(values, observed[observed >= 0])
    if (inherits(x, "declared")) {
        labels <- attr(x, "labels", exact = TRUE)
        values <- c(values, labels[is.finite(labels) & labels >= 0])
    }
    if (!any(values > 1)) {
        return(NULL)
    }
    return(sort(unique(values)))
}


`sparseLevels` <- function(levels) {
    levels[vapply(levels, function(x) {
        length(x) > 0 && any(x != seq_along(x) - 1L)
    }, logical(1))]
}


`recodeCondition` <- function(x, levels, restore = FALSE) {
    codes <- seq_along(levels) - 1L
    positions <- match(suppressWarnings(as.numeric(x)), if (restore) codes else levels)
    matched <- !is.na(positions)
    replacement <- if (restore) levels else codes
    if (restore && is.character(x)) {
        replacement <- sprintf("%.0f", replacement)
    }
    x[matched] <- replacement[positions[matched]]
    if (!restore) {
        attr(x, "QCA.levels") <- attr(x, "QCA.noflevels") <- NULL
        if (inherits(x, "declared")) {
            labels <- attr(x, "labels", exact = TRUE)
            positions <- match(labels, levels)
            labels[!is.na(positions)] <- codes[na.omit(positions)]
            attr(x, "labels") <- labels
        }
    }
    return(x)
}


`recodeLevelExpressions` <- function(x, levels, restore = FALSE) {
    if (!length(levels) || !length(x)) {
        return(x)
    }
    # Match each complete literal so A[2] never replaces the suffix of BA[2].
    matches <- gregexpr(
        "[^+*~(),;<>=\\[\\]{}[:space:]-][^+*~(),;<>=\\[\\]{}]*(?:\\[[^\\]]+\\]|\\{[^}]+\\})",
        x, perl = TRUE
    )
    literals <- regmatches(x, matches)
    literals <- lapply(literals, function(terms) {
        nms <- trimws(sub("[\\[{].*$", "", terms, perl = TRUE))
        for (i in which(is.element(nms, names(levels)))) {
            term <- terms[i]
            opening <- regexpr("[\\[{]", term, perl = TRUE)[1]
            values <- levels[[nms[i]]]
            codes <- seq_along(values) - 1L
            original <- admisc::splitstr(substr(term, opening + 1L, nchar(term) - 1L))
            position <- match(suppressWarnings(as.numeric(original)), if (restore) codes else values)
            if (anyNA(position)) {
                admisc::stopError(paste0(
                    "Unknown category for ", nms[i], ": ",
                    paste(original[is.na(position)], collapse = ", "), "."
                ))
            }
            replacement <- if (restore) values[position] else codes[position]
            terms[i] <- paste0(
                substr(term, 1L, opening), paste(sprintf("%.0f", replacement), collapse = ","),
                substr(term, nchar(term), nchar(term))
            )
        }
        return(terms)
    })
    regmatches(x, matches) <- literals
    return(x)
}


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
