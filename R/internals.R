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


`pof_binary` <- function(x, relation, info) {
    # Only explicit products of unambiguous column names can be read
    # directly. Let admisc handle labels, compact notation and diagnostics.
    if (
        !length(x) || (length(x) == 2L && (is.na(relation) || grepl("[*+]", x[2L]))) ||
        any(grepl("^[*+]|[*+]$|[*+][*+]", x))
    ) {
        return(NULL)
    }
    terms <- strsplit(x[1L], "+", fixed = TRUE)[[1L]]
    factors <- strsplit(terms, "*", fixed = TRUE)
    tokens <- c(unlist(factors), x[-1L])
    columns <- sub("^~", "", tokens)
    snames <- names(info$data)
    index <- match(columns, snames)
    if (
        !length(terms) || anyNA(index) || anyDuplicated(snames) ||
        any(!grepl("^[A-Z][A-Za-z0-9_]*$", columns)) ||
        any(info$noflevels[index] != 2L) ||
        any(is.element(columns, unlist(info$categories, use.names = FALSE)))
    ) {
        return(NULL)
    }

    values <- ifelse(startsWith(tokens, "~"), "0", "1")
    outmtrx <- NA
    if (length(x) == 2L) {
        last <- length(index)
        if (is.element(index[last], index[-last])) {
            return(NULL)
        }
        outmtrx <- matrix(values[last], dimnames = list(x[2L], columns[last]))
        index <- index[-last]
        values <- values[-last]
    }

    used <- sort.int(unique(index))
    cells <- cbind(rep(seq_along(terms), lengths(factors)), match(index, used))
    if (anyDuplicated(cells, MARGIN = 1L)) {
        return(NULL)
    }
    condmtrx <- matrix(
        "-1", nrow = length(terms), ncol = length(used),
        dimnames = list(terms, snames[used])
    )
    condmtrx[cells] <- values
    return(list(
        condmtrx = condmtrx, outmtrx = outmtrx, expression = x[1L],
        oexpr = x[1L], relation = relation, multivalue = FALSE
    ))
}


`pof_evaluate` <- function(expression, translated, data, separate = TRUE) {
    # The parser has already identified the terms and their columns.
    # Keep compound category selections and grouped negations in admisc.
    conditions <- colnames(translated)
    if (
        (separate || nrow(translated) == 1L) &&
        all(grepl("^[A-Z][A-Za-z0-9_.]*$", conditions)) &&
        all(is.element(conditions, names(data))) &&
        !grepl("1-|[()]", expression) &&
        all(is.element(translated, c("-1", "0", "1")))
    ) {
        primes <- matrix(
            as.integer(translated) + 1L, nrow = nrow(translated),
            dimnames = dimnames(translated)
        )
        literals <- pof_literals(data[conditions], rep(2L, length(conditions)))
        if (!is.null(literals) && all(rowSums(primes) > 0L)) {
            scores <- pof_terms(primes, literals, rownames(data))
            if (ncol(scores) == 1L) {
                return(scores[[1L]])
            }
            return(scores)
        }
    }
    return(admisc::compute(expression, data = data, separate = separate))
}


`pof_literals` <- function(data, noflevels) {
    if (
        anyNA(data) || any(noflevels > 20L) ||
        !all(vapply(data, is.numeric, logical(1)))
    ) {
        return(NULL)
    }

    literals <- vector("list", length(data))
    for (j in seq_along(data)) {
        x <- as.numeric(data[[j]])
        if (noflevels[j] == 2L && all(x == 0 | x == 1)) {
            literals[[j]] <- list(1 - x, x)
        }
        else if (any(abs(x - round(x)) >= .Machine$double.eps^0.5)) {
            if (any(x < 0 | x > 1) || noflevels[j] > 2L) {
                return(NULL)
            }
            literals[[j]] <- list(1 - x, x)
        }
        else {
            # A temporal don't-care belongs to neither crisp category.
            literals[[j]] <- lapply(seq_len(noflevels[j]) - 1L, function(level) {
                as.numeric(x == level)
            })
        }
    }
    return(literals)
}


`pof_terms` <- function(primes, literals, cases) {
    # Implicants use zero for an omitted condition and level + 1 otherwise.
    scores <- lapply(seq_len(nrow(primes)), function(i) {
        term <- primes[i, ]
        columns <- which(term > 0L)
        values <- lapply(columns, function(j) literals[[j]][[term[j]]])
        do.call(pmin, values)
    })
    return(structure(
        scores, names = rownames(primes), row.names = cases, class = "data.frame"
    ))
}


`pof_solution_list` <- function(result.list, options, categories, x) {
    solution.list <- options$solution.list
    setms <- options$setms
    outcome <- options$outcome
    relation <- options$relation
    necessity <- nec(relation)
    if (necessity) {
        measures <- c("inclN", "RoN", "covN")
    }
    else {
        measures <- c("inclS", "PRI", "covS")
    }
    individual <- vector("list", length(solution.list))

    numeric.sets <- all(vapply(setms, function(z) {
        is.numeric(z) || is.logical(z)
    }, logical(1)))
    if (numeric.sets) {
        columns <- seq_along(setms)
        names(columns) <- names(setms)
        values <- lapply(setms, as.vector)
    }

    for (i in seq_along(solution.list)) {
        terms <- solution.list[[i]]
        temp <- setms[, terms, drop = FALSE]
        if (numeric.sets) {
            # Reuse the term memberships and replace the union of all
            # primes in the last column with the union for this model.
            scores <- x[, c(columns[terms], ncol(x)), drop = FALSE]
            scores[, ncol(scores)] <- do.call(pmax, unname(values[terms]))
        }
        else {
            scores <- pof_matrix(temp)
        }

        fit <- .Call("C_pof", scores, outcome, necessity, PACKAGE = "QCA")
        fit[fit < 0.0001] <- 0

        rows <- seq_len(ncol(temp))
        last <- nrow(fit)
        incl.cov <- list(fit[rows, 1L], fit[rows, 2L], fit[rows, 3L])
        sol.incl.cov <- list(fit[last, 1L], fit[last, 2L], fit[last, 3L])
        names(incl.cov) <- names(sol.incl.cov) <- measures
        if (!necessity) {
            incl.cov$covU <- fit[rows, 4L]
            if (length(rows) == 1L) {
                incl.cov$covU <- NA_real_
            }
        }

        individual[[i]] <- list(
            incl.cov = structure(
                incl.cov, row.names = names(temp), class = "data.frame"
            ),
            sol.incl.cov = structure(
                sol.incl.cov, row.names = "expression", class = "data.frame"
            ),
            pims = as.data.frame(temp)
        )
    }

    return(structure(list(
        overall = result.list,
        individual = individual,
        essential = options$essential,
        pims = as.data.frame(setms),
        relation = relation,
        categories = categories,
        options = options
    ), class = "QCA_pof"))
}
