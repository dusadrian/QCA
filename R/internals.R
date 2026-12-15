`removeRedundants` <- function(
    implicants, noflevels
) {
    .Call(
        "C_removeRedundants",
        implicants,
        noflevels - 1,
        rev(c(1, cumprod(rev(noflevels))))[-1], # mbase
        PACKAGE = "QCA"
    )
}

`replaceCategories` <- function(x, categories = NULL) {

    mv <- any(grepl("\\[|\\{", x)) && all(grepl("\\]|\\}", x))
    target <- replacement <- c()
    nms <- names(categories)

    for (i in seq(length(categories))) {
        if (mv) {
            values <- attr(categories[[i]], "QCA.levels", exact = TRUE)
            if (is.null(values)) {
                values <- seq_along(categories[[i]]) - 1L
            }
            values <- sprintf("%.0f", values)
            target <- c(target, paste0(nms[i], "[", values, "]"))
        }
        else {
            target <- c(target, paste0("~", nms[i]), nms[i])
        }

        replacement <- c(replacement, categories[[i]])
    }

    names(replacement) <- target

    for (i in seq(length(x))) {
        x[i] <- admisc::replaceText(
            x[i],
            replacement = replacement,
            target = target
        )
    }

    return(x)
}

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

`resolveConditionNames` <- function(expr, nms, envir) {
    # Preserve QCA ranges while leaving ordinary R subscripts such as names(d)[1:4] alone.
    preserveRanges <- function(x) {
        if (
            is.call(x) && identical(x[[1L]], quote(`:`)) &&
            is.symbol(x[[2L]]) && is.symbol(x[[3L]])
        ) {
            return(paste(as.character(x[[2L]]), as.character(x[[3L]]), sep = ":"))
        }
        if (is.call(x) && identical(x[[1L]], quote(c))) {
            args <- as.list(x)
            args[-1L] <- lapply(args[-1L], preserveRanges)
            return(as.call(args))
        }
        return(x)
    }

    conditions <- admisc::recreate(
        preserveRanges(expr), nms, mode = "columns", envir = envir
    )
    if (all(is.element(conditions, nms))) {
        return(unname(conditions))
    }
    if (!any(grepl(":", conditions, fixed = TRUE))) {
        return(admisc::splitstr(conditions))
    }

    if (length(conditions) != 1L || grepl("[,;]", conditions)) {
        admisc::stopError("Only one sequence of conditions allowed.")
    }
    ends <- trimws(strsplit(conditions, ":", fixed = TRUE)[[1L]])
    positions <- match(ends, nms)
    if (length(positions) != 2L || anyNA(positions)) {
        admisc::stopError("Conditions not found in the data.")
    }
    return(nms[seq(positions[1L], positions[2L])])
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

`pof_matrix` <- function(setms) {
    # Each column already contains memberships. The final column is their union.
    if (all(vapply(setms, function(x) is.numeric(x) || is.logical(x), logical(1)))) {
        union <- do.call(pmax, unname(lapply(setms, as.vector)))
        return(cbind(as.matrix(setms), union))
    }
    return(as.matrix(cbind(setms, fuzzyor(setms))))
}

`pof_fit` <- function(
    x, options, categories, addexpression = FALSE, ic1 = 0.75, ic0 = 0.5
) {
    setms <- options$setms
    relation <- options$relation
    incl.cov <- pof_measures(x, options$outcome, relation, options$inf.test, ic1, ic0)
    result <- list(incl.cov = pof_term_rows(incl.cov, setms, relation, addexpression))

    if (is.element("show.cases", names(options)) && options$show.cases) {
        result$incl.cov <- cbind(result$incl.cov, cases = options$cases, stringsAsFactors = FALSE)
    }

    if (is.element("minimize", names(options))) {
        result$pims <- as.data.frame(setms)
        result$sol.incl.cov <- incl.cov[nrow(incl.cov), 1:3]
    }

    if (is.element("solution.list", names(options))) {
        return(pof_solution_list(result, options, categories, x))
    }

    result$categories <- categories
    result$options <- options
    return(structure(result, class = "QCA_pof"))
}

`pof_groups` <- function(by, data, n) {
    if (!is.null(data) && is.character(by) && length(by) == 1L) {
        if (!is.element(by, colnames(data))) {
            admisc::stopError("Unknown grouping column: ", by)
        }
        by <- as.data.frame(data)[[by]]
    }
    if (!is.atomic(by) || !is.null(dim(by)) || length(by) != n || !n) {
        admisc::stopError("Supply one group identifier per observation.")
    }
    if (anyNA(by)) {
        admisc::stopError("Missing group identifiers are not allowed.")
    }
    return(by)
}

`pof_measures` <- function(x, outcome, relation, inf.test, ic1, ic0) {
    incl.cov <- .Call("C_pof", x, outcome, nec(relation), PACKAGE = "QCA")
    incl.cov[incl.cov < 0 & incl.cov > -.Machine$double.eps^0.5] <- 0
    incl.cov <- as.data.frame(incl.cov)
    if (nec(relation)) {
        colnames(incl.cov) <- c("inclN", "RoN", "covN", "covU")
    }
    else {
        colnames(incl.cov) <- c("inclS", "PRI", "covS", "covU")
    }
    if (identical(inf.test[1], "binom")) {
        incl.cov <- pof_binom_test(incl.cov, x, outcome, relation, inf.test, ic1, ic0)
    }
    return(incl.cov)
}

`pof_term_rows` <- function(fit, setms, relation, addexpression) {
    if (nec(relation)) {
        fit$covU <- NULL
    }
    else {
        fit$covU[nrow(fit)] <- NA_real_
        if (ncol(setms) == 1) {
            fit$covU[1] <- NA_real_
        }
    }
    if (addexpression) {
        rownames(fit) <- c(colnames(setms), "expression")
    }
    else {
        fit <- fit[seq_len(ncol(setms)), , drop = FALSE]
        rownames(fit) <- colnames(setms)
    }
    return(fit)
}

`pof_extract` <- function(x, snames = "", data = NULL, info = NULL, ...) {
    if (grepl("<=>|<->", x)) {
        admisc::stopError(
            "Incorrect expression: relation can be either necessity or sufficiency.",
            ... = ...
        )
    }

    multivalue <- grepl("\\{|\\}|\\[|\\]", x)
    relation <- ifelse(
        grepl("=|-", x),
        ifelse(
            grepl("=>|->", x),
            "suf",
            ifelse(
                grepl("<=|<-", x),
                "nec",
                NA
            )
        ),
        NA
    )

    x <- gsub("<=|=>|<-|->", "@", gsub("[[:space:]]", "", x))
    x <- unlist(strsplit(x, split = "@"))
    xcopy <- x

    if (!multivalue) {
        if (!is.null(info) && length(x) <= 2L) {
            parsed <- pof_binary(x, relation, info)
            if (!is.null(parsed)) {
                return(parsed)
            }
        }

        x[1] <- mvSOP(x[1], snames = snames, data = data, .info = info)
        if (!is.na(x[2])) {
            x[2] <- mvSOP(x[2], snames = snames, data = data, .info = info)
        }
    }

    if (grepl("\\+|\\*", x[2])) {
        # Keep the original term names and outcome aligned with the translation.
        x <- rev(x)
        xcopy <- rev(xcopy)
        if (relation == "nec") {
            relation <- "suf"
        }
        else if (relation == "suf") {
            relation <- "nec"
        }
    }

    if (identical(snames, "") & !is.null(data)) {
        snames <- colnames(data)
    }

    if (identical(substring(x[1], 1, 2), "1-")) {
        x[1] <- invert(gsub("1-", "", x[1]), snames = snames)
    }

    if (identical(substring(x[2], 1, 2), "1-")) {
        x[2] <- invert(gsub("1-", "", x[2]), snames = snames)
    }

    outmtrx <- NA

    if (length(x) > 1) {
        outmtrx <- validateNames(x[2], snames = snames, data = data, .info = info)
    }

    if (!identical(outmtrx, NA)) {
        if (!multivalue) {
            rownames(outmtrx) <- xcopy[2]
        }

        if (!is.null(data)) {
            data <- data[, -which(is.element(colnames(data), colnames(outmtrx))), drop = FALSE]
            info <- NULL
        }
    }

    condmtrx <- validateNames(x[1], snames = snames, data = data, .info = info)
    if (!multivalue & is.data.frame(condmtrx)) {
        rownames(condmtrx) <- admisc::trimstr(unlist(strsplit(xcopy[1], split = "\\+")))
    }

    return(
        list(
            condmtrx = condmtrx,
            outmtrx = outmtrx,
            expression = x[1],
            oexpr = xcopy[1],
            relation = relation,
            multivalue = multivalue
        )
    )
}

`pof_binom_test` <- function(incl.cov, x, outcome, relation, inf.test, ic1, ic0) {
    if (length(inf.test) > 1) {
        alpha <- as.numeric(inf.test[2]) # already checked if a number between 0 and 1
    }
    else {
        alpha <- 0.05
    }

    if (nec(relation)) {
        nofcases <- rep(sum(outcome), ncol(x))
    }
    else {
        nofcases <- colSums(x)
    }

    success <- as.vector(round(nofcases * incl.cov[, which(grepl("incl", colnames(incl.cov)))[1]]))

    incl.cov$pval0 <- incl.cov$pval1 <- NA_real_

    for (i in which(nofcases > 0)) {
        incl.cov[i, "pval1"] <- binom.test(success[i], nofcases[i], p = ic1, alternative = "greater")$p.value
        incl.cov[i, "pval0"] <- binom.test(success[i], nofcases[i], p = ic0, alternative = "greater")$p.value
    }

    return(incl.cov)
}

`restoreSolutionLevels` <- function(output, levels) {
    restore <- function(x) recodeLevelExpressions(x, levels, restore = TRUE)
    restoreChart <- function(x) {
        rownames(x) <- restore(rownames(x))
        primes <- attr(x, "PI", exact = TRUE)
        if (!is.null(primes)) {
            rownames(primes) <- restore(rownames(primes))
            attr(x, "PI") <- primes
        }
        return(x)
    }
    restoreRows <- function(x) {
        for (condition in intersect(colnames(x), names(levels))) {
            x[, condition] <- recodeCondition(x[, condition], levels[[condition]], restore = TRUE)
        }
        return(x)
    }

    output$initials <- restore(output$initials)
    output$solution <- lapply(output$solution, restore)
    output$essential <- restore(output$essential)
    rownames(output$primes) <- restore(rownames(output$primes))
    output$PIchart <- restoreChart(output$PIchart)

    if (length(output$SA)) {
        output$SA <- lapply(output$SA, restoreRows)
    }
    for (i in seq_along(output$i.sol)) {
        branch <- output$i.sol[[i]]
        branch$solution <- lapply(branch$solution, restore)
        branch$essential <- restore(branch$essential)
        branch$c.sol <- restore(branch$c.sol)
        branch$p.sol <- restore(branch$p.sol)
        rownames(branch$primes) <- restore(rownames(branch$primes))
        branch$PIchart <- restoreChart(branch$PIchart)
        branch$EC <- restoreRows(branch$EC)
        branch$DC <- restoreRows(branch$DC)
        output$i.sol[[i]] <- branch
    }
    return(output)
}
