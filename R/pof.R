`pof` <- function(
    setms = NULL, outcome = NULL, data = NULL, relation = "necessity",
    use.labels = FALSE, inf.test = "", incl.cut = c(0.75, 0.5), add = NULL, ..., by = NULL
) {

    # Objective: detect if an input (setms or outcome) was negated using 1 -
    # and present its name with a tilde in front in the output

    # this is an usually easy task via funargs, for instance if an outcome named "Y"
    # was negated, then funargs would show:
    # $outcome
    # [1] "1 - Y"

    # however, if the function pof() is called via do.call(), this is no longer the case
    # and funargs shows:
    # $outcome
    # [1] "c(0.47,0.7,0.03,0.03,0.03,0.27,0.15,0.44,0.47,0.36,"
    # [2] "0.6, 0.38)"

    ## Below an attempt to detect A -> B that is inverted into B <- A by the parser
    ## srcref is an attribute returned by the parser *only* from sourced files
    ## still to figure out how to deal with multiple expressions: c("A -> B", "A*B -> C")
    ## etc.
    # setms <- substitute(setms)
    # srcref <- as.character(attr(sys.call(), "srcref"))
    # if (length(srcref) > 0) {
    #     srcref <- unlist(strsplit(srcref, split = "pof\\("))[2]
    #     srcref <- unlist(strsplit(srcref, split = ","))[1]
    #     srcref <- gsub(paste0("\"|\'|[[:space:]|)|", "\u00a0", "]"), "", srcref)
    # }
    ## Then srcref should be passed to recreate() via the three dots ...

    if (is.null(data)) {
        syscalls <- as.character(sys.calls())
        usingwith <- "admisc::using\\(|using\\(|with\\("
        if (any(usingdata <- grepl(usingwith, syscalls))) {
            dataname <- unlist(strsplit(gsub(usingwith, "", syscalls), split = ","))[1]
            data <- eval.parent(parse(text = dataname, n = 1))
        }
    }

    outcome <- admisc::recreate(substitute(outcome), snames = names(data))
    setms <- admisc::recreate(substitute(setms), snames = names(data))

    if (methods::is(setms, "admisc_deMorgan")) {
        setms <- unlist(setms, use.names = FALSE)
    }

    # Resolve the built-in name only when the caller has no binding for it.
    builtin.inclH <- identical(substitute(add), quote(inclH)) &&
                     !exists("inclH", envir = parent.frame(), inherits = TRUE)
    if (builtin.inclH) {
        add <- list(inclH = inclH)
    }

    if (is.null(setms) & !is.null(data)) {
        if (is.null(by) && !builtin.inclH) {
            return(pofind(data = data, outcome = outcome, relation = relation,
                use.labels = use.labels, ... = ...))
        }
        return(pofind(
            data = data,
            outcome = outcome,
            relation = relation,
            use.labels = use.labels,
            by = by,
            inf.test = inf.test, incl.cut = incl.cut, add = add,
            ... = ...
        ))
    }

    if (inherits(outcome, "declared")) {
        attributes(outcome) <- NULL
    }

    funargs <- lapply(
        lapply(match.call(), deparse)[-1],
        function(x) gsub(paste0("'|\"|[[:space:]|", "\u00a0", "]"), "", x)
    )

    dots <- list(...)
    level.values <- dots$level.values
    dots$level.values <- NULL

    if (isTRUE(dots$categorical)) { # backwards compatibility
        use.labels <- TRUE
        dots$categorical <- NULL
    }

    # because of the objective above, otherwise when doing
    # tilde1st(funargs$outcome) it would throw a warning
    funargs$outcome <- paste(funargs$outcome, collapse = "")

    if (is.null(setms)) {
        admisc::stopError(
            "The argument <setms> is missing.", ... = ...
        )
    }

    if (!(nec(relation) | suf(relation))) {
        admisc::stopError(
            "The relation should be either \"necessity\" or \"sufficiency\".",
            ... = ...
        )
    }

    # making sure the defaults are there
    ic1 <- 0.75
    ic0 <- 0.5

    if (is.character(incl.cut) & length(incl.cut) == 1) {
        incl.cut <- admisc::splitstr(incl.cut)
    }

    ic1 <- incl.cut[1]
    if (length(incl.cut) > 1) {
        ic0 <- incl.cut[2]
    }
    ###
    ### ### backwards compatibility
    ###
        neg.out <- isTRUE(dots$neg.out)

        if (is.element("incl.cut1", names(dots)) & identical(ic1, 0.75)) {
            ic1 <- dots$incl.cut1
        }

        if (is.element("incl.cut0", names(dots)) & identical(ic0, 0.5)) {
            ic0 <- dots$incl.cut0
        }
    ###
    ### ### backwards compatibility
    ###

    complete <- FALSE
    if (is.element("complete", names(dots))) {
        if (is.logical(dots$complete)) {
            complete <- dots$complete
        }
    }

    if (!is.null(by) && !is.null(data)) {
        groups <- pof_groups(by, data, nrow(data))
    }

    if (is.null(level.values) && !is.null(data) && is.character(setms) &&
        any(grepl(mvregexp, c(setms, if (is.character(outcome)) outcome)))) {
        data <- as.data.frame(data)
        level.values <- sparseLevels(lapply(data, conditionLevels))
        setms <- recodeLevelExpressions(setms, level.values)
        if (is.character(outcome)) {
            outcome <- recodeLevelExpressions(outcome, level.values)
        }
        for (condition in names(level.values)) {
            data[[condition]] <- recodeCondition(data[[condition]], level.values[[condition]])
        }
    }

    # getInfo() can interpret a missing crisp value as a temporal category.
    # Translate the observed levels first and keep the original missing positions.
    missing.values <- NULL
    if (!is.null(data) && anyNA(data)) {
        data <- as.data.frame(data)
        missing.values <- is.na(data)
        for (column in which(colSums(missing.values) > 0)) {
            missing.rows <- missing.values[, column]
            if (!all(missing.rows)) {
                data[[column]][missing.rows] <- data[[column]][which(!missing.rows)[1]]
            }
            else if (is.numeric(data[[column]])) {
                data[[column]][] <- 0
            }
        }
    }
    source.columns <- character()

    odata <- data
    infodata <- NULL
    categories <- list()

    if (is.element("categories", names(dots))) {
        categories <- dots$categories
        dots$categories <- NULL
    }

    if (!is.null(data)) {
        if (is.element("data.frame", class(data)) | is.matrix(data)) {
            # just in case it was a tibble, produced by package haven
            data <- as.data.frame(data)
        }

        infodata <- admisc::getInfo(data)
        categories <- infodata$categories
        for (condition in intersect(names(categories), names(level.values))) {
            attr(categories[[condition]], "QCA.levels") <- level.values[[condition]]
        }

        data <- infodata$data

        if (is.element("minimize", names(dots))) {
            # the outcome is surely arranged in the last column
            if (is.element("use.letters", names(dots))) {
                if (dots$use.letters) {
                    colnames(data)[seq(1, ncol(data) - 1)] <- LETTERS[seq(1, ncol(data) - 1)]
                }
            }
        }
    }

    conditions <- outcomename <- ""
    condnegated <- outnegated <- FALSE

    checkoutcome <- TRUE
    addexpression <- FALSE

    if (is.element("character", class(setms))) {
        # a character setms does not throw an evaluation error
        # it is not a formula, and not an R object

        if (is.null(data)) {
            admisc::stopError(
                "The data argument is missing, with no default.", ... = ...
            )
        }

        if (length(setms) > 1) {
            admisc::stopError(
                "Only one expression allowed.", ... = ...
            )
        }

        toverify <- pof_extract(setms, data = odata, ... = ...)

        if (!is.na(toverify$relation)) {
            relation <- toverify$relation
        }

        conditions <- colnames(toverify$condmtrx)
        source.columns <- conditions
        if (identical(toverify$outmtrx, NA)) {

            if (missing(outcome)) {
                admisc::stopError(
                    "Expression without outcome.", ... = ...
                )
                # outcome <- "Y" # a generic name in case nothing else is found
            }

            temp <- subset(
                data,
                select = which(
                    is.element(
                        colnames(data),
                        conditions
                    )
                )
            )

            verify.qca(temp)

            # return(list(expression = toverify$expression, data = temp))
            setms <- admisc::compute(
                toverify$expression,
                data = temp,
                separate = TRUE
            )

            if (!toverify$multivalue & is.data.frame(setms)) {
                colnames(setms) <- admisc::trimstr(
                    unlist(strsplit(toverify$oexpr, split = "\\+"))
                )
            }

            # data <- data[, which(is.element(colnames(data), conditions)), drop = FALSE]
            funargs$setms <- toverify$expression

        }
        else {

            # here, the outcome was already verified by function extract()
            # that is part of the data
            outcomename <- colnames(toverify$outmtrx)
            source.columns <- union(source.columns, outcomename)

            temp <- subset(
                data,
                select = which(
                    is.element(
                        colnames(data),
                        c(conditions, outcomename)
                    )
                )
            )

            verify.qca(temp)

            # return(list(expression = toverify$expression, data = data[, -which(colnames(data) == outcomename)]))
            expression <- toverify$expression
            setms <- admisc::compute(expression, data = temp, separate = TRUE)

            if (!toverify$multivalue & is.data.frame(setms)) {
                colnames(setms) <- admisc::trimstr(
                    unlist(strsplit(toverify$oexpr, split = "\\+"))
                )
            }

            funargs$setms <- paste(
                paste(
                    unlist(toverify$expression),
                    collapse = "+"
                ),
                ifelse(
                    toverify$relation == "suf",
                    "->",
                    "<-"
                ),
                rownames(toverify$outmtrx)
            )

            # outcome <- as.numeric(is.element(data[, colnames(toverify$outcome)[1]], admisc::splitstr(toverify$outcome[1, 1])))

            expression <- rownames(toverify$outmtrx)[1]  # [1] is redundant of course, but just in case
            outcome <- admisc::compute(expression, data = temp)

            checkoutcome <- FALSE

        }


        if (is.vector(setms)) {
            setms <- data.frame(setms)
            colnames(setms) <- toverify$oexpr
        }

        rownames(setms) <- rownames(data)

        if (!is.element("minimize", names(dots)) & ncol(setms) > 1) {
            addexpression <- TRUE
        }
    }

    if (is.element("QCA_fuzzy", class(setms))) {
        # conditions <- attr(setms, "name")
        conditions <- "expression"
        setms <- data.frame(X = as.vector(setms))
        colnames(setms) <- conditions
    }


    if (checkoutcome) {
        if (missing(outcome)) {
            admisc::stopError(
                "Outcome is missing, with no default.", ... = ...
            )
        }

        if (is.element("character", class(outcome))) {

            if (grepl("\\+|\\*", outcome)) {
                outcomename <- outcome
            }
            else {
                if (grepl("^1[[:space:]]*-", outcome)) {
                    outnegated <- TRUE
                    outcome <- sub("^1[[:space:]]*-[[:space:]]*", "", outcome)
                }
                if (admisc::tilde1st(outcome)) {
                    outnegated <- !outnegated
                    outcome <- admisc::notilde(outcome)
                }

                if (grepl("\\{", outcome)) {
                    outcomename <- admisc::curlyBrackets(outcome, outside = TRUE)
                }
                else {
                    outcomename <- admisc::squareBrackets(outcome, outside = TRUE)
                }
            }

            if (is.null(data)) {
                admisc::stopError(
                    "The data argument is missing, with no default.", ... = ...
                )
            }

            if (!is.element(outcomename, colnames(data))) {
                admisc::stopError(
                    "Outcome not found in the data.", ... = ...
                )
            }

            source.columns <- union(source.columns, outcomename)
            verify.qca(
                data[, which(colnames(data) == outcomename), drop = FALSE]
            )

            if (grepl("\\+|\\*", outcome)) {
                outcome <- data[[outcomename]]
            }
            else {
                outcome <- admisc::compute(outcome, data = data)
            }

            if (outnegated) {
                outcome <- 1 - outcome
            }

        }
        else if (is.vector(outcome)) {

            # Something like do.call("pof", list(1 - c(1,0,0,1,0), c(0,1,1,1,0)))
            # would NOT detect the negation of setms, which is OK
            # suppose we would have
            # ll <- list(1 - c(1,0,0,1,0), c(0,1,1,1,0))
            # do.call("pof", ll)
            # here, too, setms is negated and it would not be detected, hence OK
            # who uses a list instead of objects of conditions from a dataset, gets this

            if (admisc::tilde1st(gsub("1-", "", funargs$outcome))) {
                outnegated <- !outnegated
            }

            if (identical(substr(funargs$outcome, 1, 2), "1-")) {
                outnegated <- !outnegated
            }

            outcomename <- admisc::notilde(gsub("1-", "", funargs$outcome))

            if (identical(substr(outcomename, 1, 2), "c(")) {
                outcomename <- "Y"
            }
        }
    }


    if (is.vector(outcome)) {
        if (!is.numeric(outcome) & admisc::possibleNumeric(outcome)) {
            outcome <- admisc::asNumeric(outcome)
        }
        # if (identical(outcomename, "")) {
        # outcomename <- "Y"

        if (!is.numeric(outcome) || !all(is.na(outcome))) {
            verify.qca(outcome)
        }

        # if (!inherits(tc <- tryCatch(getName(funargs$outcome), error = function(e) e), "error")) {
        #     outcomename <- tc
        # }
        # }
    }
    else {
        admisc::stopError(
            paste(
                "The outcome should be either a column name in a dataset",
                "       or a vector of set membership values.",
                sep = "\n"
            ),
            ... = ...
        )
    }

    if (identical(substr(funargs$setms, 1, 2), "1-")) {
        condnegated <- !condnegated
    }

    if (inherits(setms, "declared")) {
        attributes(setms) <- NULL
    }

    if (is.vector(setms)) {
        setms <- data.frame(setms)

        conditions <- admisc::notilde(gsub("1-", "", funargs$setms))

        if (grepl("[$]", conditions)) {
            conditions <- tail(unlist(strsplit(conditions, split = "[$]")), 1)
        }
        else if (identical(substr(conditions, 1, 2), "c(")) {
            conditions <- "X"
        }

        colnames(setms) <- conditions
    }

    if (is.element("data.frame", class(setms))) {
        for (i in seq(ncol(setms))) {
            if (!is.numeric(setms[, i]) & admisc::possibleNumeric(setms[, i])) {
                setms[, i] <- admisc::asNumeric(setms[, i])
            }
        }

        # A numeric column with no observed memberships supplies no evidence.
        unknown <- vapply(setms, function(x) is.numeric(x) && all(is.na(x)), logical(1))
        if (!all(unknown)) {
            verify.qca(setms[, !unknown, drop = FALSE])
        }

        colnames(setms) <- gsub("[[:space:]]", "", colnames(setms))

        if (identical(conditions, "")) {
            conditions <- all.vars(parse(text = paste(colnames(setms), collapse = "+")))
        }

        if (condnegated) {
            conditions <- all.vars(parse(text = paste(conditions, collapse = "+")))

            # this is necessary when if the setms is a pims or coms component and it should be negated
            # in which case we need the set names, something like:
            # pof(1 - cCVF$pims, PROTEST, relation = "sufficiency")

            # assuming that setms is a pims or coms component, they should have a "conditions" attribute
            if (any(grepl("\\$coms|\\$pims", funargs$setms))) {
                toverify <- unlist(strsplit(admisc::notilde(gsub("1-", "", funargs$setms)), split = "\\$"))[1]
                if (grepl("pims", funargs$setms)) { # minimize()
                    tt <- eval.parent(
                        parse(text = sprintf("%s$tt", toverify)),
                        n = 1
                    )
                    if (tt$options$use.letters) {
                        conditions <- LETTERS[seq(length(conditions))]
                    }
                    else {
                        conditions <- tt$options$conditions
                    }
                }
                else {
                    conditions <- eval.parent(
                        parse(text = sprintf("%s$options$conditions", toverify)),
                        n = 1
                    )
                }
            }

            # in the meantime, conditions might have changed
            if (identical(conditions, "")) {
                colnames(setms) <- paste("~", colnames(setms), sep = "")
            }
            else {
                # return(list(input = colnames(setms), snames = conditions))
                colnames(setms) <- gsub("[[:space:]]", "", admisc::invert(colnames(setms), snames = conditions))
            }
        }
    }
    else {
        admisc::stopError(
            "The argument <setms> is not standard.", ... = ...
        )
    }

    if (!is.null(by) && length(outcome) != nrow(setms)) {
        admisc::stopError("Set and outcome memberships must refer to the same observations.")
    }
    memberships <- cbind(setms, outcome)
    if (any(memberships < 0 | memberships > 1, na.rm = TRUE)) {
        admisc::stopError(
            "Set membership scores should be numbers between 0 and 1.",
            ... = ...
        )
    }

    notmiss <- stats::complete.cases(memberships)
    if (!is.null(missing.values)) {
        if (length(source.columns)) {
            notmiss <- notmiss & rowSums(missing.values[, source.columns, drop = FALSE]) == 0
        }
        data[missing.values] <- NA
    }

    if (!is.null(by)) {
        if (is.null(odata)) {
            groups <- pof_groups(by, NULL, nrow(memberships))
        }
        group.names <- unique(groups)
        if (length(groups) != nrow(memberships)) {
            admisc::stopError("Supply one group identifier per observation.")
        }
        group.rows <- split(seq_len(sum(notmiss)),
            factor(match(groups[notmiss], group.names), levels = seq_along(group.names)))
    }

    outcome <- outcome[notmiss]
    setms <- setms[notmiss, , drop = FALSE]

    if (neg.out) {
        outcome <- admisc::getLevels(outcome) - outcome - 1
    }

    if (length(level.values)) {
        colnames(setms) <- recodeLevelExpressions(colnames(setms), level.values, restore = TRUE)
        if (length(dots$solution.list)) {
            dots$solution.list <- lapply(
                dots$solution.list, recodeLevelExpressions, levels = level.values, restore = TRUE
            )
            dots$essential <- recodeLevelExpressions(dots$essential, level.values, restore = TRUE)
        }
    }

    result.list <- list()
    x <- as.matrix(cbind(setms, fuzzyor(setms)))

    if (is.character(inf.test) & length(inf.test) == 1) {
        inf.test <- admisc::splitstr(inf.test)
    }

    if (!identical(inf.test, "")) {
        if (!is.null(by)) {
            verify.inf.test(inf.test, cbind(setms, outcome))
        }
        else {
            if (missing(data)) {
                data <- cbind(setms, outcome)
                colnames(data) <- c(conditions, outcomename)
            }
            verify.inf.test(inf.test, data)
        }
    }

    incl.cov <- pof_measures(x, outcome, relation, inf.test, ic1, ic0)
    result.list$incl.cov <- pof_term_rows(incl.cov, setms, relation, addexpression)

    if (is.element("show.cases", names(dots))) {
        if (dots$show.cases) {
            result.list$incl.cov <- cbind(result.list$incl.cov, cases = dots$cases, stringsAsFactors = FALSE)
        }
    }


    if (is.element("minimize", names(dots))) {
        result.list$pims <- as.data.frame(setms)
        result.list$sol.incl.cov <- incl.cov[nrow(incl.cov), 1:3]
    }


    if (is.element("solution.list", names(dots))) {
        return(pof_solution_list(
            result.list = result.list,
            setms = setms,
            outcome = outcome,
            relation = relation,
            categories = categories,
            inf.test = inf.test,
            incl.cut = incl.cut,
            add = add,
            use.labels = use.labels,
            dots = dots,
            data = data
        ))
    }

    result.list$categories <- categories

    if (!is.null(add)) {
        added <- pof_add_functions(
            incl.cov = result.list$incl.cov,
            add = add,
            funargs_add = funargs$add,
            setms = setms,
            outcome = outcome,
            relation = relation,
            ... = ...
        )
        result.list$incl.cov <- added$incl.cov
        add <- added$add
    }

    result.list$options <- c(
        list(
            setms = setms,
            outcome = outcome,
            data = data,
            relation = relation,
            inf.test = inf.test,
            incl.cut = incl.cut,
            add = add,
            use.labels = use.labels
        ),
        dots)

    if (!is.null(by)) {
        grouped <- vector("list", length(group.rows))
        for (i in seq_along(group.rows)) {
            rows <- group.rows[[i]]
            gx <- x[rows, , drop = FALSE]
            gy <- outcome[rows]
            terms <- setms[rows, , drop = FALSE]
            fit <- pof_measures(gx, gy, relation, inf.test, ic1, ic0)
            fit <- pof_term_rows(fit, terms, relation, addexpression)
            if (!is.null(add)) {
                if (length(rows)) {
                    fit <- pof_add_functions(
                        fit, add, funargs$add, terms, gy, relation, ...
                    )$incl.cov
                }
                else {
                    fit[substr(names(add), 1, 5)] <- NA_real_
                }
            }
            support <- gx[, seq_len(nrow(fit)), drop = FALSE]
            grouped[[i]] <- data.frame(
                group = group.names[i], term = rownames(fit), n = length(rows),
                inX = unname(colSums(support > 0.5)), sumX = unname(colSums(support)),
                sumY = sum(gy), fit, row.names = NULL, check.names = FALSE
            )
        }
        result.list$grouped <- do.call(rbind, grouped)
        empty <- result.list$grouped$sumX == 0 | result.list$grouped$sumY == 0
        if (any(empty)) {
            warning(paste0(
                "Zero membership total in group(s): ",
                paste(unique(result.list$grouped$group[empty]), collapse = ", "),
                ". Fit ratios with a zero denominator are undefined."
            ), call. = FALSE)
        }
    }

    return(structure(result.list, class = "QCA_pof"))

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

`pof_extract` <- function(x, snames = "", data = NULL, ...) {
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
        x[1] <- mvSOP(x[1], snames = snames, data = data)
        if (!is.na(x[2])) {
            x[2] <- mvSOP(x[2], snames = snames, data = data)
        }
    }

    if (grepl("\\+|\\*", x[2])) {
        x <- rev(x)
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
        outmtrx <- validateNames(x[2], snames = snames, data = data)
    }

    if (!identical(outmtrx, NA)) {
        if (!multivalue) {
            rownames(outmtrx) <- xcopy[2]
        }

        if (!is.null(data)) {
            data <- data[, -which(is.element(colnames(data), colnames(outmtrx))), drop = FALSE]
        }
    }

    condmtrx <- validateNames(x[1], snames = snames, data = data)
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

`pof_solution_list` <- function(result.list, setms, outcome, relation, categories, inf.test, incl.cut, add, use.labels, dots, data) {
    solution.list <- dots$solution.list
    length.solution <- length(solution.list)
    individual <- vector("list", length = length.solution)

    for (i in seq(length.solution)) {
        individual[[i]] <- list()
        temp <- setms[, solution.list[[i]], drop = FALSE]

        incl.cov <- .Call("C_pof", as.matrix(cbind(temp, fuzzyor(temp))), outcome, nec(relation), PACKAGE = "QCA")
        incl.cov[incl.cov < 0.0001] <- 0
        incl.cov <- as.data.frame(incl.cov)

        rownames(incl.cov) <- c(colnames(temp), "expression")

        if (nec(relation)) {
            colnames(incl.cov) <- c("inclN", "RoN", "covN", "covU")
            incl.cov <- incl.cov[, -4]
        }
        else {
            colnames(incl.cov) <- c("inclS", "PRI", "covS", "covU")
            incl.cov[nrow(incl.cov), 4] <- NA
        }

        if (nrow(incl.cov) == 2 & suf(relation)) {
            incl.cov[1, 4] <- NA
        }

        individual[[i]]$incl.cov <- incl.cov[-nrow(incl.cov), ]
        individual[[i]]$sol.incl.cov <- incl.cov[nrow(incl.cov), 1:3]
        individual[[i]]$pims <- as.data.frame(temp)
    }

    return(structure(list(
        overall = result.list,
        individual = individual,
        essential = dots$essential,
        pims = as.data.frame(setms),
        relation = relation,
        categories = categories,
        options = c(
            list(
                setms = setms,
                outcome = outcome,
                data = data,
                relation = relation,
                inf.test = inf.test,
                incl.cut = incl.cut,
                add = add,
                use.labels = use.labels
            ),
            dots)
        ), class = "QCA_pof"))
}
