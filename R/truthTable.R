`truthTable` <- function(
    data, outcome = "", conditions = "", incl.cut = 1, n.cut = 1, pri.cut = 0,
    exclude = NULL, complete = FALSE, use.letters = FALSE, use.labels = FALSE,
    show.cases = FALSE, dcc = FALSE, sort.by = "", inf.test = "", ...
) {

    metacall <- match.call(expand.dots = TRUE)
    dots <- admisc::recreate(substitute(list(...)))

    back.args <- c("outcome", "conditions", "n.cut", "incl.cut", "complete",
                    "show.cases", "sort.by", "use.letters", "inf.test")
    check.args <- pmatch(names(dots), back.args)
    names(dots)[!is.na(check.args)] <- back.args[check.args[!is.na(check.args)]]

    ic0 <- 1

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

        if (is.element("incl.cut1", names(dots)) && identical(ic1, 1)) {
            ic1 <- dots$incl.cut1
            incl.cut[1] <- ic1
        }

        if (is.element("incl.cut0", names(dots)) && identical(ic0, 1)) {
            ic0 <- dots$incl.cut0
            incl.cut[2] <- ic0
        }

        if (isTRUE(dots$categorical)) { # backwards compatibility
            use.labels <- TRUE
            dots$categorical <- NULL
        }
    ###
    ### ### backwards compatibility
    ###

    initialcols <- colnames(data)
    outcome <- admisc::recreate(substitute(outcome), colnames(data))

    if (length(admisc::splitstr(outcome)) > 1) {
        admisc::stopError(
            "Only one outcome is allowed.",
            ... = ...
        )
    }

    # just in case it was a tibble, produced by any tidyverse package
    data <- as.data.frame(data)

    outcome.copy <- outcome
    initial.data <- data
    declared <- FALSE # just to initialise
    multivalue <- grepl(mvregexp, outcome)


    compound <- grepl("\\+|\\*", outcome)
    if (compound && is.element(outcome, names(data))) {
        # Older truth tables retained the computed expression with their input.
        data[[outcome]] <- NULL
        initial.data <- data
    }
    outcome.columns <- character()
    if (!identical(outcome, "")) {
        outcometest <- admisc::tryCatchWEM(
            translated <- admisc::translate(admisc::notilde(outcome), data = data)
        )
        if (!is.null(outcometest$error)) {
            if (
                grepl("does not match the set names", outcometest$error)
            ) {
                admisc::stopError(
                    "Incorrect outcome specification.",
                    ... = ...
                )
            }
            else if (
                grepl("multi-value data", outcometest$error)
            ) {
                admisc::stopError(
                    "Minimization should be Boolean but the outcome is multi-value.",
                    ... = ...
                )
            }
            else {
                admisc::stopError(
                    gsub("\\n", "", outcometest$error),
                    ... = ...
                )
            }
        }

        outcome.columns <- colnames(translated)[colSums(translated != "-1") > 0]
        if (!compound && multivalue) {
            if (any(grepl("\\{", outcome))) {
                outcome.value <- admisc::curlyBrackets(outcome)
                outcome <- admisc::curlyBrackets(outcome, outside = TRUE)
            }
            else {
                outcome.value <- admisc::squareBrackets(outcome)
                outcome <- admisc::squareBrackets(outcome, outside = TRUE)
            }

            outcometest <- data[, admisc::notilde(outcome)]
            declared <- inherits(outcometest, "declared")
            if (declared) {
                outcomelabels <- attr(outcometest, "labels", exact = TRUE)
            }

            data[, admisc::notilde(outcome)] <- is.element(
                data[, admisc::notilde(outcome)],
                admisc::splitstr(outcome.value)
            ) * 1
        }
        else if (!compound) {
            outcometest <- data[, admisc::notilde(outcome)]
            declared <- inherits(outcometest, "declared")
            if (declared) {
                outcomelabels <- attr(outcometest, "labels", exact = TRUE)
            }
            ### TODO: vezi ce se intampla cand are tilde, deci ceea ce se explica este absenta si atunci labels pentru valoarea 0 trebuie sa ajunga in categories
        }
    }



    conditions <- admisc::recreate(substitute(conditions), colnames(data))

    if (identical(conditions, "")) {
        conditions <- setdiff(colnames(data), outcome.columns)
        if (!length(conditions)) {
            admisc::stopError("Specify conditions separate from the outcome.")
        }
    }

    if (length(conditions) == 1 && is.character(conditions)) {
        conditions <- admisc::splitstr(conditions)
        if (any(grepl(":", conditions))) {
            if (length(conditions) > 1) {
                admisc::stopError("Only one sequence of conditions allowed.")
            }

            ends <- strsplit(conditions, ":", fixed = TRUE)[[1]]
            positions <- match(ends, colnames(data))
            if (length(positions) != 2 || anyNA(positions)) {
                admisc::stopError("Conditions not found in the data.")
            }
            conditions <- colnames(data)[seq(positions[1], positions[2])]
        }
    }

    if (length(conditions) > 25) {
        admisc::stopError(
            "Running a QCA analysis with so many conditions is difficult.",
            ... = ...
        )
    }

    if (is.character(sort.by) & length(sort.by) == 1 & !identical(sort.by, "")) {
        sort.by <- admisc::splitstr(sort.by)
    }

    decreasing <- TRUE # initialize a default value
    if (is.element("decreasing", names(dots))) {
        decreasing <- dots$decreasing
    }

    if (is.character(decreasing) & length(decreasing) == 1) {
        decreasing <- admisc::splitstr(decreasing)
    }


    if (!identical(inf.test, "")) {
        inf.test <- admisc::splitstr(inf.test)
    }


    if (is.matrix(data)) {
        if (is.null(colnames(data))) {
            admisc::stopError(
                "The data should have column names.",
                ... = ...
            )
        }

        if (any(duplicated(rownames(data)))) {
            rownames(data) <- seq(nrow(data))
        }

        data <- as.data.frame(data)
        data[] <- lapply(data, function(x) {
            if (admisc::possibleNumeric(x)) {
                x <- admisc::asNumeric(x)
            }
            return(x)
        })

        initial.data <- data
    }

    # admisc::simplify() supplies configurations already encoded as zero-based rows.
    levels <- lapply(
        data[intersect(conditions, names(data))], conditionLevels, infer = !isTRUE(dots$simplify)
    )
    sparse <- sparseLevels(levels)
    check.data <- data
    for (condition in names(sparse)) {
        check.data[[condition]] <- recodeCondition(data[[condition]], sparse[[condition]])
    }

    verify.tt(
        check.data,
        outcome,
        conditions,
        complete,
        show.cases,
        ic1,
        ic0,
        inf.test,
        ... = ...
    )

    if (!compound && length(intersect(conditions, outcome.columns))) {
        admisc::stopError("An outcome column cannot also be a condition.")
    }

    if (compound) {
        data[[outcome]] <- admisc::compute(outcome, data)
    }
    outcome.column <- if (compound) outcome else admisc::notilde(outcome)
    data <- data[, c(conditions, outcome.column), drop = FALSE]
    data[names(sparse)] <- check.data[names(sparse)]
    if (neg.out || (!compound && admisc::tilde1st(outcome))) {
        data[, outcome.column] <- 1 - data[, outcome.column]
    }
    outcome <- outcome.column

    nofconditions <- length(conditions)

    infodata <- admisc::getInfo(data[, conditions, drop = FALSE])

    for (i in seq_along(conditions)) {
        n <- length(levels[[conditions[i]]])
        if (n == 0 || infodata$fuzzy.cc[i]) {
            next
        }
        # A temporal don't-care occupies the slot after the crisp categories.
        n <- n + infodata$hastime[i]
        if (infodata$hastime[i]) {
            dc <- infodata$data[[i]] == infodata$noflevels[i] - 1
            infodata$data[[i]][dc] <- n - 1
        }
        infodata$noflevels[i] <- n
    }

    data[, conditions] <- infodata$data # having treated the "don't care" cells
    hastime <- infodata$hastime
    fuzzy.cc <- infodata$fuzzy.cc
    noflevels <- infodata$noflevels
    dc.code <- infodata$dc.code
    rownames(data) <- rownames(initial.data)

    categories <- infodata$categories
    for (condition in intersect(names(categories), names(sparse))) {
        attr(categories[[condition]], "QCA.levels") <- sparse[[condition]]
    }
    if (declared & !is.null(categories)) {
        categories[[outcome]] <- names(outcomelabels)
    }

    condata <- data[, conditions, drop = FALSE]

    if (any(fuzzy.cc)) {
        if (any(data[, conditions[fuzzy.cc]] == 0.5)) {
            warning(
                paste0(
                    "\n",
                    "Fuzzy causal conditions should not have values of 0.5 in the data.",
                    "\n\n"
                )
            )
        }
        condata[, fuzzy.cc] <- lapply(
            condata[, fuzzy.cc, drop = FALSE],
            function(x) as.numeric(x > 0.5)
        )
    }

    line.data <- configurationRows(condata, noflevels)
    if (is.character(line.data)) {
        row.order <- order(nchar(line.data), line.data, method = "radix")
    }
    else {
        row.order <- order(line.data)
    }
    uniq <- row.order[!duplicated(line.data[row.order])]
    tt <- condata[uniq, , drop = FALSE]
    # Keep the generated OUT and cases fields accessible by their usual names.
    table.names <- make.unique(c("OUT", "cases", conditions))[-(1:2)]
    colnames(tt) <- table.names
    rownstt <- line.data[uniq]
    rownames(tt) <- rownstt

    if (
        is.atomic(outcome) && is.character(outcome) && length(outcome) == 1 &&
        is.element(outcome, colnames(data))
    ) {
        vo <- data[, outcome]
    } else {
        vo <- admisc::compute(outcome, data)
    }

    # return(list(X = as.matrix(data[, conditions]), Y = as.matrix(tt), FUZ = as.numeric(fuzzy.cc), VO = data[, outcome]))
    ipc <- .Call(
        "C_truthTable",
        as.matrix(data[, conditions]),
        vo,
        as.matrix(tt),
        as.numeric(fuzzy.cc),
        PACKAGE = "QCA"
    )

    colnames(ipc) <- rownstt

    minmat <- ipc[seq(4, nrow(ipc)), , drop = FALSE]
    ipc <- ipc[1:3, , drop = FALSE]

    rownames(minmat) <- rownames(data)
    rownames(ipc) <- c("n", "incl", "PRI")

    # obremove means to remove observed configurations
    obremove <- ipc[1, ] < n.cut # | ipc[3, ] < pri.cut

    if (sum(!obremove) == 0) {
        admisc::stopError(
            "There are no configurations, using these cutoff values.",
            ... = ...
        )
    }

    tt$OUT <- "?"
    tt$OUT[!obremove] <- 1 * (
        admisc::agteb(ipc[2, !obremove], ic1) &
        admisc::agteb(ipc[3, !obremove], pri.cut)
    )

    contradiction <- ipc[2, ] < ic1 & admisc::agteb(ipc[2, ], ic0)
    tt$OUT[!obremove & contradiction] <- "C"

    tt <- cbind(tt, t(ipc))

    cases <- vapply(seq_along(rownstt), function(i) {
        paste(rownames(data)[minmat[, i] > 0.5], collapse = ",")
    }, character(1))

    DCC <- apply(minmat, 2, function(x) {
        paste(rownames(data)[x > 0.5 & data[, outcome] < 0.5], collapse = ",")
    })

    casesexcl <- cases[obremove]
    DCCexcl <- DCC[obremove]

    removed <- tt[obremove, , drop = FALSE]
    removed$OUT <- 1 * (
        admisc::agteb(ipc[2, obremove], ic1) &
        admisc::agteb(ipc[3, obremove], pri.cut)
    )

    removed$OUT[contradiction[obremove]] <- "C"

    frcallist <- NULL

    if (!is.null(exclude)) {

        exact.exclude <- is.character(line.data) && is.character(exclude) &&
            all(grepl("^[0-9]+$", exclude))
        if (!exact.exclude && admisc::possibleNumeric(exclude)) {
            exclude <- admisc::asNumeric(exclude)
        }

        if (is.character(exclude) && !exact.exclude) {
            frargs <- setdiff(names(formals(findRows)), "...")
            callist <- as.list(metacall)
            frcallist <- list(expression = exclude)
            callist$exclude <- NULL
            common <- intersect(names(dots), frargs)
            if (length(common) > 0) {
                for (i in seq(length(common))) {
                    frcallist[[common[i]]] <- dots[[common[i]]]
                    callist[[common[i]]] <- NULL
                }
            }
            # DNF expression
            # transform it into row numbers
            # exclude <- findRows(exclude, conditions, noflevels) # remainders only, by default
            exclude <- NULL
        }

        if (length(exclude) > 0) {
            # exclude <- setdiff(exclude, rownames(tt)[is.element(tt$tt$OUT, 0:1)])
            if (is.character(line.data)) {
                if (is.numeric(exclude)) {
                    if (any(exclude > 2^53 | exclude != floor(exclude))) {
                        admisc::stopError("Supply large row numbers as exact decimal strings.")
                    }
                    exclude <- sprintf("%.0f", exclude)
                }
                exclude <- sub("^0+(?=[0-9])", "", exclude, perl = TRUE)
                if (prod(noflevels) < 2^64) {
                    last <- configurationRows(matrix(noflevels - 1, nrow = 1), noflevels)
                    exclude <- exclude[
                        nchar(exclude) < nchar(last) |
                        (nchar(exclude) == nchar(last) & exclude <= last)
                    ]
                }
            }
            else {
                exclude <- exclude[exclude <= prod(noflevels)]
            }
        }
    }

    if (length(exclude) == 0) {
        exclude <- NULL
    }


    if (length(conditions) > 7) {
        rownstt <- rownstt[!obremove]
        cases <- cases[!obremove]
        DCC <- DCC[!obremove]
        tt <- tt[!obremove, , drop = FALSE]

        if (!is.null(exclude)) {
            observed.exclude <- intersect(
                rownames(tt),
                as.character(exclude)
            )
            tt[observed.exclude, "OUT"] <- 0

            unobserved.exclude <- exclude[
                !is.element(as.character(exclude), rownames(tt))
            ]

            if (length(unobserved.exclude) > 0) {
                excl.matrix <- as.data.frame(
                    getRow(unobserved.exclude, noflevels)
                )
                rownames(excl.matrix) <- unobserved.exclude
                colnames(excl.matrix) <- table.names
                excl.matrix$OUT <- 0
                excl.matrix$n <- 0
                excl.matrix$incl <- "-"
                excl.matrix$PRI <- "-"

                tt <- rbind(tt, excl.matrix)
            }
        }
    }
    else {
        ttc <- as.data.frame(matrix(nrow = prod(noflevels), ncol = ncol(tt)))
        colnames(ttc) <- colnames(tt)
        ttc[, seq(length(conditions))] <- createMatrix(noflevels)
        ttc$OUT   <- "?"
        ttc$n     <-  0
        ttc$incl  <- "-"

        # sometimes a causal condition may be named PRI (see Porter data)
        whichpri <- which(colnames(ttc) == "PRI")

        ttc[, whichpri[length(whichpri)]] <- "-"
        ttc[rownames(tt), ] <- tt

        if (!is.null(exclude)) {
            ttc$OUT[exclude] <- "0"
        }

        tt <- ttc
    }


    if (!identical(sort.by, "")) {

        if (is.logical(sort.by)) { # & !is.null(names(sort.by)) # if logical, it should _always_ have names
            decreasing <- as.vector(sort.by)
            sort.by <- names(sort.by)
        }
        else {
            # just to make sure we _do_ have a "decreasing" object
            if (missing(decreasing)) {
                decreasing <- rep(TRUE, length(sort.by))
            }
            else {
                if (is.logical(decreasing)) {
                    if (length(decreasing) == 1) {
                        decreasing <- rep(decreasing, length(sort.by))
                    }
                    else if (length(decreasing) < length(sort.by)) {
                        decreasing <- c(
                            decreasing,
                            rep(
                                TRUE,
                                length(sort.by) - length(decreasing)
                            )
                        )
                    }
                }
                else {
                    decreasing <- rep(TRUE, length(sort.by))
                }
            }
        }

        sort.by[sort.by == "out"] <- "OUT"

        decreasing <- decreasing[is.element(sort.by, names(tt))]
        sort.by <- sort.by[is.element(sort.by, names(tt))]


        rowsorder <- seq_len(nrow(tt))
        for (i in rev(seq(length(sort.by)))) {
            rowsorder <- rowsorder[
                order(
                    tt[rowsorder, sort.by[i]],
                    decreasing = decreasing[i]
                )
            ]
        }

        sortvector <- rep(1, nrow(tt))
        sortvector[tt[rowsorder, "OUT"] == "?"] <- 2
        rowsorder <- rowsorder[order(sortvector)]

    }

    if (any(hastime) && length(dc.code) > 1) {
        admisc::stopError("Multiple \"don't care\" codes found.")
    }

    # TO SOLVE: perhaps using categorical QCA, dc.code (or -1) does not perform well with CCubes
    for (i in seq(length(conditions))) {
        if (hastime[i]) {
            tt[, i][tt[, i] == max(tt[, i])] <- dc.code
            data[, i][data[, i] == max(data[, i])] <- -1 # was dc.code
            noflevels[i] <- noflevels[i] - 1
        }
    }

    statistical.testing <- FALSE

    if (inf.test[1] == "binom") {
        statistical.testing <- TRUE
        if (length(inf.test) > 1) {
            alpha <- as.numeric(inf.test[2])
            # already checked if a number between 0 and 1
        }
        else {
            alpha <- 0.05
        }

        observed <- which(
            tt$OUT != "?" & !is.element(rownames(tt), as.character(exclude))
        )
        success <- round(tt[observed, "n"] * as.numeric(tt[observed, "incl"]))

        tt$pval1 <- "-"
        if (length(incl.cut) > 1) {
            tt$pval0 <- "-"
        }
        tt[observed, "OUT"] <- 0

        for (i in seq_along(observed)) {

            pval1 <- tt[observed[i], "pval1"] <- binom.test(
                success[i],
                tt[observed[i], "n"],
                p = ic1,
                alternative = "greater"
            )$p.value

            if (length(incl.cut) > 1) {
                pval0 <- tt[observed[i], "pval0"] <- binom.test(
                    success[i],
                    tt[observed[i], "n"],
                    p = ic0,
                    alternative = "greater"
                )$p.value
            }

            if (pval1 < alpha) {
                tt[observed[i], "OUT"] <- 1
            }
            else if (length(incl.cut) > 1) {
                if (pval0 < alpha) {
                    tt[observed[i], "OUT"] <- "C"
                }
            }
        }
    }


    # deal with the show.cases in the print function
    # if (show.cases) {

        # apparently this is necessary, otherwise
        # the new column cases will be a factor
        tt$cases <- ""

        if (length(conditions) < 8) {
            tt$cases[rownstt] <- cases
        }
        else {
            if (nrow(tt) > length(cases)) {
                tt$cases <- c(cases, rep("", nrow(tt) - length(cases)))
            } else {
                tt$cases <- cases
            }
        }

    # }

    numerics <- unlist(lapply(initial.data, admisc::possibleNumeric))
    colnames(initial.data)[!numerics] <- initialcols[!numerics]

    multivalue <- multivalue | any(noflevels > 2) | length(sparse) > 0
    for (i in match(names(sparse), conditions)) {
        values <- sparse[[conditions[i]]]
        tt[[i]] <- recodeCondition(tt[[i]], values, restore = TRUE)
        removed[[i]] <- recodeCondition(removed[[i]], values, restore = TRUE)
    }
    x <- list(
        tt = tt,
        indexes = rownstt,
        noflevels = as.vector(noflevels),
        initial.data = initial.data,
        recoded.data = data,
        cases = cases,
        DCC = DCC,
        minmat = minmat,
        categories = categories,
        multivalue = multivalue,
        options = list(
            outcome = outcome.copy,
            conditions = conditions,
            neg.out = neg.out,
            n.cut = n.cut,
            incl.cut = incl.cut,
            pri.cut = pri.cut,
            exclude = exclude,
            complete = complete,
            show.cases = show.cases,
            dcc = dcc,
            use.letters = use.letters,
            use.labels = use.labels,
            inf.test = statistical.testing
        )
    )

    if (length(sparse)) {
        x$level.values <- sparse
    }

    if (any(obremove)) {
        removed$cases <- ""
        removed$cases <- casesexcl
        x$removed <- structure(
            list(
                tt = removed,
                DCC = DCCexcl,
                categories = categories,
                multivalue = multivalue,
                options = list(
                    complete = FALSE,
                    show.cases = show.cases,
                    dcc = dcc,
                    removed = TRUE,
                    use.labels = use.labels
                )
            ),
            class = "QCA_tt"
        )
        if (length(sparse)) {
            x$removed$level.values <- sparse
        }
    }

    # also verify if not already letters
    if (use.letters & any(nchar(conditions) > 1)) {
        colnames(x$tt)[seq(nofconditions)] <- LETTERS[seq(nofconditions)]
    }

    if (!identical(sort.by, "")) {
        x$rowsorder <- rowsorder
    }

    x$fs <- unname(fuzzy.cc)
    x$call <- metacall
    x <- structure(x, class = "QCA_tt")

    if (!is.null(frcallist)) {
        tempcall <- callist
        for (i in seq(2, length(tempcall))) {
            if (identical(names(tempcall)[i], "conditions")) {
                tempcall[[i]] <- conditions
                next
            }
            tc <- tryCatch(eval.parent(tempcall[[i]]), error = function(e) e)
            if (is.list(tc) && identical(names(tc), c("message", "call"))) {
                tc <- as.character(tempcall[[i]])
            }

            tempcall[[i]] <- tc
        }
        x$call <- as.call(tempcall)
        frcallist$obj <- x
        tempcall$exclude <- do.call("findRows", frcallist)
        x <- do.call("truthTable", tempcall[-1])
        callist$exclude <- tempcall$exclude
        x$call <- as.call(callist)
    }

    return(x)
}
