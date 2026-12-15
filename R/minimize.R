`minimize` <- function(
    input, include = "", dir.exp = NULL, details = FALSE, pi.cons = 0,
    sol.cons = 0, all.sol = FALSE, row.dom = FALSE, first.min = FALSE,
    max.comb = 0, use.labels = FALSE, method = "CCubes", ...
) {

    # argument dir.exp should NOT be defaulted to "", because that might be
    # interpreted as an universal don't care

    metacall <- match.call()
    dots <- as.list(substitute(list(...)))[-1]

    # Force the caller's logical flag before interpreting unquoted QCA names.
    if (is.element("use.letters", names(dots))) {
        dots$use.letters <- ...elt(match("use.letters", names(dots)))
    }

    if (isTRUE(dots$categorical)) { # backwards compatibility
        use.labels <- TRUE
        dots$categorical <- NULL
    }

    if (is.element("data", names(dots))) {
        input <- eval.parent(dots$data)
        dots$data <- NULL
    }

    min.pin <- isTRUE(dots$min.pin)

    enter <- if (is.element("enter", names(dots))) dots$enter else "\n" # internal

    if (missing(input)) {
        admisc::stopError(
            "The input (a truth table or a dataset) is missing.",
            ... = ...
        )
    }
    else {
        ttinput <- methods::is(input, "QCA_tt")

        if (is.matrix(input)) {
            if (is.null(colnames(input))) {
                admisc::stopError(
                    "The data should have column names.",
                    ... = ...
                )
            }

            if (any(duplicated(rownames(input)))) {
                rownames(input) <- seq(nrow(input))
            }

            input <- as.data.frame(input)
            for (i in seq(ncol(input))) {
                if (admisc::possibleNumeric(input[, i])) {
                    input[, i] <- admisc::asNumeric(input[, i])
                }
            }
        }

        if(!(is.data.frame(input) | ttinput)) {
            admisc::stopError(
                "The input should be a truth table or a dataset.",
                ... = ...
            )
        }
    }


    print.truth.table <- details & !ttinput

    if (ttinput) {
        nms <- colnames(input$recoded.data)[seq(length(input$noflevels))]
    }
    else {
        nms <- colnames(input)
    }

    if (length(dots) > 0) {
        for (i in seq(length(dots))) {
            tc <- admisc::tryCatchWEM(
                ieval <- eval(dots[[i]])
            )

            if (!is.null(tc$error)) {
                ieval <- admisc::recreate(dots[[i]], nms)
            }

            dots[[i]] <- ieval
        }
    }


    ### ### backwards compatibility
    ###
    back.args <- c(
        "outcome", "conditions", "n.cut", "incl.cut", "complete", "show.cases",
        "sort.by" = "", "use.letters", "inf.test", "rowdom", "direxp", "neg.out",
        "data", "relation", "explain", "omit", "exclude"
    )

    check.args <- pmatch(names(dots), back.args)
    names(dots)[!is.na(check.args)] <- back.args[check.args[!is.na(check.args)]]

    explain     <- if (is.element("explain",     names(dots))) dots$explain      else "1"
    outcome     <- if (is.element("outcome",     names(dots))) dots$outcome      else ""
    conditions  <- if (is.element("conditions",  names(dots))) dots$conditions   else ""
    incl.cut    <- if (is.element("incl.cut",    names(dots))) dots$incl.cut     else 1
    n.cut       <- if (is.element("n.cut",       names(dots))) dots$n.cut        else 1
    complete    <- if (is.element("complete",    names(dots))) dots$complete     else FALSE
    show.cases  <- if (is.element("show.cases",  names(dots))) dots$show.cases   else FALSE
    dcc         <- if (is.element("dcc",         names(dots))) dots$dcc          else FALSE
    sort.by     <- if (is.element("sort.by",     names(dots))) dots$sort.by      else ""
    use.letters <- if (is.element("use.letters", names(dots))) dots$use.letters  else FALSE
    inf.test    <- if (is.element("inf.test",    names(dots))) dots$inf.test     else ""
    relation    <- if (is.element("relation",    names(dots))) dots$relation     else "sufficiency"
    neg.out     <- if (is.element("neg.out",     names(dots))) dots$neg.out      else FALSE

    pi.depth    <- if (is.element("pi.depth",    names(dots))) dots$pi.depth     else 0
    sol.cov     <- if (is.element("sol.cov",     names(dots))) dots$sol.cov      else 1
    sol.depth   <- if (is.element("sol.depth",   names(dots))) dots$sol.depth    else 0

    # internal
    # procedure   <- if (is.element("procedure",   names(dots))) dots$procedure    else 0
    keep.trying <- if (is.element("keep.trying", names(dots))) dots$keep.trying  else FALSE

    ###
    ### ### backwards compatibility


    if (is.element("omit", names(dots)) && !is.element("exclude", names(dots))) {
        dots$exclude <- dots$omit
    }

    if (is.null(include)) {
        admisc::stopError(
            "The <include> argument cannot be NULL.",
            ... = ...
        )
        # this solves a potential situation when users set include = NULL
        # and dir.exp to "" (2020.03.18 Paola Scuglio)
    }



    dir.exp <- admisc::recreate(substitute(dir.exp))
    row.dom     <- if (is.element("rowdom",      names(dots))) dots$rowdom       else row.dom
    dir.exp     <- if (is.element("direxp",      names(dots))) dots$direxp       else dir.exp



    if (identical(dir.exp, character(0))) {
        dir.exp <- NULL
    }
    else if (!is.null(dir.exp)) {
        if (length(dir.exp) == 1) {
            if (grepl(":", dir.exp)) {
                des <- unlist(strsplit(dir.exp, split = ":"))
                if (!all(is.element(des, nms))) {
                    admisc::stopError(
                        "Inexisting condition(s) in the sequence of directional expectations.",
                        ... = ...
                    )
                }

                dir.exp <- nms[seq(which(nms == des[1]), which(nms == des[2]))]
            }
            else {
                dir.exp <- admisc::splitstr(dir.exp)
            }
        }
    }




    if (identical(include, "")) {
        if (!is.null(dir.exp)) {
            admisc::stopError(
                "Directional expectations cannot be specified without including the remainders.",
                ... = ...
            )
        }
    }

    if (is.character(explain) & !identical(explain, "1")) {
        explain <- admisc::splitstr(explain)
    }

    if (is.character(include) & !identical(include, "")) {
        include <- admisc::splitstr(include)
    }

    if (ttinput) { # input already is a tt
        tt <- input

        ttargs <- setdiff(names(formals(truthTable)), c("show.cases", "use.labels"))
        # ttargs <- names(formals(truthTable))

        if (any(is.element(ttargs, names(dots)))) {
            callist <- as.list(tt$call)

            common <- intersect(names(dots), ttargs)
            if (length(common) > 0) {
                for (i in seq(length(common))) {
                    callist[[common[i]]] <- dots[[common[i]]]
                }
            }

            dataname <- callist$data

            for (i in seq(2, length(callist))) {
                if (length(callist[[i]]) == 1) {
                    callist[[i]] <- admisc::recreate(callist[[i]])
                }
            }

            callist$data <- tt$initial.data

            tt <- do.call("truthTable", callist[-1])
            callist$data <- dataname
            tt$call <- as.call(callist)
        }

        if (isTRUE(use.labels)) {
            tt$options$use.labels <- TRUE
        }
        else if (isTRUE(tt$options$use.labels)) {
            use.labels <- TRUE
        }
    }
    else {
        if (identical(outcome, "")) {
            admisc::stopError(
                "Consider creating a truth table first, or formally specify the argument <outcome>.",
                ... = ...
            )
        }

        if (any(c(pi.cons, sol.cons) > 0) & incl.cut[1] == 1) {
            incl.cut[1] <- min(c(pi.cons, sol.cons))
        }

        if (is.character(outcome) & !identical(outcome, "")) {
            outcome <- admisc::splitstr(outcome)
        }

        if (length(outcome) > 1) {
            # metacall[[1]] <- as.name("minimizeLoop")
            # return(suppressWarnings(eval(metacall, envir = parent.frame())))
            return(do.call("minimizeLoop", as.list(metacall)[-1], envir = parent.frame()))
        }

        outcome.copy <- outcome.name <- outcome
        indata <- input # important before altering the outcome, if multi-value

        testoutcome <- admisc::tryCatchWEM(
            trout <- admisc::translate(outcome, data = input)
        )

        if (is.element("error", names(testoutcome))) {
            admisc::stopError(
                "Incorrect outcome specification.",
                ... = ...
            )
        }

        testrout <- apply(trout, 2, function(x) {
            any(x != "-1")
        })

        if (sum(testrout) == 1) {
            outcome.name <- names(testrout)[testrout]
        }


        if (identical(conditions, "")) {
            conditions <- setdiff(names(input), names(testrout)[testrout])
        }
        else {
            conditions <- admisc::splitstr(conditions)
        }

        verify.data(input, outcome.name, conditions)

        if (length(conditions) == 1) {
            if (grepl(":", conditions)) {
                # they are already verified as existing columns
                nms <- colnames(input)
                cs <- unlist(strsplit(conditions, split = ":"))
                conditions <- nms[seq(which(nms == cs[1]), which(nms == cs[2]))]
            }
        }

        input <- input[, unique(c(conditions, names(testrout)[testrout]))]
        verify.minimize(input, outcome.name, conditions, explain, include, use.letters)

        if (!is.element("incl.cut", names(dots))) {
            dots$incl.cut <- incl.cut
        }

        tt <- do.call("truthTable", c(list(data = input), dots))

        # tt$initial.data <- indata
        # indata <- input # data is already altered in outcome value, if initially multi-value

        # recdata <- tt$recoded.data
        # outcome <- outcome.name
        # names(indata) <- c(conditions, outcome)

    }

    curly <- grepl("\\{", tt$options$outcome)

    recdata <- tt$recoded.data
    conditions <- colnames(recdata)[seq(length(tt$noflevels))]
    outcome <- colnames(recdata)[ncol(recdata)]

    ### bug fix 2016.08.05 reported by Carsten Schneider and Nena Oana
    indata <- tt$initial.data
    if (grepl("\\+|\\*", outcome) && !is.element(outcome, names(indata))) {
        indata[[outcome]] <- admisc::compute(outcome, indata)
    }
    indata <- indata[, colnames(recdata), drop = FALSE]
    level.values <- tt$level.values
    indata[names(level.values)] <- recdata[names(level.values)]
    ###

    use.letters <- tt$options$use.letters
    show.cases <- show.cases | tt$options$show.cases # it can be forced here, even if truthTable() doesn't have it
    neg.out <- tt$options$neg.out

    output <- list()
    output$tt <- tt
    output$options$print.truth.table <- print.truth.table

    rowsNotMissing <- which(tt$tt$OUT != "?")
    if (any(tt$tt$OUT == "?")) {
        missings <- which(tt$tt$OUT == "?")
        tt$tt <- tt$tt[-missings, , drop = FALSE]
    }

    ttrownms <- rownames(tt$tt)

    # return(list(data=recdata, outcome=outcome, conditions=conditions, dir.exp=dir.exp))

    noflevels <- tt$noflevels
    mbaseplus <- rev(c(1, cumprod(rev(noflevels + 1))))[-1]

    # truthTable() numbers a temporal don't-care after the ordinary levels.
    # Keep that slot for row numbers, but use zero in implicant matrices.
    temporal <- which(vapply(recdata[conditions], function(x) any(x == -1), logical(1)))
    row.levels <- noflevels
    row.levels[temporal] <- row.levels[temporal] + 1L

    # check if the column names are not already letters
    alreadyletters <- sum(nchar(colnames(recdata)[-ncol(recdata)])) == ncol(recdata) - 1

    tt$tt[seq(length(conditions))] <- as.data.frame(lapply(tt$tt[seq(length(conditions))], function(x) {
        x[is.element(x, c("-", "dc"))] <- -1
        return(admisc::asNumeric(x))
    }))
    for (i in match(names(level.values), conditions)) {
        tt$tt[[i]] <- recodeCondition(tt$tt[[i]], level.values[[conditions[i]]])
    }

    # if (!is.null(tt$options$exclude)) {
    #     if (identical(include, "")) {
    #         include <- "?"
    #     }
    #     else if (!is.element("?", include)) { # include is already split
    #         include <- c("?", include)
    #     }
    # }

    pos.incl <- unique(c(explain, include)) # here "include" may contain contradictions; missings are irrelevant as they were already erased
    explained <- is.element(tt$tt[, "OUT"], explain)
    subset.tt <- ttrownms[explained]
    subset.pos <- is.element(tt$tt[, "OUT"], pos.incl)

    configurations <- as.matrix(tt$tt[, seq_along(noflevels), drop = FALSE])
    if (length(temporal)) {
        rows <- ttrownms
        if (prod(row.levels) < 1e15) {
            rows <- as.numeric(rows)
        }
    }
    else {
        rows <- configurationRows(configurations, noflevels)
    }
    rownames(configurations) <- rows
    negative.rows <- rows[!subset.pos]
    pos.matrix <- configurations[subset.pos, , drop = FALSE] + 1
    neg.matrix <- configurations[!subset.pos, , drop = FALSE] + 1

    if (sum(subset.pos) == 0) {
        admisc::stopError(
            "None of the values in OUT is explained. Please check the truth table.",
            ... = ...
        )
    }

    inputt <- configurations[explained, , drop = FALSE] + 1

    # when excluding remainders and number of conditions > 7, the "cases" component
    # is larger than the "indexes" component (there are more 0s in the "OUT" column)
    inputcases <- tt$cases[seq(length(tt$indexes))][is.element(tt$indexes, subset.tt)]

    nofcases1 <- sum(tt$tt$n[tt$tt$OUT == 1])
    nofcases0 <- sum(tt$tt$n[tt$tt$OUT == 0])
    nofcasesC <- sum(tt$tt$n[tt$tt$OUT == "C"])

    excl.matrix <- matrix(nrow = 0, ncol = length(conditions))


    if (is.character(negative.rows)) {
        row.order <- order(nchar(negative.rows), negative.rows, method = "radix")
        output$negatives <- negative.rows[row.order]
    }
    else {
        output$negatives <- sort(negative.rows)
    }
    rownms <- rownames(inputt)

    if (nrow(pos.matrix) == 0) {
        admisc::stopError(
            "Nothing to explain. Please check the truth table.",
            ... = ...
        )
    }

    include <- admisc::trimstr(include)
    incl.rem <- is.element("?", include)

    if (
        nrow(neg.matrix) == 0 &
        incl.rem &
        !is.element("causalChain", names(dots))
    ) {
        # & method == "QMC"
        admisc::stopError(
            paste(
                "All truth table configurations are used, all conditions are minimized.",
                "       Please check the truth table.",
                sep = "\n"
            ),
            ... = ...
        )
    }

    # pos.matrix needs to be unaltered for incl.rem
    expressions <- pos.matrix

    recdata[, conditions] <- as.data.frame(lapply(recdata[, conditions, drop = FALSE], function(x) {
        x[is.element(x, c("-", "?", "dc"))] <- -1
        return(as.numeric(x))
    }))

    # check if the data has multiple values
    mv <- any(recdata[, seq(ncol(recdata) - 1)] > 1) | tt$multivalue


    collapse <- "*"

    # if not already letters and user specifies using letters for conditions, change it
    if (use.letters & !alreadyletters) {
        colnms <- LETTERS[seq(ncol(inputt))]
    }
    else {
        colnms <- colnames(recdata[, seq(ncol(inputt)), drop = FALSE])
    }
    expression.levels <- level.values
    if (length(expression.levels) && use.letters) {
        names(expression.levels) <- colnms[match(names(expression.levels), conditions)]
    }

    admisc::setColnames(expressions, colnms)
    admisc::setColnames(inputt, colnms)
    admisc::setColnames(pos.matrix, colnms)
    admisc::setColnames(neg.matrix, colnms)

    output$initials <- admisc::writePIs(
        impmat = inputt,
        mv = mv,
        collapse = collapse,
        curly = curly
    )
    # initial <- drop(rev(c(1, cumprod(rev(noflevels))))[-1] %*% t(inputt - 1)) + 1

    # if (any(c(pi.cons, sol.cons) > 0)) {
    #     incl.rem <- TRUE
    #     method <- "CCubes"
    # }

    expressions <- .Call("C_QMC", expressions, noflevels, PACKAGE = "QCA")

    if (is.element("simplify", names(dots))) {
        expressions <- admisc::sortExpressions(expressions)
    }

    callist <- list(
        expressions = expressions,
        mv = mv,
        collapse = collapse,
        inputt = inputt,
        row.dom = row.dom,
        initial = rownms,
        all.sol = all.sol,
        indata = indata,
        curly = curly,
        use.labels = tt$options$use.labels,
        enter = enter
    )

    callist <- c(callist, dots)

    # return(callist)
    if (!incl.rem || (!is.null(dir.exp) & !identical(include, ""))) {
        if (pi.cons > 0) {
            callist$outcome <- outcome
        }
        # return(callist)
        c.sol <- p.sol <- do.call("getSolution", callist)
    }

    # return(p.sol)

    if (incl.rem) {

        # if (prod(noflevels) == nrow(tt$tt)) {
        #     admisc::stopError("There are no remainders to include, all configurations are observed.", ... = ...)
        # }

        # contradictions should no longer be part of the formal explained matrix
        # since they are treated as remainders (by being taken out of the excluded matrix)
        pos.matrix <- inputt

        if (method == "QMC") {
            expressions <- .Call(
                "C_QMC",
                createMatrix(row.levels)[-output$negatives, , drop = FALSE] + 1,
                row.levels,
                PACKAGE = "QCA"
            )
            # The extra slot can never be a literal in a solution.
            for (j in temporal) {
                expressions <- expressions[expressions[, j] != row.levels[j], , drop = FALSE]
            }
            admisc::setColnames(expressions, colnames(inputt))
        }
        else if (method == "eQMC") {
            if (nrow(neg.matrix) > 0) {
                expressions <- sort.int(setdiff(findSupersets(pos.matrix, noflevels + 1), findSupersets(neg.matrix, noflevels + 1)))
            }
            else {
                expressions <- sort.int(findSupersets(pos.matrix, noflevels + 1))
            }
            expressions <- .Call("C_removeRedundants", expressions, noflevels, mbaseplus, PACKAGE = "QCA")
            expressions <- admisc::sortExpressions(getRow(expressions, noflevels + 1))
            admisc::setColnames(expressions, colnames(inputt))
            # return(expressions)
        }
        else { # CCubes

            # if (all.sol) {
            #     min.pin <- FALSE
            # }

            extended.data <- as.matrix(tt$recoded.data)
            if (nrow(excl.matrix) > 0) {
                extended.data <- rbind(extended.data, cbind(excl.matrix, 0))
            }

            # DEBUG:
            # save into an object called "aa"
            # return(list(
            #     tt = cbind(rbind(pos.matrix, neg.matrix) - 1, rep(c(1, 0), c(nrow(pos.matrix), nrow(neg.matrix)))),
            #     data = extended.data,
            #     all.sol = all.sol,
            #     row.dom = row.dom,
            #     min.pin = min.pin,
            #     pi.cons = pi.cons,
            #     depth = as.integer(c(pi.depth, sol.depth)),
            #     sol.cons = sol.cons,
            #     sol.cov = sol.cov,
            #     fs = tt$fs,
            #     max.comb = max.comb,
            #     first.min = first.min,
            #     keep.trying = keep.trying
            # ))
            # dyn.load("~/Lucru/_R/QCA/src/QCA.so")
            # .Call("C_Cubes", aa)

            use_native_gurobi <- FALSE
            hybrid <- !isFALSE(dots$hybrid)

            if (!isFALSE(dots$gurobi) && !hybrid) {
                native_gurobi_available <- getOption("native.gurobi.available", NULL)
                if (is.null(native_gurobi_available) || !is.logical(native_gurobi_available)) {
                    native_gurobi_available <- isTRUE(.Call("C_gurobiRuntimeAvailable", PACKAGE = "QCA"))
                    options(native.gurobi.available = native_gurobi_available)
                }
                use_native_gurobi <- isTRUE(native_gurobi_available)
            }

            expressions <- .Call("C_Cubes", list(
                            tt = cbind(rbind(pos.matrix, neg.matrix) - 1, rep(c(1, 0), c(nrow(pos.matrix), nrow(neg.matrix)))),
                            data = extended.data,
                            all.sol = all.sol,
                            row.dom = row.dom,
                            min.pin = min.pin,
                            pi.cons = pi.cons,
                            depth = as.integer(c(pi.depth, sol.depth)),
                            sol.cons = sol.cons,
                            sol.cov = sol.cov,
                            fs = tt$fs,
                            max.comb = max.comb,
                            first.min = first.min,
                            keep.trying = keep.trying,
                            hybrid = hybrid,
                            gurobi = use_native_gurobi,
                            solind = !isFALSE(dots$solind)),
                            PACKAGE = "QCA")
            output$certification <- attr(expressions, "certification", exact = TRUE)
            # dyn.unload("~/Lucru/_R/QCA/src/QCA.so")
            # return(expressions)
        }


        ### time and memory being spent to copy this matrix just to send it to getSolution()...!
        callist$expressions <- expressions
        # return(callist)
        p.sol <- do.call("getSolution", callist)
    }

    # output$PIs <- p.sol$all.PIs
    # output$PIchart <- structure(list(p.sol$mtrx), class = "QCA_pic")
    output$PIchart <- p.sol$mtrx
    class(output$PIchart) <- c("matrix", "QCA_pic")
    attr(output$PIchart, "PI") <- p.sol$expressions

    output$primes    <- p.sol$reduced$expressions
    output$solution  <- p.sol$solution.list[[1]]
    output$essential <- p.sol$solution.list[[2]]

    output$options$explain     <- explain
    output$options$include     <- include
    output$options$neg.out     <- neg.out
    output$options$details     <- details
    output$options$sol.cons    <- sol.cons
    output$options$sol.cov     <- sol.cov
    output$options$relation    <- relation
    output$options$show.cases  <- show.cases
    output$options$use.letters <- use.letters
    output$options$collapse    <- collapse
    output$options$curly       <- curly
    output$options$use.labels  <- use.labels

    output$inputcases <- inputcases

    # Chart columns follow the explained configurations in inputt.
    casesForPrimes <- function(chart, primes) {
        rows <- match(primes, rownames(chart))
        vapply(rows, function(row) {
            paste(inputcases[which(chart[row, ])], collapse = "; ")
        }, character(1))
    }

    # Both fits use the names written on the implicants, including existing
    # single-letter names that are not in alphabetical order.
    fit.data <- indata
    names(fit.data)[seq_along(conditions)] <- colnms
    fit.outcome <- tt$options$outcome
    if (is.element(outcome, colnms)) {
        names(fit.data)[ncol(fit.data)] <- "QCAOUTCOME"
        fit.outcome <- sub(outcome, "QCAOUTCOME", fit.outcome, fixed = TRUE)
    }

    fit.args <- list(
        outcome = fit.outcome,
        data = fit.data,
        relation = "sufficiency",
        neg.out = neg.out,
        minimize = TRUE,
        use.letters = use.letters,
        show.cases = TRUE
    )
    fit.args$use.labels <- output$tt$use.labels

    # The model and its intermediate solutions share the same calibrated
    # columns. Evaluate their implicants before converting them to formulas.
    literals <- NULL
    if (!is.element("simplify", names(dots))) {
        if (
            !length(expression.levels) && !anyNA(indata) &&
            identical(colnames(output$primes), colnms) &&
            all(grepl("^[A-Z][A-Za-z0-9_.]*$", colnms))
        ) {
            literals <- pof_literals(tt$recoded.data[conditions], noflevels)
        }
        poflist <- fit.args
        if (is.null(literals)) {
            poflist$setms <- paste(rownames(output$primes), collapse = "+")
        }
        else {
            poflist$setms <- pof_terms(output$primes, literals, rownames(indata))
        }
        poflist$cases <- casesForPrimes(p.sol$mtrx, rownames(output$primes))
        if (length(output$solution) > 1L) {
            poflist$solution.list <- output$solution
            poflist$essential <- output$essential
        }
        if (length(expression.levels)) {
            poflist$level.values <- expression.levels
        }

        listIC <- do.call("pof", poflist)

        if (sol.cons > 0 & identical(include, "")) {
            error <- FALSE
            if (is.element("overall", names(listIC))) {
                lind <- length(listIC$individual)
                eligible <- logical(lind)

                for (i in seq(lind)) {
                    eligible[i] <- listIC$individual[[i]]$sol.incl.cov[1, 1] >= sol.cons
                }

                wel <- which(eligible)
                if (length(wel) == 0) {
                    error <- TRUE
                }
                else if (length(wel) == 1) {
                    listIC <- list(
                        incl.cov = listIC$individual[wel]$incl.cov,
                        pims = listIC$individual[wel]$pims,
                        sol.incl.cov = listIC$individual[wel]$sol.incl.cov,
                        options = listIC$options
                    )
                }
                else {
                    listIC$individual <- listIC$individual[wel]
                }
            }
            else {
                error <- listIC$sol.incl.cov[1, 1] < sol.cons
            }

            if (error) {
                admisc::stopError(
                    "There are no solutions, given these constraints.",
                    ... = ...
                )
            }

        }

        listIC$options$show.cases <- show.cases

        output$pims <- listIC$pims
        attr(output$pims, "conditions") <- conditions
        output$IC <- listIC
    }


    output$numbers <- c(
        OUT1 = nofcases1,
        OUT0 = nofcases0,
        OUTC = nofcasesC,
        Total = nofcases1 + nofcases0 + nofcasesC
    )

    SA <- TRUE
    if (is.element("SA", names(dots))) {
        SA <- dots$SA
    }


    if (SA && length(noflevels) < 20L) {
        # Temporal QCA can omit condition columns from the expressions.
        expr.columns <- match(colnames(inputt), colnames(p.sol$reduced$expressions), nomatch = 0L)
        output$SA <- .Call(
            "C_getSA",
            p.sol$solution.list[[1]],
            p.sol$reduced$expressions,
            noflevels,
            inputt,
            expr.columns,
            PACKAGE = "QCA"
        )
        if (length(temporal)) {
            for (i in seq_along(output$SA)) {
                if (NROW(output$SA[[i]]) > 0L) {
                    rownames(output$SA[[i]]) <- configurationRows(output$SA[[i]], row.levels)
                }
            }
        }


        prettyNums <- formatC(
            seq(length(p.sol$solution.list[[1]])),
            digits = nchar(length(p.sol$solution.list[[1]])) - 1,
            flag = 0
        )


        if (
            !is.null(dir.exp) && !identical(include, "") &&
            !identical(c.sol$solution.list, NA)
        ) {
            dir.exp <- verify.dir.exp(
                recdata, outcome, conditions, noflevels, dir.exp, enter, level.values
            )
            no.assumptions <- identical(dir.exp, matrix(0L, ncol = length(conditions))) ||
                all(vapply(output$SA, is.null, logical(1)))

            if (no.assumptions) {
                ECmat <- as.data.frame(matrix(ncol = length(conditions), nrow = 0))
                colnames(ECmat) <- colnames(inputt)
            }
            else {
                easy.rows <- .Call(
                    "C_getEC",
                    dir.exp,
                    c.sol$expressions,
                    c.sol$sol.matrix,
                    p.sol$expressions,
                    p.sol$sol.matrix,
                    output$SA,
                    as.integer(noflevels),
                    PACKAGE = "QCA"
                )
            }

            fitIntermediate <- function(c.s, ec) {
                if (no.assumptions) {
                    model <- c.sol
                    model$solution.list[[1]] <- c.sol$solution.list[[1]][c.s]
                }
                else {
                    pos.matrix.i.sol <- unique(as.matrix(rbind(pos.matrix, ec + 1L)))
                    callist$expressions <- .Call(
                        "C_QMC", pos.matrix.i.sol, noflevels, PACKAGE = "QCA"
                    )
                    model <- do.call("getSolution", callist)
                }

                solutions <- model$solution.list[[1]]
                essential <- model$solution.list[[2]]
                fit.primes <- rownames(model$reduced$expressions)
                if (length(solutions) == 1L) {
                    fit.primes <- solutions[[1L]]
                }

                chart <- model$mtrx
                class(chart) <- c("matrix", "QCA_pic")
                expr.cases <- casesForPrimes(chart, fit.primes)

                if (is.null(literals)) {
                    args <- fit.args
                    args$setms <- paste(fit.primes, collapse = "+")
                    args$cases <- expr.cases
                    if (length(expression.levels)) {
                        args$level.values <- expression.levels
                    }
                }
                else {
                    # The outer fit has already prepared the calibrated data and
                    # evaluated the outcome. Only the terms and models change.
                    args <- output$IC$options
                    args$cases <- expr.cases
                    args$show.cases <- TRUE
                    args$solution.list <- NULL
                    args$essential <- NULL
                    primes <- model$reduced$expressions[fit.primes, , drop = FALSE]
                    args$setms <- pof_terms(primes, literals, rownames(indata))
                }

                if (length(solutions) > 1L) {
                    args$solution.list <- solutions
                    if (!identical(solutions, essential)) {
                        args$essential <- essential
                    }
                }

                if (is.null(literals)) {
                    fit <- do.call("pof", args)
                }
                else {
                    fit <- pof_fit(pof_matrix(args$setms), args, output$IC$categories)
                }
                fit$options$show.cases <- show.cases
                pims <- fit$pims
                attr(pims, "conditions") <- conditions
                fit$pims <- NULL

                return(list(
                    EC = as.data.frame(ec),
                    solution = solutions,
                    essential = essential,
                    primes = model$reduced$expressions,
                    PIchart = chart,
                    IC = fit,
                    pims = pims
                ))
            }

            n.conservative <- ncol(c.sol$sol.matrix)
            n.parsimonious <- ncol(p.sol$sol.matrix)
            i.sol <- vector("list", n.conservative * n.parsimonious)
            names(i.sol) <- paste0(
                "C", rep(seq_len(n.conservative), each = n.parsimonious),
                "P", seq_len(n.parsimonious)
            )
            if (length(i.sol) > 1L) {
                if (no.assumptions) {
                    fit.index <- rep(seq_len(n.conservative), each = n.parsimonious)
                }
                else {
                    # C_getSA returns configurations in row-number order.
                    # The same easy rows produce the same chart and fit.
                    assumption.rows <- lapply(output$SA, rownames)
                    easy.keys <- vapply(seq_along(easy.rows), function(i) {
                        p.s <- (i - 1L) %% n.parsimonious + 1L
                        paste(assumption.rows[[p.s]][easy.rows[[i]]], collapse = ",")
                    }, character(1))
                    fit.index <- match(easy.keys, unique(easy.keys))
                }
                fits <- vector("list", max(fit.index))
                skipCache <- function(condition) {
                    cacheable <<- FALSE
                }
            }

            index <- 1L
            for (c.s in seq_len(n.conservative)) {
                for (p.s in seq_len(n.parsimonious)) {
                    if (no.assumptions) {
                        assumptions <- ECmat
                        easy <- integer(0)
                        difficult <- ECmat
                    }
                    else {
                        assumptions <- output$SA[[p.s]]
                        easy <- easy.rows[[index]]
                        remaining <- setdiff(seq_len(NROW(assumptions)), easy)
                        difficult <- assumptions[remaining, , drop = FALSE]
                    }

                    if (length(i.sol) == 1L) {
                        model.fit <- fitIntermediate(c.s, assumptions[easy, , drop = FALSE])
                    }
                    else {
                        fit.row <- fit.index[index]
                        model.fit <- fits[[fit.row]]
                        if (is.null(model.fit)) {
                            cacheable <- TRUE
                            # Let each affected pair report its own diagnostics.
                            model.fit <- withCallingHandlers(
                                fitIntermediate(c.s, assumptions[easy, , drop = FALSE]),
                                warning = skipCache, message = skipCache
                            )
                            if (cacheable) {
                                fits[[fit.row]] <- model.fit
                            }
                        }
                    }

                    i.sol[[index]] <- list(
                        EC = model.fit$EC,
                        DC = difficult,
                        solution = model.fit$solution,
                        essential = model.fit$essential,
                        primes = model.fit$primes,
                        PIchart = model.fit$PIchart,
                        c.sol = c.sol$solution.list[[1]][[c.s]],
                        p.sol = p.sol$solution.list[[1]][[p.s]],
                        IC = model.fit$IC,
                        pims = model.fit$pims
                    )
                    index <- index + 1L
                }
            }
            output$i.sol <- i.sol
        }

        names(output$SA) <- paste("M", prettyNums, sep = "")
        output$SA <- lapply(output$SA, as.data.frame)
    }
    else if (SA && !is.null(dir.exp) && !identical(include, "")) {
        warning(
            "With 20 or more conditions, QCA skips simplifying assumptions and the requested intermediate solution.",
            call. = FALSE
        )
    }

    if (!methods::is(input, "QCA_tt")) {
        output$tt$options$outcome <- outcome.copy
    }

    output$complex <- p.sol$complex

    output$call <- metacall

    if (is.element("via.web", names(dots))) {
        output$via.web <- TRUE
    }


    if (mv & !grepl(mvregexp, output$tt$options$outcome)) {
        output$tt$options$outcome <- paste(output$tt$options$outcome, "[1]", sep = "")
    }

    if (length(expression.levels)) {
        output <- restoreSolutionLevels(output, expression.levels)
    }

    return(structure(output, class = "QCA_min"))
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






`minimizeLoop` <-
function(...) {

    allargs <- list(...)

    verify.mqca(allargs)

    outcome <- admisc::splitstr(allargs$outcome)

    minimize.list <- lapply(outcome, function(x) {
        allargs[["outcome"]] <- x
        return(do.call("minimize", allargs))
    })

    names(minimize.list) <- outcome

    return(structure(minimize.list, class = "QCA_loopmin"))

}




`eqmcc` <- function(...) {
    .Deprecated(msg = "Function eqmcc() is deprecated, and has been renamed to minimize()\n")
    minimize(...)
}
