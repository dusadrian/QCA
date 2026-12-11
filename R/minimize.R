`minimize` <- function(
    input, include = "", dir.exp = NULL, details = FALSE, pi.cons = 0,
    sol.cons = 0, all.sol = FALSE, row.dom = FALSE, first.min = FALSE,
    max.comb = 0, use.labels = FALSE, method = "CCubes", ...
) {

    # argument dir.exp should NOT be defaulted to "", because that might be
    # interpreted as an universal don't care

    metacall <- match.call()
    dots <- as.list(substitute(list(...)))[-1]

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
    subset.tt <- ttrownms[is.element(tt$tt[, "OUT"], explain)]
    subset.pos <- is.element(tt$tt[, "OUT"], pos.incl)


    pos.matrix <- as.matrix(tt$tt[subset.pos, seq(length(noflevels))])
    # fixes bug reported by Ben Gibson, 17.05.2016
    rownames(pos.matrix) <- configurationRows(pos.matrix, noflevels)
    # was rownames(pos.matrix) <- tt$indexes[subset.tt]
    pos.matrix <- pos.matrix + 1

    neg.matrix <- as.matrix(tt$tt[!is.element(tt$tt[, "OUT"], pos.incl), seq(length(noflevels))])
    neg.matrix <- matrix(as.numeric(neg.matrix), ncol = length(noflevels)) + 1
    negative.rows <- configurationRows(neg.matrix - 1, noflevels)
    rownames(neg.matrix) <- negative.rows

    if (sum(subset.pos) == 0) {
        admisc::stopError(
            "None of the values in OUT is explained. Please check the truth table.",
            ... = ...
        )
    }

    inputt <- as.matrix(tt$tt[is.element(ttrownms, subset.tt), seq(length(noflevels)), drop = FALSE])
    rownames(inputt) <- configurationRows(inputt, noflevels)
    inputt <- inputt + 1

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

    changed <- FALSE

    # if not already letters and user specifies using letters for conditions, change it
    if (use.letters & !alreadyletters) {
        colnms <- LETTERS[seq(ncol(inputt))]
        changed <- TRUE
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
                createMatrix(noflevels)[-output$negatives, , drop = FALSE] + 1,
                noflevels,
                PACKAGE = "QCA"
            )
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

    # produce inclusion and coverage even if not specifically required, the printing function will deal with it
    # same with show cases
    expr.cases <- rep(NA, nrow(p.sol$reduced$expressions))

    tt.rows <- admisc::writePIs(
        impmat = inputt,
        mv = mv,
        collapse = collapse
    )

    if (any(grepl("[*]", rownames(p.sol$reduced$expressions)))) {
        if (use.letters) {
            mtrxlines <- makeChart(
                primes = rownames(p.sol$reduced$expressions),
                snames = LETTERS[seq(length(conditions))],
                configs = tt.rows,
                mv = mv,
                noflevels = noflevels
            )
        }
        else {
            mtrxlines <- makeChart(
                primes = rownames(p.sol$reduced$expressions),
                snames = conditions,
                configs = tt.rows,
                mv = mv,
                noflevels = noflevels
            )
        }
    }
    else {
        if (use.letters) {
            mtrxlines <- makeChart(
                primes = rownames(p.sol$reduced$expressions),
                configs = tt.rows,
                snames = LETTERS[seq(length(conditions))],
                mv = mv,
                noflevels = noflevels
            )
        }
        else {
            mtrxlines <- makeChart(
                primes = rownames(p.sol$reduced$expressions),
                configs = tt.rows,
                snames = conditions,
                mv = mv,
                noflevels = noflevels
            )
        }
    }

    colnames(mtrxlines) <- colnames(p.sol$reduced$mtrx) <- rownms

    for (l in seq(length(expr.cases))) {
        expr.cases[l] <- paste(inputcases[mtrxlines[l, ]], collapse="; ")
    }

    output$inputcases <- inputcases


    conds <- conditions
    if (all(is.element(colnames(p.sol$reduced$expressions), conditions))) {
        conds <- colnames(p.sol$reduced$expressions)
    }
    else {
        if (all(is.element(colnames(p.sol$reduced$expressions), LETTERS))) {
            conds <- conditions[match(colnames(p.sol$reduced$expressions), LETTERS)]
        }
    }

    if (!is.element("simplify", names(dots))) {
        poflist <- list(
            setms = paste(
                rownames(p.sol$reduced$expressions),
                collapse = "+"
            ),
            outcome = tt$options$outcome,
            data = indata,
            relation = "sufficiency",
            use.labels = use.labels,
            neg.out = neg.out,
            minimize = TRUE,
            use.letters = tt$options$use.letters,
            show.cases = TRUE,
            cases = expr.cases
        )

        if (poflist$use.letters) {
            names(poflist$data)[seq(length(conditions))] <- LETTERS[seq(length(conditions))]
        }

        if (length(output$solution) > 1) {
            poflist$solution.list <- output$solution
            poflist$essential <- output$essential
        }

        poflist$use.labels <- output$tt$use.labels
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

    # output$options$warn1conf <- ifelse(nrow(pos.matrix) == 1 & !incl.rem, TRUE, FALSE)
    mtrx <- p.sol$mtrx[p.sol$all.PIs, , drop = FALSE]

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


        prettyNums <- formatC(
            seq(length(p.sol$solution.list[[1]])),
            digits = nchar(length(p.sol$solution.list[[1]])) - 1,
            flag = 0
        )


        # return(list(dir.exp = dir.exp, include = include, c.sol = c.sol, p.sol = p.sol,
        #             mv = mv, inputt = inputt, row.dom = row.dom,
        #             rownms=rownms, all.sol=all.sol, conditions = conditions,
        #             noflevels = noflevels, output = output, pos.matrix = pos.matrix,
        #             exclude = exclude, collapse = collapse))


        if (!is.null(dir.exp) & !identical(include, "")) {
            if (!identical(c.sol$solution.list, NA)) {

            # return(list(data = recdata, outcome = outcome, conditions = conditions, noflevels = noflevels, dir.exp = dir.exp))
            dir.exp <- verify.dir.exp(
                recdata, outcome, conditions, noflevels, dir.exp, enter, level.values
            )
            isoliscsol <- identical(dir.exp, matrix(0L, ncol = length(conditions)))

            # return(dir.exp)
            # return(list(dir.exp = dir.exp, cexpressions = c.sol$expressions,
            #     csol.matrix = c.sol$sol.matrix, pexpressions = p.sol$expressions,
            #     psol.matrix = p.sol$sol.matrix, SA = output$SA, noflevels = as.integer(noflevels)))
            # bla <- .Call("C_getEC", aa[[1]], aa[[2]], aa[[3]], aa[[4]], aa[[5]], aa[[6]], aa[[7]])

            if (all(unlist(lapply(output$SA, is.null))) | isoliscsol) {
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

            tt.rows <- admisc::writePIs(
                impmat = inputt,
                mv = mv,
                collapse = collapse
            )

            i.sol <- vector("list", ncol(c.sol$sol.matrix)*ncol(p.sol$sol.matrix))
            index <- 1

            for (c.s in seq(ncol(c.sol$sol.matrix))) {

                for (p.s in seq(ncol(p.sol$sol.matrix))) {
                    # print(p.s)
                    names(i.sol)[index] <- paste("C", c.s, "P", p.s, sep = "")

                    if (all(unlist(lapply(output$SA, is.null))) | isoliscsol) {
                        i.sol[[index]]$EC <- ECmat
                        i.sol[[index]]$DC <- ECmat
                        i.sol.index <- c.sol
                        i.sol.index$solution.list[[1]] <- c.sol$solution.list[[1]][c.s]
                    }
                    else {
                        assumptions <- output$SA[[p.s]]
                        easy <- easy.rows[[index]]
                        i.sol[[index]]$EC <- assumptions[easy, , drop = FALSE]
                        difficult <- setdiff(seq_len(NROW(assumptions)), easy)
                        i.sol[[index]]$DC <- assumptions[difficult, , drop = FALSE]
                        pos.matrix.i.sol <- unique(as.matrix(rbind(
                            pos.matrix, i.sol[[index]]$EC + 1L
                        )))
                        expressions <- .Call(
                            "C_QMC",
                            pos.matrix.i.sol,
                            noflevels,
                            PACKAGE = "QCA"
                        )

                        callist$expressions <- expressions
                        # return(callist)
                        i.sol.index <- do.call("getSolution", callist)

                        i.sol.index$expressions <- i.sol.index$expressions[rowSums(i.sol.index$mtrx) > 0, , drop = FALSE]
                    }

                    i.sol[[index]]$solution       <- i.sol.index$solution.list[[1]]
                    i.sol[[index]]$essential      <- i.sol.index$solution.list[[2]]
                    i.sol[[index]]$primes         <- i.sol.index$reduced$expressions
                    i.sol[[index]]$PIchart        <- i.sol.index$mtrx
                    class(i.sol[[index]]$PIchart) <- c("matrix", "QCA_pic")


                    i.sol[[index]]$c.sol          <- c.sol$solution.list[[1]][[c.s]]
                    i.sol[[index]]$p.sol          <- p.sol$solution.list[[1]][[p.s]]

                    fit.primes <- rownames(i.sol[[index]]$primes)
                    if (length(i.sol[[index]]$solution) == 1L) {
                        fit.primes <- i.sol[[index]]$solution[[1L]]
                    }
                    expr.cases <- rep(NA, length(fit.primes))


                    if (use.letters) {
                        mtrxlines <- makeChart(
                            primes = fit.primes,
                            configs = tt.rows,
                            snames = LETTERS[seq(length(conditions))],
                            mv = mv,
                            noflevels = noflevels
                        )
                    }
                    else {
                        mtrxlines <- makeChart(
                            primes = fit.primes,
                            configs = tt.rows,
                            snames = conditions,
                            mv = mv,
                            noflevels = noflevels
                        )
                    }


                    # which() also fixes a possibility that truthTable() doesn't correctly subsets cases
                    # bug fix 2016.06.10 Carsten and Nena
                    for (l in seq(length(expr.cases))) {
                        expr.cases[l] <- paste(inputcases[which(mtrxlines[l, ])], collapse="; ")
                    }

                    poflist <- list(
                        setms = paste(fit.primes, collapse = "+"),
                        outcome = tt$options$outcome,
                        data = indata,
                        relation = "sufficiency",
                        use.labels = use.labels,
                        neg.out = neg.out,
                        minimize = TRUE,
                        use.letters = tt$options$use.letters,
                        show.cases = TRUE,
                        cases = expr.cases
                    )

                    if (length(i.sol.index$solution.list[[1]]) > 1) {
                        poflist$solution.list <- i.sol.index$solution.list[[1]]
                        if (!identical(i.sol.index$solution.list[[1]], i.sol.index$solution.list[[2]])) {
                            poflist$essential <- i.sol.index$solution.list[[2]]
                        }
                    }

                    poflist$use.labels <- output$tt$use.labels
                    if (length(expression.levels)) {
                        poflist$level.values <- expression.levels
                        if (poflist$use.letters) {
                            names(poflist$data)[seq_along(conditions)] <- colnms
                        }
                    }
                    # return(poflist)
                    i.sol[[index]]$IC <- do.call("pof", poflist)
                    i.sol[[index]]$IC$options$show.cases <- show.cases

                    i.sol[[index]]$pims <- i.sol[[index]]$IC$pims
                    attr(i.sol[[index]]$pims, "conditions") <- conditions
                    i.sol[[index]]$IC$pims <- NULL
                    index <- index + 1
                }
            }
            output$i.sol <- i.sol
        }}

        # transform the SAs and the easy counterfactuals in data frames

        names(output$SA) <- paste("M", prettyNums, sep = "")
        output$SA <- lapply(output$SA, as.data.frame)
    }
    else if (SA && !is.null(dir.exp) && !identical(include, "")) {
        warning(
            "With 20 or more conditions, QCA skips simplifying assumptions and the requested intermediate solution.",
            call. = FALSE
        )
    }

    if (any(names(output) == "i.sol")) {
        for (i in seq(length(output$i.sol))) {
            output$i.sol[[i]]$EC <- as.data.frame(output$i.sol[[i]]$EC)
        }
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
