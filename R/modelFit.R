`modelFit` <- function(
    model, theory = "", select = NULL, ...
) {

    if (!(methods::is(model, "QCA_min") | methods::is(model, "admisc_deMorgan"))) {
        admisc::stopError(
            "The model should be a minimization object or its negation.",
            ... = ...
        )
    }

    theory <- admisc::recreate(substitute(theory))

    if (is.character(theory)) {
        if (length(theory) != 1) {
            admisc::stopError(
                "Theory should be a single SOP expression.",
                ... = ...
            )
        }
    }
    else {
        admisc::stopError(
            "Theory should be a SOP expression.",
            ... = ...
        )
    }

    noflevels <- model$tt$noflevels
    conditions <- model$tt$options$conditions
    snames <- conditions
    if (model$tt$options$use.letters) {
        snames <- colnames(model$primes)
    }
    level.values <- model$tt$level.values
    fit.data <- model$tt$initial.data
    if (length(level.values)) {
        fit.data[names(level.values)] <- model$tt$recoded.data[names(level.values)]
        names(level.values) <- snames[match(names(level.values), conditions)]
    }
    if (model$tt$options$use.letters) {
        fit.data <- fit.data[, conditions, drop = FALSE]
        names(fit.data) <- snames
    }
    fit.theory <- recodeLevelExpressions(theory, level.values)

    pims <- model$pims

    if (is.element("i.sol", names(model))) {
        pims <- lapply(model$i.sol, function(x) x$pims)
        names(pims) <- NULL
        pims <- do.call("cbind", pims)

        solutions <- lapply(model$i.sol, function(x) x$solution)
    }
    else {
        solutions <- list(model$solution)
        if (identical(model$options$include, "")) {
            # conservative solution
            if (length(solutions[[1]][[1]]) > 2) {
                message("Warning: the negation of the conservative solution is potentially computer intensive.")
            }
        }
    }

    if (!is.null(select)) {
        if (!is.atomic(select) || !(is.numeric(select) | is.character(select))) {
            admisc::stopError(
                "Argument 'select' should be a numerical or character vector.",
                ... = ...
            )
        }

        if (is.character(select)) {
            if (!all(is.element(select, names(solutions)))) {
                admisc::stopError(
                    "Component specified with 'select' not found.",
                    ... = ...
                )
            }
        } else if (is.numeric(select)) {
            if (any(select > length(solutions))) {
                admisc::stopError(
                    "Numbers in 'select' greater than number of existing solutions.",
                    ... = ...
                )
            }
        }

        solutions <- solutions[select]
    }

    if (max(unlist(lapply(solutions, function(x) sapply(x, length)))) > 4) {
        message("Warning: the negation of the such model(s) is potentially computer intensive.")
    }

    models <- unlist(lapply(solutions, function(x) unlist(lapply(x, paste, collapse = " + "))))
    slengths <- unlist(lapply(solutions, length))

    if (is.null(names(solutions))) {
        names(models) <- "M"
        if (slengths > 1) {
            names(models) <- paste("M", seq(slengths), sep = "")
        }
    }
    else {
        mnum <- unlist(lapply(slengths, function(x) {
            mnum <- ""
            if (x > 1) {
                mnum <- seq(x)
            }
            paste("M", mnum, sep = "")
        }))
        names(models) <- paste(mnum, rep(names(solutions), slengths), sep = "-")
    }

    result <- intersections <- vector(mode = "list", length = length(models))
    arglist <- list(snames = snames, noflevels = noflevels)

    for (i in seq(length(models))) {
        expression <- models[i]
        cpims <- pims[, unlist(strsplit(expression, split = " \\+ ")), drop = FALSE]
        fit.expression <- recodeLevelExpressions(expression, level.values)
        cpims$model <- admisc::compute(fit.expression, data = fit.data)

        testheory <- admisc::tryCatchWEM(
            cpims$theory <- admisc::compute(
                fit.theory,
                data = fit.data,
                enter = ""
            )
        )

        if (!is.null(testheory$error)) {
            if (grepl("multi-value", testheory$error)) {
                admisc::stopError(
                    "Theory expression should be specified in multi-value notation.",
                    ... = ...
                )
            }
        }

        intersections <- rep("", 4)

        negtheory <- invert(
            fit.theory, snames = snames, noflevels = noflevels, simplify = !length(level.values)
        )[[1]][1]
        negexp <- invert(
            fit.expression, snames = snames, noflevels = noflevels, simplify = !length(level.values)
        )[[1]][1]

        intersections[1] <- do.call(
            admisc::intersection,
            c(
                list(fit.theory, fit.expression),
                arglist
            )
        )

        intersections[2] <- do.call(
            admisc::intersection,
            c(
                list(
                    negtheory,
                    fit.expression
                ),
                arglist
            )
        )

        intersections[3] <- do.call(
            admisc::intersection,
            c(
                list(
                    fit.theory,
                    negexp
                ),
                arglist
            )
        )

        intersections[4] <- do.call(
            admisc::intersection,
            c(
                list(
                    negtheory,
                    negexp
                ),
                arglist
            )
        )

        intnms <- c("model*theory", "model*~theory", "~model*theory", "~model*~theory")

        for (nm in seq(4)) {
            int <- intersections[nm]
            if (int == "") {
                cpims[[intnms[nm]]] <- rep(0, nrow(model$tt$initial.data))
            }
            else {
                cpims[[intnms[nm]]] <- admisc::compute(int, data = fit.data)
            }
        }

        intersections[intersections == ""] <- "-"
        intersections <- recodeLevelExpressions(intersections, level.values, restore = TRUE)
        names(intersections) <- intnms

        if (length(level.values) || grepl(mvregexp, model$tt$options$outcome)) {
            recdata <- model$tt$recoded.data
            fitted.outcome <- as.numeric(recdata[[ncol(recdata)]])
            neg.out <- FALSE
        }
        else {
            fitted.outcome <- as.numeric(
                model$tt$initial.data[, admisc::notilde(model$tt$options$outcome)]
            )
            neg.out <- admisc::hastilde(model$tt$options$outcome)
        }
        pofobj <- pof(
            cpims,
            fitted.outcome,
            relation = "sufficiency",
            neg.out = neg.out
        )

        pofobj$incl.cov <- pofobj$incl.cov[, 1:3]
        pofobj$incl.cov[is.na(pofobj$incl.cov[, 1]), 3] <- NA

        pofobj$modelfit <- list(
            model = expression,
            theory = theory,
            intersections = intersections
        )

        result[[i]] <- pofobj
    }

    if (length(result) == 1) {
        return(result[[1]])
    }

    return(structure(result, class = "QCA_modelFit"))
}
