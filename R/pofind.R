`pofind` <- function(
    data = NULL, outcome = "", conditions = "", relation = "necessity",
    use.labels = FALSE, ..., by = NULL
) {
    
    if (missing(data)) {
        admisc::stopError(
            "Data is missing.", ... = ...
        )
    }

    dots <- list(...)

    if (isTRUE(dots$categorical)) { # backwards compatibility
        use.labels <- TRUE
        dots$categorical <- NULL
    }

    funargs <- lapply(match.call(), deparse)
    outcome <- admisc::recreate(substitute(outcome), colnames(data))
    conditions <- admisc::recreate(substitute(conditions), colnames(data))
    enter <- if (is.element("enter", names(dots))) "" else "\n" # internal
    
    if (!identical(conditions, "")) {
        if (is.character(conditions) & length(conditions) == 1) {
            conditions <- admisc::splitstr(conditions)
            if (length(conditions) == 1) {
                if (grepl(":", conditions)) {
                    # they are already verified as existing columns, in verify.tt()
                    nms <- colnames(data)
                    cs <- unlist(strsplit(conditions, split = ":"))
                    if (!all(is.element(cs, nms))) {
                        admisc::stopError(
                            "Inexisting condition(s) in the sequence.", ... = ...
                        )
                    }
                    conditions <- nms[seq(which(nms == cs[1]), which(nms == cs[2]))]
                }
            }
        }
    }
    
    if (identical(outcome, "")) {
        admisc::stopError(
            "The outcome is missing.", ... = ...
        )
    }
    
        
    if (is.matrix(data)) {
        data <- as.data.frame(data)
    }
    
    group.column <- character()
    if (is.null(by)) {
        verify.qca(data)
    }
    else {
        if (is.character(by) && length(by) == 1L) {
            group.column <- by
        }
        by <- pof_groups(by, data, nrow(data))
        if (is.character(by) && length(by) == 1L) {
            by <- factor(by)
        }
    }
    
    for (i in seq(ncol(data))) {
        if (!is.numeric(data[, i])) {
            if (admisc::possibleNumeric(data[, i])) {
                data[, i] <- admisc::asNumeric(data[, i])
            }
        }
    }
    origoutcome <- outcome

    if (grepl("\\{", outcome)) {
        outcome <- admisc::curlyBrackets(outcome, outside = TRUE)
    }
    else {
        outcome <- admisc::squareBrackets(outcome, outside = TRUE)
    }

    outcome <- admisc::notilde(outcome)
    if (!is.element(outcome, colnames(data))) {
        admisc::stopError(
            "Outcome not found in the data.", ... = ...
        )
    }
    
    if (identical(conditions, "")) {
        conditions <- setdiff(colnames(data), c(outcome, group.column))
    }
    if (is.null(by)) {
        verify.data(data, outcome, conditions)
    }
    else {
        if (!all(is.element(conditions, names(data)))) {
            admisc::stopError("Conditions not found in the data.")
        }
        selected <- data[, c(conditions, outcome), drop = FALSE]
        verify.data(selected[stats::complete.cases(selected), , drop = FALSE], outcome, conditions)
    }

    data <- data[, c(conditions, outcome)]

    condition.data <- data[, conditions, drop = FALSE]
    if (!is.null(by) && anyNA(condition.data)) {
        noflevels <- vapply(condition.data, function(x) {
            observed <- x[!is.na(x)]
            if (!length(observed)) {
                return(2)
            }
            return(admisc::getLevels(observed))
        }, numeric(1))
    }
    else {
        noflevels <- admisc::getInfo(condition.data)$noflevels
    }

    if (any(noflevels > 2)) { # multivalue conditions
        expression <- paste(unlist(lapply(seq(length(conditions)), function(x) {
            values <- sort(unique(data[, conditions[x]]))
            return(
                paste(conditions[x], "[", values, "]", sep = "")
            )
        })), collapse = "+")
    }
    else {
        negconditions <- paste("~", conditions, sep = "")
        expression <- paste(
            negconditions,
            conditions,
            sep = "+",
            collapse = "+"
        )
    }

    # return(list(setms = paste(c(conditions, negconditions), collapse = "+"),
    #                 outcome = origoutcome,
    #                 data = data,
    #                 relation = relation,
    #                 ... = ...))
    
    pofargs <- list(
        setms = expression,
        outcome = origoutcome,
        data = data,
        relation = relation,
        use.labels = use.labels,
        ... = ...
    )
    
    
    pofargs$by <- by
    result <- do.call(pof, pofargs)
    if (!is.null(by)) {
        result$grouped <- result$grouped[result$grouped$term != "expression", , drop = FALSE]
        result$grouped$covU <- NULL
        rownames(result$grouped) <- NULL
    }
    result$incl.cov <- result$incl.cov[-nrow(result$incl.cov), , drop = FALSE]
    result$options$setms <- result$options$setms[, -ncol(result$options$setms), drop = FALSE]
    if (is.element("covU", colnames(result$incl.cov))) {
        result$incl.cov <- result$incl.cov[, setdiff(colnames(result$incl.cov), "covU")]
    }
    
    rownames(result$incl.cov)[seq(length(conditions))] <- paste(
        "",
        rownames(result$incl.cov)[
            seq(length(conditions))
        ]
    )
    
    result$options$data <- funargs$data
    
    return(result)
}
