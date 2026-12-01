`caseDiagnostics` <- function(expression, data, solution = FALSE, model = NULL, branch = NULL) {

    if (missing(expression)) {
        admisc::stopError("Supply a relation or a minimization result.")
    }

    expression <- admisc::recreate(substitute(expression), envir = parent.frame())
    fitted <- inherits(expression, "QCA_min")

    if (fitted) {
        if (!missing(data) || (!missing(solution) && !isTRUE(solution))) {
            admisc::stopError("A fitted solution uses its saved data and is assessed as a whole solution.")
        }

        fit <- expression
        selected <- fit

        if (!is.null(branch)) {
            if (
                !is.character(branch) || length(branch) != 1 ||
                !is.element(branch, names(fit$i.sol))
            ) {
                admisc::stopError("Supply the name of an intermediate solution branch.")
            }
            selected <- fit$i.sol[[branch]]
        }

        models <- selected$solution

        if (!is.list(models) || !length(models)) {
            admisc::stopError("The result contains no selectable models.")
        }

        if (is.null(model) && length(models) == 1) {
            model <- 1L
        }

        if (is.character(model) && length(model) == 1) {
            model <- match(model, paste0("M", seq_along(models)))
        }

        if (
            !is.numeric(model) || length(model) != 1 || !is.finite(model) ||
            model < 1 || model > length(models) || model != floor(model)
        ) {
            admisc::stopError(paste0("Select a model from 1 to ", length(models), "."))
        }

        model <- as.integer(model)
        terms <- models[[model]]
        data <- fit$tt$recoded.data
        pims <- selected$pims

        if (
            !is.data.frame(data) || !nrow(data) || !ncol(data) ||
            !length(terms) || !all(is.element(terms, colnames(pims))) ||
            !setequal(rownames(data), rownames(pims)) || anyDuplicated(rownames(pims))
        ) {
            admisc::stopError("The saved case or term memberships are incomplete.")
        }

        pims <- as.data.frame(pims)[rownames(data), terms, drop = FALSE]
        x <- do.call(pmax, unname(as.list(pims)))
        y <- data[[ncol(data)]]
        outcome <- fit$tt$options$outcome

        if (isTRUE(fit$tt$options$neg.out)) {
            if (grepl("[+*]", outcome)) {
                outcome <- paste0("~(", outcome, ")")
            }
            else if (!startsWith(outcome, "~")) {
                outcome <- paste0("~", outcome)
            }
        }

        parts <- c(paste(terms, collapse = " + "), outcome)
        relation <- "sufficiency"
        solution <- TRUE
    }
    else {
        if (missing(data)) {
            admisc::stopError("Supply calibrated data for the relation.")
        }

        if (!is.null(model) || !is.null(branch)) {
            admisc::stopError("Model and branch selection require a minimization result.")
        }

        if (
            !is.character(expression) || length(expression) != 1 ||
            is.na(expression) || !nzchar(trimws(expression))
        ) {
            admisc::stopError("Supply one relation as an expression.")
        }

        if (!is.data.frame(data) && !is.matrix(data)) {
            admisc::stopError("Supply a data frame or a matrix.")
        }

        data <- as.data.frame(data)

        if (
            !nrow(data) || !ncol(data) || is.null(names(data)) ||
            anyNA(names(data)) || any(!nzchar(names(data))) ||
            anyDuplicated(names(data))
        ) {
            admisc::stopError("Data must have cases and unique, nonempty column names.")
        }

        if (!is.logical(solution) || length(solution) != 1 || is.na(solution)) {
            admisc::stopError("Argument <solution> must be TRUE or FALSE.")
        }

        arrows <- gregexpr("->|=>|<-|<=", expression)[[1]]

        if (length(arrows) != 1 || arrows[1] < 1 || grepl("<->|<=>", expression)) {
            admisc::stopError("Specify one relation using ->, =>, <- or <=.")
        }

        arrow <- regmatches(expression, list(arrows))[[1]]
        parts <- strsplit(expression, arrow, fixed = TRUE)[[1]]

        if (length(parts) != 2 || any(!nzchar(trimws(parts)))) {
            admisc::stopError("Specify an expression and an outcome on either side of the arrow.")
        }

        parts <- trimws(parts)
        relation <- ifelse(is.element(arrow, c("->", "=>")), "sufficiency", "necessity")

        if (solution && relation != "sufficiency") {
            admisc::stopError("Argument <solution> applies to sufficiency relations.")
        }

        x <- caseMembership(parts[1], data)
        y <- caseMembership(parts[2], data)

    }

    if (
        !is.numeric(x) || !is.numeric(y) ||
        length(x) != nrow(data) || length(y) != nrow(data) ||
        any(is.nan(x)) || any(is.nan(y)) ||
        any(!is.finite(x[!is.na(x)])) || any(!is.finite(y[!is.na(y)])) ||
        any(x < 0 | x > 1, na.rm = TRUE) ||
        any(y < 0 | y > 1, na.rm = TRUE)
    ) {
        admisc::stopError("Expressions must yield memberships between 0 and 1 for each case.")
    }

    x <- as.numeric(x)
    y <- as.numeric(y)
    complete <- !is.na(x) & !is.na(y)
    boundary <- complete & (x == 0.5 | y == 0.5)
    difference <- caseMembershipDifference(x, y)
    quadrant <- caseQuadrant(x, y, difference)

    if (relation == "sufficiency") {
        deficit <- pmax(-difference, 0)
    }
    else {
        deficit <- pmax(difference, 0)
    }

    uncovered <- pmax(difference, 0)

    consistency <- rep(NA_character_, nrow(data))
    consistency[complete & deficit == 0] <- "consistent"
    consistency[complete & deficit > 0 & boundary] <- "crossover"

    in.kind <- complete & !boundary & deficit > 0 &
        ((x > 0.5 & y < 0.5) | (x < 0.5 & y > 0.5))

    consistency[in.kind] <- "deviant in kind"
    consistency[complete & !boundary & deficit > 0 & !in.kind] <- "deviant in degree"

    coverage <- rep(NA_character_, nrow(data))

    if (relation == "sufficiency") {
        coverage[complete & x > 0.5 & y > 0.5] <- "both above 0.5"
        coverage[complete & x < 0.5 & y < 0.5] <- "both below 0.5"
        coverage[quadrant == "lower-right"] <- "set > 0.5, outcome < 0.5"
        poor <- quadrant == "upper-left"
        coverage[poor] <- ifelse(solution, "deviant coverage", "poorly covered")
        coverage[boundary] <- "crossover"
    }

    result <- data.frame(
        case = rownames(data), set = x, outcome = y,
        category = ifelse(deficit > 0, "deviant", "normal"),
        consistency = consistency, deficit = deficit,
        uncovered = uncovered,
        coverage = coverage, crossover = ifelse(complete, boundary, NA),
        quadrant = quadrant,
        stringsAsFactors = FALSE, row.names = NULL
    )

    attr(result, "expression") <- parts
    attr(result, "relation") <- relation
    attr(result, "solution") <- solution

    if (fitted) {
        attr(result, "model") <- model
        attr(result, "branch") <- branch
    }

    class(result) <- c("QCA_cases", "data.frame")
    return(result)
}
