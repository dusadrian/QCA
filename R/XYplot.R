`XYplot` <- function(
    x, y, data, relation = "sufficiency", mguides = TRUE,
    jitter = FALSE, clabels = NULL, enhance = FALSE, model = FALSE, ...
) {
    
    # TO DO: add ggplot option

    dots <- list(...)
    funargs <- unlist(lapply(match.call(), deparse)[-1])
    
    if (missing(x)) {
        admisc::stopError(
            "Argument x is mandatory.", ... = ...
        )
    }
    
    xarg <- substitute(x)
    x <- admisc::recreate(xarg)
    if (!missing(y)) {
        y <- admisc::recreate(substitute(y))
    }

    explicit.relation <- !missing(relation)
    if (length(relation) == 1 && nec(relation)) {
        relation <- "necessity"
    }
    else if (length(relation) == 1 && suf(relation)) {
        relation <- "sufficiency"
    }
    else {
        admisc::stopError(
            "The relation should be either \"necessity\" or \"sufficiency\".",
            ... = ...
        )
    }
    
    via.web <- FALSE
    if (length(testarg <- which(names(dots) == "via.web")) > 0) {
        via.web <- dots$via.web
        dots <- dots[-testarg]
    }
    
    
    negated <- logical(2)
    
    xname <- yname <- ""
    minus <- rawToChar(as.raw(c(226, 128, 147)))
    
    fit <- NULL
    if (inherits(x, "QCA_min")) {
        fit <- x
        x <- fit$solution
    }
    else {
        while (
            is.call(xarg) && is.symbol(xarg[[1]]) &&
            is.element(as.character(xarg[[1]]), c("[", "[["))
        ) {
            xarg <- xarg[[2]]
        }
        if (
            is.call(xarg) && identical(xarg[[1]], as.name("$")) &&
            identical(as.character(xarg[[3]]), "solution")
        ) {
            object <- eval.parent(xarg[[2]])
            if (inherits(object, "QCA_min")) {
                fit <- object
            }
        }
    }

    if (!is.null(fit)) {
        if (!length(x) || (is.list(x) && length(x) != 1)) {
            admisc::stopError("Select a single solution to plot.", ... = ...)
        }
        model <- TRUE
        if (missing(data)) {
            data <- fit$tt$initial.data
        }
        if (missing(y)) {
            y <- fit$tt$options$outcome
            if (isTRUE(fit$tt$options$neg.out)) {
                y <- paste0("~", y)
            }
        }
        x <- paste(unlist(x), collapse = " + ")
    }
    
    
    if (!is.data.frame(x) & !is.matrix(x) & !missing(y)) {
        testit <- capture.output(tryCatch(eval(y), error = function(e) e))
        if (length(testit) == 1 & is.character(testit)) {
            if (grepl("Error", testit)) {
                y <- as.vector(funargs["y"])
            }
        }
    }
    
    
    if (is.character(x)) {
        
        if (length(x) == 1) {
            x <- admisc::splitstr(x)
        }
        
        if (length(x) == 1) {
            
            arrow <- regmatches(x, regexpr("->|=>|<-|<=", x))
            if (length(arrow) > 0) {
                arrow.relation <- ifelse(
                    is.element(arrow, c("->", "=>")), "sufficiency", "necessity"
                )
                if (explicit.relation && relation != arrow.relation) {
                    admisc::stopError(
                        "The arrow and the argument <relation> specify different relations.",
                        ... = ...
                    )
                }
                relation <- arrow.relation
                x <- unlist(strsplit(x, split = arrow, fixed = TRUE))
                y <- admisc::trimstr(x[2])
                x <- admisc::trimstr(x[1])
            }
            
            if (missing(y)) {
                admisc::stopError(
                    "The outcome's name is missing.", ... = ...
                )
            }
            else if (!is.character(y) && !is.numeric(y)) {
                # x and y need not necessarily be data columns,
                # they might be individual objects as well
                admisc::stopError(
                    "Unknown <x> and/or <y> arguments.", ... = ...
                )
            }
        }
        else {
            if (!missing(y)) {
                if (is.data.frame(y)) {
                    data <- y
                }
            }
            
            y <- x[2]
            x <- x[1]
        }
        
        
        if (missing(data)) {
            admisc::stopError(
                "Data is missing.", ... = ...
            )
        }
        else {
            verify.qca(data)
        }
        
        # xname <- gsub("-", minus, as.character(parse(text = x)))
        # yname <- gsub("-", minus, as.character(parse(text = y)))
        
        xname <- as.character(parse(text = x))
        yname <- "Y"
        expressions <- x
        if (is.character(y)) {
            yname <- as.character(parse(text = y))
            expressions <- c(x, y)
        }
        expressions <- gsub(minus, "-", gsub("[[:space:]]", "", expressions))
        if (any(checks <- grepl("1-", expressions) & !startsWith(expressions, "1-"))) {
            admisc::stopError(
                paste0(
                    "Incorrect expression in \"",
                    paste(
                        expressions[checks],
                        collapse = "\" and \""
                    ),
                    "\"."
                ),
                ... = ...
            )
        }
        
        x <- admisc::compute(expressions[1], data = data)
        if (length(expressions) == 2) {
            y <- admisc::compute(expressions[2], data = data)
        }
        
    }
    else if (is.data.frame(x) | is.matrix(x)) {
        
        verify.qca(as.data.frame(x))
        
        if (ncol(x) < 2) {
            admisc::stopError(
                "At least two columns are needed.", ... = ...
            )
        }
        xname <- colnames(x)[1]
        yname <- colnames(x)[2]
        y <- x[, 2]
        x <- x[, 1]
    }
    else if (!missing(y)) {
        
        if (length(x) > 1 & is.numeric(x)) { # X is a numerical vector
            
            ## sanity checks oneminus
            oneminus <- identical(unname(substring(gsub("[[:space:]]", "", funargs[1]), 1, 2)), "1-")
            if (any((admisc::hastilde(funargs[1])    & !admisc::tilde1st(funargs[1])) | 
                    (grepl("1-", funargs[1]) & !oneminus)
                   )) {
                admisc::stopError(
                    paste0("Incorrect expression in \"", funargs[1], "\"."),
                    ... = ...
                )
            }
            
            negated[1] <- oneminus | admisc::tilde1st(funargs[1])
            xname <- "X"
            tc <- capture.output(
                tryCatch(
                    admisc::getName(funargs[1]),
                    error = function(e) e,
                    warning = function(w) w
                )
            )
            if (!grepl("simpleError", tc)) {
                xname <- admisc::notilde(admisc::getName(funargs[1]))
            }
        }
        
        if (length(y) > 1 & is.numeric(y)) { # Y is a numeric vector
            
            oneminus <- identical(unname(substring(gsub("[[:space:]]", "", funargs[2]), 1, 2)), "1-")
            if (any((admisc::hastilde(funargs[2])    & !admisc::tilde1st(funargs[2])) | 
                    (grepl("1-", funargs[2]) & !oneminus)
                   )) {
                admisc::stopError(
                    paste0("Incorrect expression in \"", funargs[2], "\"."),
                    ... = ...
                )
            }
            
            
            negated[2] <- oneminus | admisc::tilde1st(funargs[2])
            yname <- "Y"
            tc <- capture.output(
                tryCatch(
                    admisc::getName(funargs[2]),
                    error = function(e) e,
                    warning = function(w) w
                )
            )
            if (!grepl("simpleError", tc)) {
                yname <- admisc::notilde(admisc::getName(funargs[2]))
            }
        }
        
        if (length(y) == 1 & is.character(y)) {
            if (missing(data)) {
                admisc::stopError(
                    "Data is missing.", ... = ...
                )
            }
            else {
                verify.qca(data)
            }
            
            # yname <- gsub("-", minus, as.character(parse(text = y)))
            yname <- as.character(parse(text = y))
            
            y <- gsub(minus, "-", gsub("[[:space:]]", "", y))
            negated[2] <- identical(unname(substring(y, 1, 2)), "1-")
            
            if (grepl("1-", y) & !negated[2]) {
                admisc::stopError(
                    paste0("Incorrect expression in \"", y, "\"."),
                    ... = ...
                )
            }
            
            y <- admisc::compute(y, data = data)
            
            negated[2] <- FALSE
        }
    }
    else {
        admisc::stopError(
            "Either a dataframe with two columns or two vectors are needed.",
            ... = ...
        )
    }
    
    
    # x and y should be bound between 0 and 1
    if (any(x > 1) | any(y > 1)) {
        admisc::stopError(
            "Values should be bound between 0 and 1.", ... = ...
        )
    }
    
    xcopy <- x
    ycopy <- y

    if (is.element("QCA_fuzzy", class(xcopy))) {
        attributes(xcopy) <- NULL
    }

    if (is.element("QCA_fuzzy", class(ycopy))) {
        attributes(ycopy) <- NULL
    }
    
    
    jitfactor <- 0.01
    jitamount <- 0.01
    cexaxis <- 0.8
    hadj <- 1.1
    padj <- 0
    linex <- 1.75
    liney <- 2
    linet <- 1.5
    
    pch <- rep(21, length(x))
    cexpoints <- rep(0.8, length(x))
    bgpoints <- rep("#707070", length(x)) # "#ababab"
    # colpoints <- "#000000" # or "#707070"
    
    
    if (length(testarg <- which(names(dots) == "pch")) > 0) {
        pch <- dots$pch
        if (length(pch) == 1) {
            pch <- rep(pch, length(x))
        }
        else {
            if (length(pch) != length(x)) {
                admisc::stopError(
                    sprintf(
                        "Length of argument \"pch\" different from the %s.",
                        ifelse(
                            missing(data),
                            "length of \"x\"",
                            "number of rows in the data"
                        )
                    ),
                    ... = ...
                )
            }
        }
        dots <- dots[-testarg]
    }
    
    if (length(testarg <- which(names(dots) == "cex")) > 0) {
        cexpoints <- dots$cex
        if (length(cexpoints) == 1) {
            cexpoints <- rep(cexpoints, length(x))
        }
        else {
            if (length(cexpoints) != length(x)) {
                admisc::stopError(
                    sprintf(
                        "Length of argument \"cex\" different from the %s.",
                        ifelse(
                            missing(data),
                            "length of \"x\"",
                            "number of rows in the data"
                        )
                    ),
                    ... = ...
                )
            }
        }
        dots <- dots[-testarg]
    }
    
    bginput <- is.element("bg", names(dots))
    if (length(testarg <- which(names(dots) == "bg")) > 0) {
        bgpoints <- dots$bg
        if (length(bgpoints) == 1) {
            bgpoints <- rep(bgpoints, length(x))
        }
        else {
            if (length(bgpoints) != length(x)) {
                admisc::stopError(
                    sprintf(
                        "Length of argument \"bg\" different from the %s.",
                        ifelse(
                            missing(data),
                            "length of \"x\"",
                            "number of rows in the data"
                        )
                    ),
                    ... = ...
                )
            }
        }
        dots <- dots[-testarg]
    }
    
    if (length(testarg <- which(names(dots) == "factor")) > 0) {
        jitfactor <- dots$factor
        dots <- dots[-testarg]
    }
    
    if (length(testarg <- which(names(dots) == "amount")) > 0) {
        jitamount <- dots$amount
        dots <- dots[-testarg]
    }
    
    # if (length(testarg <- which(names(dots) == "col")) > 0) {
    #     colpoints <- dots$col
    #     dots <- dots[-testarg]
    # }
    
    if (length(testarg <- which(names(dots) == "hadj")) > 0) {
        hadj <- dots$hadj
        dots <- dots[-testarg]
    }
    
    if (length(testarg <- which(names(dots) == "padj")) > 0) {
        padj <- dots$padj
        dots <- dots[-testarg]
    }
    
    if (length(testarg <- which(names(dots) == "line")) > 0) {
        linex <- dots$line[1]
        liney <- ifelse(is.na(dots$line[2]), dots$line[1], dots$line[2])
        linet <- ifelse(is.na(dots$line[3]), dots$line[1], dots$line[3])
        dots <- dots[-testarg]
    }
    
    
    # cases <- rep(TRUE, length(x))
    
    # if (is.logical(clabels) & !missing(data) & !enhance) {
    #     clabels <- rownames(data)[clabels]
        # clabels[!cases] <- ""
    # }
    
    if (!is.null(clabels)) {
        
        if (is.numeric(clabels)) {
            if (length(clabels) < length(x)) {
                if (all(clabels <= length(x))) {
                    rownms <- rep("", length(x))
                    rownms[clabels] <- clabels
                    clabels <- rownms
                }
                else {
                    admisc::stopError(
                        "Values in the argument <clabels> outside the data rows.",
                        ... = ...
                    )
                }
            }
            clabels <- as.character(clabels)
        }
        
        if (length(clabels) != length(x)) {
            admisc::stopError(
                sprintf(
                    "Length of argument <clabels> larger than %s.",
                    ifelse(
                        missing(data),
                        "length of <x>",
                        "number of rows in the data"
                    )
                ),
                ... = ...
            )
        }
        
        if (is.logical(clabels)) {
            if (missing(data)) {
                rownms <- seq(length(x))
            }
            else {
                rownms <- rownames(data)
            }
            
            rownms[!clabels] <- ""
            clabels <- rownms
        }
    }
    
    cexlabels <- cexpoints
    
    if (enhance) {
        
        if (is.null(clabels)) {
            caselabels <- rep("", length(x))
        }
        
        if (relation == "sufficiency") {
            # zone 1
            if (any(selection <- x >= 0.5 & y >= 0.5 & x <= y)) {
                if (is.null(clabels) & !model) {
                    if (missing(data)) {
                        caselabels[selection] <- which(selection)
                    }
                    else {
                        caselabels[selection] <- rownames(data)[selection]
                    }
                }
                xs <- x[selection]
                ys <- y[selection]
                pch[which(selection)][which.min((ys - xs)/xs)] <- 3
            }
            
            # zone 2
            if (any(selection <- x >= 0.5 & y >= 0.5 & x > y)) {
                if (is.null(clabels) & !model) {
                    if (missing(data)) {
                        caselabels[selection] <- which(selection)
                    }
                    else {
                        caselabels[selection] <- rownames(data)[selection]
                    }
                }
                
                if (!bginput) {
                    bgpoints[selection] <- "#cccccc"
                }
            }
            
            # zone 3
            if (any(selection <- x >= 0.5 & y < 0.5)) {
                xs <- x[selection]
                ys <- y[selection]
                pch[selection] <- 23
                
                if (!bginput) {
                    bgpoints[which(selection)][
                        which.min(1 - (ys - xs)/xs)
                    ] <- "#cccccc"
                }
            }
            
            # zone 4
            if (any(selection <- x < 0.5 & y < 0.5)) {
                if (is.null(clabels) & model) {
                    if (missing(data)) {
                        caselabels[selection] <- which(selection)
                    }
                    else {
                        caselabels[selection] <- rownames(data)[selection]
                    }
                }
                cexpoints[selection] <- 0.875 * cexpoints[selection]
                pch[selection] <- 24
                
                if (!bginput) {
                    bgpoints[selection] <- "#cccccc"
                }
            }
            
            # zone 5
            if (any(selection <- x < 0.5 & y >= 0.5)) {
                if (is.null(clabels) & model) {
                    if (missing(data)) {
                        caselabels[selection] <- which(selection)
                    }
                    else {
                        caselabels[selection] <- rownames(data)[selection]
                    }
                }
                pch[selection] <- 22
                
                if (!bginput) {
                    bgpoints[selection] <- "#cccccc"
                }
            }
        }
        
        
        if (is.null(clabels)) {
            clabels <- caselabels
        }
    }
    
    
    if (jitter) {
        x <- jitter(x, jitfactor, jitamount)
        y <- jitter(y, jitfactor, jitamount)
    }
    
    coordinates <- list(x = x, y = y)
    toplot <- coordinates
    
    xlabel <- paste0(ifelse(negated[1], "~", ""), xname)
    ylabel <- paste0(ifelse(negated[2], "~", ""), yname)
    
    if (model) xlabel <- "MODEL"
    
    if (length(testarg <- which(names(dots) == "xlab")) > 0) {
        xlabel <- dots$xlab
        dots <- dots[-testarg]
    }
    
    if (length(testarg <- which(names(dots) == "ylab")) > 0) {
        ylabel <- dots$ylab
        dots <- dots[-testarg]
    }
    
    if (length(testarg <- which(names(dots) == "cex.axis")) > 0) {
        cexaxis <- dots$cex.axis
        dots <- dots[-testarg]
    }
    
    toplot$type <- "n"
    toplot$xlim <- c(0, 1)
    toplot$ylim <- c(0, 1)
    toplot$xlab <- ""
    toplot$ylab <- ""
    toplot$axes <- FALSE
    
    if (length(dots) > 0) {
        toplot <- c(toplot, dots)
    }
    
    
    par(mar = c(3, 3.1, 2.5, 0.5), cex.axis = cexaxis, tck = -.015,
        las = 1, xpd = FALSE, mgp = c(1.5, 0.5, 0))
    suppressWarnings(do.call("plot", toplot))
    
    box()
    axis(1, xaxp = c(0, 1, 10), padj = padj)
    axis(2, yaxp = c(0, 1, 10), hadj = hadj)
    
    
    
    
    title(xlab = xlabel, cex.lab = cexaxis + 0.1, font.lab = 2, line = linex)
	
    title(ylab = ylabel, cex.lab = cexaxis + 0.1, font.lab = 2, line = liney)
    
	title(
        main = paste(
            ifelse(
                nec(relation),
                "Necessity",
                "Sufficiency"
            ),
            "relation"
            ),
        cex.main = cexaxis/0.8,
        font.main = 2,
        line = linet
    )
    
    if (mguides) {
        abline(v = .5, lty = 2, col = "gray")
        abline(h = .5, lty = 2, col = "gray")
    }
    
    abline(0, 1, col = "gray")
    
    plotpoints <- list(
        x,
        y,
        pch = pch,
        cex = cexpoints,
        bg = bgpoints
    ) # , col = colpoints
    
    suppressWarnings(do.call("points", c(plotpoints, dots)))

    inclcov <- as.numeric(pof(
        setms = xcopy,
        outcome = ycopy,
        relation = relation
    )$incl.cov[1, 1:3])
    inclcov <- ifelse(is.na(inclcov), "NA", sprintf("%.3f", round(inclcov, 3)))
    
    mtext(
        paste(
            c(
                "Inclusion:",
                "Coverage:",
                ifelse(nec(relation), "Relevance:", "PRI:")
            ),
            inclcov[c(1, 3, 2)],
            collapse = "   "
        ),
        at = 0,
        adj = 0,
        cex = cexaxis
    )
    
    cexl <- ifelse(any(names(dots) == "cex"), dots$cex, 1)
    srtl <- ifelse(any(names(dots) == "srt"), dots$srt, 0)
    
    if (!is.null(clabels)) {
        # clabels[!cases] <- ""
        text(
            x,
            y + 0.02,
            labels = clabels,
            srt = srtl,
            cex = cexlabels * cexl
        )
    }

    return(invisible(coordinates))
}
