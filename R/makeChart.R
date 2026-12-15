`makeChart` <- function(
    primes = "", configs = "", snames = "", mv = FALSE, collapse = "*", ...
) {


    primes <- admisc::recreate(substitute(primes))
    configs <- admisc::recreate(substitute(configs))
    snames <- admisc::recreate(substitute(snames))

    prmat <- is.matrix(primes)
    comat <- is.matrix(configs)
    
    dots <- list(...)

    curly <- ifelse(is.null(dots$curly), FALSE, dots$curly)

    if (prmat & comat) {

        if (!(is.numeric(primes) & is.numeric(configs))) {
            admisc::stopError(
                "Matrices have to be numeric.", ... = ...
            )
        }

        if (any(primes < 0) | any(configs < 0)) {
            admisc::stopError(
                "Matrix values have to be non-negative.", ... = ...
            )
        }

        ### bug fix 22.09.2017, when function minimize returns a complete Boolean elimination
        # due to a complete truth table being fed into the QMS for c.sol
        # example from Michael Baumgartner
        # if (!is.element("getSolution", unlist(lapply(lapply(sys.calls(), as.character), "[[", 1)))) {
        if (
            !is.element("getSolution", names(dots)) &&
            (
                any(rowSums(primes) == 0) || any(rowSums(configs) == 0)
            )
        ) {
            admisc::stopError(
                "Matrices have to be specified at implicants level.", ... = ...
            )
            
        }

        if (sum(primes) == 0) {
            mtrx <- matrix(nrow = 0, ncol = nrow(configs))
        }
        else {
            if (ncol(primes) == ncol(configs)) {
                # Zero leaves a condition unspecified. Each other level rules
                # out all configurations with a different value in this column.
                mtrx <- matrix(TRUE, nrow = nrow(primes), ncol = nrow(configs))
                for (j in seq_len(ncol(primes))) {
                    values <- primes[, j]
                    for (level in unique(values[values > 0])) {
                        mtrx[values == level, configs[, j] != level] <- FALSE
                    }
                }
            }
            else {
                # Temporal expressions can omit condition columns.
                mtrx <- matrix(FALSE, nrow = nrow(primes), ncol = nrow(configs))
                for (i in seq_len(nrow(primes))) {
                    specified <- primes[i, ] > 0
                    mtrx[i, ] <- apply(configs, 1, function(y) {
                        all(primes[i, specified] == y[specified])
                    })
                }
            }

            rownames(mtrx) <- admisc::writePIs(
                primes,
                mv = mv,
                collapse = collapse,
                curly = curly
            )
        }

        colnames(mtrx) <- admisc::writePIs(
            configs,
            mv = mv,
            collapse = collapse,
            curly = curly
        )

        class(mtrx) <- c("matrix", "pic")
        return(mtrx)
        
    }
    else if (!prmat & !comat) {
        
        if (!identical(snames, "")) {
            if (length(snames) == 1 & is.character(snames)) {
                snames <- admisc::splitstr(snames)
            }
        }

        noflevels <- dots$noflevels
        if (!identical(snames, "") && is.null(noflevels)) {
            noflevels <- rep(2, length(snames))
        }

        # noflevels is redundant, but solves a bug with the GUI, via findRows/minimize
        tconfigs <- attr(
            admisc::translate(
                expression = configs,
                snames = snames,
                noflevels = noflevels,
                retlist = TRUE
            ),
            "retlist"
        )

        if (identical(snames, "")) {
            snames <- names(tconfigs[[1]])
        }

        tprimes <- attr(
            admisc::translate(
                expression = primes,
                snames = snames,
                noflevels = noflevels,
                retlist = TRUE
            ),
            "retlist"
        )

        # both primes and configs cannot contain multiple levels

        mtrx <- matrix(
            FALSE,
            nrow = length(tprimes),
            ncol = length(tconfigs)
        )

        for (i in seq(nrow(mtrx))) {
            # so we can unlist
            # tp <- unlist(tprimes[[i]])

            for (j in seq(ncol(mtrx))) {
                # tc <- unlist(tconfigs[[j]])
                subset <- TRUE
                s <- 1
                while (subset & s <= length(tprimes[[i]])) {
                    # all(tp[tp >= 0] == tc[tp >= 0])
                    if (tprimes[[i]][[s]] >= 0) {
                        subset <- is.element(
                            tprimes[[i]][[s]],
                            tconfigs[[j]][[s]]
                        )
                    }
                    s <- s + 1
                }
                mtrx[i, j] <- subset
            }
        }

        colnames(mtrx) <- names(tconfigs)
        rownames(mtrx) <- names(tprimes)

        class(mtrx) <- c("matrix", "QCA_pic")
        return(mtrx)
    }
    else {
        admisc::stopError(
            "Both arguments have to be matrices.", ... = ...
        )
    }
}
