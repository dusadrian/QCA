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
