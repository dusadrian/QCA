\name{filterCases}
\alias{filterCases}
\title{Select cases and preserve calibrated condition levels}
\description{
Select cases by outcome membership, a logical expression, or both.
The resulting data frame retains the original multivalue condition levels
for use in \code{\link{truthTable}()}.
}
\usage{
filterCases(data, subset, outcome, incl.cut = 1)
}
\arguments{
  \item{data}{A data frame.}
  \item{subset}{Optional logical expression evaluated in the data frame.
    Cases with a missing value in the selection are omitted.}
  \item{outcome}{Optional name of a numeric outcome column with memberships
    between 0 and 1. Accepts a bare column name or a character string.}
  \item{incl.cut}{Minimum outcome membership for a case to be selected,
    including cases equal to the cutoff. Used when an outcome is supplied.}
}
\details{
The outcome cutoff applies to individual cases. When both an outcome and a
subset are supplied, a case must meet both criteria.

For an ordinary numeric multivalue condition, \code{filterCases()} infers
the categories from the values in the input data before selecting rows.
If the full panel contains 0, 2 and 9 and the selected year contains only
0 and 2, the complete truth table for that year still contains rows for
9 with zero cases. Successive calls to \code{filterCases()} retain those
categories. With \code{subset()} on an ordinary numeric column, the truth
table infers the categories from the selected rows.

Use \code{declared::declared()} to specify the categories independently of
which values occur in the data. Base \code{subset()} preserves a declaration
that is already attached to a column.
}
\value{
A data frame with the selected rows in input order and their original case
names. Numeric multivalue columns carry their category values, and factors
retain their levels.
}
\examples{
panel <- data.frame(
    year = c(2020, 2020, 2021, 2021),
    A = c(0, 2, 9, 0),
    B = c(1, 1, 0, 0),
    Y = c(1, 1, 0, 0.75)
)
subset2020 <- subset(panel, year == 2020)
filter2020 <- filterCases(panel, year == 2020)

tt_subset <- truthTable(subset2020, Y, c(A, B), complete = TRUE)
tt_filter <- truthTable(filter2020, Y, c(A, B), complete = TRUE)
tt_subset$tt[, c("A", "B", "n", "OUT")]
tt_filter$tt[, c("A", "B", "n", "OUT")]

## Declare the categories explicitly, even though 9 is absent in 2020.
subset2020$A <- declared::declared(
    subset2020$A, labels = c(low = 0, middle = 2, high = 9)
)

tt_declared <- truthTable(subset2020, Y, c(A, B), complete = TRUE)
identical(tt_declared$tt, tt_filter$tt)

eligible <- filterCases(panel, outcome = Y, incl.cut = 0.75)
}
