\name{filterCases}
\alias{filterCases}
\title{Select cases and preserve calibrated condition levels}
\description{
Select cases by outcome membership, a logical expression, or both.
The resulting data frame retains the original multivalue condition levels
for use in \code{\link{truthTable}()}.
}
\usage{
filterCases(data, outcome, incl.cut = 1, subset)
}
\arguments{
  \item{data}{A data frame.}
  \item{outcome}{Optional name of a numeric outcome column with memberships
    between 0 and 1. Accepts a bare column name or a character string.}
  \item{incl.cut}{Minimum outcome membership for a case to be selected,
    including cases equal to the cutoff. Used when an outcome is supplied.}
  \item{subset}{Optional logical expression evaluated in the data frame.
    Cases with a missing value in the selection are omitted.}
}
\details{
The outcome cutoff applies to individual cases. When both an outcome and a
subset are supplied, a case must meet both criteria.

The distinct calibrated values of numeric multivalue conditions are determined
before selecting cases. If a multi-value condition has values 0, 2 and 9 in
the full panel and only 0 and 2 in the selected year, the complete truth table
still contains rows for the value 9 with zero cases. Both \code{subset()} and
\code{filterCases()} select the same cases for that year. With an ordinary
numeric column, \code{subset()} leaves the truth table to infer the categories
from the selected rows. Successive calls to \code{filterCases()} retain the
full set of values.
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
year.only <- subset(panel, year == 2020)
panel.slice <- filterCases(panel, subset = year == 2020)

tt.year <- truthTable(year.only, Y, c(A, B), complete = TRUE)
tt.panel <- truthTable(panel.slice, Y, c(A, B), complete = TRUE)
tt.year$tt[, c("A", "B", "n", "OUT")]
tt.panel$tt[, c("A", "B", "n", "OUT")]

eligible <- filterCases(panel, Y, incl.cut = 0.75)
}
