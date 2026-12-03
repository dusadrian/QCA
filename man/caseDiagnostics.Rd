\name{caseDiagnostics}
\alias{caseDiagnostics}
\alias{print.QCA_cases}
\alias{print.QCA_caseComparison}
\title{Examine case memberships in a set relation}
\description{
Examines cases in a necessity or sufficiency relation. Supply a second
relation or revised data to compare the two analyses by case ID.
}
\usage{
caseDiagnostics(expression, data, solution = FALSE, model = NULL, branch = NULL,
                after = NULL)

\method{print}{QCA_cases}(x, n = 6, ..., row.names = FALSE, max = .Machine$integer.max)
\method{print}{QCA_caseComparison}(x, n = 6, ..., row.names = FALSE, max = .Machine$integer.max)
}
\arguments{
  \item{x}{A result from \code{caseDiagnostics()}.}
  \item{n}{Maximum number of cases to print. The default shows the first six
        cases in their current order. Use zero for counts only or \code{Inf}
        for every case. Counts refer to all cases in \code{x}. The preview
        shows the two memberships, consistency, deficit, and the case's
        quadrant on the XY plot. For a comparison it shows the values before
        and after for membership in the set and outcome, consistency and deficit.
        Use \code{as.data.frame(x)} to display
        or export the complete table with its original columns.}
  \item{..., row.names, max}{Additional formatting arguments passed to
        \code{print.data.frame()} for the displayed rows.}
  \item{expression}{One quoted relation, such as \code{"X <- Y"} or
        \code{"A*B + C -> Y"}. The proposed condition or expression is on the
        left and the outcome on the right. \code{=>} and \code{<=} are also
        accepted. In a comparison this is the first relation. Alternatively, supply a fitted \code{minimize()} object
        or the first of two results from \code{caseDiagnostics()}.}
  \item{data}{A data frame or matrix containing the variables used in the
        expression. Expressions can include complements and multi-value
        category specifications supported by \code{admisc::compute()}.
        Omit this argument for a fitted object. When \code{expression} is
        a saved diagnostics result, supply the second result here.}
  \item{solution}{Logical. Set to \code{TRUE} when the left side is the
        complete sufficient solution. A fitted model is automatically assessed
        as a complete sufficient solution.}
  \item{model}{Select one fitted model by its number or label, for example
        \code{2} or \code{"M2"}. Required when the selected component contains
        several alternatives.}
  \item{branch}{For an intermediate solution, supply its exact branch name
        from \code{names(fit$i.sol)}, for example \code{"C1P2"}. The default
        selects from \code{fit$solution}, including when the fit also contains
        intermediate branches.}
  \item{after}{What to compare with the first analysis. A second relation
        uses the original data. A data frame or matrix uses the original
        relation on the supplied cases. To change both, pass
        \code{list(expression = "A*B -> Y", data = revised)}.
        A fitted model or saved diagnostics result uses its own cases.}
}
\details{
The function compares the membership in the left-hand expression, X, with
membership in the outcome, Y. For sufficiency the consistency deficit is
\eqn{\max(X-Y,0)}. For necessity it is \eqn{\max(Y-X,0)}. In both cases
\code{uncovered} is \eqn{\max(Y-X,0)}.

The \code{quadrant} column locates each case on the XY plot. X increases
from left to right and Y from bottom to top. In the upper-right and
lower-left quadrants, \code{(a)} means above the diagonal (Y greater
than X) and \code{(b)} means below (Y less than X). Cases on the
diagonal have the plain quadrant name. The dividing lines between
quadrants are at 0.5 on each axis. A case on either line is labelled \code{"crossover"}.
A missing membership gives \code{NA}.

The \code{category} column groups cases by consistency. A normal case satisfies
the specified inequality. A deviant case violates it. A case with a missing
membership has category \code{NA}.

A violation is in kind when the two memberships lie strictly on opposite
sides of 0.5. A violation is in degree when both lie strictly on the same
side. These two types are mutually exclusive. A violation at an exact
crossover belongs to the deviant category with consistency \code{"crossover"}.
The separate \code{crossover} column also identifies cases on a crossover
that satisfy the numerical relation. Equality on the diagonal is consistent.

For necessity, the lower-right quadrant contains cases with X above 0.5 and
Y below 0.5. These cases satisfy the necessity inequality. Relevance of
Necessity (RoN) is a parameter of fit calculated across cases by \code{\link{pof}}.

For sufficiency, the summary counts cases in the upper-left quadrant
(X below 0.5 and Y above 0.5). The \code{coverage} column identifies them
as poorly covered cases for a path, or as deviant coverage cases for a
whole solution (\code{solution = TRUE}). In the remaining quadrants the label gives the
positions of the two memberships relative to 0.5. For example, two
memberships above 0.5 give the same coverage label whether X exceeds Y
or Y exceeds X. The \code{uncovered} column gives the amount of outcome
membership left uncovered. The function relies on the user to identify the
complete solution. Missing memberships remain in the output, with unavailable
comparisons reported as \code{NA}. When both memberships lie strictly on the
same side of 0.5, differences within eight machine epsilons times the larger
membership are treated as zero to allow for floating-point arithmetic.
Crossover membership is tested exactly.

For fitted models, X is the casewise maximum of the saved prime implicant
memberships for the selected terms. Y is the recoded outcome used to build
the truth table, including its polarity and any selected outcome categories.
The cases follow their saved truth-table data order.

For example, \code{caseDiagnostics("A -> Y", d, after = "A*B -> Y")}
shows what happens to each case when the second condition is added.
With \code{caseDiagnostics("A -> Y", d, after = revised)}, the relation
stays the same and the measurements or cases may differ. This form uses the
first analysis's relation on each dataset. A fitted object is assessed with
its saved memberships. An explicitly supplied \code{solution}, \code{model}
or \code{branch} applies to each analysis computed by the call.
If the two fits need different selections, save each diagnostics result and
use \code{caseDiagnostics(first, second)} to compare them.

The case ID is the original data row name stored in
the \code{case} column. Give the data stable row names before analysis:
automatically assigned row numbers can refer to different cases in two files.
IDs are matched exactly and must be unique, nonmissing and nonempty in each
result. The comparison keeps the order of the first result, followed by
cases found only in the second, in their original order.

The two sets, outcomes and directions are the ones used in the original
analyses. For example, a change from a path to a whole solution can change
a coverage label even when the memberships coincide. Check the meanings
of the two relations when interpreting a difference.
}
\value{
A data frame with one row per case. It contains the case name, expression and
outcome memberships, consistency classification, deficit, uncovered outcome
membership, coverage classification, quadrant, and crossover flag.
The \code{expression}, \code{relation}, and \code{solution} attributes record
the inputs. Fitted results also record the selected \code{model} number and,
for intermediate solutions, the \code{branch} name.

Comparing two results returns a \code{QCA_caseComparison} data frame with
one row per distinct case ID. The \code{presence} column distinguishes
\code{"both"}, \code{"before only"} and \code{"after only"}. For
\code{set}, \code{outcome}, \code{deficit} and \code{uncovered}, the
suffixes \code{.before}, \code{.after} and \code{.change} give the
two values and their signed difference (after minus before). For
\code{category}, \code{consistency}, \code{coverage}, \code{crossover}
and \code{quadrant}, \code{.changed} records whether the two available
values differ. A missing value on either side gives \code{NA} for that
comparison. A case with incomplete measurements can still have
\code{presence = "both"}. The \code{before} and \code{after} attributes
retain the corresponding expression, relation, solution status and any
model or branch selection.
}
\seealso{\code{\link{pof}}, \code{\link{XYplot}}, \code{\link{truthTable}}}
\examples{
d <- data.frame(X = c(.8, .9, .8, .2, .3, .2),
                Y = c(.9, .7, .2, .8, .2, .3),
                row.names = paste0("R", 1:6))
caseDiagnostics("X -> Y", d)
caseDiagnostics("X <- Y", d)
pof("X <- Y", data = d)

# Two explanations for the same cases.
d$Z <- c(.7, .6, .9, .3, .4, .2)
caseDiagnostics("X -> Y", d, after = "X*Z -> Y")

# Same explanation, revised memberships. Only the first analysis contains R3.
revised <- d[c("R2", "R1", "R4", "R5", "R6"), ]
revised["R1", "X"] <- .95
comparison <- caseDiagnostics("X -> Y", d, after = revised)
comparison
as.data.frame(comparison)[c("case", "presence", "set.change", "deficit.change")]
caseDiagnostics("X -> Y", d, solution = TRUE)

tt <- truthTable(CVF, outcome = "PROTEST", incl.cut = 0.85)
fit <- minimize(tt, include = "?")
cases <- caseDiagnostics(fit, model = 2)
print(cases)
print(subset(cases, category == "deviant"), n = 10)
}
\keyword{functions}
