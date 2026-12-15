\name{minimize}

\alias{minimize}
\alias{eqmcc}

\title{Minimize a truth table}

\description{
This function performs the QCA minimization of an input truth table, or if the
input is a dataset it minimizes a set of causal conditions with
respect to an outcome. Three minimization methods are available: the classical
Quine-McCluskey, the enhanced Quine-McCluskey and the latest Consistency Cubes
algorithm that is built for performance.

All algorithms return the same, exact solutions, see
\href{https://journal.r-project.org/articles/RJ-2018-080/}{Dusa (2018)}
and \href{https://www.tandfonline.com/doi/full/10.1080/0022250X.2014.897949}{Dusa and Thiem (2015)}.
}

\usage{
minimize(input, include = "", dir.exp = NULL, details = FALSE, pi.cons = 0,
         sol.cons = 0, all.sol = FALSE, row.dom = FALSE, first.min = FALSE,
         max.comb = 0, use.labels = FALSE, method = "CCubes", ...)
}

\arguments{
  \item{input}{A truth table object (preferred) or a data frame containing
        calibrated causal conditions and an outcome.}
  \item{include}{A vector of other output values to include in the minimization
        process.}
  \item{dir.exp}{Character, a vector of directional expectations to derive the
        intermediate solution.}
  \item{details}{Logical, print more details about the solution.}
  \item{pi.cons}{Numerical fuzzy value between 0 and 1, minimal consistency
        threshold for a prime implicant to be declared as sufficient. CCubes only.}
  \item{sol.cons}{Numerical fuzzy value between 0 and 1, minimal consistency
        threshold for a model to be declared as sufficient. CCubes only.}
  \item{all.sol}{Logical, search for all possible models, including the non-minimal.}
  \item{row.dom}{Logical, perform row dominance in the prime implicants' chart to
        eliminate redundant prime implicants.}
  \item{first.min}{Logical, to return only the very first minimal solution (see
        Details).}
  \item{max.comb}{Numeric real, to limit the size of the PI chart (see Details).}
  \item{use.labels}{Logical, use category labels if present (see Examples).}
  \item{method}{Minimization method, one of "CCubes" (default), or "QMC" the
        classical Quine-McCluskey, or "eQMC" the enhanced Quine-McCluskey.}
  \item{...}{Other arguments, passed to other functions.}
}

\details{
Most of the times, this function takes a truth table object as the \bold{\code{input}}
for the minimization procedure, but the same argument can refer to a data frame
containing calibrated columns.

For the later case, the function \bold{\code{minimize()}} originally had some additional
formal arguments which were sent to the function \bold{\code{\link[QCA]{truthTable}()}}:
\bold{\code{outcome}}, \bold{\code{conditions}}, \bold{\code{n.cut}},
\bold{\code{incl.cut}}, \bold{\code{show.cases}}, \bold{\code{use.letters}} and
\bold{\code{inf.test}}.

All of these parameters are still possible with function \bold{\code{minimize()}}, but
since they are sent to the \bold{\code{\link[QCA]{truthTable}()}} function anyway, it is
unnecessary to duplicate their explanation here. The only situation which does need
an additional description relates to the argument \bold{\code{outcome}}, where
unlike \bold{\code{\link[QCA]{truthTable}()}} which accepts a single one, the function
\bold{\code{minimize()}} accepts multiple outcomes and performs a minimization for
each of them (a situation when all columns are considered causal conditions).

The argument \bold{\code{include}} specifies which other truth table rows are
included in the minimization process. Most often, the remainders are included but
any value accepted in the argument \bold{\code{explain}} is also accepted in the
argument \bold{\code{include}}.

The argument \bold{\code{dir.exp}} is used to specify directional expectations, as
described by Ragin (2003). They can be specified using SOP (sum of products)
expressions, which opens up the possibility to experiment with conjunctural
directional expectations. "Don't care" conditions are simply left unspecified.
In positional notation, a dash leaves one condition unspecified. For
example, with conditions A and B, \code{dir.exp = "-, 1"} specifies an
expectation only for B. An intermediate solution requires at least one
directional expectation, so \code{dir.exp = "-, -"} produces an error.
Omit \code{dir.exp} for a conservative solution or use \code{include = "?"}
without \code{dir.exp} for a parsimonious solution.

With 20 or more conditions, a request for an intermediate solution produces a
warning. QCA skips the calculation of simplifying assumptions and the
intermediate solution.

QCA applies Boolean absorption before deriving selection terms. If one
directional expectation describes a subset of another, QCA retains the
larger set. For example, \code{dir.exp = "~A, ~A*B"} is equivalent to
\code{dir.exp = "~A"} in either order. The absorbed conjunction provides
no reason to change \code{B}. If the expectation applies only to the
intersection, specify \code{dir.exp = "~A*B"} on its own. Two expectations
such as \code{~A*B} and \code{~A*C} can share a literal and both remain
effective because neither set contains the other.

For each conservative term contained in a parsimonious term, the latter's
literals are retained. A conjunctural expectation is evaluated as a group
against the conservative term. When the group contradicts that term, its
eligible literals can drop together, including a literal that individually
matches the expectation. A fully satisfied expectation protects its literals
when it overlaps a failed group. The resulting selection term identifies the easy
counterfactuals among the parsimonious solution's simplifying assumptions.

For example, with conservative term \code{A*C*S*~I*~R}, parsimonious term
\code{~I}, and expectations \code{A*C, S*R, ~I}, the selection term is
\code{A*C*~I}. The group \code{A*C} matches, and the group \code{S*R}
contradicts \code{S*~R}. With conservative term \code{~A*~B*~C},
parsimonious term \code{~A}, and expectations \code{~A*B, ~A*C}, the
selection term is \code{~A}, covering the remainders \code{001},
\code{010}, and \code{011} in condition order A, B, C.
For a multi-value condition, \code{B[1]} supports changing B from 0 to 1.
\code{B[1,2]} also supports changing B from 0 to 2.

If at least one of the conditions included in the analysis is multi-value, the
entire \bold{\code{dir.exp}} expression should be specified in multi-value
notation using squared brackets. If a condition X is crisp or fuzzy, the
multi-value notation X[0] is interpreted as its absence, as in the ~X notation.

Activating the \bold{\code{details}} argument has the effect of printing parameters
of fit for each prime implicant and each overall model, the essential prime
implicants being listed in the top part of the table. It also prints the truth
table, in case the argument \bold{\code{input}} has been provided as a data frame
instead of a truth table object.

The default method (when \bold{\code{all.sol = FALSE}}), is to find the minimal number
(\bold{\code{k}}) of prime implicants needed to cover all initial positive output
configurations (minterms), then exhaustively search through all possible disjunctions of
\bold{\code{k}} prime implicants which do cover those configurations.

The minimal number \bold{\code{k}} is determined by solving the set covering problem on
the PI chart. During prime implicant generation, duplicate and dominated coverage
columns are marked and omitted from the chart passed to every solver backend; the
full set of generated PIs remains available for output and solution enumeration. Every
available backend returns a proven minimum. By default, the internal hybrid solver combines
a level-2 Lagrangian relaxation bound with
reduced-cost fixing and a progress-adaptive branch-and-bound search. When that search is
inconclusive, the reduced core is completed by the internal lp_solve backend (see
\bold{\code{\link[QCA]{findmin}()}} for details). Setting \code{hybrid = FALSE} instead uses
an integer programming formulation, solved with the Gurobi library when available or with
the internal lp_solve library otherwise. The choice of backend can therefore
only affect the solving time, never the solutions.

Once the PI chart is constructed using the prime implicants found in the previous
stages, the argument \bold{\code{row.dom}} can be used to further eliminate
irrelevant prime implicants when solving the PI chart, applying the principle of row
dominance: if a prime implicant A covers the same (intial) positive output
configurations as another prime implicant B and in the same time covers
other configurations which B does not cover, then B is irrelevant and eliminated.

A large number of causal conditions (i.e. over 15), combined with a large number of cases
(i.e. hundreds) usually produce a very large number of prime implicants, resulting in a huge
and extremely complex PI chart with sometimes thousands of rows and hundreds of columns.

For such a complex PI chart, even finding a minimum is a formidable task, and exhaustively
solving it is very likely impossible in polynomial time. For this reason, after each level
of complexity the CCubes algorithm determines if the PI chart is too difficult, by
calculating the total number of combinations of minimum \bold{\code{k}} PIs necessary to
cover all columns.

The argument \bold{\code{max.comb}} controls this maximum number of combinations. It is a
rational number counted in (fractions of) billions, defaulted at zero to signal searching
to the maximum possible extent. If the total number of combinations exceeds a positive
value of \bold{\code{max.comb}}, the PI chart is determined as too complex, the search is
stopped and CCubes attempts to return all possible models using the PIs from the previous
levels of complexity, when the PI chart was still not too complex.

In the extreme situation even this is not feasible, the argument \bold{\code{first.min}}
controls returning only one (the very first found) minimal model, if at all possible.

For ordinary truth-table minimization, CCubes uses one stalled complexity level
as a trigger for exact checks. With \bold{\code{first.min = TRUE}}, a bounded
weighted integer search and a native SAT solver check whether a smaller binary
cover can exist. A one-term cover is already minimal for a nonempty outcome.
When the check finds a smaller cover is possible, generation continues so that the
systematic chart contains the terms needed for a minimum model.

With the default \bold{\code{all.sol = FALSE}} and \bold{\code{first.min = FALSE}},
CCubes returns the models tied for the smallest number of terms. On a binary
point table, it may stop generating PIs once it proves both the minimum size
and that every model of that size can be built from the PIs already found.
If the minimum stays unchanged across two levels, a bounded implicit
prime search can jump to longer terms. It finds the positive configurations
left uncovered by the other terms of each minimum cover and generates the
prime implicants that can cover them. Distinct terms with identical coverage
remain eligible. The search also checks for a one-term solution when an
empty level precedes the first cover. These shortcuts apply to unrestricted
binary searches with \code{row.dom = FALSE} and \code{max.comb = 0}.
The returned PI chart can omit terms used only in larger models.
With \bold{\code{all.sol = TRUE}}, the search also includes larger irredundant
models. A proof of the minimum alone cannot stop PI generation in this mode.
If a completeness check is inconclusive, generation continues within the
applicable search limits.
For searches using \bold{\code{pi.cons}} or \bold{\code{sol.cons}}, an
independent finite-domain verifier reconstructs eligible prime implicants from
the truth table and calibrated cases. A complete-family proof may end PI
generation at a stalled level. After model search, the verifier checks a
smallest returned model and exhaustively excludes all smaller PI models.
It uses the same ordered double sums, membership operations and threshold
tolerances as QCA, with no rounded integer weights or floating-point pruning
bounds. With \bold{\code{sol.cons > 0}}, feasibility uses the case-wise union's
consistency and \bold{\code{sol.cov}}; otherwise it requires covering the positive
truth-table rows. The domain consists of eligible prime implicants, not arbitrary
narrower conjunctions that might have better fit.

The returned \bold{\code{certification}} component reports whether minimum size
was independently certified. Its scope is global when PI depth is unrestricted,
or relative to \bold{\code{pi.depth}} otherwise. A minimum-size certificate does
not assert that all returned irredundant models have that size, or that all
minimum models have been enumerated under other search limits. Verification
uses bounded work and memory: exhaustion leaves the existing search and
PI-chart fallbacks, including lp_solve, available and reports an inconclusive
certificate. It never changes an inconclusive check into a minimum claim.

Consistency-based PI generation also respects that depth. In the CCubes search with remainders,
a positive \bold{\code{pi.depth}} imposes a hard limit on the number of conditions
in each prime implicant, regardless of \bold{\code{pi.cons}} or
\bold{\code{all.sol}}. The default \bold{\code{pi.depth = 0}} leaves conjunction
depth unrestricted by the user and retains automatic stopping. A positive limit
can exclude deeper terms and increase the minimum number of terms in a model;
any minimum is then relative to the permitted terms. The limit is respected even
if no cover exists within it. A positive \bold{\code{max.comb}} can also limit
the search.

With \bold{\code{sol.cons > 0}}, model sizes are searched in increasing order,
so the first successful size establishes the minimum for the generated prime
implicants. With \code{all.sol = FALSE}, the search finishes that size to
collect its ties and stops before searching larger sizes. The default
\bold{\code{sol.depth = 0}} leaves model size unrestricted by the user.
With \bold{\code{max.comb = 0}}, consistency-based enumeration stops once
all branches are redundant with accepted models or provably unable to meet the
fit thresholds at any larger size. A size with no new models is not sufficient
to stop. Larger irredundant models remain available with \bold{\code{all.sol = TRUE}}.
A positive \bold{\code{sol.depth}} is an explicit model-size limit. See
\code{\link{causalChain}} for the data-derived upper bound and resource behavior.
This stopping rule concerns consistency-based enumeration, not Petrick's method.

Only CCubes supports the CNA-style consistency thresholds \code{pi.cons}
for prime implicants and \code{sol.cons} for models. A positive value for
either argument requires remainders. Specify \code{include = "?"} or
include \code{"?"} among the requested output values. Otherwise,
\code{minimize()} stops with an error. If the requested method is
\code{"QMC"} or \code{"eQMC"}, \code{minimize()} issues a warning and
switches to \code{"CCubes"}. When both thresholds are zero, the requested
method is unchanged.

When the input is a calibrated data set, \code{minimize()} passes
\code{incl.cut} to \code{\link{truthTable}()}. If omitted, the truth table
uses its default of 1, regardless of \code{pi.cons} and \code{sol.cons}.

These thresholds apply to the parsimonious search. When \code{dir.exp}
is specified, QCA derives each intermediate solution separately using
the easy counterfactuals. The resulting prime implicants and models can
fall below the requested thresholds. Their consistency is reported in
the \code{IC} component of each intermediate solution.
}

\value{
An object of class \code{"qca"} when using a single outcome, or class \code{"mqca"}
when using multiple outcomes. These objects are lists having the following components:

\item{tt}{The truth table object.}
\item{options}{Values for the various options used in the function (including defaults).}
\item{negatives}{The line number(s) of the negative configuration(s).}
\item{initials}{The initial positive configuration(s).}
\item{PIchart}{A list containing the PI chart(s).}
\item{primes}{The prime implicant(s).}
\item{solution}{A list of solution model(s).}
\item{certification}{For consistency-based CCubes searches with returned models,
a list with \code{status} (\code{certified}, \code{inconclusive},
\code{smaller-model-exists}, or \code{verification-failed}), \code{minimum}
(the independently proved size, otherwise \code{NA}), \code{scope}
(\code{global} or \code{pi.depth}), \code{domain}, verification \code{work},
and resource \code{stop} reason.}
\item{essential}{A list of essential PI(s).}
\item{pims}{A list of PI membership scores.}
\item{IC}{The matrix containing the inclusion and coverage scores for the model(s).}
\item{SA}{A list of simplifying assumptions.}
\item{i.sol}{A list of components specific to intermediate model(s), each having
      a PI chart, prime implicant membership scores, (non-simplifying) easy
      counterfactuals and difficult counterfactuals.}
\item{complex}{Flag solutions from a too complex PI chart}
\item{call}{The user's command which produced all these objects and result(s).}
}

\author{
Adrian Dusa
}

\references{
Cebotari, V.; Vink, M.P. (2013) \dQuote{A Configurational Analysis of Ethnic
Protest in Europe}. \emph{International Journal of Comparative Sociology}
vol.54, no.4, pp.298-324, \doi{10.1177/0020715213508567}.

Cebotari, V.; Vink, M.P. (2015) \dQuote{Replication Data for: A configurational
analysis of ethnic protest in Europe}, Harvard Dataverse, V2, \doi{10.7910/DVN/PT2IB9}.

Cronqvist, L.; Berg-Schlosser, D. (2009) \dQuote{Multi-Value QCA (mvQCA)}, in
Rihoux, B.; Ragin, C. (eds.) \emph{Configurational Comparative Methods. Qualitative
Comparative Analysis (QCA) and Related Techniques}, SAGE.

Dusa, A.; Thiem, A. (2015) \dQuote{Enhancing the Minimization of Boolean and
Multivalue Output Functions With eQMC} \emph{Journal of Mathematical Sociology}
vol.39, no.2, pp.92-108,\cr
\doi{10.1080/0022250X.2014.897949}.

Dusa, A. (2018) \dQuote{Consistency Cubes: A Fast, Efficient Method for Boolean
Minimization}, R Journal vol.10, issue 2, pp. 357-370, \doi{10.32614/RJ-2018-080}

Dusa, A. (2019) \emph{QCA with R. A Comprehensive Resource}.
Springer International Publishing, \doi{10.1007/978-3-319-75668-4}.

Ragin, C. (2003) \emph{Recent Advances in Fuzzy-Set Methods and Their Application to
Policy Questions}. WP 2003-9,
\href{https://www.zotero.org/groups/611034/compasss_working_papers/}{COMPASSS Working Papers series}.

Ragin, C. (2009) \dQuote{Qualitative Comparative Analysis Using Fuzzy-Sets (fsQCA)},
in Rihoux, B.; Ragin, C. (eds.) \emph{Configurational Comparative Methods.
Qualitative Comparative Analysis (QCA) and Related Techniques}, SAGE.

Ragin, C.C.; Strand, S.I. (2008) \dQuote{Using Qualitative Comparative
Analysis to Study Causal Order: Comment on Caren and Panofsky (2005).}
\emph{Sociological Methods & Research} vol.36, no.4, pp.431-441,
\doi{10.1177/0049124107313903}.

Rihoux, B.; De Meur, G. (2009) \dQuote{Crisp Sets Qualitative Comparative Analysis
(mvQCA)}, in Rihoux, B.; Ragin, C. (eds.) \emph{Configurational Comparative Methods.
Qualitative Comparative Analysis (QCA) and Related Techniques}, SAGE.

}

\seealso{\code{\link{truthTable}}, \code{\link[admisc]{factorize}}}

\examples{
\dontrun{
# -----
# Lipset binary crisp data

# the associated truth table
ttLC <- truthTable(LC, SURV, sort.by = "incl, n", show.cases = TRUE)
ttLC

# conservative solution (Rihoux & De Meur 2009, p.57)
cLC <- minimize(ttLC)
cLC

# view the Venn diagram for the associated truth table
library(venn)
venn(cLC)

# add details and case names
minimize(ttLC, details = TRUE)

# negating the outcome
ttLCn <- truthTable(LC, ~SURV, sort.by = "incl, n", show.cases = TRUE)
minimize(ttLCn)

# parsimonious solution, positive output
pLC <- minimize(ttLC, include = "?", details = TRUE)
pLC

# the associated simplifying assumptions
pLC$SA

# parsimonious solution, negative output
pLCn <- minimize(ttLCn, include = "?", details = TRUE)
pLCn


# -----
# Lipset multi-value crisp data (Cronqvist & Berg-Schlosser 2009, p.80)

# truth table, conditions all columns from DEV to IND
# note the sequence operator ":"
ttLM <- truthTable(LM, SURV, conditions = DEV:IND,
        sort.by = "incl", show.cases = TRUE)

# conservative solution, positive output
minimize(ttLM, details = TRUE)

# parsimonious solution, positive output
minimize(ttLM, include = "?", details = TRUE)

# negate the outcome
ttLMn <- truthTable(LM, ~SURV, conditions = DEV:IND,
         sort.by = "incl", show.cases = TRUE)

# conservative solution, negative output
minimize(ttLMn, details = TRUE)

# parsimonious solution, positive output
minimize(ttLMn, include = "?", details = TRUE)


# -----
# Lipset fuzzy sets data (Ragin 2009, p.112)

ttLF <- truthTable(LF, SURV, incl.cut = 0.8, sort.by = "incl", show.cases = TRUE)

# conservative solution
minimize(ttLF, details = TRUE)

# parsimonious solution
minimize(ttLF, include = "?", details = TRUE)

# intermediate solution
minimize(ttLF, include = "?", details = TRUE,
         dir.exp = c(DEV, URB, LIT, IND, STB))

# directional expectations can also be specified using a sequence
minimize(ttLF, include = "?", details = TRUE, dir.exp = DEV:STB)

# URB as a don't care condition (left unspecified) and
# conjunctural directional expectations
minimize(ttLF, include = "?", details = TRUE,
         dir.exp = c(DEV, STB, ~LIT*IND))


# -----
# Cebotari & Vink (2013, 2015)

ttCVF <- truthTable(CVF, outcome = PROTEST, incl.cut = 0.8,
                    sort.by = "incl, n", show.cases = TRUE)

pCVF <- minimize(ttCVF, include = "?", details = TRUE)
pCVF

# inspect the PI chart
pCVF$PIchart

# DEMOC*ETHFRACT*~POLDIS is dominated by DEMOC*ETHFRACT*GEOCON
# using row dominance to solve the PI chart
pCVFrd <- minimize(ttCVF, include = "?", row.dom = TRUE, details = TRUE)

# plot the prime implicants on the outcome
pims <- pCVFrd$pims

par(mfrow = c(2, 2))
for(i in 1:4) {
    XYplot(pims[, i], CVF$PROTEST, cex.axis = 0.6)
}


# -----
# temporal QCA (Ragin & Strand 2008) serving the input as a dataset,
# which will automatically be passed to truthTable() as an intermediary
# step before the minimization

minimize(RS, outcome = REC, details = TRUE)


# -----
# employ category labels

ttLF <- truthTable(LF, SURV, incl.cut = 0.8, sort.by = "incl", show.cases = TRUE)

minimize(ttLF, include = "?", use.labels = TRUE)

# or

ttLF <- truthTable(
    LF, SURV, incl.cut = 0.8, sort.by = "incl", show.cases = TRUE,
    use.labels = TRUE
)

minimize(ttLF, include = "?")

}
}

\keyword{functions}
