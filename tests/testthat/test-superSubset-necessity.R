test_that("coverage and RoN only filter necessary expressions after redundancy checks", {
    d <- data.frame(
        A = c(1, .9, .9, .09, .10, .10),
        B = c(.9, 1, .9, .10, .09, .10),
        C = c(.9, .9, 1, .10, .10, .09),
        Y = c(1, 1, 1, 0, 0, 0)
    )

    # The single conditions rule out all disjunctions, even when filtered out.
    singles <- superSubset(d, Y, incl.cut = .91, cov.cut = .906)
    expect_identical(rownames(singles$incl.cov), c("A", "B", "C"))

    for (cutoff in c(.9062, .909)) {
        expect_null(superSubset(d, Y, incl.cut = .91, cov.cut = cutoff, msg = FALSE))
    }

    # At .94 the pairs rule out the triple. At .97 only the triple qualifies.
    expect_null(superSubset(d, Y, incl.cut = .94, cov.cut = .909, msg = FALSE))
    triple <- superSubset(d, Y, incl.cut = .97, cov.cut = .909)
    expect_identical(rownames(triple$incl.cov), "A + B + C")

    # Raising either cutoff must give the same rows as filtering the initial fit.
    fit <- superSubset(d, Y, incl.cut = .90)$incl.cov
    covered <- superSubset(d, Y, incl.cut = .90, cov.cut = .909)
    relevant <- superSubset(d, Y, incl.cut = .90, ron.cut = .91)
    expect_equal(covered$incl.cov, fit[fit$covN >= .909, , drop = FALSE])
    expect_equal(relevant$incl.cov, fit[fit$RoN >= .91, , drop = FALSE])
})
