test_that("raising coverage or PRI only filters minimally sufficient configurations", {
    d <- data.frame(
        A = c(1, 1, 1, 0, .8, 0),
        B = c(1, 1, 0, 0, .2, 0),
        C = c(0, 1, 1, 1, 0, .1),
        Y = c(1, 1, 1, 1, .2, 0)
    )

    fit <- superSubset(d, Y, relation = "suf", incl.cut = .75)$incl.cov
    expect_identical(rownames(fit), c("A", "B", "C"))

    # Coverage removes B, PRI removes A, and only C passes both cutoffs.
    # A has inclusion above .84 but PRI below .84.
    covered <- superSubset(d, Y, relation = "suf", incl.cut = .75, cov.cut = .60)
    relevant <- superSubset(d, Y, relation = "suf", incl.cut = .75, pri.cut = .84)
    both <- superSubset(
        d, Y, relation = "suf", incl.cut = .75, cov.cut = .60, pri.cut = .84
    )

    expect_equal(covered$incl.cov, fit[fit$covS >= .60, , drop = FALSE])
    expect_equal(relevant$incl.cov, fit[fit$PRI >= .84, , drop = FALSE])
    expect_equal(both$incl.cov, fit["C", , drop = FALSE])
})
