context("Test implementation of lin.cor() ...")

x <- c(1, 4, 2, 8, 5, 7)
y <- c(3, 5, 1, 9, 9, 2)
m <- cbind(x, y, z = c(2, 7, 1, 8, 2, 8))

uncentred <- function(a, b) sum(a * b) / sqrt(sum(a^2) * sum(b^2))

test_that("lin.cor() computes the correlation of two vectors", {
        
        expect_equal(unname(lin.cor(x, y, method = "pearson")), cor(x, y))
        expect_equal(unname(lin.cor(x, y, method = "sq_pearson")), cor(x, y)^2)
        expect_equal(unname(lin.cor(x, y, method = "pearson2")), uncentred(x, y))
        
})

test_that("lin.cor() computes the correlation matrix of the columns of a matrix or data.frame", {
        
        expect_equal(unname(lin.cor(m, method = "pearson")), unname(cor(m)))
        expect_equal(unname(lin.cor(m, method = "sq_pearson")), unname(cor(m)^2))
        expect_equal(lin.cor(m, method = "pearson2")[1, 2], uncentred(x, y))
        expect_equal(lin.cor(as.data.frame(m)), lin.cor(m))
        
})

test_that("lin.cor() stops for NA values if test.na = TRUE", {
        
        expect_error(lin.cor(c(x, NA), c(y, 1), test.na = TRUE), "NA values")
        
})
