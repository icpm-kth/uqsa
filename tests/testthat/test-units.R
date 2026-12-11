test_that("%as% works on this system", {
	skip_if(nchar(Sys.which('units'))==0)
	u <- "11 pound"
	y <- u %as% "kg"
	expect_named(y,u)
	expect_lt(y,5)
})

test_that("%as% fails gracefully", {
	skip_if(nchar(Sys.which('units'))==0)
	platform <- Sys.info()['sysname']
	expect_warning(z <- "pounds" %as% "meters")
	expect_equal(attr(z,"status"),1)
	expect_true(nzchar(attr(z,"stderr")))
	expect_true(is.na(z))
})
