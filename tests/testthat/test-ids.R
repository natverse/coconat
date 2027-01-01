test_that("id2char works", {
  expect_equal(id2char(1000), "1000")
  expect_equal(id2char(NA), NA_character_)
  expect_equal(id2char("1000"), "1000")
  expect_equal(id2char(1e5), "100000")
  expect_error(id2char(TRUE))
  expect_equal(id2char(factor("456")), "456")
  expect_identical(coconat::id2char, nat.utils::id2char)
})

