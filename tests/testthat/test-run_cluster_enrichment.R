test_that("run_cluster_cameraPR errors on invalid FCM input", {
  skip_if_not_installed("TMSig")
  expect_error(
    run_cluster_cameraPR(FCM = "not_a_list"),
    "named list of fclust objects"
  )
  expect_error(
    run_cluster_cameraPR(FCM = list(1, 2, 3)),
    "named list of fclust objects"
  )
})

test_that("run_cluster_ORA errors on invalid FCM input", {
  skip_if_not_installed("TMSig")
  expect_error(
    run_cluster_ORA(FCM = "not_a_list"),
    "named list of fclust objects"
  )
})

test_that(".cluster_ORA does not test sets with no feature in the cluster", {
  skip_if_not_installed("TMSig")
  background <- paste0("g", 1:20)
  index <- list(A = background[1:5], B = background[6:10], C = background[4:8])
  cluster_list <- list("1" = background[1:4],
                       "2" = background[6:7],
                       "3" = character(0))

  res <- .cluster_ORA(cluster_list = cluster_list,
                      background = background,
                      index = index)

  # Cluster 1 has no feature in B, cluster 2 none in A, and cluster 3 is empty
  expect_setequal(paste(res$cluster, res$set), c("1 A", "1 C", "2 B", "2 C"))
  expect_true(all(res$set_size_in_cluster >= 1L))
  expect_equal(
    res$p_value,
    phyper(res$set_size_in_cluster - 1L, res$set_size,
           res$background_size - res$set_size, res$cluster_size,
           lower.tail = FALSE)
  )
  expect_equal(res$adj_p_value, p.adjust(res$p_value, method = "BH"))
})

test_that("FCM_ORA adjusts over the sets with a feature in the cluster", {
  expect_true(all(FCM_ORA$set_size_in_cluster >= 1L))

  group <- interaction(FCM_ORA$tissue, FCM_ORA$assay, FCM_ORA$collection,
                       FCM_ORA$cluster, drop = TRUE)
  expected <- ave(FCM_ORA$p_value, group, FUN = function(p) {
    return(p.adjust(p, method = "BH"))
  })
  expect_equal(FCM_ORA$adj_p_value, expected)
})
