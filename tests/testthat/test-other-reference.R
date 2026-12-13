test_that("literal Other reference cells are counted before semantic interpretation", {
  p <- cbind(Other = seq(.2,.5,length.out=40), T_NK = seq(.5,.2,length.out=40), Myeloid = .3)
  ref <- data.frame(donor_id = rep(paste0("D",1:5),each=50),
                    cell_type = "Other", suspension_type = "cell")
  ref <- rbind(ref, transform(ref,cell_type="T_NK"))
  a <- audit_composition(P=p,group=rep(c("Control","Case"),20),
                         ref_meta=ref,target_lineage="Other")
  expect_equal(a$metrics$n_ref_target,250L)
})

test_that("a residual Other group cannot gain primary eligibility from cell counts", {
  p <- cbind(Other=seq(.2,.5,length.out=40),T_NK=seq(.8,.5,length.out=40))
  ref <- data.frame(donor_id=rep(paste0("D",1:5),each=500),cell_type="Other",suspension_type="cell")
  a <- audit_composition(P=p,group=rep(c("Control","Case"),20),ref_meta=ref,target_lineage="Other")
  expect_equal(a$metrics$n_ref_target,2500L)
  expect_identical(a$metrics$reference_target_semantics,"RESIDUAL_HETEROGENEOUS")
  expect_identical(a$reference_status,"GUARD")
  expect_true(any(a$flags$check=="reference_target_definition" & a$flags$severity=="GUARD"))
})

test_that("an explicitly mapped defined target counts raw Other labels", {
  p <- cbind(DefinedTarget=seq(.2,.5,length.out=40),T_NK=seq(.8,.5,length.out=40))
  ref <- data.frame(donor_id=rep(paste0("D",1:5),each=500),cell_type="Other",suspension_type="cell")
  a <- audit_composition(P=p,group=rep(c("Control","Case"),20),ref_meta=ref,
       target_lineage="DefinedTarget",lineage_map=c(Other="DefinedTarget"))
  expect_equal(a$metrics$n_ref_target,2500L)
  expect_identical(a$reference_status,"PASS")
})

test_that("Other is still unknown in donor and modality fields", {
  p <- cbind(Other=seq(.2,.5,length.out=40),T_NK=seq(.8,.5,length.out=40))
  ref <- data.frame(donor_id="Other",cell_type="Other",suspension_type="Other")
  a <- audit_composition(P=p,group=rep(c("Control","Case"),20),ref_meta=ref,target_lineage="Other")
  expect_equal(a$metrics$n_ref_target,1L)
  expect_true(is.na(a$metrics$n_ref_donors))
  expect_equal(a$metrics$ref_missing_modality_frac,1)
  expect_false(identical(a$reference_status,"PASS"))
})
