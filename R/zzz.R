#' Module descriptor for `jaspCochraneNg` (discovered by `jaspNg`).
#' @export
MODULE <- jaspNg::jasp_module(
  name     = "jaspCochraneNg",
  version  = "0.1.0",
  analyses = list(
    CochraneContinuousClassicalMetaAnalysis  = CochraneContinuousClassicalMetaAnalysis,
    CochraneDichotomousClassicalMetaAnalysis = CochraneDichotomousClassicalMetaAnalysis,
    CochraneContinuousBayesianMetaAnalysis   = CochraneContinuousBayesianMetaAnalysis,
    CochraneDichotomousBayesianMetaAnalysis  = CochraneDichotomousBayesianMetaAnalysis
  )
)

.onLoad <- function(libname, pkgname) {
  jaspNg::jasp_bind_package_metadata(asNamespace(pkgname), pkgname)
}
