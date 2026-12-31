# Dynamic S3 method registration for optional nlme and lme4 generics
# (avoids adding mandatory Imports dependencies).

.register_s3_method <- function(pkg, generic, class, fun) {
  stopifnot(is.character(pkg), length(pkg) == 1L)
  stopifnot(is.character(generic), length(generic) == 1L)
  stopifnot(is.character(class), length(class) == 1L)
  stopifnot(is.function(fun))

  do_reg <- function() {
    ns <- asNamespace(pkg)
    if (exists(generic, envir = ns, inherits = FALSE)) {
      registerS3method(generic, class, fun, envir = ns)
    }
  }
  if (isNamespaceLoaded(pkg)) do_reg()
  setHook(packageEvent(pkg, "onLoad"), function(...) do_reg())
}

.onLoad <- function(libname, pkgname) {
  for (pkg in c("nlme", "lme4")) {
    .register_s3_method(pkg, "ranef", "qrMixed", ranef.qrMixed)
    .register_s3_method(pkg, "VarCorr", "qrMixed", VarCorr.qrMixed)
    .register_s3_method(pkg, "fixef", "qrMixed", fixef.qrMixed)
    .register_s3_method(pkg, "fixef", "qrMixed_list", fixef.qrMixed_list)
  }
  .register_s3_method("nlme", "ACF", "qrMixed", ACF.qrMixed)
  .register_s3_method("nlme", "intervals", "qrMixed", intervals.qrMixed)
  .register_s3_method("nlme", "getVarCov", "qrMixed", getVarCov.qrMixed)
  .register_s3_method("lme4", "ngrps", "qrMixed", ngrps.qrMixed)
  .register_s3_method("lme4", "ngrps", "qrMixed_list", ngrps.qrMixed_list)
  invisible(NULL)
}
