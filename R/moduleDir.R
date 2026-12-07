# moduleDir(): this module's folder. `modulePath` may hold several folders (SpaDES.project adds a
# repository's nested module folder, e.g. modules/scfm/modules, to the module path); the module's
# folder is the first of `file.path(modulePath, module)` that holds `<module>.R`.
moduleDir <- function(modulePath, module) {
  d <- file.path(modulePath, module)
  d <- d[file.exists(file.path(d, paste0(module, ".R")))]
  if (!length(d))
    stop(module, ": no folder ", module, "/", module, ".R in the module path (",
         paste(modulePath, collapse = ", "), ")", call. = FALSE)
  d[[1L]]
}
