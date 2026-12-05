args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || !args[1] %in% c("enigma", "peer"))
  stop("Usage: Rscript check_runtime.R enigma|peer [package-library]")
role <- args[1]
lib <- if (length(args) > 1L) args[2] else .Library
.libPaths(c(lib, .libPaths()))
pkg <- if (role == "enigma") "ENIGMA" else "peer"
path <- find.package(pkg, lib.loc = lib, quiet = TRUE)
if (!length(path)) stop(pkg, " is not installed in the selected R library: ", lib)
suppressPackageStartupMessages(library(pkg, character.only = TRUE, lib.loc = lib))
if (role == "enigma") {
  exports <- c("create_ENIGMA", "ENIGMA_trace_norm", "sce2array")
  if (!all(exports %in% getNamespaceExports(pkg)))
    stop("ENIGMA is missing required APIs: ", paste(exports, collapse = ", "))
  bulk <- matrix(c(10, 5, 3, 8, 6, 4, 9, 7, 2, 6, 5, 8), nrow = 3,
                 dimnames = list(c("G1", "G2", "G3"), c("S1", "S2", "S3", "S4")))
  ref <- matrix(c(5, 3, 1, 2, 4, 6), nrow = 3,
                dimnames = list(c("G1", "G2", "G3"), c("A", "B")))
  model <- ENIGMA::create_ENIGMA(bulk = bulk, ref = ref, ref_type = "aggre")
  if (!isS4(model)) stop("ENIGMA constructor failed")
} else {
  model <- peer::PEER()
  pheno <- matrix(sin(seq_len(120)) + seq_len(120) / 100, nrow = 20)
  peer::PEER_setPhenoMean(model, pheno)
  peer::PEER_setNk(model, 2L)
  peer::PEER_setAdd_mean(model, TRUE)
  peer::PEER_setNmax_iterations(model, 5L)
  peer::PEER_update(model)
  factors <- peer::PEER_getX(model)
  residuals <- peer::PEER_getResiduals(model)
  if (nrow(factors) != 20L || ncol(factors) != 3L ||
      !all(dim(residuals) == dim(pheno)) || any(!is.finite(factors)) ||
      any(!is.finite(residuals))) stop("PEER native fit returned invalid results")
}
cat(pkg, as.character(packageVersion(pkg, lib.loc = lib)), "OK; R", as.character(getRversion()),
    "; library:", normalizePath(path), "\n")
