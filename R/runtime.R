# Runtime helpers shared by command-line entry points.
plexus_cli = function(args, defaults) {
  if (any(args %in% c("-h", "--help"))) {
    return(list(help = TRUE))
  }
  for (arg in args) {
    if (!grepl("^--[^=]+=.+$", arg)) stop("Use --name=value arguments: ", arg)
    key = sub("^--([^=]+)=.*$", "\\1", arg)
    value = sub("^--[^=]+=", "", arg)
    if (!key %in% names(defaults)) stop("Unknown option: --", key)
    defaults[[key]] = value
  }
  defaults
}

plexus_activate = function(root) {
  lib = file.path(root, ".local", "library")
  if (dir.exists(lib)) .libPaths(c(lib, .libPaths()))
  lock = read.csv(file.path(root, "config", "dependencies.csv"), stringsAsFactors = FALSE)
  actual = vapply(lock$package, function(p) {
    if (p %in% loadedNamespaces()) {
      return(as.character(getNamespaceVersion(p)))
    }
    path = find.package(p, quiet = TRUE)
    if (!length(path)) {
      return(NA_character_)
    }
    read.dcf(file.path(path, "DESCRIPTION"), fields = "Version")[[1L]]
  }, character(1))
  mismatch = is.na(actual) | actual != lock$version
  if (any(mismatch)) {
    stop("Locked package versions differ: ", paste(lock$package[mismatch], collapse = ", "),
      ". Run scripts/bootstrap.R --install-dependencies in a fresh R process.")
  }
  if (!requireNamespace("mlr3mbspls", quietly = TRUE)) {
    stop("Run Rscript scripts/bootstrap.R before running the analysis.")
  }
  version = as.character(utils::packageVersion("mlr3mbspls"))
  if (version != "0.2.7") {
    stop("This analysis requires mlr3mbspls 0.2.7; found ", version,
      ". Run Rscript scripts/bootstrap.R to install the pinned source privately.")
  }
  if (!startsWith(normalizePath(find.package("mlr3mbspls")), normalizePath(lib))) {
    stop("Use the privately built, pinned package in .local/library.")
  }
  invisible(version)
}

plexus_hash_files = function(paths, base = NULL) {
  paths = sort(paths[file.exists(paths) & !dir.exists(paths)])
  data.frame(
    file = if (is.null(base)) basename(paths) else substring(paths, nchar(base) + 2L),
    bytes = unname(file.info(paths)$size),
    sha256 = vapply(paths, digest::digest, character(1), algo = "sha256", file = TRUE),
    stringsAsFactors = FALSE
  )
}

plexus_session = function(path, config) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(path, "sessionInfo.txt"))
  saveRDS(config, file.path(path, "config.rds"))
  dput(config, file = file.path(path, "config.R"))
  ip = installed.packages()
  loaded = unique(c(loadedNamespaces(), "mlr3mbspls"))
  tab = ip[intersect(loaded, rownames(ip)), c("Package", "Version", "Built"), drop = FALSE]
  write.csv(tab, file.path(path, "package_versions.csv"), row.names = FALSE)
}

plexus_output_manifest = function(output_dir) {
  output_dir = normalizePath(output_dir, mustWork = TRUE)
  files = list.files(output_dir, recursive = TRUE, full.names = TRUE, all.files = TRUE)
  files = files[basename(files) != "SHA256SUMS.csv"]
  write.csv(plexus_hash_files(files, normalizePath(output_dir)),
    file.path(output_dir, "SHA256SUMS.csv"), row.names = FALSE)
}
