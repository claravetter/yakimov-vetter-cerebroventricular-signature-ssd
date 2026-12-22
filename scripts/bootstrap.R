#!/usr/bin/env Rscript
# Explicit setup: never invoked automatically by an analysis.
entry = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root = dirname(dirname(normalizePath(entry, mustWork = TRUE)))
args = commandArgs(TRUE)
if (length(args) && !identical(args, "--install-dependencies")) {
  stop("Usage: Rscript scripts/bootstrap.R [--install-dependencies]")
}
lib = file.path(root, ".local", "library")
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
lock = read.csv(file.path(root, "config", "dependencies.csv"), stringsAsFactors = FALSE)
lock = lock[lock$package != "mlr3mbspls", ]
have = vapply(lock$package, function(p) {
  path = find.package(p, quiet = TRUE)
  if (!length(path)) {
    return(NA_character_)
  }
  read.dcf(file.path(path, "DESCRIPTION"), fields = "Version")[[1L]]
}, character(1))
need = lock[is.na(have) | have != lock$version, , drop = FALSE]
if (nrow(need) && !"--install-dependencies" %in% args) {
  print(need[c("package", "version")], row.names = FALSE)
  stop("Locked dependencies are missing/different. Re-run with --install-dependencies to download exact CRAN sources.")
}
if (nrow(need)) {
  # Fetch exact versions; never substitute a latest release after a failure.
  cache = file.path(root, ".local", "downloads")
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  pending = need
  for (iteration in seq_len(nrow(need) + 1L)) {
    progress = FALSE
    for (i in rev(seq_len(nrow(pending)))) {
      p = pending$package[i]
      v = pending$version[i]
      archive = file.path(cache, paste0(p, "_", v, ".tar.gz"))
      if (!file.exists(archive)) {
        urls = c(sprintf("https://cran.r-project.org/src/contrib/%s_%s.tar.gz", p, v),
          sprintf("https://cran.r-project.org/src/contrib/Archive/%s/%s_%s.tar.gz", p, p, v))
        for (url in urls) {
          temporary = paste0(archive, ".part")
          ok = tryCatch({
            utils::download.file(url, temporary, mode = "wb", quiet = TRUE)
            file.info(temporary)$size > 0
          }, error = function(e) FALSE)
          if (isTRUE(ok)) ok <- file.rename(temporary, archive) else unlink(temporary)
          if (isTRUE(ok)) break
        }
        if (!file.exists(archive)) next
      }
      status = system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "--preclean", "--clean",
        paste0("--library=", shQuote(lib)), shQuote(archive)))
      if (status == 0L) {
        pending = pending[-i, , drop = FALSE]
        progress = TRUE
      }
    }
    if (!nrow(pending)) break
    if (!progress) stop("Could not install the locked dependencies. See compiler/dependency errors above.")
  }
}
manifest = jsonlite::read_json(file.path(root, "config", "package.json"))
archive = file.path(root, manifest$source_archive$path)
actual = digest::digest(archive, algo = "sha256", file = TRUE)
if (!identical(actual, manifest$source_archive$sha256)) stop("Vendored source hash mismatch.")
status = system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "--preclean", "--clean",
  paste0("--library=", shQuote(lib)), shQuote(archive)))
if (status != 0L) stop("Pinned native package build failed.")
record = list(package = "mlr3mbspls", version = "0.2.7",
  commit = manifest$commit, archive_sha256 = actual,
  repository = "https://github.com/claravetter/mlr3mbspls",
  built_utc = format(Sys.time(), tz = "UTC", usetz = TRUE), R = R.version.string)
jsonlite::write_json(record, file.path(root, ".local", "installation.json"), pretty = TRUE, auto_unbox = TRUE)
cat("Pinned mlr3mbspls 0.2.7 built from source in .local/library.\n")
