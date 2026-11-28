# Exercise R entry points with stub executables to check quoting, parallel output and failures.
patched <- normalizePath("analysis/patches/p4_eagle/pileup_and_phase_eagle.R")
phase <- normalizePath("analysis/scripts/p4_eagle_phasing.R")
root <- tempfile("eagle audit '")
dir.create(root)
eagle <- file.path(root, "fake eagle")
writeLines(c(
  "#!/usr/bin/env bash",
  "set -eu",
  'test "$1" = --numThreads && test "$3" = --vcfTarget && test "$5" = --vcfRef',
  'test -f "$4" && test -f "$6" && test -f "${7#*=}" && test "$8" = --outPrefix',
  'if [[ "$4" == *"_chr2.vcf.gz" && -e "${7#*=}.fail" ]]; then exit 37; fi',
  'printf "%s\n" "$4" > "$9.vcf.gz"'
), eagle)
Sys.chmod(eagle, "0755")
label <- "Label A's"
panel <- file.path(root, "panel files")
map <- file.path(root, "genetic map.txt")
dir.create(panel)
stopifnot(all(file.create(map, file.path(panel, sprintf("chr%d.genotypes.bcf", 1:22)))))
run_phase <- function(jobs, failing) {
  dest <- tempfile("run '", tmpdir = root)
  phasing <- file.path(dest, "phasing")
  dir.create(phasing, recursive = TRUE)
  target <- file.path(phasing, sprintf("%s_chr%d.vcf.gz", label, 1:22))
  stopifnot(all(file.create(target)))
  if (failing) file.create(paste0(map, ".fail"))
  on.exit(unlink(paste0(map, ".fail")))
  log <- file.path(dest, "outer.log")
  status <- system2("Rscript", shQuote(c(phase, patched, dest, label,
    panel, map, eagle, 2, jobs, 1)), stdout = log, stderr = log)
  output <- sub("\\.vcf\\.gz$", ".phased.vcf.gz", target)
  if (failing) {
    stopifnot(status != 0L, !file.exists(output[2]))
  } else {
    if (status != 0L) {
      cat(readLines(file.path(dest, "outer.log")), sep = "\n")
      phase_log <- file.path(dest, "phasing.log")
      if (file.exists(phase_log)) cat(readLines(phase_log), sep = "\n")
    }
    stopifnot(status == 0L, all(file.exists(output)),
              identical(unname(vapply(output, readLines, "")), target))
  }
}
for (jobs in c(1, 3)) {
  run_phase(jobs, FALSE)
  run_phase(jobs, TRUE)
}

cellsnp <- file.path(root, "cellsnp-lite")
writeLines(c(
  "#!/usr/bin/env bash",
  "set -eu",
  'test "$1" = -S && test "$3" = -i && test "$5" = -O && test "$7" = -R',
  'if [[ "$6" == *"sample two" && -e "$8.fail" ]]; then exit 23; fi',
  'cat "$2" "$4" > "$6/inputs.tsv"'
), cellsnp)
Sys.chmod(cellsnp, "0755")
old_path <- Sys.getenv("PATH")
Sys.setenv(PATH = paste(root, old_path, sep = ":"))
source_lines <- readLines(patched)
start <- match("## pileup", source_lines)
end <- match("## VCF creation", source_lines)
pileup <- parse(text = source_lines[(start + 1):(end - 1)])
samples <- c("sample one's", "sample two")
bams <- file.path(root, paste0(samples, ".bam"))
stopifnot(all(file.create(bams)))
for (failing in c(FALSE, TRUE)) {
  dest <- tempfile("pileup ", tmpdir = root)
  for (s in samples) dir.create(file.path(dest, "pileup", s), recursive = TRUE)
  if (failing) file.create(paste0(map, ".fail"))
  env <- list2env(list(bulk = TRUE, outdir = dest, n_samples = length(samples),
    samples = samples, bams = bams, snpvcf = map, ncores = 2L, glue = glue::glue))
  outcome <- try(eval(pileup, env), silent = TRUE)
  outputs <- file.path(dest, "pileup", samples, "inputs.tsv")
  stopifnot(identical(readLines(outputs[1]), c(bams[1], samples[1])))
  if (failing) {
    stopifnot(inherits(outcome, "try-error"), !file.exists(outputs[2]))
  } else {
    stopifnot(!inherits(outcome, "try-error"), identical(readLines(outputs[2]), c(bams[2], samples[2])))
  }
}
Sys.setenv(PATH = old_path)
unlink(root, recursive = TRUE)
cat("Eagle2 serial, parallel and multi-sample pileup checks passed\n")
