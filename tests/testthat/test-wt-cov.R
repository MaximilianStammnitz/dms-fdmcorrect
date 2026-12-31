## The exposure of the correction (fdmcorrect 0.1.3): with a wildtype-coverage table the expected error
## reads of SNV j are e_j x wt_cov_j. A table with wt_cov = cov gives the corrected counts of a run without
## one; with wt_cov = cov / 2 half as many reads are subtracted.

ext <- function(f) system.file("extdata", f, package = "fdmcorrect", mustWork = TRUE)

out <- file.path(tempdir(), "wtcov")
suppressMessages(fdm_run(ext("GID1A_input.variant_counts.tsv.gz"), codon_library = ext("GID1A_codon_library.csv.gz"),
                         reference = ext("GID1A.fasta"), outdir = out, ids = "lib", pool = "pool"))
lv <- file.path(out, "lib", "fdm_library_variants.csv")
ev <- file.path(out, "lib", "fdm_evidence.csv")
rt <- file.path(out, "pool", "fdm_rates.csv")
base <- read.csv(file.path(out, "lib", "fdm_corrected_counts.csv"))

## a coverage track from the single-nucleotide variants' coverage
wt <- fdmcorrect:::read_first_fasta(ext("GID1A.fasta"))
snv <- base[!grepl(",", base$base_mut), ]
pos <- as.integer(sub(":.*", "", snv$base_mut))
cv <- tapply(snv$cov, pos, max)
track <- function(f) {
    p <- as.integer(names(cv))
    f_ <- tempfile(fileext = ".tsv")
    write.table(data.frame(pos = p, ref = wt[p], cov = as.numeric(cv), wt_cov = floor(f * as.numeric(cv))),
                f_, sep = "\t", quote = FALSE, row.names = FALSE)
    f_
}

test_that("wt_cov = cov gives the same corrected counts as no wt_cov", {
    r <- suppressMessages(fdm_correct(lv, ev, rt, ext("GID1A.fasta"), wt_cov = track(1)))
    expect_equal(as.numeric(r$counts$counts), as.numeric(base$counts))
})

test_that("wt_cov = cov / 2 subtracts half as many reads", {
    r <- suppressMessages(fdm_correct(lv, ev, rt, ext("GID1A.fasta"), wt_cov = track(0.5)))
    rates <- read.csv(rt)
    i <- which(!grepl(",", r$counts$base_mut))
    e <- rates$e[match(r$counts$base_mut[i], rates$base_mut)]
    p <- as.integer(sub(":.*", "", r$counts$base_mut[i]))
    expo <- pmin(floor(0.5 * as.numeric(cv[as.character(p)])), r$counts$cov[i])
    want <- ifelse(is.na(e), r$counts$counts_raw[i], pmax(0, round(r$counts$counts_raw[i] - e * expo)))
    expect_equal(r$counts$counts[i], want)
    expect_true(all(r$counts$counts >= base$counts))
    expect_true(sum(r$counts$counts_raw[i] - r$counts$counts[i]) < sum(base$counts_raw[i] - base$counts[i]))
    expect_true("wildtype fraction of coverage" %in% names(r$seq_error_rate))
})

test_that("a coverage table of another reference is refused", {
    f <- track(1)
    x <- read.delim(f); x$ref <- ifelse(x$ref == "A", "C", "A"); write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE)
    expect_error(suppressMessages(fdm_correct(lv, ev, rt, ext("GID1A.fasta"), wt_cov = f)), "does not match the reference")
})

## the genuine-double step of the estimate: f^true = f_obs - e x wildtype fraction
evs <- file.path(out, "lib", "fdm_evidence.csv")
test_that("estimate with wt_cov = cov is the estimate without wt_cov", {
    a <- suppressMessages(fdm_estimate(evs, id = "pool"))$rates
    b <- suppressMessages(fdm_estimate(evs, id = "pool", wt_cov = track(1)))$rates
    expect_equal(b$e, a$e); expect_equal(b$G, a$G)
})

test_that("a lower wildtype fraction removes at least as many genuine doubles", {
    a <- suppressMessages(fdm_estimate(evs, id = "pool"))$rates
    b <- suppressMessages(fdm_estimate(evs, id = "pool", wt_cov = track(0.3)))$rates
    expect_true(sum(b$G) >= sum(a$G))
    expect_true(sum(b$F_error) <= sum(a$F_error))
    expect_error(fdm_estimate(evs, id = "pool", wt_cov = c(track(1), track(1))), "one wildtype coverage table")
})
