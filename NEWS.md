# fdmcorrect 0.1.3

* The exposure of the correction is the wildtype-read coverage. A sequencing error at base j gives a
  false single-nucleotide variant only on a read that is wildtype everywhere else; on a read carrying
  another variant it gives a double mutant, which is not counted for j. The false reads of SNV j are
  therefore e_j x (wildtype reads covering j), and `correct` (`fdm_correct()`, `fdm_run()`) takes them
  from `--wt_cov` (`wt_cov =`), the table `dms_count --wt_cov` (0.2.1) writes. 0.1 multiplied e_j by
  the SNV's whole coverage, which over-corrects by 1 / the wildtype fraction of the reads: little in a
  nicking library (about 0.89 wildtype, 9 % fewer reads subtracted), a lot in oligo pools and tiled
  libraries (0.10-0.35 wildtype: on a simulated tile the corrected counts were 0.02-0.29 of the truth,
  and are 0.95-1.00 with the new exposure). Without `wt_cov` the correction is unchanged and warns.
  `seq_error_rate.csv` gains a column `wildtype fraction of coverage` when `wt_cov` is given.

* The same exposure in the genuine-double removal of `estimate` (`fdm_estimate(wt_cov =)`, `--wt_cov`,
  passed on by `fdm_run()`). The expected genuine doubles of SNV j are f_j^true x sum kappa m, with
  f_j^true = f_j - e_j x w_j, w_j the wildtype fraction of j's coverage (0.1: f_j - e_j). In a library
  with few wildtype reads, f_j - e_j was negative for most SNVs, so no genuine doubles were removed and
  the rate absorbed them. In a tiled oligo pool (16-35 % wildtype reads,
  about 20 % of variant reads with two designs) the share of false doubles removed as genuine rises from
  11 % to 58 %, and the mean rate falls from 2.27 to 1.20 x 10^-4. Measured directly on the reads
  carrying one programmed variant, the error rate is 0.93 x 10^-4. Nicking libraries and a simulation
  without genuine doubles are unchanged (mean rates within 0.5 %).

# fdmcorrect 0.1.2

- Libraries with no double mutants, no usable anchors or an empty count table no longer stop `evidence`, `estimate` or `correct`: they give tables without rows and are left uncorrected (or corrected with the rates of the other libraries of their pool).
- The libraries of a pool are combined in the order of their names (the `library` column of their evidence), not in the order the files were given: floating-point sums depend on the order of their terms, so the rates could differ in the last digits.
- `--method mle` needs at least 1,000 false-double reads in a pool (`eb`: 100, as before).
- The reference is read in upper case, so a soft-masked FASTA gives the same results.

# fdmcorrect 0.1.1

- Base R only: the count tables are read with `scan()` instead of `data.table::fread()`, so the package has no dependencies. Outputs are unchanged (byte-identical).

# fdmcorrect 0.1.0

- First release: the false-double-mutant error correction of nf-core/deepmutscan as an R package (`fdmcorrect`) with the command-line tool `dms-fdmcorrect`.
