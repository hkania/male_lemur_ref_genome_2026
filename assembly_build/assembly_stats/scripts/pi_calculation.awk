$1 == "R" { callable_bases += ($4 - $3) }
$1 == "V" && $5 == 1 && length($7) == 1 && length($8) == 1 && $7 != "-" && $8 != "-" { snps++ }
END {
  printf "SNPs: %d\nCallable bases: %d\nPi: %.8f\n", snps, callable_bases, snps / callable_bases
}
