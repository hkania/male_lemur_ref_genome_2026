#!/bin/bash

HAP1_FAI=${1}
HAP2_FAI=${2}
OUT_ALL="trf_all_sequences_summary.tsv"

for HAP in hap1 hap2; do
    IN_BED="${HAP}_trf_with_seq.bed"

    # A. Canonical Telomeres: period 6/12/18 bp, >= 60 bp span, matching TTAGGG/CCCTAA shifts
    awk 'BEGIN{OFS="\t"}
         ($4 == 6 || $4 == 12 || $4 == 18) && ($3 - $2) >= 60 {
             seq = toupper($6);
             if (seq ~ /^(TTAGGG|TAGGGT|AGGGTT|GGGTTA|GGTTAG|GTTAGG|CCCTAA|CCTAAC|CTAACC|TAACCC|AACCCT|ACCCTA)+$/)
                 print $1, $2, $3;
         }' "${IN_BED}" | sort -k1,1 -k2,2n | bedtools merge -i - > "${HAP}_telomeres_merged.bed"

    # B. Satellites: period >= 100 bp OR (period >= 10 bp and array span >= 1,000 bp)
    awk 'BEGIN{OFS="\t"}
         $4 >= 100 || ($4 >= 10 && ($3 - $2) >= 1000) {
             print $1, $2, $3;
         }' "${IN_BED}" | sort -k1,1 -k2,2n | bedtools merge -i - > "${HAP}_satellites_merged.bed"
done

awk 'BEGIN{
         OFS="\t";
         print "Haplotype","Sequence","Seq_Length_bp","Sat_Arrays","Total_Sat_bp","Sat_Pct","Tel_Arrays","Total_Tel_bp","Tel_Pct","Terminal_Tel_Arrays"
     }
     # Load FAI lengths (ARGIND 1 = Hap1, ARGIND 2 = Hap2)
     ARGIND == 1 || ARGIND == 2 {
         hap = (ARGIND == 1) ? "Hap1" : "Hap2";
         key = hap SUBSEP $1;
         seq_order[++n] = key;
         len[key] = $2;
         next;
     }
     # Load Satellites (ARGIND 3 = Hap1, ARGIND 4 = Hap2)
     ARGIND == 3 || ARGIND == 4 {
         hap = (ARGIND == 3) ? "Hap1" : "Hap2";
         key = hap SUBSEP $1;
         if (key in len) {
             sat_arr[key]++;
             sat_bp[key] += ($3 - $2);
         }
         next;
     }
     # Load Telomeres (ARGIND 5 = Hap1, ARGIND 6 = Hap2)
     ARGIND == 5 || ARGIND == 6 {
         hap = (ARGIND == 5) ? "Hap1" : "Hap2";
         key = hap SUBSEP $1;
         if (key in len) {
             tel_arr[key]++;
             tel_bp[key] += ($3 - $2);
             # Check if telomere is within 5,000 bp of either sequence end
             if ($2 <= 5000 || (len[key] - $3) <= 5000) {
                 term_tel[key]++;
             }
         }
         next;
     }
     END {
         for (i = 1; i <= n; i++) {
             k = seq_order[i];
             split(k, parts, SUBSEP);
             h = parts[1];
             s = parts[2];
             l = len[k];
             s_pct = (l > 0) ? (sat_bp[k] / l) * 100 : 0;
             t_pct = (l > 0) ? (tel_bp[k] / l) * 100 : 0;
             printf "%s\t%s\t%d\t%d\t%d\t%.2f%%\t%d\t%d\t%.4f%%\t%d\n",
                    h, s, l,
                    sat_arr[k]+0, sat_bp[k]+0, s_pct,
                    tel_arr[k]+0, tel_bp[k]+0, t_pct,
                    term_tel[k]+0;
         }
     }' "${HAP1_FAI}" "${HAP2_FAI}" \
        hap1_satellites_merged.bed hap2_satellites_merged.bed \
        hap1_telomeres_merged.bed hap2_telomeres_merged.bed > "${OUT_ALL}"

column -t "${OUT_ALL}"
