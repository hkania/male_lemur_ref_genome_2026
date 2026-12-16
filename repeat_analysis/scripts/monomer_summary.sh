#!/bin/bash

HAP1_FAI=${1}
HAP2_FAI=${2}
OUT_TOTALS="trf_category_totals.tsv"
OUT_MONOMERS="trf_top_monomers_by_category.tsv"

# ==============================================================================
# PART 1: NON-REDUNDANT SATELLITE & TELOMERE TOTALS BY CATEGORY (HAP1 + HAP2)
# ==============================================================================
awk 'BEGIN{
         OFS="\t";
         print "Category","Total_Seqs","Total_Length_bp","Sat_Arrays","Total_Sat_bp","Sat_Pct","Tel_Arrays","Total_Tel_bp","Tel_Pct","Terminal_Tel_Arrays"
     }
     ARGIND == 1 || ARGIND == 2 {
         chr = $1; len = $2;
         if (chr == "CHROMOSOME_X") cat = "CHROMOSOME_X";
         else if (chr == "CHROMOSOME_Y") cat = "CHROMOSOME_Y";
         else if (chr ~ /CHROMOSOME_/) cat = "All_Autosomes";
         else cat = "All_Unplaced";

         seq_cat[ARGIND, chr] = cat;
         seq_len[ARGIND, chr] = len;
         cnt[cat]++;
         tot_len[cat] += len;
         next;
     }
     ARGIND == 3 || ARGIND == 4 {
         hap_idx = ARGIND - 2;
         c = seq_cat[hap_idx, $1];
         if (c != "") {
             sat_arr[c]++;
             sat_bp[c] += ($3 - $2);
         }
         next;
     }
     ARGIND == 5 || ARGIND == 6 {
         hap_idx = ARGIND - 4;
         c = seq_cat[hap_idx, $1];
         l = seq_len[hap_idx, $1];
         if (c != "") {
             tel_arr[c]++;
             tel_bp[c] += ($3 - $2);
             if ($2 <= 5000 || (l - $3) <= 5000) {
                 term_tel[c]++;
             }
         }
         next;
     }
     END {
         order[1]="All_Autosomes"; order[2]="CHROMOSOME_X"; order[3]="CHROMOSOME_Y"; order[4]="All_Unplaced";
         for (i=1; i<=4; i++) {
             c = order[i];
             s_pct = (tot_len[c] > 0) ? (sat_bp[c] / tot_len[c]) * 100 : 0;
             t_pct = (tot_len[c] > 0) ? (tel_bp[c] / tot_len[c]) * 100 : 0;
             printf "%s\t%d\t%d\t%d\t%d\t%.2f%%\t%d\t%d\t%.4f%%\t%d\n",
                    c, cnt[c]+0, tot_len[c]+0,
                    sat_arr[c]+0, sat_bp[c]+0, s_pct,
                    tel_arr[c]+0, tel_bp[c]+0, t_pct,
                    term_tel[c]+0;
         }
     }' "${HAP1_FAI}" "${HAP2_FAI}" \
        hap1_satellites_merged.bed hap2_satellites_merged.bed \
        hap1_telomeres_merged.bed hap2_telomeres_merged.bed > "${OUT_TOTALS}"

echo "=== CATEGORY TOTALS (HAP1 + HAP2) ==="
column -t "${OUT_TOTALS}"
echo ""

# ==============================================================================
# PART 2: TOP 10 DOMINANT MONOMER PERIODS PER CATEGORY (SATELLITES >= 10 bp)
# ==============================================================================
awk 'BEGIN{
         OFS="\t";
         print "Category","Monomer_Period_bp","Raw_Arrays","Total_Raw_Span_bp","Mean_Copy_Num"
     }
     ($4 >= 100 || ($4 >= 10 && ($3 - $2) >= 1000)) {
         if ($1 == "CHROMOSOME_X") cat = "CHROMOSOME_X";
         else if ($1 == "CHROMOSOME_Y") cat = "CHROMOSOME_Y";
         else if ($1 ~ /CHROMOSOME_/) cat = "All_Autosomes";
         else cat = "All_Unplaced";

         key = cat SUBSEP $4;
         cnt[key]++;
         span[key] += ($3 - $2);
         copies[key] += $5;
     }
     END {
         for (k in span) {
             split(k, a, SUBSEP);
             printf "%s\t%d\t%d\t%d\t%.1f\n", a[1], a[2], cnt[k], span[k], copies[k]/cnt[k];
         }
     }' hap1_trf_with_seq.bed hap2_trf_with_seq.bed \
    | sort -k1,1 -k4,4nr \
    | awk 'NR==1 {print; next} !seen[$1]++ || seen[$1] <= 10' > "${OUT_MONOMERS}"

echo "=== TOP 10 SATELLITE MONOMER PERIODS PER CATEGORY ==="
column -t "${OUT_MONOMERS}"
