#!/usr/bin/env bash
# Usage: gfa_sort.sh [file.gfa ...]
# Reads from stdin if no files given.

awk '
BEGIN { h=""; s=""; l=""; p="" }

/^H/ { h = h $0 "\n"; next }
/^S/ { s = s $0 "\n"; next }
/^L/ { l = l $0 "\n"; next }
/^P/ { p = p $0 "\n"; next }
      { other = other $0 "\n" }   # preserve any unrecognised lines at end

END {
    # Sort S lines by node name (field 2), lexicographic
    if (s != "") {
        n = split(s, sarr, "\n")
        for (i = 1; i <= n; i++) if (sarr[i] != "") slines[++sc] = sarr[i]
        # Bubble sort (fine for typical GFA sizes; replace with pipe to sort for huge files)
        for (i = 1; i <= sc; i++)
            for (j = i+1; j <= sc; j++) {
                split(slines[i], a); split(slines[j], b)
                if (a[2] > b[2]) { tmp=slines[i]; slines[i]=slines[j]; slines[j]=tmp }
            }
        for (i = 1; i <= sc; i++) s_out = s_out slines[i] "\n"
    }

    # Sort L lines by start node (field 2) then end node (field 4), lexicographic
    if (l != "") {
        n = split(l, larr, "\n")
        for (i = 1; i <= n; i++) if (larr[i] != "") llines[++lc] = larr[i]
        for (i = 1; i <= lc; i++)
            for (j = i+1; j <= lc; j++) {
                split(llines[i], a); split(llines[j], b)
                if (a[2] > b[2] || (a[2] == b[2] && a[4] > b[4])) {
                    tmp=llines[i]; llines[i]=llines[j]; llines[j]=tmp
                }
            }
        for (i = 1; i <= lc; i++) l_out = l_out llines[i] "\n"
    }

    printf "%s%s%s%s%s", h, s_out, l_out, p, other
}
' "${snakemake_input[0]}" > "${snakemake_output[0]}" 2> "${snakemake_log[0]}"