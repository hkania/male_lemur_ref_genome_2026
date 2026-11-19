NR <= 5 { next }  # Skip first 5 lines

{
    # Split the line using |
    n = split($0, arr, "|")
    output = ""

    for (i = 1; i <= n; i++) {
        gsub(/^[ \t]+|[ \t]+$/, "", arr[i])  # Trim spaces/tabs around each part

        # Split trimmed segment into words (whitespace)
        numFields = split(arr[i], fields, /[ \t]+/)
        for (j = 1; j <= numFields; j++) {
            output = output (output == "" ? "" : "\t") fields[j]
        }
    }

    print output
}
