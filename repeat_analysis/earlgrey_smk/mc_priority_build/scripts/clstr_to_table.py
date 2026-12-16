#!/usr/bin/env python3

import re

input_file = snakemake.input.clusters
cluster_table = snakemake.output.cluster_table

cluster_re = re.compile(r'^>Cluster\s+(\d+)')
name_re = re.compile(r'>([^.]+)')

clusters = {}
current = None

with open(input_file) as infile:

    for line in infile:
        line = line.rstrip()

        m = cluster_re.match(line)
        if m:
            current = int(m.group(1))
            clusters[current] = {
                "library": [],
                "curated": []
            }
            continue

        if current is None:
            continue

        m = name_re.search(line)
        if not m:
            continue

        name = m.group(1)

        if name.startswith("rnd-"):
            clusters[current]["library"].append(name)
        else:
            clusters[current]["curated"].append(name)

#with open(clusters_with_curated, "w") as out:

 #   for cluster in sorted(clusters):

  #      if (len(clusters[cluster]["library"]) > 0 and
   #         len(clusters[cluster]["curated"]) > 0):

    #        out.write(f"{cluster}\n")

#with open(clusters_library_only, "w") as out:

 #   for cluster in sorted(clusters):

  #      if (len(clusters[cluster]["library"]) > 0 and
   #         len(clusters[cluster]["curated"]) == 0):

    #        out.write(f"{cluster}\n")

with open(cluster_table, "w") as out:

    out.write(
        "Library\tCluster\tCurated\tN_curated\tN_library\tCluster_size\n"
    )

    for cluster in sorted(clusters):

        libs = clusters[cluster]["library"]
        cur = clusters[cluster]["curated"]

        curated = "YES" if len(cur) else "NO"

        for lib in libs:

            out.write(
                f"{lib}\t"
                f"{cluster}\t"
                f"{curated}\t"
                f"{len(cur)}\t"
                f"{len(libs)}\t"
                f"{len(cur)+len(libs)}\n"
            )

n_clusters = len(clusters)
n_library = sum(len(c["library"]) for c in clusters.values())

print(f"Processed {n_clusters:,} clusters.")
print(f"Found {n_library:,} library sequences.")

#print(f"Wrote {clusters_with_curated}")
#print(f"Wrote {clusters_library_only}")
print(f"Wrote {cluster_table}")
