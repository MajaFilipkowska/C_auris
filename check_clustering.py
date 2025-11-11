# Read in coverage-extended expressed ref transcripts and supported novel transcripts from their respective gtf files and check how clustered they are

# Get a list of the non-coding transcript ids annotated in CGD (tRNA, rRNA, ncRNA)
with open("non_coding_transcript_ids.txt", "r") as f:
    non_coding_transcript_ids = [line.strip() for line in f]

def populate_directory(file):
    d = {}
    counts = {"total": 0, "CGD_coding": 0, "CGD_non_coding": 0, "lncRNA": 0}
    with open(file, "r") as f:
        for line in f:
            if line.startswith("#"):
                continue
            info = line.split('\t')
            chrom = info[0]
            source = info[1]
            strand = info[6]
            if info[2] != "transcript":
                continue
            attributes = info[8]
            for attr in attributes.split(";"):
                attr = attr.strip()
                if attr.startswith("transcript_id"):
                    transcript_id = attr.split()[1].replace('"', '')
            start = int(info[3])
            end = int(info[4])
            counts["total"] += 1
            if source == "CGD":
                if transcript_id in non_coding_transcript_ids:
                    counts["CGD_non_coding"] += 1
                else:
                    counts["CGD_coding"] += 1
            elif source == "lncCatalog":
                counts["lncRNA"] += 1
            if chrom in d:
                if strand in d[chrom]:
                    d[chrom][strand][transcript_id] = {"start":start, "end":end, "num_exons":0, "exon_coords": []}
                else:
                    d[chrom][strand] = {transcript_id:{"start":start, "end":end, "num_exons":0, "exon_coords": []}}
            else:
                d[chrom] = {strand:{transcript_id:{"start":start, "end":end, "num_exons":0, "exon_coords": []}}}

    return d, counts

import copy

def deep_merge_dicts(dict1, dict2):
    merged_dict = copy.deepcopy(dict1)
    for key, value in dict2.items():
        if key in merged_dict and isinstance(merged_dict[key], dict) and isinstance(value, dict):
            # If both values are dictionaries, recursively merge them
            merged_dict[key] = deep_merge_dicts(merged_dict[key], value)
        else:
            # Otherwise, add the value from dict2
            merged_dict[key] = copy.deepcopy(value)
    return merged_dict

def sort_transcripts(d, threshold):
    isolated = {}
    clustered = {}
    isolated_count = [0,0,0,0]
    clustered_count = [0,0,0,0]

    for contig, strands in d.items():
        for strand, transcripts in strands.items():
            # Sort transcripts by start position
            sorted_transcripts = sorted(
                transcripts.items(),
                key=lambda x: x[1]["start"]
            )

            # Initialize storage for this contig/strand
            isolated.setdefault(contig, {}).setdefault(strand, {})
            clustered.setdefault(contig, {}).setdefault(strand, {})

            n = len(sorted_transcripts)
            for i, (tx_id, data) in enumerate(sorted_transcripts):
                start, end = data["start"], data["end"]

                # Check neighbors (previous and next transcript)
                is_clustered = False
                if i > 0:
                    prev_tx, prev_data = sorted_transcripts[i-1]
                    if abs(start - prev_data["end"]) <= threshold or abs(end - prev_data["start"]) <= threshold:
                        is_clustered = True
                if i < n - 1:
                    next_tx, next_data = sorted_transcripts[i+1]
                    if abs(start - next_data["end"]) <= threshold or abs(end - next_data["start"]) <= threshold:
                        is_clustered = True

                # Place transcript into correct category
                if is_clustered:
                    clustered[contig][strand][tx_id] = data
                    clustered_count[0] += 1
                    if tx_id.startswith("B9J08"):
                        clustered_count[1] += 1
                    elif tx_id.startswith("LNCRNA"):
                        clustered_count[2] += 1
                    else:
                        clustered_count[3] += 1
                else:
                    isolated[contig][strand][tx_id] = data
                    isolated_count[0] += 1
                    if tx_id.startswith("B9J08"):
                        isolated_count[1] += 1
                    elif tx_id.startswith("LNCRNA"):
                        isolated_count[2] += 1
                    else:
                        isolated_count[3] += 1

    print_summary(threshold, isolated_count, clustered_count)


def print_summary(threshold, isolated_count, clustered_count):
    headers = ["Type", "Total", "CGD", "LncRNA", "Novel"]

    print(f"\nThreshold for clustered transcripts: {threshold} bp")
    print("-" * 55)
    print(f"{headers[0]:<10}{headers[1]:>8}{headers[2]:>8}{headers[3]:>10}{headers[4]:>10}")
    print("-" * 55)
    print(f"{'Isolated':<10}{isolated_count[0]:>8}{isolated_count[1]:>8}{isolated_count[2]:>10}{isolated_count[3]:>10}")
    print(f"{'Clustered':<10}{clustered_count[0]:>8}{clustered_count[1]:>8}{clustered_count[2]:>10}{clustered_count[3]:>10}")
    print("-" * 55)
    print(f"{'TOTAL':<10}{isolated_count[0] + clustered_count[0]:>8}")
    print("-" * 55)
    print()


cbe, cbe_counts = populate_directory("transcripts_with_extensions.gtf")

print("From transcripts with extensions:")
for x, y in cbe_counts.items():
    print(f"{x}\t{y}")
print()
novel, novel_counts = populate_directory("supported_novel_transcripts.gtf")
print(f"{novel_counts['total']} novel transcripts")

together = deep_merge_dicts(cbe, novel)

sort_transcripts(together, 1)
