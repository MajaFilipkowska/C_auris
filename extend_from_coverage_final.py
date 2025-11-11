# Code developed by Maja Filipkowska from the Caro Ross lab at the University of Cape Town, South Africa

# Read in normalized_count.txt file (containing CPM in 10bp blocks) for each of 39 conditions
# Extend reference transcripts based on read coverage to find candidate UTRs

import sys
import math
import statistics
import copy
import numpy
from collections import defaultdict
from collections import Counter
import csv 

if len(sys.argv) != 4:
    print("Usage: extend_from_coverage.py ref.gtf expressed_ref_transcripts.txt normalized_count_file_names.txt", file=sys.stderr)
    sys.exit(1)

# Use reference transcripts that were detected in assembly. Provide reference.gtf file and a list of transcript_ids to use in a text file like expressed_ref_transcripts.txt
# normalized_count_file_names.txt lists the names of the files containing the normalized counts per 10bp block for each condition

ref_file = sys.argv[1]
expressed_ref = sys.argv[2]
norm_file_names = sys.argv[3]

# Get a list of the non-coding transcript ids annotated in CGD (tRNA, rRNA, ncRNA)
with open("non_coding_transcript_ids.txt", "r") as f:
    non_coding_transcript_ids = [line.strip() for line in f]

# Populate ref directory from reference gtf. Going to be important to get ref coords.
# "num_exons" stores number of exons. "exon_coords" is an ordered list of exon tuples
def populate_ref_dir(file):
    ref = {}
    counts = {"total": 0, "CGD": 0, "lncRNA": 0}
    with open(file, "r") as f:
        for line in f:
            if line.startswith("#"):
                continue
            info = line.split('\t')
            chrom = info[0]
            source = info[1]
            strand = info[6]
            if strand not in ["+", "-"]:
                continue
            attributes = info[8]
            for attr in attributes.split(";"):
                attr = attr.strip()
                if attr.startswith("transcript_id"):
                    transcript_id = attr.split()[1].replace('"', '')
            if info[2] == "transcript":
                start = int(info[3])
                end = int(info[4])
                
                counts["total"] += 1
                if source == "CGD":
                    counts["CGD"] += 1
                elif source == "lncCatalog":
                    counts["lncRNA"] += 1
                
                if chrom in ref:
                    if strand in ref[chrom]:
                        ref[chrom][strand][transcript_id] = {"start":start, "end":end, "num_exons":0, "exon_coords": []}
                    else:
                        ref[chrom][strand] = {transcript_id:{"start":start, "end":end, "num_exons":0, "exon_coords": []}}
                else:
                    ref[chrom] = {strand:{transcript_id:{"start":start, "end":end, "num_exons":0, "exon_coords": []}}}
            elif info[2] == "exon":
                ref[chrom][strand][transcript_id]["num_exons"] += 1
                ref[chrom][strand][transcript_id]["exon_coords"].append((int(info[3]), int(info[4])))
    return ref, counts


# Find the condition which has the greatest median or mean CPM per 10bp for particular region
def find_cond_max_single_exon(chrom, strand, start, end, method):
    cov_by_cond = {}
    for cond in coverage:
        if method == "mean":
            cov = calc_mean_exon_cov(cond, chrom, strand, start, end)
            cov_by_cond[cond] = cov
        else: # method == "median"
            cov = calc_med_exon_cov(cond, chrom, strand, start, end)
            cov_by_cond[cond] = cov
    # Get the names of the conditions with the highest & 2nd highest coverages of the region
    sorted_conds = sorted(cov_by_cond, key=cov_by_cond.get, reverse=True)
    cond_max = sorted_conds[0]
    
    return cond_max, cov_by_cond



# In the case of multi-exon transcripts where different exons have different max-coverage conditions, pick the condition which maximizes coverage across all exons
def find_cond_max_multi_exon(chrom, strand, exon_coords, method):
    # sum up the total CPM across all exon regions in a condition and divide by the sum of the total number of bins occupied by exons
    # return the condition which maximizes this value
    per_exon_cpm_by_cond = {}
    overall_exon_cov_per_cond = {}
    total_exon_bins = 0
    exon_counter = 1
    for exon_start, exon_end in exon_coords:
        start_bin, end_bin, num_bins = get_bins(exon_start, exon_end)
        total_exon_bins += num_bins
        x_cond_max, x_cpm_by_cond = find_cond_max_single_exon(chrom, strand, exon_start, exon_end, method)
        # Multiply by number of bins for that exon just to get the total CPM in that region irrespecitive of number of bins
        for k, v in x_cpm_by_cond.items():
            x_cpm_by_cond[k] = v * num_bins
        per_exon_cpm_by_cond[exon_counter] = x_cpm_by_cond
        exon_counter += 1
    for cond in coverage:
        overall_exon_cov_per_cond[cond] = 0
        for x in per_exon_cpm_by_cond:
            for k, v in per_exon_cpm_by_cond[x].items():
                if k == cond:
                    overall_exon_cov_per_cond[cond] += v
    # Now divide the total CPM counts by the total number of bins occupied by exons to get average CPM per 10bp bin = average coverage
    # N.B. Assumes that the number and sizes of exons are consistent across conditions
    for cond, total_count in overall_exon_cov_per_cond.items():
        overall_exon_cov_per_cond[cond] = total_count/total_exon_bins
        
    # Get the names of the conditions with the highest & 2nd highest overall exon coverages
    sorted_conds = sorted(overall_exon_cov_per_cond, key=overall_exon_cov_per_cond.get, reverse=True)
    cond_max = sorted_conds[0]
 
    return cond_max, overall_exon_cov_per_cond

    
# Coverage is CPM - normalized counts per 10 bp bins 
def get_bins(start, end):
    start_bin = math.floor(start / 10) * 10
    end_bin = math.floor(end / 10) * 10
    num_bins = (end_bin - start_bin) // 10
    #print(f"starting bin: {start_bin}, ending bin: {end_bin}, no. bins = {num_bins}")
    # If an exon is less than 10bp long, set num_bins = 1 to avoid dividing by zero error
    if num_bins == 0:
        num_bins = 1
    return start_bin, end_bin, num_bins


# Calculate the median CPM per 10bp over a specified exon region
def calc_med_exon_cov(cond, chrom, strand, start, end):
    start_bin, end_bin, num_bins = get_bins(start, end)
    coverage_counts = []
    i = start_bin
    while i <= end_bin:
        coverage_counts.append(coverage[cond][chrom][strand][str(i)])
        i += 10
    median_cov = statistics.median(coverage_counts)
    return median_cov


# Calculate the average CPM per 10bp over a specified exon region
def calc_mean_exon_cov(cond, chrom, strand, start, end):
    start_bin, end_bin, num_bins = get_bins(start, end)
    total_cov = 0
    i = start_bin
    while i <= end_bin:
        total_cov += int(coverage[cond][chrom][strand][str(i)])
        i += 10
    avg_cov = total_cov/num_bins
    return avg_cov
    

def extend_left(cond, avg_cov, chrom, strand, ref_bound, threshold):
    i = math.floor(ref_bound / 10) * 10
    local_cov = coverage[cond][chrom][strand][str(i)]
    
    while local_cov >= (threshold * avg_cov):
        cov_prev = coverage[cond][chrom][strand][str(i + 10)]
        cov_next = coverage[cond][chrom][strand][str(i - 10)]
        local_cov = (coverage[cond][chrom][strand][str(i)] + cov_prev + cov_next) / 3
        i -= 10 
        
    new_bound = i
    # if did not extend, return the original start instead of the rounded down bin co-oordinate
    return new_bound if new_bound <= ref_bound - 10 else ref_bound


def extend_right(cond, avg_cov, chrom, strand, ref_bound, threshold):
    i = math.floor(ref_bound / 10) * 10
    local_cov = coverage[cond][chrom][strand][str(i)]
    
    while local_cov >= (threshold * avg_cov):
        cov_prev = coverage[cond][chrom][strand][str(i + 10)]
        cov_next = coverage[cond][chrom][strand][str(i - 10)]
        local_cov = (coverage[cond][chrom][strand][str(i)] + cov_prev + cov_next) / 3
        i += 10

    new_bound = i
    # if did not extend, return the original end instead of the rounded down bin co-oordinate
    return new_bound if new_bound >= ref_bound + 10 else ref_bound


# Extension statistics from cov_adj directory 
def print_stats(d):
    # Print summary of extensions found overall
    print("TOTAL EXTENSIONS")
    extension_table(d)
    print()
    print()
    # Print five-number summary of extension lengths overall and per chromosome per strand
    five_number_summary(d)
    # Check if any coverage-extended transcripts now run into each other
    #overlap, overlapping_transcripts, overlapping_pairs = check_overlaps(d)
    print()


# Table of counts of extension types per strand and overall
def extension_table(d):
    extend_count = {'+': [0, 0], '-' : [0, 0]}
    total = 0
    for chrom in d:
        for strand in d[chrom]:
            for transcript_id, data in d[chrom][strand].items():
                if data["extended_5"] or data["extended_3"]:
                    total += 1
                if data["extended_5"]:
                    extend_count[strand][0] += 1
                if data["extended_3"]:
                    extend_count[strand][1] += 1
    print(f"Total extended transcripts: {total}")        
    print_summary(extend_count)


def print_summary(count):
    headers = ["Strand", "5-prime", "3-prime"]
    print('\t'.join(headers))
    print('\t'.join(["+"] + list(map(str, count['+']))))
    print('\t'.join(["-"] + list(map(str, count['-']))))
    print()


# Retrieve 5-number summaries of extension lengths prints them to a csv
def five_number_summary(d):
    extension_types = ["five_prime", "three_prime"]
    lengths_by_strand = {"+": {"five_prime": [], "three_prime": []}, "-": {"five_prime": [], "three_prime": []}}
    pcg_five_prime = []
    pcg_three_prime = []
    all_five_prime = []
    all_three_prime = []
    
    for chrom in d:
        for strand in d[chrom]:
            for transcript_id, data in d[chrom][strand].items():
                if data["extended_5"] and data["extended_3"]:
                    if strand == "+":
                        five_prime, three_prime = data["length_extended"]
                    else:
                        three_prime, five_prime = data["length_extended"]
                    all_five_prime.append(five_prime)
                    all_three_prime.append(three_prime)
                    lengths_by_strand[strand]["five_prime"].append(five_prime)
                    lengths_by_strand[strand]["three_prime"].append(three_prime)
                    if not transcript_id.startswith("LNCRNA") and not transcript_id in non_coding_transcript_ids:
                        pcg_five_prime.append(five_prime)
                        pcg_three_prime.append(three_prime)
                elif data["extended_5"]:
                    all_five_prime.append(data["length_extended"][0])
                    lengths_by_strand[strand]["five_prime"].append(data["length_extended"][0])
                    if not transcript_id.startswith("LNCRNA") and not transcript_id in non_coding_transcript_ids:
                        pcg_five_prime.append(data["length_extended"][0])
                elif data["extended_3"]:
                    all_three_prime.append(data["length_extended"][0])
                    lengths_by_strand[strand]["three_prime"].append(data["length_extended"][0])
                    if not transcript_id.startswith("LNCRNA") and not transcript_id in non_coding_transcript_ids:
                        pcg_three_prime.append(data["length_extended"][0])


    print("OVERALL STATS\n")
    for extension in extension_types:
        data = all_five_prime if extension == "five_prime" else all_three_prime
        if not data:
            print(f"{extension_type} extension lengths: no data available\n")
            continue
        minimum, q1, med, q3, maximum = numpy.percentile(data, [0, 25, 50, 75, 100], interpolation="midpoint")
        mean = round(sum(data)/len(data), 2)
        print(f"{extension} extension lengths (average = {mean})\nMinimum: {minimum}\tQ1: {q1}\tMedian: {med}\tQ3: {q3}\tMaximum: {maximum}\n")
    print()
    print()

    
    with open("all_five_prime_extensions.csv", "w") as csvfile:
        writer = csv.writer(csvfile)
        writer.writerow(all_five_prime)

    with open("all_three_prime_extensions.csv", "w") as csvfile:
        writer = csv.writer(csvfile)
        writer.writerow(all_three_prime)

    with open("pcg_five_prime_extensions.csv", "w") as csvfile:
        writer = csv.writer(csvfile)
        writer.writerow(pcg_five_prime)

    with open("pcg_three_prime_extensions.csv", "w") as csvfile:
        writer = csv.writer(csvfile)
        writer.writerow(pcg_three_prime)


    print("BREAKDOWN PER STRAND")
    for strand, extensions in lengths_by_strand.items():
        print(f"Extensions on {strand}")
        for extension_type in extension_types:
            data = extensions[extension_type]
            if not data:
                print(f"{extension_type}\t{strand} extension lengths: no data available\n")
                continue
            minimum, q1, med, q3, maximum = numpy.percentile(data, [0, 25, 50, 75, 100], interpolation="midpoint")
            mean = round(sum(data)/len(data), 2)
            print(f"\t{extension_type} extension lengths (average = {mean})\n\tMinimum: {minimum}\tQ1: {q1}\tMedian: {med}\tQ3: {q3}\tMaximum: {maximum}\n")
            print()


# Check if the coordinates of the coverage-extended transcripts run into each other
def check_overlaps(d):
    overlap = {}
    overlapping_transcripts = set()
    
    for chrom in d:
        for strand in d[chrom]:
            strand_transcripts = d[chrom][strand]
            for transcript_id, data in d[chrom][strand].items():
                start = data["adj_start"]
                end = data["adj_end"]
                overlaps = []
                for neighbour in strand_transcripts:
                    # every transcript will overlap with itself, skip this case
                    if neighbour == transcript_id:
                        continue
                    neighbour_start = strand_transcripts[neighbour]["adj_start"]
                    neighbour_end = strand_transcripts[neighbour]["adj_end"]
                    # transcripts overlap if they do not NOT overlap
                    if not (start > neighbour_end or end < neighbour_start):
                        overlaps.append(neighbour)
                if overlaps:
                    overlap.setdefault(chrom, {}).setdefault(strand, {})[transcript_id] = overlaps
                    overlapping_transcripts.add(transcript_id)
    
    multi_overlapping_transcripts = set()
    # list of overlap lengths in case I want to look at that.
    overlap_lengths = []
    overlapping_pairs = []
    envelopes = {}
    
    for chrom in overlap:
        for strand in overlap[chrom]:
            for t1, overlaps in overlap[chrom][strand].items():
                if len(overlaps) > 1:
                    multi_overlapping_transcripts.add(t1)
                t1_start, t1_end = d[chrom][strand][t1]["adj_start"], d[chrom][strand][t1]["adj_end"]
                for t2 in overlaps:
                    # make a set (unordered collection) of a pair of transcripts that overlap, so I do not over-count
                    overlap_pair = {t1, t2}
                    # If that pair of transcripts has already been consisdered, skip it
                    if overlap_pair in overlapping_pairs:
                        continue
                    overlapping_pairs.append(overlap_pair)
                    t2_start, t2_end = d[chrom][strand][t2]["adj_start"], d[chrom][strand][t2]["adj_end"]
                    # distinguish "normal" overlapping from enveloping, which is a bigger problem
                    if t2_start < t1_start and t2_end < t1_end:
                        overlap_lengths.append(t2_end - t1_start)
                    elif t2_start > t1_start and t2_end > t1_end:
                        overlap_lengths.append(t1_end - t2_start)
                    else: # one envelops the other
                        if t2_start < t1_start and t2_end > t1_end:
                            envelopes.setdefault(t2, [])
                            envelopes[t2].append(t1)
                        elif t1_start < t2_start and t1_end > t2_end:
                            envelopes.setdefault(t1, [])
                            envelopes[t1].append(t2)

    total_overlapping_transcripts = sum(len(overlap[chrom][strand])
                                        for chrom in overlap
                                        for strand in overlap[chrom])
    print(f"WARNING: {total_overlapping_transcripts} transcripts overlap with others after extending\n"
          f"\tOf which {len(multi_overlapping_transcripts)} overlap with multiple extended transcripts and {len(envelopes)} transcripts envelop others after extension")

    return overlap, overlapping_transcripts, overlapping_pairs
                
                

# Get names of files containing normalized counts for each condition
with open(norm_file_names, "r") as f:
    norm_files = [line.strip() for line in f]

# Read in normalized counts for 10bp windows for each condition
# coverage directory has structure like {chrom: {strand: {window_start_position: {normalized_read_count}}}}
coverage = {}

for file in norm_files:
    cond = file.replace("_normalized_count.txt", "")
    coverage[cond] = {}
    
    with open("/home/mfilipkowska/lustre/coverage_check_NEW/coverage_output/"+file, "r") as f:
        print(f"Reading in coverage data for {cond}...")
        for line in f:
            info = line.strip().split('\t')
            chrom = info[0]
            strand = info[5]
            win_start = info[1]
            count = float(info[6])
            if chrom in coverage[cond]:
                if strand in coverage[cond][chrom]:
                    coverage[cond][chrom][strand][win_start] = count
                else:
                    coverage[cond][chrom][strand] = {win_start: count}
            else:
                coverage[cond][chrom] = {strand: {win_start: count}}


# Check coverage dictionary
print("\nCoverage dictionary successfully built.")
print(f"Total conditions loaded: {len(coverage)}")

# Populate ref directory
ref, ref_counts = populate_ref_dir(ref_file)
print(f'{ref_counts["total"]} reference transcripts\n\tOf which {ref_counts["CGD"]} are from the CGD and {ref_counts["lncRNA"]} are lncRNAs')

# Read in expressed ref transcripts and count
with open(expressed_ref, "r") as f:
    expressed_transcripts = [line.strip() for line in f]
    
expressed_counts = {"total": 0, "CGD_non_coding": 0, "CGD_coding": 0, "lncRNA": 0}
for transcript_id in expressed_transcripts:
    expressed_counts["total"] += 1
    if transcript_id.startswith("B9J08"):
        if transcript_id in non_coding_transcript_ids:
            expressed_counts["CGD_non_coding"] += 1
        else:
            expressed_counts["CGD_coding"] += 1
    elif transcript_id.startswith("LNCRNA"):
        expressed_counts["lncRNA"] += 1

print(f'{expressed_counts["total"]} reference transcripts loaded for analysis\n\tOf which {expressed_counts["CGD_coding"]} are protein coding and {expressed_counts["CGD_non_coding"]} and non-coding from the CGD, and {expressed_counts["lncRNA"]} are lncRNAs')
print()

# find the extensions given a list of transcript IDs to process, a method of comapring (median or mean) and a threshold (proportion)
def process_extensions(ids, method, threshold):
    if method not in ["mean", "median"]:
        print("Invalid method")
        return None
    if threshold < 0 or threshold > 1:
        print("Invalid threshold")
        return None
    print(f"METHOD = {method}\nTHRESHOLD = {threshold}")
   
    # Make a cheeky counter of conditions to keep track of the number of times each is chosen as the max-coverage condition
    cond_max_counts = {}
    for cond in coverage:
        cond_max_counts[cond] = 0

    # Output of extension algorithm will be a directory containing coverage-extended transcripts like ref with additional keys & values
    # cov_adj = {chrom: {strand: {transcript_id: {"start": ... , "end": ... , "num_exons": ... , "exon_coords": [] , "adj_start": ... , "adj_end": ... , "extended_5": T/F "extended_3": T/F}
    cov_adj = {}
    
    # Find extensions in 5' and 3' directions based on read coverage
    # Two pathways to consider: single-exon transcripts and multi-exon transcripts
        
    # Skip transcripts where the average coverage per 10 bp is very low (<0.5 CPM)in condition where the transcript is most expressed - suggests overall sparse/inconsistent coverage
    low_cov_transcripts = {}
    low_cov_tids = []
    # Note transcripts which have an exon that is < 10bp long to look at later
    short_exon_transcripts = []

    other_skipped = set()
        
    for chrom in ref:
        for strand in ref[chrom]:
            print(f"Extending transcripts on {chrom}, {strand} strand")        
            for transcript_id, data in ref[chrom][strand].items():
                # skip transcripts not represented in assembly
                if transcript_id not in ids:
                    continue
        
                short_exon = False

                # N.B. the variable avg_cov actually stores the median cov per 10bp if method == "median".
                # The extension logic is the same regardless of if the median or mean of CPM per 10bp is used to gate extensions
                
                # Single-exon transcripts
                if data["num_exons"] == 1:
                    start, end = data["start"], data["end"]
                    cond_max, cov_by_cond = find_cond_max_single_exon(chrom, strand, start, end, method)
                    avg_cov = cov_by_cond[cond_max]
                    if end - start + 1 < 10:
                        short_exon = True
                  
                # Multi-exon transcripts
                else:
                    cond_max, cov_by_cond = find_cond_max_multi_exon(chrom, strand, data["exon_coords"], method)
                    avg_cov = cov_by_cond[cond_max]
                    # Any generator returns true if any element in the generator is true. 
                    short_exon = any(
                        exon_end - exon_start + 1 < 10 
                        for exon_start, exon_end in data["exon_coords"]
                    )
                    # Get the start and end of the transcript overall
                    start, end = data["start"], data["end"]
        
                # Extend, same method for single and multi-exon transcripts
                    
                # Skip transcripts which have very low average CPM per 10bp, could indicate inconsistent coverage at that locus
                if avg_cov < 0.5:
                    low_cov_tids.append(transcript_id)
                    low_cov_transcripts.setdefault(chrom, {}).setdefault(strand, {})[transcript_id] = copy.deepcopy(data)
                    low_cov_transcripts[chrom][strand][transcript_id]["cond_max_cov"] = cond_max
                    low_cov_transcripts[chrom][strand][transcript_id]["avg_cov_10bp"] = avg_cov
                    continue
        
                cond_max_counts[cond_max] += 1

                # Extend, making sure that the extended ends are not more than 50bp apart across the three highest cov conditions
                # Otherwise default to shortest extension (max adj_start or min adj_end)
                # Get the names of the conditions with the top 3 highest coverages of the region
                sorted_conds = sorted(cov_by_cond, key=cov_by_cond.get, reverse=True)
                highest_cov_conds = sorted_conds[:3]
                adj_starts = []
                adj_ends = []

                for cond in highest_cov_conds:
                    cov = cov_by_cond[cond]
                    if cov < 0.5:
                        highest_cov_conds.remove(cond)
                        continue
                    adj_starts.append(extend_left(cond, cov, chrom, strand, start, threshold))
                    adj_ends.append(extend_right(cond, cov, chrom, strand, end, threshold))
                if len(highest_cov_conds) < 2:
                    other_skipped.add(transcript_id)
                    continue
                start_range = max(adj_starts) - min(adj_starts)
                if start_range >= 50:
                    adj_start = max(adj_starts)
                else:
                    adj_start = adj_starts[0]
                end_range = max(adj_ends) - min(adj_ends)
                if end_range >= 50:
                    adj_end = min(adj_ends)
                else:
                    adj_end = adj_ends[0]
                    
                    
                extended_5, extended_3 = False, False
                # length_extended will store a list of extension lengths.
                # If both ends of a transcript are extended, the length of the extension towards the "left" is given first
                # I.e."left" is the 5' extension on the sense strand or 3' extension on the antisense strand
                length_extended = []
                if adj_start != start:
                    length_extended.append(start - adj_start + 1)
                    if strand == '+':
                        extended_5 = True
                    else: # strand == '-'
                        extended_3 = True
                if adj_end != end:
                    length_extended.append(adj_end - end + 1)
                    if strand == '+':
                        extended_3 = True
                    else: # strand == '-'
                        extended_5 = True
        
                # Initialize ouput cov_adj directory
                cov_adj.setdefault(chrom, {}).setdefault(strand, {})[transcript_id] = copy.deepcopy(data)
        
                # Add the extra attributes
                cov_adj[chrom][strand][transcript_id]["cond_max_cov"] = cond_max
                cov_adj[chrom][strand][transcript_id]["avg_cov_10bp"] = avg_cov 
                cov_adj[chrom][strand][transcript_id]["adj_start"] = adj_start
                cov_adj[chrom][strand][transcript_id]["adj_end"] = adj_end
                cov_adj[chrom][strand][transcript_id]["extended_5"] = extended_5
                cov_adj[chrom][strand][transcript_id]["extended_3"] = extended_3
                cov_adj[chrom][strand][transcript_id]["length_extended"] = length_extended
        
                # Collect transcripts with short exons (but passed minimum average cov and resolved a single cond_max)to have a look at later
                if short_exon:
                    short_exon_transcripts.append(transcript_id)
                    
        
    total_skipped = sum(
        len(low_cov_transcripts[chrom][strand]) 
        for chrom in low_cov_transcripts
        for strand in low_cov_transcripts[chrom])
    print(f"\nSkipped {total_skipped} transcripts due to low coverage (median CPM per 10bp < 0.5 in max-coverage condition)")
    print(f"{len(other_skipped)} transcripts skipped because <2 conditions >0.5 CPM")
    if len(other_skipped) != 0:
        print(f"Also skipped {len(other_skipped)} transcripts because they did not have median CPM per 10bp > 0.5 in at least two conditions)")
    print(f"\n{sum(cond_max_counts[cond] for cond in cond_max_counts) - len(other_skipped)} transcripts considered")
    print()
        
    print(f"WARNING: {len(short_exon_transcripts)} transcripts have exons that are less than 10bp long in the original reference annotations")
    print()
        
    '''
    # Print the counts of max-coverage conditions
    print("Checking counts of transcripts with maximum average CPM per 10bp bin in that condition")
    for cond in cond_max_counts:
        print(f"{cond}\t{cond_max_counts[cond]}")
    print()
    print()
    '''
    return cov_adj, low_cov_tids, short_exon_transcripts


# In overlapping_transcripts_2, if a PCG extends into a predicted lncRNA, then the predicted lncRNA is actually part of the PCG UTR
# Need to exclude out these lncRNAs from the ones which are supported
# Use the list of overlapping transcript pairs from check_overlaps() when the comparision threshold is 0.8
def identify_fake_lncRNAs(overlapping_pairs):
    PCG_lncRNA_overlaps = []
    other_overlaps = []
    processed_pcgs = []
    processed_lncRNAs = []
    fake_lncRNAs = set()
    PCGs_with_lncRNA_extensions = set()
    
    for pair in overlapping_pairs:
        t1, t2 = pair
        if t1.startswith("LNCRNA") and t2.startswith("B9J08"):
            lncRNA = t1
            pcg = t2
            PCG_lncRNA_overlaps.append(pair)
        elif t1.startswith("B9J08") and t2.startswith("LNCRNA"):
            pcg = t1
            lncRNA = t2
            PCG_lncRNA_overlaps.append(pair)
        else:
            other_overlaps.append(pair)
            continue
    
        fake_lncRNAs.add(lncRNA)
        PCGs_with_lncRNA_extensions.add(pcg)

    print(f"Out of {len(overlapping_pairs)} pairs of overlapping transcripts:\n\t{len(PCGs_with_lncRNA_extensions)} were a PCG extended into a predicted lncRNA and {len(other_overlaps)} were not.\n\t{len(fake_lncRNAs)} predicted lncRNAs are actually UTRs of PCGs.\n")
    
    return fake_lncRNAs


# Make a summary file in gtf format of reference transcripts and candidate UTRs (exclude fake lncRNAs and non-expressed ref transcripts)
def make_gtf(ref, cov_adj_dir, extended_transcripts):
    lines = []
    problems = []
    for chrom in ref:
        for strand in ref[chrom]:
            for transcript_id, ref_data in ref[chrom][strand].items():

                # Skip transcripts not expressed in final assembly or fake lncRNAs
                if transcript_id not in expressed_transcripts_minus_fake_lncRNAs:
                    continue
                
                # Write the transcripts which were not extended
                if transcript_id not in extended_transcripts:
                    gene_id = transcript_id.rstrip("-T")
                    
                    if transcript_id.startswith("B9J08"): #CGD source
                        source = "CGD"
                        # Add each transcript as a "transcript" feature first, before breaking it up into exons
                        feature = "transcript"
                        start = ref_data["start"]
                        end = ref_data["end"]
                        attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '";' 
                        newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                        lines.append(newline)
                        
                        # Write each exon separately if multi-exon transcript
                        feature = "exon"
                        if ref_data["num_exons"] != 1:
                            for i in range(ref_data["num_exons"]):
                                start, end = ref_data["exon_coords"][i]
                                exon_no = i + 1
                                feature_id = transcript_id + "." + str(exon_no)
                                attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '"; feature_id "' + feature_id + '";' 
                                newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                                lines.append(newline)
                        else: # just one exon
                            start, end = ref_data["start"], ref_data["end"]
                            feature_id = transcript_id + ".1"
                            attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '"; feature_id "' + feature_id + '";' 
                            newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                            lines.append(newline)
                    
                    else: # lncRNA
                        source = "lncCatalog"
                        # Add each transcript as a "transcript" feature first, then exons
                        feature = "transcript"
                        start = ref_data["start"]
                        end = ref_data["end"]
                        attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '";' 
                        newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                        lines.append(newline)
                        
                        feature = "exon"
                        if ref_data["num_exons"] != 1:
                            for i in range(ref_data["num_exons"]):
                                start, end = ref_data["exon_coords"][i]
                                exon_no = i + 1
                                attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '";'
                                newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                                lines.append(newline)
                        else: # just one exon
                            start, end = ref_data["start"], ref_data["end"]
                            attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '";'
                            newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                            lines.append(newline)

                
                # Extended transcripts
                elif transcript_id in extended_transcripts:
                    data = cov_adj_dir[chrom][strand][transcript_id]
                    gene_id = transcript_id.rstrip("-T")
                    
                    if transcript_id.startswith("B9J08"):
                        # Add each transcript as a "transcript" feature first, before breaking it up into UTRs and exons
                        source = "CGD"
                        feature = "transcript"
                        start = data["adj_start"]
                        end = data["adj_end"]
                        attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '";' 
                        newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                        lines.append(newline)
                        
                        # Add exon and UTR features in correct order
                        if strand == '+':
                            # 5' UTR
                            if data["extended_5"]:
                                source = "extension_algorithm"
                                feature = "5_prime_UTR" if not transcript_id in non_coding_transcript_ids else "5_prime_extension"
                                start = data["adj_start"]
                                end = data["start"] - 1
                                feature_id = transcript_id + "." + feature
                                attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '"; feature_id "' + feature_id + '";' 
                                newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                                lines.append(newline)
        
                            # Regular ORF/CDS feature. Call them exons
                            source = "CGD"
                            feature = "exon"
                            # Write each exon separately if multi-exon transcript
                            if data["num_exons"] != 1:
                                for i in range(data["num_exons"]):
                                    start, end = data["exon_coords"][i]
                                    exon_no = i + 1
                                    feature_id = transcript_id + "." + str(exon_no)
                                    attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '"; feature_id "' + feature_id + '";' 
                                    newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                                    lines.append(newline)
                            else: # just one exon
                                start, end = data["start"], data["end"]
                                feature_id = transcript_id + ".1"
                                attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '"; feature_id "' + feature_id + '";' 
                                newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                                lines.append(newline)
    
                            # 3' UTR
                            if data["extended_3"]:
                                source = "extension_algorithm"
                                feature = "3_prime_UTR" if not transcript_id in non_coding_transcript_ids else "3_prime_extension"
                                start = data["end"] + 1
                                end = data["adj_end"]
                                feature_id = transcript_id + "." + feature
                                attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '"; feature_id "' + feature_id + '";'
                                newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                                lines.append(newline)
    
                        elif strand == '-':
                            # 3_prime_UTR
                            if data["extended_3"]:
                                source = "extension_algorithm"
                                feature = "3_prime_UTR" if not transcript_id in non_coding_transcript_ids else "3_prime_extension"
                                start = data["adj_start"]
                                end = data["start"] - 1
                                feature_id = transcript_id + "." + feature
                                attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '"; feature_id "' + feature_id + '";'
                                newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                                lines.append(newline)
                                
                            # exons
                            source = "CGD"
                            feature = "exon"
                            # Write each exon separately if multi-exon transcript
                            if data["num_exons"] != 1:
                                for i in range(data["num_exons"]):
                                    start, end = data["exon_coords"][i]
                                    exon_no = i + 1
                                    feature_id = transcript_id + "." + str(exon_no)
                                    attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '"; feature_id "' + feature_id + '";' 
                                    newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                                    lines.append(newline)
                            else: # just one exon
                                start, end = data["start"], data["end"]
                                feature_id = transcript_id + ".1"
                                attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '"; feature_id "' + feature_id + '";' 
                                newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                                lines.append(newline)
                            
                            # 5_prime_UTR
                            # 5' UTR
                            if data["extended_5"]:
                                source = "extension_algorithm"
                                feature = "5_prime_UTR" if not transcript_id in non_coding_transcript_ids else "5_prime_extension"
                                start = data["end"] + 1
                                end = data["adj_end"]
                                feature_id = transcript_id + "." + feature
                                attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '"; feature_id "' + feature_id + '";' 
                                newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                                lines.append(newline)
                        
                    else: # lncRNA
                        source = "lncCatalog"
                        # Add each transcript as a "transcript" feature first, then exons
                        feature = "transcript"
                        start = data["adj_start"]
                        end = data["adj_end"]
                        attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '";' 
                        newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                        lines.append(newline)

                        if strand == '+':
                            # 5' extension
                            if data["extended_5"]:
                                source = "extension_algorithm"
                                feature = "5_prime_extension"
                                start = data["adj_start"]
                                end = data["start"] - 1
                                feature_id = transcript_id + "." + feature
                                attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '"; feature_id "' + feature_id + '";' 
                                newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                                lines.append(newline)

                            # exons
                            feature = "exon"
                            if data["num_exons"] != 1:
                                for i in range(data["num_exons"]):
                                    start, end = data["exon_coords"][i]
                                    # If the first exon, check if extended left. If last exon, check if extended right
                                    if data["exon_coords"][i] == data["exon_coords"][0]:
                                        start = data["adj_start"]
                                    elif data["exon_coords"][i] == data["exon_coords"][-1]:
                                        end = data["adj_end"]
    
                                    exon_no = i + 1
                                    attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '";'
                                    newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                                    lines.append(newline)
                            else: # just one exon
                                start, end = data["adj_start"], data["adj_end"]
                                attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '";'
                                newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                                lines.append(newline)

                            # 3' extension
                            if data["extended_3"]:
                                source = "extension_algorithm"
                                feature = "3_prime_extension"
                                start = data["end"] + 1
                                end = data["adj_end"]
                                feature_id = transcript_id + "." + feature
                                attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '"; feature_id "' + feature_id + '";'
                                newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                                lines.append(newline)


                        elif strand == '-':
                            # 3' extension
                            if data["extended_3"]:
                                source = "extension_algorithm"
                                feature = "3_prime_extension"
                                start = data["adj_start"]
                                end = data["start"] - 1
                                feature_id = transcript_id + "." + feature
                                attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '"; feature_id "' + feature_id + '";'
                                newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                                lines.append(newline)

                            # exons
                            feature = "exon"
                            if data["num_exons"] != 1:
                                for i in range(data["num_exons"]):
                                    start, end = data["exon_coords"][i]
                                    # If the first exon, check if extended left. If last exon, check if extended right
                                    if data["exon_coords"][i] == data["exon_coords"][0]:
                                        start = data["adj_start"]
                                    elif data["exon_coords"][i] == data["exon_coords"][-1]:
                                        end = data["adj_end"]
    
                                    exon_no = i + 1
                                    attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '";'
                                    newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                                    lines.append(newline)
                            else: # just one exon
                                start, end = data["adj_start"], data["adj_end"]
                                attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '";'
                                newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                                lines.append(newline)

                            # 5' extension
                            if data["extended_5"]:
                                source = "extension_algorithm"
                                feature = "5_prime_extension"
                                start = data["end"] + 1
                                end = data["adj_end"]
                                feature_id = transcript_id + "." + feature
                                attributes = 'transcript_id "' + transcript_id + '"; gene_id "' + gene_id + '"; feature_id "' + feature_id + '";' 
                                newline = '\t'.join([chrom, source, feature, str(start), str(end), '.', strand, '.', attributes])
                                lines.append(newline)

                else: # Not extended and not in expressed_transcripts_minus_fake_lncRNAs. These transcripts are either not expressed or fake lncRNAs
                    problems.append(transcript_id)

    print(f"Expected {len(expressed_transcripts_minus_fake_lncRNAs)} transcripts")
    count_trans = 0
    for line in lines:
        if "\ttranscript\t" in line:
            count_trans += 1
    print(f"Will write {count_trans} transcript entries")
    print(f"{len(problems)} transcripts are not written")

    with open("transcripts_with_extensions.gtf", "w") as w:
        w.write("# Reference transcripts from CGD and lncCatalog expressed in my transcriptome assembly, with candidate UTRs detected from coverage analysis\n")
        w.write("# Chrom\tSource\tFeature\tStart\tEnd\tScore\tStrand\tFrame\tAttributes\n")
        for line in lines:
            w.write(line+'\n')


# First process all 10 740 expressed ref transcripts, then take the ids of transcripts which overlap with others after extension and process those again with a stricter threshold
print("Extending...\n")
cov_adj_1, low_cov_tids_1, short_exon_transcripts_1 = process_extensions(expressed_transcripts, "median", 0.5)
# Check if any coverage-extended transcripts now run into each other
overlap_1, overlapping_transcripts_1, overlapping_pairs_1 = check_overlaps(cov_adj_1)
print()


# In overlapping_transcripts_2, if a PCG extends into a predicted lncRNA, then the predicted lncRNA is actually part of the PCG UTR
# Need to exclude out these lncRNAs from the ones which are supported
# Use the list of overlapping transcript pairs from check_overlaps() when the comparision threshold is 0.8
fake_lncRNAs = identify_fake_lncRNAs(overlapping_pairs_1)

with open("fake_lncRNAs.txt", "w") as w:
    for lncRNA in fake_lncRNAs:
        w.write(lncRNA+'\n')

# remove the fake lncRNAs from the list of expressed ref transcripts
expressed_transcripts_minus_fake_lncRNAs = [transcript_id for transcript_id in expressed_transcripts if transcript_id not in fake_lncRNAs]
print(f"There are {len(expressed_transcripts_minus_fake_lncRNAs)} expressed transcripts excluding fake lncRNAs\n")

# Run extension algorithm on this new list of transcripts with original threshold (0.5)
print("Final refinement...\n")
cov_adj_2, low_cov_tids_2, short_exon_transcripts_2 = process_extensions(expressed_transcripts_minus_fake_lncRNAs, "median", 0.5)
overlap_2, overlapping_transcripts_2, overlapping_pairs_2 = check_overlaps(cov_adj_2)
print()

# FINAL STATS
# Remove transcripts that still overlaps after extending
# Count up how many transcripts of each type were extended
extend_count = {"CGD_non_coding": 0, "CGD_coding": 0, "lncRNAs": 0}
to_remove = set()
cov_adj_final = {}
extended_transcripts = set()

for chrom in cov_adj_2:
    for strand in cov_adj_2[chrom]:
        for transcript_id, data in cov_adj_2[chrom][strand].items():
            # Remove transcripts which still overlap others, are fake lncRNAs or low coverage
            if transcript_id not in overlapping_transcripts_2 and transcript_id not in fake_lncRNAs and transcript_id not in low_cov_tids_2:
                cov_adj_final.setdefault(chrom, {}).setdefault(strand, {})[transcript_id] = copy.deepcopy(data)
                
                if data["extended_5"] or data["extended_3"]:
                    extended_transcripts.add(transcript_id)
                    if transcript_id.startswith("B9J08"):
                        if transcript_id in non_coding_transcript_ids:
                            extend_count["CGD_non_coding"] += 1
                        else:
                            extend_count["CGD_coding"] += 1
                    elif transcript_id.startswith("LNCRNA"):
                        extend_count["lncRNAs"] += 1
            else:
                to_remove.add((chrom, strand, transcript_id))
                    

print(f"\n{len(to_remove)} transcripts were removed to get cov_adj_final\n")

cov_adj_transcripts = []
for chrom in cov_adj_final:
    for strand in cov_adj_final[chrom]:
        for transcript_id in cov_adj_final[chrom][strand]:
            cov_adj_transcripts.append(transcript_id)

print(f"Total transcripts considered for extension after removing fake lncRNAs, persistent overlappers and low cov transcripts: {len(cov_adj_transcripts)}")
print(f"Total transcripts extended: {len(extended_transcripts)}")
print(f"Total transcripts not considered for extension: {len(overlapping_transcripts_2) + len(low_cov_tids_2)}\n\t{len(low_cov_tids_2)} low coverage transcripts and {len(overlapping_transcripts_2)} persistant overlappers")
print()

print_stats(cov_adj_final)

print("Counts of transcripts extended by type")
for x, y in extend_count.items():
    print(f"{x}:\t{y}")
print()

# Make a summary file of the short exon transcripts to have a look at, were these extended?

# Make a list of transcripts which were expressed but not considered for extension due to low median cov or persistant overlapping
other_expressed_transcripts = [transcript_id for transcript_id in expressed_transcripts_minus_fake_lncRNAs if transcript_id not in cov_adj_transcripts]
print(f"There are {len(other_expressed_transcripts)} transcripts which were not considered for extension but are not fake lncRNAs\n")

# Make a gtf file containing the ref co-ordinates of transcripts not considered for coverage-based extensions (low median cov or persistent overlappers), and the co-ordinates of extended transcripts (exons and UTRs). Remember to exclude fake lncRNAs
missing = [
    tid for tid in expressed_transcripts_minus_fake_lncRNAs
    if tid not in low_cov_tids_2
    and tid not in overlapping_transcripts_2
    and tid not in fake_lncRNAs
    and not any(tid in cov_adj_final[chrom][strand]
                for chrom in cov_adj_final for strand in cov_adj_final[chrom])
]
print(f"{len(missing)} transcripts unaccounted for:")
for tid in missing[:20]:
    print(tid)
    
make_gtf(ref, cov_adj_final, extended_transcripts)
print("Made summary gtf file")
