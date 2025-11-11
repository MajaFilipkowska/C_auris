# Identify overlapping transcripts between stringtie-assembled transcriptome and annotated reference

# Usage: python find_overlaps.py exp.gtf ref.gtf exp.tmap
import sys

if len(sys.argv) != 4:
    print("Usage: find_overlaps.py exp.gtf ref.gtf exp.tmap", file=sys.stderr)
    sys.exit(1)

exp_file = sys.argv[1]
ref_file = sys.argv[2]
tmap_file = sys.argv[3]

# Populate exp and ref dictionaries

exp = {}
ref = {}

# Populate exp
with open(exp_file, "r") as f:
    for line in f:
        if line.startswith("#"):
            continue
        info = line.split('\t')
        contig = info[0]
        strand = info[6]
        if strand not in ["+", "-"]:
            continue
        attributes = info[8]
        for attr in attributes.split(";"):
            attr = attr.strip()
            if attr.startswith("transcript_id"):
                transcript_id = attr.split()[1].replace('"', '')
            elif attr.startswith("gene_id"):
                gene_id = attr.split()[1].replace('"', '')
        start = int(info[3])
        end = int(info[4])
        if info[2] == "transcript":
            if contig in exp:
                if strand in exp[contig]:
                    if gene_id in exp[contig][strand]:
                        exp[contig][strand][gene_id][transcript_id] = {"start":start, "end":end, "exons":0, "exon_coords": []}
                    else:
                        exp[contig][strand][gene_id] = {transcript_id:{"start":start, "end":end, "exons":0, "exon_coords": []}}
                else:
                    exp[contig][strand] = {gene_id:{transcript_id:{"start":start, "end":end, "exons":0, "exon_coords": []}}}
            else:
                exp[contig] = {strand:{gene_id:{transcript_id:{"start":start, "end":end, "exons":0, "exon_coords": []}}}}
        elif info[2] == "exon":
            exp[contig][strand][gene_id][transcript_id]["exons"] += 1
            exp[contig][strand][gene_id][transcript_id]["exon_coords"].append((int(info[3]), int(info[4])))


# Populate ref and make list of all lncRNA ids
lncRNAs = []

with open(ref_file, "r") as f:
    for line in f:
        if line.startswith("#"):
            continue
        info = line.split('\t')
        contig = info[0]
        strand = info[6]
        if strand not in ["+", "-"]:
            continue
        attributes = info[8]
        for attr in attributes.split(";"):
            attr = attr.strip()
            if attr.startswith("transcript_id"):
                transcript_id = attr.split()[1].replace('"', '')
            elif attr.startswith("gene_id"):
                gene_id = attr.split()[1].replace('"', '')
        if info[2] == "transcript":
            start = int(info[3])
            end = int(info[4])
            if info[1] == "lncCatalog":
                lncRNAs.append(transcript_id)
            if contig in ref:
                if strand in ref[contig]:
                    if gene_id in ref[contig][strand]:
                        ref[contig][strand][gene_id][transcript_id] = {"start":start, "end":end, "exons":0}
                    else:
                        ref[contig][strand][gene_id] = {transcript_id:{"start":start, "end":end, "exons":0}}
                else:
                    ref[contig][strand] = {gene_id:{transcript_id:{"start":start, "end":end, "exons":0}}}
            else:
                ref[contig] = {strand:{gene_id:{transcript_id:{"start":start, "end":end, "exons":0}}}}
        elif info[2] == "exon":
            ref[contig][strand][gene_id][transcript_id]["exons"] += 1

# Get a list of the non-coding transcript ids annotated in CGD (tRNA, rRNA, ncRNA)
with open("non_coding_transcript_ids.txt", "r") as f:
    non_coding_transcript_ids = [line.strip() for line in f]

# Check if any transcript features have the same gene ID. Verify total number of contigs, gene IDs and transcripts in the stringtie transcriptome and ref
def check(d, label=""):
    total_geneIDs = 0
    unique_geneIDs = set()
    total_transcripts = 0
    duplicate_geneIDs = {}
    print("Checking " + label)
    for contig in d:
        for strand in d[contig]:
            total_geneIDs += len(d[contig][strand])
            for gene_id in d[contig][strand]:
                total_transcripts += len(d[contig][strand][gene_id])
                count_transcripts = len(d[contig][strand][gene_id])
                if count_transcripts == 1:
                    unique_geneIDs.add(gene_id)
                elif count_transcripts > 1:
                    duplicate_geneIDs[gene_id] = d[contig][strand][gene_id]

    print(str(len(d)) + " contigs")
    print(str(total_geneIDs) + " gene IDs")
    print(str(total_transcripts) + " transcripts")
    print(str(len(duplicate_geneIDs)) + " gene IDs are are assigned to multiple transcripts")
    print(str(len(unique_geneIDs)) + " gene IDs are unique (assigned to only one transcript)")
    print()
    return duplicate_geneIDs

# make a boxplot of number of transcript IDs assigned to geneIDs (if gene ID is assigned to multiple transcripts)
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from collections import Counter

def isoform_check(duplicate_geneIDs, one_overlap, more_overlaps):   
    # Get counts of isoforms per gene id
    # Check how many transcripts assigned to duplicate gene ids are unique vs multi-overlappers
    data = []
    transIDs_unique_overlap = []
    transIDs_multi_overlap = []
    transIDs_no_overlap = []
    for gene_id, transcripts in duplicate_geneIDs.items():
        data.append(len(transcripts))
        for transcript in transcripts:
            if transcript in one_overlap:
                transIDs_unique_overlap.append(transcript)
            elif transcript in more_overlaps:
                transIDs_multi_overlap.append(transcript)
            else:
                transIDs_no_overlap.append(transcript)
              
    # Count how many genes have N isoforms
    counts = Counter(data)
    x = sorted(counts.keys())       # isoform numbers
    y = [counts[i] for i in x]      # how many genes have that many isoforms

    # Make Bar Chart
    plt.figure(figsize=(8,5))
    plt.bar(x, y, color="steelblue", edgecolor="black")
    plt.xlabel("Number of isoforms per gene", fontsize=12)
    plt.ylabel("Number of genes", fontsize=12)
    plt.title("Distribution of isoform counts per gene", fontsize=14)
    plt.xticks(x)   # show all isoform numbers on x-axis
    plt.tight_layout()
    plt.savefig("isoformsPerGene.png", dpi=300, bbox_inches='tight')

    
    # Do transcripts assigned to the same geneID differ in length and no. of exons?
    isoforms_diff_length = {}
    isoforms_diff_exons = {}
    
    for gene_id, transcript_data in duplicate_geneIDs.items():
        num_exons = set()
        for transcript_id, info in transcript_data.items():
            num_exons.add(["exons"])
        if len(num_exons) > 1:
            isoforms_diff_length[gene_id] = transcript_data
            
    
    print("Checking transcripts assigned to duplicate gene ids...")
    print(str(len(duplicate_geneIDs)) + " gene IDs are are assigned to multiple transcripts")
    print(str(sum(data)) + " transcripts are assigned to these duplicated gene IDs")
    print(str(len(transIDs_unique_overlap)) + " transcripts overlap unique with one ref")
    print(str(len(transIDs_multi_overlap)) + " transcripts overlap with more than one ref")
    print(str(len(transIDs_no_overlap)) + " transcripts have no ref overlaps")
    print()
    print(f"{len(isoforms_diff_length)} gene IDs are assigned to transcripts with different no. exons")
    print()


# Return directory of transcripts for that contig and strand, regardless of gene id. Use to find overlaps
def flatten_transcripts(d, contig, strand):
    flat = {}
    if contig not in d or strand not in d[contig]:
        return flat
    for gene_id in d[contig][strand]:
        for transcript_id, data in d[contig][strand][gene_id].items():
            flat[transcript_id] = data
    return flat

def flatten_overlap(d):
    flat = {}
    for contig in d:
        for strand in d[contig]:
            for transcript_id, overlaps in d[contig][strand].items():
                flat[transcript_id] = overlaps
    return flat

# Find ref transcripts which overlap with exp transcripts
def find_overlaps_from_gtfs(exp_dir, ref_dir):
    overlap = {}
    
    for contig in exp_dir:
        if contig not in overlap:
            overlap[contig] = {"+": {}, "-": {}}
        for strand in ["+", "-"]:
            exp_transcripts = flatten_transcripts(exp_dir, contig, strand)
            ref_transcripts = flatten_transcripts(ref_dir, contig, strand)
            for name, exp_data in exp_transcripts.items():
                start = exp_data["start"]
                end = exp_data["end"]
                ref_overlaps = []
                for ref_name, ref_data in ref_transcripts.items():
                    ref_start = ref_data["start"]
                    ref_end = ref_data["end"]
                    if not (ref_end < start or ref_start > end):
                        ref_overlaps.append(ref_name)
                overlap[contig][strand][name] = ref_overlaps

    # Count how many exp transcripts have 0, 1 or >1 ref overlaps
    # How many transcripts overlap uniquely with predicted lncRNAs?
    no_overlaps = []
    one_overlap = []
    more_overlaps = []
    lncRNA_unique_overlaps = []
    
    for contig in overlap:
        for strand in overlap[contig]:
            for name, overlaps in overlap[contig][strand].items():
                if not overlaps:
                    no_overlaps.append(name)
                elif len(overlaps) == 1:
                    one_overlap.append(name)
                    if overlaps[0].startswith("LNCRNA"):
                        lncRNA_unique_overlaps.append(name)
                elif len(overlaps) > 1:
                    more_overlaps.append(name)

    print("Rough Transcript Stats:")
    print(str(len(no_overlaps)) + " transcripts with no ref overlap")
    print(str(len(one_overlap)) + " transcripts with one ref overlap ONLY")
    print("\tOf those " + str(len(lncRNA_unique_overlaps)) + " transcripts uniquely overlap with predicted lncRNAs")
    print(str(len(more_overlaps)) + " transcripts with more than one ref overlap")
    print()

    return overlap, no_overlaps, one_overlap, more_overlaps, lncRNA_unique_overlaps


# read .tmap file from gff comapre output to finding overlaps manually
def process_tmap(tmap_file, overlap, one_overlap, no_overlaps, more_overlaps):
    tmap = {}
    ux = {}
    processed_ref_ids = []
    multi_overlap_ref = {}
    p_transcripts = []
    with open(tmap_file, "r") as f:
        next(f)
        for line in f:
            info = line.split('\t')
            ref_id = info[1].strip()
            class_code = info[2].strip()
            query_id = info[4].strip()
            length = info[9].strip()
            ref_match_length = info[11].strip()
            tmap[query_id] = {"ref_id": ref_id, "class_code": class_code, "length": length, "ref_match_length": ref_match_length}
            if ref_id in processed_ref_ids:
                if ref_id in multi_overlap_ref:
                    transcripts = multi_overlap_ref[ref_id]
                else:
                    transcripts = []
                transcripts.append(query_id)
                multi_overlap_ref[ref_id] = transcripts
            else:
                 processed_ref_ids.append(ref_id)
            if class_code in ['u', 'x']:
                ux[query_id] = {"class_code": class_code, "length": length}
            if class_code in ['s', 'i', 'y', 'p', 'r',]:
                p_transcripts.append(query_id)  

    print(".tmap file stats:")
    print(str(len(tmap)) + " transcripts")
    print(str(len(multi_overlap_ref)) + " ref transcripts assigned to multiple exp transcripts")
    print(str(len(ux)) + " transcripts assigned class codes u or x")
    print(str(len(p_transcripts)) + " transcripts assigned class codes s, i, y, p or r")
    print()
    
    # Compare tmap class code stats and overlaps found manually from gtf
    overlap_flat = flatten_overlap(overlap)
    mismatched_transcripts = set()
    matched_transcripts = set()
    p_count = 0
    class_code_counts = {'=': 0, 'c': 0, 'k': 0, 'm': 0, 'n': 0, 'j': 0, 'e': 0, 'o': 0, 's': 0, 'x': 0, 'i': 0, 'y': 0, 'p': 0, 'r': 0, 'u': 0}
    
    for transcript_id, ref_overlaps in overlap_flat.items():
        # Check if overlap directory contains any s, i, y, p or r transcripts
        if transcript_id in p_transcripts:
            p_count += 1
        if transcript_id in one_overlap:
            # Check if transcripts in one_overlap are assigned the same one ref transcript in tmap
            if tmap[transcript_id]["ref_id"] == ref_overlaps[0]:
                matched_transcripts.add(transcript_id)
            elif tmap[transcript_id]["ref_id"] != ref_overlaps[0]:
                mismatched_transcripts.add(transcript_id)
                print(transcript_id + " is assigned a different ref_id by gffcompare than what it uniquely overlaps with")
                print("overlap: " + transcript_id + str(overlap_flat[transcript_id]))
                print("tmap: " + transcript_id + str(tmap[transcript_id]))
                print()
            else: # Record which transcripts are missing
                print(f"Warning: {transcript_id} not found in tmap file")

            # Count class codes assigned to uniquely overlapping transcripts and check if any have inappropriate ones
            code = tmap[transcript_id]["class_code"]
            class_code_counts[code] += 1
            if code in ['s', 'x', 'i', 'y', 'p', 'r', 'u']:
                print(transcript_id + " uniquely overlaps with one ref transcript but is assigned a class code of s, x, i, y, p, r or u")
                
    print(f"{len(matched_transcripts)} transcripts are assigned the correctly overlapping ref id by gffcompare")
    print(f"{len(mismatched_transcripts)} transcripts which uniquely overlap a ref transcript are assigned different ref_ids by gffcompare than what they uniquely overlap with")
    print(f"{p_count} transcripts are assigned class codes s, i, y, p or r")

    print("Class code counts for selected transcripts which overlap uniquely with a reference. No s, i, y, p, or r. No u or x.")
    print(class_code_counts)
    print()

    
    # Check for differences in novel transcripts identified in each way
    unstranded_transcripts = []
    no_overlaps_no_ux = set()
    for transcript_id in list(ux.keys()):
        if transcript_id not in no_overlaps:
            if transcript_id not in list(overlap_flat.keys()):
                unstranded_transcripts.append(transcript_id)
            else:
                print(transcript_id + " classed as novel by gffcompare but is not in no_overlaps")
                print("novel: " + str(ux[transcript_id]))
                print("overlap: " + transcript_id, str(overlap_flat[transcript_id]))
                print()
                
    for transcript_id in no_overlaps:
        if transcript_id in p_transcripts:
            continue
        elif transcript_id not in list(ux.keys()):
            print(f"{transcript_id} has no ref overlaps but is not classed as novel by gffcompare")
            print(f"tmap: {transcript_id} {tmap[transcript_id]}")
            no_overlaps_no_ux.add(transcript_id)
            print()
    
    multi_overlappers_tmap = set()
    for transcript in more_overlaps:
        if transcript in list(tmap.keys()):
            multi_overlappers_tmap.add(transcript)
    print()
    print(f"{len(multi_overlappers_tmap)} transcripts overlapping multiple ref annotations found in tmap")
    print(f"{len(unstranded_transcripts)} unstranded mistakes")
    print(f"{len(no_overlaps_no_ux)} transcripts have no ref overlaps but are not given u or x class codes by gffcompare")
    print()

    
    # MSTRG.6836.1 is problematic because it uniquely overlaps a ref transcript within its introns, and also partially overlaps a predicted lncRNA on opposite strand. Change the class code of this from x to y (contains a reference within its introns), and add it to p_transcripts.
    tmap["MSTRG.6836.1"]["class_code"] = "y"
    p_transcripts.append("MSTRG.6836.1")
    print("Changed class code of MSTRG.6836.1 from x to y and added it to problematic transcripts to exclude"+"\n")
    
    # Compile a dictionary of exp transcripts which uniquely overlap with one ref transcript
    # selected_transcripts = contig{strand{transcript_id:{"ref_id": ..., "class_code": ..., "length": ..., "ref_match_length": ...}
    # Also compile a dictionary of novel transcripts 
    # novel_transcripts = contig{strand{transcript_id:{"class_code": ..., "length": ...}
    
    selected_transcripts = {}
    novel_transcripts = {}
    sum_selected = 0
    sum_selected_lncRNA = 0
    sum_selected_PCG = 0
    sum_selected_CGD_nc = 0
    sum_novel = 0

    tids = set()
    
    for contig in overlap:
        for strand in overlap[contig]:
            exp_transcripts = flatten_transcripts(exp, contig, strand)
            for transcript_id in overlap[contig][strand]:
                if transcript_id in more_overlaps or transcript_id in p_transcripts:
                    continue
                elif transcript_id in one_overlap:
                    data = tmap[transcript_id]
                    # Add start and end attributes
                    data["start"] = exp_transcripts[transcript_id]["start"]
                    data["end"] = exp_transcripts[transcript_id]["end"]
                    data["exons"] = exp_transcripts[transcript_id]["exons"]
                    data["exon_coords"] = exp_transcripts[transcript_id]["exon_coords"]

                    # Define selected transcripts dictionary
                    if contig in selected_transcripts:
                        if strand in selected_transcripts[contig]:
                            selected_transcripts[contig][strand][transcript_id] = data
                        else:
                            selected_transcripts[contig][strand] = {transcript_id: data}
                    else:
                        selected_transcripts[contig] = {strand:{transcript_id: data}}

                    # For transcripts which are assigned different ref ids by gffcompare than what they uniquely overlap with, change ref id to manual overlap
                    if transcript_id in mismatched_transcripts:
                        manual_ref = overlap_flat[transcript_id][0]
                        selected_transcripts[contig][strand][transcript_id]["ref_id"] = manual_ref

                    # Counting the types of transcripts
                    sum_selected += 1
                    if data["ref_id"].startswith("B9J08"):
                        if data["ref_id"] in non_coding_transcript_ids:
                            sum_selected_CGD_nc += 1
                        else:
                            sum_selected_PCG += 1
                    elif data["ref_id"].startswith("LNCRNA"):
                        sum_selected_lncRNA += 1

                    tids.add(transcript_id)
                
                elif transcript_id in no_overlaps:
                    # Skip unstranded mistakes
                    if transcript_id in unstranded_transcripts or transcript_id in p_transcripts:
                        continue
                    data = tmap[transcript_id]
                    # Add start and end attributes
                    data["start"] = exp_transcripts[transcript_id]["start"]
                    data["end"] = exp_transcripts[transcript_id]["end"]
                    data["ref_id"] = "NA"
                    data["exons"] = exp_transcripts[transcript_id]["exons"]
                    data["exon_coords"] = exp_transcripts[transcript_id]["exon_coords"]

                    tids.add(transcript_id)
                    # Defining novel transcripts dictionary and counting
                    if contig in novel_transcripts:
                        if strand in novel_transcripts[contig]:
                            novel_transcripts[contig][strand][transcript_id] = data
                            sum_novel += 1
                        else:
                            novel_transcripts[contig][strand] = {transcript_id: data}
                            sum_novel += 1
                    else:
                        novel_transcripts[contig] = {strand:{transcript_id: data}}
                        sum_novel += 1

    print(f"{sum_selected} selected transcripts")
    print(f"\tOf which {sum_selected_PCG} are protein-coding, {sum_selected_CGD_nc} are CGD non-coding (tRNA, rRNA), and {sum_selected_lncRNA} are lncRNAs")
    print(f"{sum_novel} novel transcripts")
    print(f"{len(tids)} total supported transcripts for sorting into clustered and isolated")
    print()

    # Write a list of these problematic transcripts
    #with open("problem_transcripts.txt", "w") as w:
    #    for transcript in p_transcripts: 
    #        w.write(transcript + '\n')
    
    return selected_transcripts, novel_transcripts


# Find exp transcripts which are elongated compared to their ref overlap.
def find_extensions(selected_transcripts):
    extended_5 = {}
    extended_3 = {}
    ex_lncRNA = set()
    ex_CGD = set()
    ex_nc = set()
    
    for contig in selected_transcripts:
        extended_5[contig] = {'+': {}, '-': {}}
        extended_3[contig] = {'+': {}, '-': {}}
        for strand in selected_transcripts[contig]:
            ref_transcripts = flatten_transcripts(ref, contig, strand)
            for transcript_id, data in selected_transcripts[contig][strand].items():
                if data["length"] != data["ref_match_length"]:
                    start = data["start"]
                    end = data["end"]
                    ref_id = data["ref_id"]
                    if ref_id not in ref_transcripts:
                        print(f"Warning: {ref_id} not found in reference for contig {contig}, strand {strand}. The problem is {transcript_id}")
                        continue
                    ref_start = ref_transcripts[ref_id]["start"]
                    ref_end = ref_transcripts[ref_id]["end"]
                    
                    if strand == '+':
                        if start < ref_start:
                            length = ref_start - start
                            extended_5[contig][strand][transcript_id] = {"ref_id": ref_id, "length_elongated": length, "start": start, "end": ref_start - 1}
                            if data["ref_id"].startswith("B9J08"):
                                ex_CGD.add(transcript_id)
                            elif data["ref_id"].startswith("LNCRNA"):
                                ex_lncRNA.add(transcript_id)
                            elif transcript_id in non_coding_transcript_ids:
                                ex_nc.add(transcript_id)
                        if end > ref_end:
                            length = end - ref_end
                            extended_3[contig][strand][transcript_id] = {"ref_id": ref_id, "length_elongated": length, "start": ref_end + 1, "end": end}
                            if data["ref_id"].startswith("B9J08"):
                                ex_CGD.add(transcript_id)
                            elif data["ref_id"].startswith("LNCRNA"):
                                ex_lncRNA.add(transcript_id)
                            elif transcript_id in non_coding_transcript_ids:
                                ex_nc.add(transcript_id)
                    elif strand == "-":
                        if start < ref_start:
                            length = ref_start - start
                            extended_3[contig][strand][transcript_id] = {"ref_id": ref_id, "length_elongated": length, "start": start, "end": ref_start - 1}
                            if data["ref_id"].startswith("B9J08"):
                                ex_CGD.add(transcript_id)
                            elif data["ref_id"].startswith("LNCRNA"):
                                ex_lncRNA.add(transcript_id)
                            elif transcript_id in non_coding_transcript_ids:
                                ex_nc.add(transcript_id)
                        if end > ref_end:
                            length = end - ref_end
                            extended_5[contig][strand][transcript_id] = {"ref_id": ref_id, "length_elongated": length, "start": ref_end + 1, "end": end}
                            if data["ref_id"].startswith("B9J08"):
                                ex_CGD.add(transcript_id)
                            elif data["ref_id"].startswith("LNCRNA"):
                                ex_lncRNA.add(transcript_id)
                            elif transcript_id in non_coding_transcript_ids:
                                ex_nc.add(transcript_id)

    # Count how many exp transcripts are extended comapred to ref
    print(f"{len(ex_CGD)} CGD transcripts are extended comapred to ref")
    print(f"{len(ex_nc)} non-coding CGD transcripts are extended")
    print(f"{len(ex_lncRNA)} predicted lncRNA transcripts are extended comapred to ref")
    print(f"{len(ex_lncRNA) + len(ex_CGD)} transcripts are extended in total")
    print()
    return extended_5, extended_3


# Calculate extensions manually instead of relying on gffcompare
def manual_extensions(selected_transcripts):
    extended_5 = {}
    extended_3 = {}
    ex_lncRNA = set()
    ex_CGD = set()
    ex_nc = set()

    for contig in selected_transcripts:
        extended_5[contig] = {'+': {}, '-': {}}
        extended_3[contig] = {'+': {}, '-': {}}
        for strand in selected_transcripts[contig]:
            ref_transcripts = flatten_transcripts(ref, contig, strand)
            for transcript_id, data in selected_transcripts[contig][strand].items():
                start = data["start"]
                end = data["end"]
                ref_id = data.get("ref_id")
                # Skip novel transcripts (no ref_id)
                if not ref_id:
                    continue
                if ref_id not in ref_transcripts:
                    print(f"Warning: {ref_id} not found in reference for contig {contig}, strand {strand}. The problem is {transcript_id}")
                    continue
                ref_start = ref_transcripts[ref_id]["start"]
                ref_end = ref_transcripts[ref_id]["end"]
                if strand == '+':
                    if start < ref_start:
                        length = ref_start - start
                        extended_5[contig][strand][transcript_id] = {"ref_id": ref_id, "length_elongated": length, "start": start, "end": ref_start - 1}
                        if data["ref_id"].startswith("B9J08"):
                            ex_CGD.add(transcript_id)
                        elif data["ref_id"].startswith("LNCRNA"):
                            ex_lncRNA.add(transcript_id)
                        elif transcript_id in non_coding_transcript_ids:
                            ex_nc.add(transcript_id)
                    if end > ref_end:
                        length = end - ref_end
                        extended_3[contig][strand][transcript_id] = {"ref_id": ref_id, "length_elongated": length, "start": ref_end + 1, "end": end}
                        if data["ref_id"].startswith("B9J08"):
                            ex_CGD.add(transcript_id)
                        elif data["ref_id"].startswith("LNCRNA"):
                            ex_lncRNA.add(transcript_id)
                        elif transcript_id in non_coding_transcript_ids:
                            ex_nc.add(transcript_id)
                    
                elif strand == "-":
                    if start < ref_start:
                        length = ref_start - start
                        extended_3[contig][strand][transcript_id] = {"ref_id": ref_id, "length_elongated": length, "start": start, "end": ref_start - 1}
                        if data["ref_id"].startswith("B9J08"):
                            ex_CGD.add(transcript_id)
                        elif data["ref_id"].startswith("LNCRNA"):
                            ex_lncRNA.add(transcript_id)
                        elif transcript_id in non_coding_transcript_ids:
                            ex_nc.add(transcript_id)
                    if end > ref_end:
                        length = end - ref_end
                        extended_5[contig][strand][transcript_id] = {"ref_id": ref_id, "length_elongated": length, "start": ref_end + 1, "end": end}
                        if data["ref_id"].startswith("B9J08"):
                            ex_CGD.add(transcript_id)
                        elif data["ref_id"].startswith("LNCRNA"):
                            ex_lncRNA.add(transcript_id)
                        elif transcript_id in non_coding_transcript_ids:
                            ex_nc.add(transcript_id)

    # Count how many exp transcripts are extended comapred to ref
    print(f"{len(ex_CGD)} CGD transcripts are extended comapred to ref")
    print(f"{len(ex_nc)} non-coding CGD transcripts are extended")
    print(f"{len(ex_lncRNA)} predicted lncRNA transcripts are extended comapred to ref")
    print(f"{len(ex_lncRNA) + len(ex_CGD)} transcripts are extended in total")
    print()
    


def plot_extensions(extended_5, extended_3, selected_transcripts, overlap):
    #Plot extensions only for protein-coding genes for now...
    data = {}

    #get list of transcript lengths, 5' extension lengths and 3' extension lengths on each contig
    for contig in selected_transcripts:
        lengths_transcripts = []
        lengths_5_extend = []
        lengths_3_extend = []
    
        for strand in selected_transcripts[contig]:
            for transcript_id, data in selected_transcripts[contig][strand].items():
                if not data["ref_id"].startswith("B9J08"):
                    continue
                if transcript_id not in extended_5[contig][strand] and transcript_id not in extended_3[contig][strand]:
                    continue
                start = data["start"]
                end = data["end"]
                length = end - start + 1
                lengths_transcripts.append(length)
    
        for strand in extended_5[contig]:
            for transcript_id in extended_5[contig][strand]:
                lengths_5_extend.append(extended_5[contig][strand][transcript_id]["length_elongated"])
    
        for strand in extended_3[contig]:
            for transcript_id in extended_3[contig][strand]:
                lengths_3_extend.append(extended_3[contig][strand][transcript_id]["length_elongated"])
    
        data[contig] = {"transcripts": lengths_transcripts, "5'_Extensions": lengths_5_extend, "3'_UTRs": lengths_3_extend}
    
    
        # Create the boxplot            
        plt.figure(figsize=(8,5))
        plt.boxplot(
            [lengths_transcripts, lengths_5_extend, lengths_3_extend],
            labels=["Transcripts", "5' Extensions", "3' Extensions"]
        )
        plt.title(f"Transcript and Extension Lengths - {contig}")
        plt.ylabel("Length (bp)")

        # Add sample size labels
        counts = [len(lengths_transcripts), len(lengths_5_extend), len(lengths_3_extend)]
        ymax = max([max(lengths_transcripts or [0]),
                    max(lengths_5_extend or [0]),
                    max(lengths_3_extend or [0])]) * 1.05
        for i, count in enumerate(counts, start=1):
            plt.text(i, ymax, f"n={count}", ha="center", fontsize=10)
        
        plt.savefig(f"{contig}_lengths.png", dpi=300, bbox_inches='tight')
        plt.close()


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
                    if data["ref_id"].startswith("B9J08"):
                        clustered_count[1] += 1
                    elif data["ref_id"].startswith("LNCRNA"):
                        clustered_count[2] += 1
                    else:
                        clustered_count[3] += 1
                else:
                    isolated[contig][strand][tx_id] = data
                    isolated_count[0] += 1
                    if data["ref_id"].startswith("B9J08"):
                        isolated_count[1] += 1
                    elif data["ref_id"].startswith("LNCRNA"):
                        isolated_count[2] += 1
                    else:
                        isolated_count[3] += 1

    print_summary(threshold, isolated_count, clustered_count)
    return isolated, clustered


def print_summary(threshold, isolated_count, clustered_count):
    headers = ["Type", "Total", "CGD", "LncRNA", "Novel"]

    print(f"\nThreshold for clustered transcripts: {threshold} bp")
    print("-" * 55)
    print(f"{headers[0]:<10}{headers[1]:>8}{headers[2]:>8}{headers[3]:>10}{headers[4]:>10}")
    print("-" * 55)
    print(f"{'Isolated':<10}{isolated_count[0]:>8}{isolated_count[1]:>8}{isolated_count[2]:>10}{isolated_count[3]:>10}")
    print(f"{'Clustered':<10}{clustered_count[0]:>8}{clustered_count[1]:>8}{clustered_count[2]:>10}{clustered_count[3]:>10}")
    print("-" * 55)
    print()

# Take a directory (d) containing either isolated or clustered EXTENDED transcripts and print summary file for them needed for coverage.py
# ex5 and ex3 are nested directories of transcripts with 5' or 3' extensions
def make_summary_file_extended(d, ex5, ex3, out_file_name):
    lines = []
    for contig in d:
        for strand in d[contig]:
            for transcript_id, data in d[contig][strand].items():
                start = data["start"]
                end = data["end"]
                class_code = data["class_code"]
                ref_id = data["ref_id"]
                num_exons = data["exons"]
                exon_coords = data["exon_coords"]
                # make a list of boolean values corresponding to extensions on 5' end, 3' end and both ends, in that order 
                is_extended = [False, False, False]
                # variable extension stores a string describing the extensions of the transcript
                extension = "NA"
                # length_extended stores the number of nucleotides transcript is extended, either at only one end (1 int value), or a both ends (2 int values)
                length_extend = []
                if transcript_id in ex5[contig][strand]:
                    is_extended[0] = True
                    extension = "5_prime"
                    length_extend.append(ex5[contig][strand][transcript_id]["length_elongated"])
                if transcript_id in ex3[contig][strand]:
                    is_extended[1] = True
                    extension = "3_prime"
                    length_extend.append(ex3[contig][strand][transcript_id]["length_elongated"])
                if is_extended[0] == True and is_extended[1] == True:
                    is_extended[2] = True
                    extension = "Both"

                # Skip that transcript id if it is not extended
                if all(val is False for val in is_extended):
                    continue
                
                newline = '\t'.join([contig, strand, transcript_id, str(start), str(end), str(num_exons), ', '.join(map(str, exon_coords)), class_code, ref_id, extension, ', '.join(map(str, length_extend))])
                lines.append(newline)

    with open(out_file_name, "w") as w:
        w.write("Chromosome\t\tStrand\tTranscript ID\tStart\tEnd\tNo. Exons\tExon Coords\tClass Code\tReference ID\tExtension End\tLength Extended\n")
        for line in lines:
            w.write(line + '\n')


# Take a directory (d) containing NOVEL transcripts and print summary file for them needed for coverage.py
# Count how many NOVEL transcripts are classed as isolated or clustered
def make_summary_file_novel(d, iso, clus, out_file_name):
    lines = []
    isolated_count = 0
    clustered_count = 0
    for contig in d:
        for strand in d[contig]:
            for transcript_id, data in d[contig][strand].items():
                start = data["start"]
                end = data["end"]
                class_code = data["class_code"]
                num_exons = data["exons"]
                exon_coords = data["exon_coords"]
                if transcript_id in iso[contig][strand]:
                    isolated_count += 1
                elif transcript_id in clus[contig][strand]:
                    clustered_count += 1 
                newline = '\t'.join([contig, strand, transcript_id, str(start), str(end), str(num_exons), ', '.join(map(str, exon_coords)), class_code])
                lines.append(newline)

    with open(out_file_name, "w") as w:
        w.write("Chromosome\t\tStrand\tTranscript ID\tStart\tEnd\tNo. Exons\tExon Coords\tClass Code\n")
        for line in lines:
            w.write(line + '\n')

    print(f"No. of novel transcripts considered ISOLATED: {isolated_count}")
    print(f"No. of novel transcripts considered CLUSTERED: {clustered_count}")


duplicate_geneIDs = check(exp, label="Experimental GTF")
print(f"{len(lncRNAs)} predicted lncRNAs in ref")
print()
    
overlap, no_overlaps, one_overlap, more_overlaps, lncRNA_unique_overlaps = find_overlaps_from_gtfs(exp, ref)

#isoform_check(duplicate_geneIDs, one_overlap, more_overlaps)

selected_transcripts, novel_transcripts = process_tmap(tmap_file, overlap, one_overlap, no_overlaps, more_overlaps)

#extended_5, extended_3 = find_extensions(selected_transcripts)

# Put selected and novel transcripts into one dict called together
together = deep_merge_dicts(selected_transcripts, novel_transcripts)
isolated, clustered = sort_transcripts(together, 1)

'''
print("Extensions found manually on all selected_transcript")
manual_extensions(selected_transcripts)

print("Extensions found with gffcompare on all selected_transcripts")
extended_5, extended_3 = find_extensions(selected_transcripts)

#print("Extensions with only isolated transcripts")
#extended_5, extended_3 = find_extensions(isolated)

#print("Extensions with only clustered transcripts")
#extended_5, extended_3 = find_extensions(clustered)

#sel_isolated, sel_clustered = sort_transcripts(selected_transcripts, 20)
#make_summary_file_extended(sel_isolated, extended_5, extended_3, "extended_transcripts_isolated.txt")
#make_summary_file_extended(sel_clustered, extended_5, extended_3, "extended_transcripts_clustered.txt")

#nov_isolated, nov_clustered = sort_transcripts(novel_transcripts, 20)
#make_summary_file_novel(novel_transcripts, nov_isolated, nov_clustered, "novel_transcripts.txt")

def count_class_codes(d):
    class_code_counts = {'=': 0, 'c': 0, 'k': 0, 'm': 0, 'n': 0, 'j': 0, 'e': 0, 'o': 0, 's': 0, 'x': 0, 'i': 0, 'y': 0, 'p': 0, 'r': 0, 'u': 0}
    for chrom in d:
        for strand in d[chrom]:
            for transcript_id, data in d[chrom][strand].items():
                code = data["class_code"]
                class_code_counts[code] += 1
    print(class_code_counts)

def extension_table(d, extended_5, extended_3):
    headers = ["Strand", "3-prime", "5-prime", "Both"]
    total = 0
    count_sense = [0, 0, 0]
    count_anti = [0, 0, 0]
    for chrom in d:
        for strand in d[chrom]:
            for transcript_id in d[chrom][strand]:
                if transcript_id in extended_5[chrom][strand] and transcript_id in extended_3[chrom][strand]:
                    if strand == "+":
                        count_sense[2] += 1
                    else:
                        count_anti[2] += 1
                elif transcript_id in extended_3[chrom][strand]:
                    if strand == "+":
                        count_sense[0] += 1
                    else:
                        count_anti[0] += 1
                elif transcript_id in extended_5[chrom][strand]:
                    if strand == "+":
                        count_sense[1] += 1
                    else:
                        count_anti[1] += 1
    total = sum(count_sense) + sum(count_anti)
    print(f"Total extended transcripts: {total}")
    print('\t'.join(headers))
    print('\t'.join(["+"] + list(map(str, count_sense))))
    print('\t'.join(["-"] + list(map(str, count_anti))))
    print()

# Count up how many class codes of each type there are
print("Isolated")
count_class_codes(sel_isolated)
print("Clustered")
count_class_codes(sel_clustered)
print()

# Print summary table of extension stats
print("Isolated")
extension_table(sel_isolated, extended_5, extended_3)
print("Clustered")
extension_table(sel_clustered, extended_5, extended_3)

# Print the transcript IDs of the reference transcripts which are present in the assembly to a text file
with open("expressed_ref_transcripts.txt", "w") as w:
    for chrom in selected_transcripts:
        for strand in selected_transcripts[chrom]:
            for transcript_id, data in selected_transcripts[chrom][strand].items():
                w.write(data["ref_id"]+'\n')
'''