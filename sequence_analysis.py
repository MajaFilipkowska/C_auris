# Code developed by Maja Filipkowska from the Caro Ross lab at the University of Cape Town, South Africa

# GTF file of CDS for each coding transcript and candidate UTRs (from extend_from_coverage.py)
# Get the FASTA sequence for each transcript, comprising all exons and UTRs (no introns if multi-exonic)

# Note the annotated ORF (positions of cannonical ATG and stop codons)
# Then check if there is a uORF in candidate 5' UTR (if transcript is 5' extended)
# Also check within original ORF (downstream of cannonical ATG) for possible PRF into alternative ORFs and what lengths these are 
# (alternative ORF can extend into candidate 3' UTR if applicable)

from Bio import SeqIO
from Bio.Seq import Seq
from collections import defaultdict
import math
import statistics
import numpy
import csv 

# Input files
extended_fasta = "coding_transcripts_with_extensions.fasta"
orf_fasta = "C_auris_ORFs.fasta"

# Read sequences into dictionaries
extended = {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(extended_fasta, "fasta")}
orfs = {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(orf_fasta, "fasta")}

# Assign canonical ORF coordinates to each transcript
ORF_positions = {}
tids_not_in_extended = []
tids_no_ORFs = []

for tid, orf_seq in orfs.items():
    if tid not in extended:
        tids_not_in_extended.append(tid)
        continue

    ext_seq = extended[tid]

    # Search for ORF within transcript
    start_idx = ext_seq.find(orf_seq)
    if start_idx == -1:
        tids_no_ORFs.append(tid)
        continue

    # 0-based coordinates, start = 1st nt of start codon, stop = 3rd nt of stop codon
    start_pos = start_idx
    stop_pos = start_pos + len(orf_seq) - 1

    ORF_positions[tid] = {
        "orf_start": start_pos, # 0-based
        "orf_stop": stop_pos, # 0-based, 3rd nt of stop codon
        "orf_length_nt": len(orf_seq),
        "orf_length_aa": len(orf_seq) // 3 - 1, # do not include stop codon
        "transcript_length": len(ext_seq)
    }

# Check loading of info
print(f"{len(ORF_positions)} coding transcripts loaded")
print(f"{len(tids_not_in_extended)} ref transcripts from {orf_fasta} not found in coding_transcript_with_extensions.fasta")
if tids_no_ORFs:
    print(f"WARNING: {len(tids_no_ORFs)} loaded transcripts do not contain an ORF")
print()

# If extended on the 5' end, are there any uORFs and how long?
stop_codons = {"TAA", "TAG", "TGA"}

uorf_results = {}
transcript_no_5prime = []

for tid, info in ORF_positions.items():
    seq = extended[tid]
    canonical_start = info["orf_start"]
    canonical_stop = info["orf_stop"]

    # only proceed if we have 5′ sequence before canonical ORF
    if canonical_start < 3:
        transcript_no_5prime.append(tid)
        continue

    utr5_seq = seq[:canonical_start]  # everything before canonical ORF start

    uorfs = []

    # Search all possible frames (0, +1, +2) relative to 1st nt of extended transcript, not necessarily canonical ATG
    # Need to determine the frame of the uORF relative to canonical ORF
    # let uORFs run into canonical ORF
    for frame in range(3):
        for i in range(frame, len(utr5_seq) - 2, 3):
            codon = utr5_seq[i:i+3]
            if codon == "ATG": # found start codon
                # In what frame is the canonical ATG relative to the uORF?
                # The remainder of the difference between canonical ATG position and uORF ATG position is equal to the number of nucleotides out of frame
                # I.e. if remainder == 0, canonical ORF and uORF are in the same frame. If remainder == 1, canonical ATG is +1 out of frame relative to uORF.
                # If remainder == 2, canonical ATG is +2 (or -1) out of frame relative to uORF
                remainder = (canonical_start - i) % 3
                # Search downstream in the full transcript (not just UTR)
                for j in range(i, len(seq) - 2, 3):
                    stop = seq[j:j+3]
                    if stop in stop_codons:
                        uorf_len = j + 3 - i  # length in nt
                        # FILTER OUT VERY SHORT uORFs NOT LIKELY TO BE BIOLOGICALLY MEANINGFUL
                        if uorf_len < 9: # minimum 3 codons
                            continue

                        # For uORFs out of frame with the canonical, give the length in nt (including stop codon) and amino acids (not including stop codon)
                        # For uORFs which are in frame with the canonical and terminate before the canonical ORF starts, do the same as above
                        # For uORFs which are in frame with the canonical AND run into it, give the length of the N-terminal extension they may encode
                        # I.e. a uORF is in frame with canonical and runs into it, consider the stop nt as the nucleotide before the canonical ATG (do not include the canonical ORF in the uORF)
                        runs_into_canonical = True if j + 2 >= canonical_start else False
    
                        if remainder == 0 and runs_into_canonical:
                            length_nt = canonical_start - i    # nt before canonical ATG
                            length_aa = length_nt // 3
                            stop_nt = canonical_start - 1 
                        else:     # uORF out of frame with canonical, or in frame but terminates before canonical ATG
                            length_nt = uorf_len
                            length_aa = length_nt // 3 - 1 
                            stop_nt = j + 2    # 0-based, stop = 3rd nt of stop codon

                        uorfs.append({
                            "frame": str(remainder) if remainder == 0 else f"+{remainder}",  # The frame of the canonical ATG relative to uORF, shows by how many bp the frames are displaced
                            "start_nt": i,           # 0-based
                            "stop_nt": stop_nt,
                            "length_nt": length_nt,
                            "length_aa": length_aa,
                            "runs_into_canonical": runs_into_canonical
                        })
                        break  # stop at first stop codon encountered in that frame

    uorf_results[tid] = uorfs


# Print uORF statistics and length info for R into file
transcripts_with_uorfs = []
uorf_counts = []
uorf_lengths = []
run_into_canonical = 0
in_frame_with_canonical = 0
lines = []

for tid, uorfs in uorf_results.items():
    if not uorfs:
        continue
    else:
        transcripts_with_uorfs.append(tid)
        uorf_counts.append(len(uorfs))        
        for i in range(0, len(uorfs)):
            uorf = uorfs[i]
            uorf_lengths.append(uorf["length_aa"])
            lines.append('\t'.join([tid, str(i + 1), uorf["frame"], str(uorf["start_nt"]), str(uorf["stop_nt"]), str(uorf["length_nt"]), str(uorf["length_aa"]), str(uorf["runs_into_canonical"])]))
            if uorf["runs_into_canonical"]:
                run_into_canonical += 1
            if uorf["frame"] == "0":
                in_frame_with_canonical += 1

with open("uORF_results.txt", "w") as w:
    w.write('\t'.join(["transcript_id", "uORF_no.", "frame", "uORF_start", "uORF_stop", "uORF_length_nt", "uORF_length_aa", "runs_into_canonical"]))
    for line in lines:
        w.write('\n'+line)
print("Wrote output of uORF testing\n")

    
# uORF statistics
print("uORF RESULTS\n")
print(f"Out of {len(ORF_positions)} coding transcripts, tested {len(ORF_positions) - len(transcript_no_5prime)} for uORFs. {len(transcript_no_5prime)} skipped due to not having a 5' extension of at least 3nt.")
print(f"Found {len(transcripts_with_uorfs)} transcripts with uORFs")
print(f"Found {sum(uorf_counts)} uORFs in total")
avg_uorf_count = round(sum(uorf_counts)/len(uorf_counts), 2)
print(f"Average number of uORFs for a transcript with at least one uORF is {avg_uorf_count}")
print()
print(f"{run_into_canonical} uORFs run into the canonical ORF")
print(f"{in_frame_with_canonical} uORFs are in-frame with the canonical start codon")
print()

# Inspect lengths of uORFs
print("uORF Lengths (aa)")

minimum, q1, med, q3, maximum = numpy.percentile(uorf_lengths, [0, 25, 50, 75, 100], interpolation="midpoint")
mean = round(sum(uorf_lengths)/len(uorf_lengths), 2)
print(f"Average length = {mean}\nMinimum: {minimum}\tQ1: {q1}\tMedian: {med}\tQ3: {q3}\tMaximum: {maximum}\n")
print()
print()


# Get the sequences of the uORFs and print them in fasta format. 
# The header should be transcript_id | "uORF" | uORF_no.
def get_uORF_seqs():
    count = 0

    with open("uORF_sequences.fasta", "w") as out:
        for tid, uorfs in uorf_results.items():
            if not uorfs:
                continue

            seq = extended[tid]
            for i, uorf in enumerate(uorfs):
                uorf_num = i + 1
                start_nt = uorf["start_nt"]
                stop_nt = uorf["stop_nt"]

                # extract the uORF sequence (remember stop_nt is inclusive)
                subseq = seq[start_nt:stop_nt + 1]

                header = f">{tid}\tuORF_{uorf_num}\tframe={uorf['frame']}\truns_into_canonical={uorf['runs_into_canonical']}"
                out.write(f"{header}\n{subseq}\n")
                count += 1

    print(f"Wrote {count} uORF sequences to uORF_sequences.fasta\n")
            


# Get Kozak Fasta sequences for those transcripts which are extended at least 6nt upstream of ATG to make sequence logo
def get_kozak():
    window_size_up = 6
    window_size_down = 3  # so total length = 6 + 3 + 3 = 12
    
    kozak_sequences = []
    
    for tid, info in ORF_positions.items():
        seq = extended[tid]
        start = info["orf_start"]
    
        # Skip any transcript without at least 6nt upstream of ATG
        if start < 6:
            continue
    
        # Define slice bounds (remember 0-based indexing)
        start_idx = max(0, start - window_size_up)
        end_idx = start + 3 + window_size_down  # include ATG + downstream 3nt
        # remember that character at end index position is not included in substring
        kozak_seq = seq[start_idx:end_idx]
        kozak_sequences.append(kozak_seq)
    
    print(f"Extracted {len(kozak_sequences)} Kozak regions")
    
    with open("kozak_sequences.fa", "w") as out:
        for i, seq in enumerate(kozak_sequences):
            out.write(f">seq{i}\n{seq}\n")
    print("Wrote kozak sequences to fasta file\n")


# Get 12nt dowstream and 12nt upstream of canonical ATG for motif search with meme
def get_seq_around_start():
    around_ATG_sequences = []
    
    for tid, info in ORF_positions.items():
        seq = extended[tid]
        start = info["orf_start"]
    
        # Skip any transcript without at least 6nt upstream of ATG
        if start <= 12:
            continue
    
        # Define slice bounds (careful with 0-based indexing)
        start_idx = max(0, start - 1 - 12)
        end_idx = start - 1 + 12  # include ATG + downstream 9 nt
    
        around_ATG_sequences.append(seq[start_idx:end_idx])
    
    print(f"Extracted {len(around_ATG_sequences)} 24nt regions surrounding ATG")
    
    with open("upstream_sequences.fasta", "w") as out:
        for i, seq in enumerate(around_ATG_sequences):
            out.write(f">seq{i}\n{seq}\n")


# Testing for +1 and -1 frameshifting at each original codon
# Create dictionary of alternate ORFs found at each codon position in each transcript, separated by +1 or -1 frameshifting

stop_codons = {"TAA", "TAG", "TGA"}
frameshift_results = {}
immediate_stops = 0

for tid, info in ORF_positions.items():
    seq = extended[tid]
    canonical_start = info["orf_start"]
    canonical_stop = info["orf_stop"]
    # get sequence downstream of canonical start, including canonical start
    downstream_seq = seq[canonical_start: ]

    alt_orfs = []
    
    # Frameshifting in original frame can happen even at stop codon position
    
    # ---- +1 FRAME ----
    
    # shift by +1 nt relative to canonical frame
    shifted_seq_plus1 = downstream_seq[1:]
    # Get the position of the 3rd nt of the canonical stop codon in this new frame
    # Limit scanning so that the last codon tested starts before canonical stop codon (exclusive)
    canonical_stop_plus1 = canonical_stop - 1
    # remember that range function stop is exclusive
    # i is the 0-based position of the 1st codon in the +1 frame
    for i in range(0, canonical_stop_plus1 + 1, 3):
        codon = shifted_seq_plus1[i:i+3]
        # if immediately encouter stop codon, note and continue
        if codon in stop_codons:
            immediate_stops += 1
            alt_orfs.append({
                    "frame": "+1",
                    "alt_frame_start_nt": canonical_start + 1 + i, # 0-based position of the start of the alternative frame, in the original seq
                    "alt_frame_stop_nt": canonical_start + i + 3, # 0-based position of 3rd nt of stop codon in the alternative frame, in the original seq
                    "length_nt": 3,
                    "length_aa": 0
                })
            continue
        
        # j is the 0-based position of the following codons in the +1 frame
        # Let alternative frame run into 3' extensions if it started before canonical stop codon
        for j in range(i+3, len(shifted_seq_plus1) - 2, 3):  
            codon = shifted_seq_plus1[j:j+3]
            if codon in stop_codons:
                uorf_len = j + 3 - i
                alt_orfs.append({
                    "frame": "+1",
                    "alt_frame_start_nt": canonical_start + 1 + i, # 0-based position of the start of the alternative frame, in the original seq
                    "alt_frame_stop_nt": canonical_start + j + 3, # 0-based position of 3rd nt of stop codon in the alternative frame, in the original seq
                    "length_nt": uorf_len,
                    "length_aa": uorf_len // 3 - 1
                })
                break  # stop at first stop codon encountered in this frame

    
    # ---- -1 FRAME ----
    
    # shift by -1 nt relative to canonical frame
    # sequence of -1 frameshift from codon after ATG is the same as the sequence of +2 frameshift from ATG
    shifted_seq_minus1 = downstream_seq[2:]
    # Get the position of the 3rd nt of the canonical stop codon in this new frame
    # Limit scanning so that the last codon tested starts before canonical stop codon (exclusive)
    canonical_stop_minus1 = canonical_stop - 2
    
    # remember that range function stop is exclusive
    # i is the 0-based position of the 1st codon in the -1 frame
    for i in range(0, canonical_stop_minus1 + 1, 3):
        codon = shifted_seq_minus1[i:i+3]
        # if immediately encouter stop codon, note and continue
        if codon in stop_codons:
            immediate_stops += 1
            alt_orfs.append({
                    "frame": "-1",
                    "alt_frame_start_nt": canonical_start + 2 + i, # 0-based position of the start of the alternative frame, in the original seq
                    "alt_frame_stop_nt": canonical_start + i + 4, # 0-based position of 3rd nt of stop codon in the alternative frame, in the original seq
                    "length_nt": 3,
                    "length_aa": 0
                })
            continue
        
        # j is the 0-based position of the following codons in the -1 frame
        # Let alternative frame run into 3' extensions if it started before canonical stop codon
        for j in range(i+3, len(shifted_seq_minus1) - 2, 3):  
            codon = shifted_seq_minus1[j:j+3]
            if codon in stop_codons:
                uorf_len = j + 3 - i
                alt_orfs.append({
                    "frame": "-1",
                    "alt_frame_start_nt": canonical_start + 2 + i, # 0-based position of the start of the alternative frame, in the original seq
                    "alt_frame_stop_nt": canonical_start + j + 4, # 0-based position of 3rd nt of stop codon in the alternative frame, in the original seq
                    "length_nt": uorf_len,
                    "length_aa": uorf_len // 3 - 1
                })
                break  # stop at first stop codon encountered in this frame
    
    frameshift_results[tid] = alt_orfs


total_plus1_frames = 0
total_minus1_frames = 0

for tid, alt_orfs in frameshift_results.items():
    for orf in alt_orfs:
        if orf["frame"] == "+1":
            total_plus1_frames += 1
        else: # -1 frame
            total_minus1_frames += 1


# Generall stats
print("FRAMESHIFT RESULTS: +1 or -1 from codons in canonical ORFs\n")
print(f"Tested {len(ORF_positions)} transcripts. Found {total_plus1_frames} +1 alternative frames and {total_minus1_frames} -1 alternative frames.")
print(f"{immediate_stops} frameshifting events immediately result in encoutering a stop codon")
print()

# Inspect lengths of alternate frames
print("Frameshifted ORF lengths\n")

plus1_lengths = []
minus1_lengths = []

for tid, orf_info in frameshift_results.items():
    for orf in orf_info:
        if orf["frame"] == "+1":
            plus1_lengths.append(orf["length_nt"])
        else: # -1 frameshift
            minus1_lengths.append(orf["length_nt"])

minimum, q1, med, q3, maximum = numpy.percentile(plus1_lengths, [0, 25, 50, 75, 100], interpolation="midpoint")
mean = round(sum(plus1_lengths)/len(plus1_lengths), 2)
print("+1 Frameshifts:")
print(f"Average length = {mean}\nMinimum: {minimum}\tQ1: {q1}\tMedian: {med}\tQ3: {q3}\tMaximum: {maximum}\n")

minimum, q1, med, q3, maximum = numpy.percentile(minus1_lengths, [0, 25, 50, 75, 100], interpolation="midpoint")
mean = round(sum(minus1_lengths)/len(minus1_lengths), 2)
print("-1 Frameshifts:")
print(f"Average length = {mean}\nMinimum: {minimum}\tQ1: {q1}\tMedian: {med}\tQ3: {q3}\tMaximum: {maximum}\n")


# Write frameshift output to file
frameshift_lines = []

for tid, alt_orfs in frameshift_results.items():
    for i in range(0, len(alt_orfs)):
        orf = alt_orfs[i]
        frameshift_lines.append('\t'.join([tid, orf["frame"], str(i+1), str(orf["alt_frame_start_nt"]), str(orf["alt_frame_stop_nt"]), str(orf["length_nt"]), str(orf["length_aa"])]))


with open("frameshift_results.txt", "w") as w:
    w.write("transcript_id\tframe\talternative_ORF_no.\tstart_nt\tend_nt\tlength_nt\tlength_aa\n")
    for line in frameshift_lines:
        w.write(line+'\n')
print("Wrote output of frameshift testing\n")


# Write length of canonical ORFs to .csv file

orf_lengths = []
for tid, info in ORF_positions.items():
    orf_lengths.append(info["orf_length_aa"])
with open("canonical_ORF_lengths.csv", "w") as csvfile:
    writer = csv.writer(csvfile)
    writer.writerow(orf_lengths)
print("Wrote output of canonical ORF lengths\n")

#get_kozak()
get_uORF_seqs()
