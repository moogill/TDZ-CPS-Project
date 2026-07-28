#!/usr/bin/env python3

""" This script was written with the aid of GPT-5.2 (OpenAI) """ 

import re
from Bio import SeqIO
import pandas as pd

#Load in the reference genome
reference_genome_path = "/path/to/EcNissle_TDZ_ALE_Ancestor.fasta"
reference_genome_records = list(SeqIO.parse(reference_genome_path, "fasta"))
reference_genome = reference_genome_records[0]  # Select the first entry

#Load the associated reference genome annotation file
annotation_file_path = "/path/to/EcNissle_TDZ_ALE_Ancestor.gff3"
annotations = pd.read_csv(annotation_file_path, sep='\t', comment='#', header=None)
annotations.columns = ["seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes"]

#Function to find homopolymer tracts (i.e. simple sequence repeats; SSRs) between 3 and 15 bp in length:
def find_homopolymer_tracts(sequence, min_length=3, max_length=15):
    pattern = re.compile(r'([ACGT])\1{%d,%d}' % (min_length - 1, max_length - 1))
    return [(match.group(), match.start(), match.end()) for match in pattern.finditer(str(sequence))]

#Use the above-defined function to detect SSRs in the wild-type, ancestral EcN reference genome
homopolymer_tracts = find_homopolymer_tracts(reference_genome.seq)

#Function to determine if SSRs are overlapping pre-defined features in the reference genome
def get_overlapping_features(start, end, annotations):
    overlapping_features = annotations[(annotations['start'] <= end) & (annotations['end'] >= start)]
    return overlapping_features

#Initiate a list to store results of the feature-overlap search
homopolymer_results = []

#Iterate over each SSR and determine if there are any overlapping features.
for tract, start, end in homopolymer_tracts:
    overlapping_features = get_overlapping_features(start, end, annotations)
    homopolymer_results.append({
        "seqid": reference_genome.id,
        "tract": tract,
        "start": start,
        "end": end,
        "length": len(tract),
        "nucleotide": tract[0],
        "overlapping_features": overlapping_features.to_dict('records')
    })

#Save the SSRs as a list in a .csv file; for downstream SSM-INDEL analysis
homopolymer_output_path = "/path/to/TDZ_Ancestor_homopolymer_tracts_with_features.csv"
pd.DataFrame(homopolymer_results).to_csv(homopolymer_output_path, index=False)


print(f"Homopolymer tracts and their overlapping features have been saved to {homopolymer_output_path}")