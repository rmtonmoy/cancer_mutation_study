

import pandas as pd
from Bio import SeqIO
import random
import sys
sys.path.append('/scratch/rm54254/BioInfo/kinase-library/src')
import kinase_library as kl


cantley_kinase_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/data/41586_2022_5575_MOESM3_ESM.xlsx'

curated_dom_seq_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/data/pkfold_hs_curated.fa'

def get_well_studied_st_kinase_ids():
    data = pd.read_excel(cantley_kinase_path, sheet_name = 1, engine='openpyxl')
    return data['Uniprot id'].to_list()

def get_well_studied_human_st_kinase_ids():
    ids = get_well_studied_st_kinase_ids()
    cancelled = ["O14874", "Q15118", "Q16654", "Q3UTQ8", "E0W1I1", "Q63285"]
    return [id for id in ids if id not in cancelled]
    
def get_well_studies_tyrosine_kinases_names():
    return kl.get_kinase_list('tyrosine')

def get_domain_seq_from_id(uniprot_id, fasta_file = curated_dom_seq_path):
    
    domain_seqs = []

    for record in SeqIO.parse(fasta_file, "fasta"):
        if record.id == uniprot_id or record.id == f"{uniprot_id}|1" or record.id == f"{uniprot_id}|2":  
            domain_seqs.append(str(record.seq))
    
    if(len(domain_seqs) == 0):
        raise AssertionError("Domain sequence not found")

    return domain_seqs

def get_formal_name(uniprot_id, fasta_file = curated_dom_seq_path):
    for record in SeqIO.parse(fasta_file, "fasta"):
        if record.id == uniprot_id or record.id == f"{uniprot_id}|1" or record.id == f"{uniprot_id}|2":  
            parts = record.description.split()
            return parts[1]


if __name__ == "__main__":
    #print((get_well_studied_human_st_kinase_ids()))
    print(get_formal_name("Q2M2I8"))