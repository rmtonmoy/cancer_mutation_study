
import csv
from tqdm import tqdm
import pandas as pd
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed, wait, ProcessPoolExecutor
import multiprocessing
import pprint
import json
import functools
import os

from cms_utils import uniprot_utils         #importing the code?
from cms_utils.mutation import mutation     #Importing the class
from cms_utils.llm_assistant import chat_with_model
#from cms_utils import phosformer_utils
#from cms_utils import well_studied_kinase_utils
from cms_utils import convex_hull_utils
from cms_utils import kl_utils
from cms_utils import well_studied_kinase_utils

#data_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/data/cmc_export.tsv'
data_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/data/sample.tsv'

schema_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/data/README_CancerMutationCensus_AllData_v101_GRCh37.txt'
json_result_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/results/grouped_by_filters/jsons'
convex_hull_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/results/conv_hulls'




k_value = 15
STANDARD_AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY-")



'''-------------------HELPER FUNCTIONS-------------------'''
''' A helper function to better present the result'''
def make_matrix(stats):
    ret = list(stats.values())
    mat = [ret[i:i+3] for i in range(0, len(ret), 3)]
    return mat

def update_json(path, key, value):
    data = dict()

    try:
        with open(path, "r") as f:
            data = json.load(f)
            data[key] = value
    except Exception:
        print("File needs to be created")
        data = dict()
        data[key] = value

    ids = list(data.keys())    
    # Doing slow bubble sort to push the worst results at the end
    for index in range(0, len(ids)):
        for pos in range(0, len(ids) - 1):
            mat_pos = data[ids[pos]]
            mat_pos_next = data[ids[pos+1]]
            weight_pos = max(mat_pos[1][2], mat_pos[2][1]) + mat_pos[1][1]
            weight_pos_next = max(mat_pos_next[1][2], mat_pos_next[2][1]) + mat_pos_next[1][1]

            if(weight_pos_next > weight_pos):
                ids[pos], ids[pos+1] = ids[pos+1], ids[pos]

    sorted_id = ids
    sorted_data = {id: data[id] for id in sorted_id}
    with open(path, "w") as f:
        json.dump(sorted_data, f)

'''-------------------HELPER FUNCTIONS-------------------'''

def is_valid_old_peptide(allowd_mid_char, peptide):
    if peptide[len(peptide)//2] not in allowd_mid_char:
        return False
        
    return set(peptide).issubset(STANDARD_AMINO_ACIDS)

def is_valid_new_peptide(peptide):
    return set(peptide).issubset(STANDARD_AMINO_ACIDS)



# lock to make sure no two threads acces the cache 
# at the same time
# lock = multiprocessing.Lock()

def process_mutation_data(mutation_data, criteria):
    #global lock    
    # All threads share one lock if data needs to be written in the cache
    #api = uniprot_utils.UniProtAPI(lock)    
    # Otherwise, they don't really need a lock
    api = uniprot_utils.UniProtAPI(multiprocessing.Lock())
    
    def is_lung_cancer(row):
        if pd.isna(row['DISEASE']):
            return False
        value = row['DISEASE']
        entries = value.strip().split(';')

        for entry in entries:
            path_str, counts, _ = entry.split('=')
            path = path_str.split('/')
            if path[0] == 'lung':
                return True
        return False  

    def is_egfr_gene(row):
        if pd.isna(row['GENE_NAME']):
            return False
        value = row['GENE_NAME']
        return value == "EGFR"   
    
    if criteria == "GERP_BIGGER_THAN_4":
        mutation_data = mutation_data[mutation_data['GERP++_RS'] > 4]
    elif criteria == "MIN_SIFT_SCORE_less_than_5_percent":
        mutation_data = mutation_data[mutation_data['MIN_SIFT_SCORE'] < 0.05]
    elif criteria == "Pathogenic":
        mutation_data = mutation_data[mutation_data['CLINVAR_CLNSIG'] == "Pathogenic"]
    elif criteria == "Lung_Cancer":
        mutation_data = mutation_data[mutation_data.apply(is_lung_cancer, axis=1)]
    elif criteria == "EGFR_GENE":
        mutation_data = mutation_data[mutation_data.apply(is_egfr_gene, axis=1)]
    elif criteria != "NO_CRITERIA":
        raise AssertionError("Need to fix the criteria term")

    #print(len(mutation_data))

    intr_muts = []

    for index, row in mutation_data.iterrows():
        mut = mutation.create_mutation_from_CMC_entry(api, row.to_dict())
        if mut is not None:
            intr_muts.append((mut, mut.find_interesting_peptides_start_locs(api, k_value)))
    
    return intr_muts


def get_interesint_mutations(big_data_path, criteria):
    chunk_size = 20000
    chunk_iter = pd.read_csv(big_data_path, sep='\t', chunksize=chunk_size, low_memory=False)    
    all_intr_muts = []
    total = 0

    with ProcessPoolExecutor(max_workers=3) as executor:
        futures_to_subinfo = [executor.submit(process_mutation_data, smol_data, criteria) for smol_data in chunk_iter]
        
        completed = 0
        for future in tqdm(as_completed(futures_to_subinfo), total=len(futures_to_subinfo)):
            try:
                intr_muts = future.result()
                total = total + len(intr_muts)
                for entry in intr_muts:
                    all_intr_muts.append(entry) 
            except Exception as exc:
                print("EXCEPTION:" + (exc))
    
    print(f"Working with {total} mutations!")
    return all_intr_muts


def inspect_change_in_substrate_specificity_ser_thr(uniprot_id, big_data_path, criteria, domain_number = 1):
    intr_muts = get_interesint_mutations(big_data_path, criteria)
    api = uniprot_utils.UniProtAPI(multiprocessing.Lock())

    batch_kinase = []
    batch_substrate_old = []
    batch_substrate_new = []
    batch_subs_uniprot = [] 

    for entry in intr_muts:
        mut, start_poses = entry

        for start_pos in start_poses:                    
            old_pep = mut.get_old_peptide(start_pos, k_value, api)
            new_pep = mut.get_new_peptide(start_pos, k_value, api)

            if not is_valid_old_peptide(["S", "T"], old_pep) or not is_valid_new_peptide(new_pep):
                continue
                        
            batch_kinase.append(uniprot_id)
            batch_subs_uniprot.append(mut.uniprot_id)
            batch_substrate_old.append(old_pep)                    
            batch_substrate_new.append(new_pep)


    prediction_old = kl_utils.predict_phosformer(batch_kinase, batch_substrate_old)
    prediction_new = kl_utils.predict_phosformer(batch_kinase, batch_substrate_new)    
    
    # The following block saves a convex hull from the data
    pnts = []
    for i in range(0, len(prediction_old)):
        pnts.append([prediction_old[i], prediction_new[i]])

    kin_name = well_studied_kinase_utils.get_formal_name(uniprot_id)
    png_path = f"{convex_hull_path}/{criteria}/{kin_name}/{domain_number}.png"
    plt = convex_hull_utils.save_convex_hull_from_points(pnts, png_path)
    
    return plt, batch_substrate_old, prediction_old, batch_substrate_new, prediction_new, batch_subs_uniprot

def inspect_change_in_substrate_specificity_tyrosine(kin_name, big_data_path, criteria):
    intr_muts = get_interesint_mutations(big_data_path, criteria)
    api = uniprot_utils.UniProtAPI(multiprocessing.Lock())

    batch_kinase = []
    batch_substrate_old = []
    batch_substrate_new = []
    batch_subs_uniprot = [] 

    for entry in intr_muts:
        mut, start_poses = entry

        for start_pos in start_poses:                    
            old_pep = mut.get_old_peptide(start_pos, k_value, api)
            new_pep = mut.get_new_peptide(start_pos, k_value, api)

            if not is_valid_old_peptide(["Y"], old_pep) or not is_valid_new_peptide(new_pep):
                continue
                        
            batch_kinase.append(kin_name)
            batch_subs_uniprot.append(mut.uniprot_id)
            batch_substrate_old.append(old_pep)                    
            batch_substrate_new.append(new_pep)


    prediction_old = kl_utils.predict_kin_lib(batch_kinase, batch_substrate_old)
    prediction_new = kl_utils.predict_kin_lib(batch_kinase, batch_substrate_new)    
    
    # The following block saves a convex hull from the data
    pnts = []
    for i in range(0, len(prediction_old)):
        pnts.append([prediction_old[i], prediction_new[i]])
    png_path = f"{convex_hull_path}/{criteria}/{kin_name}/{domain_number}.png"
    plt = convex_hull_utils.save_convex_hull_from_points(pnts, png_path)
    
    return plt, batch_substrate_old, prediction_old, batch_substrate_new, prediction_new, batch_subs_uniprot    

        
available_criterias = ["NO_CRITERIA", "GERP_BIGGER_THAN_4", "MIN_SIFT_SCORE_less_than_5_percent", "Pathogenic", "Lung_Cancer", "EGFR_GENE"]
def create_folder_for_criterias():
    for criteria in available_criterias:
        new_dir = os.path.join(convex_hull_path, criteria)

        if not os.path.exists(new_dir):
            os.makedirs(new_dir)

    
if __name__ == "__main__":
    inspect_change_in_substrate_specificity_tyrosine('EGFR', data_path, "NO_CRITERIA")