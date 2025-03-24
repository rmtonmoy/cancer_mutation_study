
import csv
from tqdm import tqdm
import pandas as pd
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed, wait, ProcessPoolExecutor
import multiprocessing

from cms_utils import uniprot_utils         #importing the code?
from cms_utils.mutation import mutation     #Importing the class
from cms_utils.llm_assistant import chat_with_model
from cms_utils import phosformer_utils
from cms_utils import well_studied_kinase_utils

data_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/data/cmc_export.tsv'
#data_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/data/sample.tsv'

schema_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/data/README_CancerMutationCensus_AllData_v101_GRCh37.txt'

k_value = 15
STANDARD_AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY-")

def is_valid_peptide(peptide):
    return set(peptide).issubset(STANDARD_AMINO_ACIDS)

# lock to make sure no two threads acces the cache 
# at the same time
# lock = multiprocessing.Lock()

def process_mutation_data(mutation_data):
    #global lock    
    # All threads share one lock if data needs to be written in the cache
    #api = uniprot_utils.UniProtAPI(lock)    
    # Otherwise, they don't really need a lock
    api = uniprot_utils.UniProtAPI(multiprocessing.Lock())
    #mutation_data = mutation_data[mutation_data['GERP++_RS'] > 4]
    print(len(mutation_data))

    intr_muts = []

    for index, row in mutation_data.iterrows():
        mut = mutation.create_mutation_from_CMC_entry(api, row.to_dict())
        if mut is not None:
            intr_muts.append((mut, mut.find_interesting_peptides_start_locs(api, k_value)))
    
    return intr_muts


def get_interesint_mutations(big_data_path):
    chunk_size = 20000
    chunk_iter = pd.read_csv(data_path, sep='\t', chunksize=chunk_size, low_memory=False)    
    all_intr_muts = []
    total = 0

    with ProcessPoolExecutor(max_workers=20) as executor:
        futures_to_subinfo = [executor.submit(process_mutation_data, smol_data) for smol_data in chunk_iter]
        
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


def inspect_change_in_substrate_specificity(big_data_path, kin_index, gpu_num, logical_gpu_count):
    physical_gpu_count = 4

    intr_muts = get_interesint_mutations(big_data_path)
    model, tokenizer = phosformer_utils.init_phosformer()
    api = uniprot_utils.UniProtAPI(multiprocessing.Lock())

    for index, kinase_id in enumerate(well_studied_kinase_utils.get_well_studied_human_kinase_ids()):
        # The cluster that I am using
        # let's me submit at most 20 jobs
        if(index % 20 != kin_index):
            continue
        if (index // 20) % logical_gpu_count != gpu_num:
            continue

        print(f"Working with kinase: {kinase_id}")

        for kinase_seq in well_studied_kinase_utils.get_domain_seq_from_id(kinase_id):
            print(f"Working with domain seq: {kinase_seq}")
         
            batch_kinase = []
            batch_substrate_old = []
            batch_substrate_new = []
            for entry in intr_muts:
                mut, start_poses = entry

                for start_pos in start_poses:                    
                    old_pep = mut.get_old_peptide(start_pos, k_value, api)
                    new_pep = mut.get_new_peptide(start_pos, k_value, api)

                    if not is_valid_peptide(old_pep) or not is_valid_peptide(new_pep):
                        continue

                    batch_kinase.append(kinase_seq)

                    batch_substrate_old.append(old_pep)                    
                    batch_substrate_new.append(new_pep)
            
            #print(f"Computing predictions for {len(batch_substrate_old)}({len(set(batch_substrate_old))}) substrates")
            #print(f"Computing predictions for {len(batch_substrate_new)}({len(set(batch_substrate_new))}) substrates")
            
            # Following optimization should be removed before further processing
            substrates = list(set(batch_substrate_old) | set(batch_substrate_new))
            print(f"Nevermind. Computing predictions for {len(substrates)} substrates")
            
            predictions = phosformer_utils.predict_many([batch_kinase[0] for _ in range(len(substrates))], substrates, model, tokenizer, k_value, gpu_num % physical_gpu_count)
    
    return True


def multi_inspect_change_in_substrate_specificity(big_data_path, kin_index, logical_gpu_count):

    with ProcessPoolExecutor(max_workers=logical_gpu_count) as executor:
        futures_to_subinfo = [executor.submit(inspect_change_in_substrate_specificity, big_data_path, kin_index, gpu_num, logical_gpu_count) for gpu_num in range(0, logical_gpu_count)]        
        completed = 0
        for future in tqdm(as_completed(futures_to_subinfo), total=len(futures_to_subinfo)):
            try:
                print(f"Status of execution: {future.result()}")            
            except Exception as exc:
                print("EXCEPTION:" + (exc))
    
    print("Done!")                 

if __name__ == "__main__":
        
    # To - do : Add filtering
    multi_inspect_change_in_substrate_specificity(data_path, int(sys.argv[1]), 4)

    
