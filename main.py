
import csv
from tqdm import tqdm
import pandas as pd
from cms_utils import uniprot_utils         #importing the code?
from cms_utils.mutation import mutation     #Importing the class
from cms_utils.llm_assistant import chat_with_model
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed, wait, ProcessPoolExecutor
import threading

data_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/data/cmc_export.tsv'
schema_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/data/README_CancerMutationCensus_AllData_v101_GRCh37.txt'

k_value = 11

# lock to make sure no two threads acces the cache 
# at the same time
# lock = threading.Lock()

def process_mutation_data(mutation_data):
    #global lock    
    # All threads share one lock if data needs to be written in the cache
    #api = uniprot_utils.UniProtAPI(lock)    
    # Otherwise, they don't really need a lock
    api = uniprot_utils.UniProtAPI(threading.Lock())
    mutation_data = mutation_data[mutation_data['GERP++_RS'] > 4]
    print(len(mutation_data))

    intr_muts = []

    for index, row in mutation_data.iterrows():
        mut = mutation.create_mutation_from_CMC_entry(api, row.to_dict())
        if mut is not None:
            intr_muts.append(mut.find_interesting_peptides_start_loc(api, k_value))
    
    return intr_muts


def inspect_change_in_substrate_specificity(big_data_path):
    chunk_size = 20000
    chunk_iter = pd.read_csv(data_path, sep='\t', chunksize=chunk_size, low_memory=False)    
    intr_muts = []

    with ProcessPoolExecutor(max_workers=50) as executor:
        futures_to_subinfo = [executor.submit(process_mutation_data, smol_data) for smol_data in chunk_iter]
        
        completed = 0
        for future in tqdm(as_completed(futures_to_subinfo), total=len(futures_to_subinfo)):
            try:
                muts = future.result()
                for entry in muts:
                    intr_muts.append(entry)
            except Exception as exc:
                print("EXCEPTION:" + (exc))
    
    print(len(intr_muts))


if __name__ == "__main__":
    ''' MAJOR ASSUMPTIONS:
        - ESTN numbers are unique
    '''
    
    inspect_change_in_substrate_specificity(data_path)

    
