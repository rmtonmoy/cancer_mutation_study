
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
import random

from cms_utils import uniprot_utils         #importing the code?
from cms_utils.mutation import mutation     #Importing the class
from cms_utils.llm_assistant import chat_with_model
from cms_utils import phosformer_utils
from cms_utils import convex_hull_utils
from cms_utils import kl_utils
from cms_utils import well_studied_kinase_utils
import matplotlib.pyplot as mtplt
mtplt.rcParams['font.family'] = 'DejaVu Sans'


data_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/data/cmc_export.tsv'
#data_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/data/sample.tsv'

schema_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/data/README_CancerMutationCensus_AllData_v101_GRCh37.txt'
json_result_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/results/grouped_by_filters/jsons'
convex_hull_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/results/conv_hulls'




k_value = 15
STANDARD_AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY-")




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
    
    #list_of_genes = ['CXCR4', 'B2M', 'BTG1', 'HLA-B', 'HLA-A', 'TMSB4X', 'CD52', 'MALAT1', 'RGS1', 'HLA-C', 'HLA-E', 'TSC22D3', 'PTPRC', 'CD69', 'ARHGDIB', 'ACTB', 'CORO1A', 'DCN', 'LUM', 'COL1A2', 'COL3A1', 'COL1A1', 'BGN', 'COL6A2', 'COL6A3', 'TAGLN', 'MFAP4', 'RARRES2', 'CALD1', 'MMP2', 'COL6A1', 'C1S', 'RGS5', 'COL5A2', 'C1R', 'FBLN1', 'PCOLCE', 'COX4I2', 'AEBP1', 'THBS2', 'HIGD1B', 'THY1', 'POSTN', 'SERPING1', 'MYL9', 'COL5A1', 'FN1', 'CCDC80', 'RARRES1', 'CTHRC1', 'SFRP2', 'PDGFRB', 'PPP1R14A', 'FSTL1', 'ISLR', 'C7', 'EMILIN1', 'MYH11', 'EGFL6', 'ACTA2', 'SERPINF1', 'SOD3', 'ADH1B', 'TPM2', 'NNMT', 'LHFPL6', 'CTSK', 'ADIRF', 'NDUFA4L2', 'PRELP', 'LTBP2', 'MXRA8', 'CCN1', 'CXCL8', 'G0S2', 'NAMPT', 'OSM', 'IER3', 'PLAUR', 'BCL2A1', 'IL1RN', 'SRGN', 'PPIF', 'PI3', 'IL1B', 'MXD1', 'ALOX5AP', 'TREM1', 'PLEK', 'FTH1', 'BASP1', 'CEBPB', 'PHACTR1', 'LITAF', 'IVNS1ABP', 'BRI3', 'AQP9', 'LCP2', 'PELATON', 'SAT1', 'CCRL2', 'HCAR2', 'NEAT1', 'HCAR3', 'ETS2', 'KRT19', 'KRT18', 'KRT8', 'KRT7', 'MGST1', 'GSTP1', 'EPCAM', 'SLPI', 'TM4SF1', 'KRT17', 'MDK', 'AKR1C2', 'PERP', 'S100P', 'IFI27', 'TACSTD2', 'TXN', 'MUC1', 'S100A16', 'S100A14', 'ELF3', 'KRT6A', 'SFN', 'SFTA2', 'AKR1C3', 'CEACAM6', 'NKG7', 'GZMA', 'GZMB', 'CD3D', 'FGFBP2', 'IL32', 'CTSW', 'PRF1', 'CD2', 'KLRF1', 'GZMH', 'CD8A', 'CD7', 'GNLY', 'CST7', 'KLRD1', 'CXCL13', 'TRBC2', 'GZMK', 'LAG3', 'CD3E', 'TRBC1', 'CD8B', 'RPL12', 'HCST', 'TMSB10', 'S100A6', 'TIGIT', 'IFNG', 'GAPDH', 'ID2', 'S100A4', 'CD3G', 'EVL', 'HAVCR2', 'LCK', 'IGHG2', 'JCHAIN', 'IGLL1', 'IGLC7', 'DERL3', 'MZB1', 'GUSBP11', 'IGHG3', 'TXNDC5', 'IGKC', 'IGLL5', 'IGLC2', 'IGHG1', 'IGLC1', 'IGHA1', 'IGLC3', 'IGHG4', 'HERPUD1', 'VWF', 'SPARC', 'IGFBP7', 'CLDN5', 'SPARCL1', 'A2M', 'CLEC14A', 'FCN3', 'MGP', 'RAMP2', 'CA4', 'COL4A1', 'CDH5', 'IFITM3', 'TIMP3', 'COL4A2', 'PLVAP', 'PTPRB', 'AQP1', 'RAMP3', 'PCDH17', 'ESAM', 'EPAS1', 'TMEM100', 'SLCO2A1', 'CAV1', 'HYAL2', 'HSPG2', 'CALCRL', 'GNG11', 'ADGRL4', 'FAM107A', 'CAVIN2', 'ACKR1', 'PECAM1', 'EGFL7', 'CD93', 'EDNRB', 'TCF4', 'GPX3', 'CD34', 'IGFBP4', 'LDB2', 'CD79A', 'MT-RNR2', 'HLA-DRA', 'CD74', 'MS4A1', 'HLA-DRB1', 'MT-RNR1', 'HLA-DPA1', 'HLA-DPB1', 'CD83', 'HLA-DQB1', 'BANK1', 'HLA-DQA1', 'LY9', 'CD37', 'VPREB3', 'IGHM', 'CD79B', 'MT-ATP8', 'HLA-DRB5', 'TNFRSF13C', 'NR4A2', 'GPR183', 'JUND', 'NR4A3', 'HLA-DMB', 'TPSAB1', 'CPA3', 'TPSB2', 'MS4A2', 'KIT', 'SLC18A2', 'HPGDS', 'GATA2', 'HDC', 'IL1RL1', 'ENSG00000233968.9', 'RGS13', 'CLU', 'VWA5A', 'LTC4S', 'MAOB', 'CLEC4OP', 'CD9', 'TYROBP', 'FCER1G', 'LYZ', 'GLUL', 'FTL', 'CTSB', 'CST3', 'AIF1', 'APOC1', 'GPNMB', 'CD68', 'S100A11', 'RNASE1', 'NPC2', 'PSAP', 'CTSD', 'C1QA', 'APOE', 'FCN1', 'MS4A7', 'C1QB', 'CTSL', 'GRN', 'MARCO', 'CD163', 'CD14', 'LGALS1', 'MS4A4A', 'MS4A6A', 'VIM', 'TIMP1', 'VCAN', 'FABP4', 'CSTB', 'CD63', 'CTSZ', 'C1QC', 'TMEM176B', 'ANXA2', 'CTSS', 'S100A10', 'VSIG4', 'SPP1', 'FCGRT', 'MAFB', 'C15orf48', 'GPX1', 'C1orf162', 'OLR1', 'RAB31', 'LILRB4', 'CYBB', 'TREM2', 'MSR1', 'CAPG', 'TGFBI', 'NUPR1', 'SLCO2B1', 'SPI1', 'FBP1', 'DAB2', 'CXCR2', 'CSF3R', 'FCGR3B', 'ENSG00000268734.1', 'S100A8', 'FPR1', 'S100A9', 'CXCR1', 'IFITM2', 'PROK2', 'C5AR1', 'PTGS2', 'ACSL1', 'IL1R2', 'MIR223HG', 'SLC25A37', 'CMTM2', 'ADGRG3', 'TRIB1', 'MMP25', 'VNN2', 'RPS27', 'RPS29', 'RPL13A', 'RPL10', 'RPS27A', 'RPL13', 'RPS18', 'RPS3', 'RPL23A', 'RPLP2', 'RPS12', 'RPL21', 'RPS15A', 'RPS6', 'RPLP1', 'RPS2', 'RPS14', 'RPS8', 'RPS23', 'RPL3', 'RPL34', 'RPS28', 'RPL31', 'RPS19', 'RPL11', 'RPL30', 'RPS11', 'RPL27A', 'RPL32', 'RPS25', 'RPL19', 'RPS4X', 'RPL28', 'RPL18A', 'RPL35A', 'RPS3A', 'RPS15', 'RPS20', 'RPL37A', 'RPL26', 'RPL37', 'RPL10A', 'RPL18', 'RPS16', 'RPL15', 'RPL14', 'RPS7', 'RPL9', 'RPL38', 'RPL7', 'RPL8', 'RPL7A', 'RPL5', 'RPSA', 'RPS13', 'RPL36', 'RPS5', 'RPL23', 'RPL27', 'RPL35', 'RPL29', 'FAU', 'RPL4', 'RPL6', 'RPS21', 'SFTPA2', 'SFTPB', 'SFTPA1', 'SFTPD', 'NAPSA', 'WFDC2', 'SFTPC', 'CXCL17', 'SCGB3A2', 'PGC', 'SLC34A2', 'DMBT1', 'PIGR', 'PEBP4', 'C16orf89', 'EEF1A1', 'RPL41', 'MT-ATP6', 'TPT1', 'MT-ND1', 'MT-ND3', 'TTC19', 'MT-ND4', 'MT-CO3', 'MT-CYB', 'MT-CO1', 'RPL17', 'MT-CO2', 'RPL36A', 'MT-ND2', 'PABPC1']
    list_of_genes = ["KCNIP4", "RBFOX1", "NRXN3", "NRXN1", "NRG3", "LSAMP", "SYT1", "PCDH9", "PTPRD", "ANK3", "CADM2", "DLG2", "MAGI2", "GPHN", "AUTS2", "FTX"]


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

    def is_ovarian_cancer(row):
        if pd.isna(row['DISEASE']):
            return False
        value = row['DISEASE']
        entries = value.strip().split(';')

        for entry in entries:
            path_str, counts, _ = entry.split('=')
            path = path_str.split('/')
            if path[0] == 'ovary':
                return True
        return False  

    def is_egfr_gene(row):
        if pd.isna(row['GENE_NAME']):
            return False
        value = row['GENE_NAME']
        return value == "EGFR"   
    
    def is_part_of_gene_list(row, gene_list):
        if pd.isna(row['GENE_NAME']):
            return False
        value = row['GENE_NAME']
        return value in gene_list  

    def coin_flip(row):
        if pd.isna(row['GENE_NAME']):
            return False
        random_number = random.randint(1, 100)
        if random_number <= 3:
            another_random_number = random.randint(1, 100)
            if another_random_number <= 60:
                return True
            return False
        return False


    if criteria == "GERP_BIGGER_THAN_4":
        mutation_data = mutation_data[mutation_data['GERP++_RS'] > 4]
    elif criteria == "MIN_SIFT_SCORE_less_than_5_percent":
        mutation_data = mutation_data[mutation_data['MIN_SIFT_SCORE'] < 0.05]
    elif criteria == "Pathogenic":
        mutation_data = mutation_data[mutation_data['CLINVAR_CLNSIG'] == "Pathogenic"]
    elif criteria == "Lung_Cancer":
        mutation_data = mutation_data[mutation_data.apply(is_lung_cancer, axis=1)]
    elif criteria == "Ovarian_Cancer":
        mutation_data = mutation_data[mutation_data.apply(is_ovarian_cancer, axis=1)]
    elif criteria == "EGFR_Gene":
        mutation_data = mutation_data[mutation_data.apply(is_egfr_gene, axis=1)]
    elif criteria == "Is_In_A_Set_Of_Genes":
        mutation_data = mutation_data[mutation_data.apply(lambda row: is_part_of_gene_list(row, list_of_genes), axis=1)]
    elif criteria == "Random":
        mutation_data = mutation_data[mutation_data.apply(coin_flip, axis=1)]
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
    model, tokenizer = phosformer_utils.init_phosformer()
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


    prediction_old = kl_utils.predict_phosformer(batch_kinase, batch_substrate_old, model, tokenizer, k_value, domain_number )
    prediction_new = kl_utils.predict_phosformer(batch_kinase, batch_substrate_new, model, tokenizer, k_value, domain_number)    
    
    # The following block saves a convex hull from the data
    pnts = []
    for i in range(0, len(prediction_old)):
        pnts.append([prediction_old[i], prediction_new[i]])

    kin_name = well_studied_kinase_utils.get_formal_name(uniprot_id)
    png_path = f"{convex_hull_path}/{criteria}/{kin_name}|{domain_number}.png"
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
    png_path = f"{convex_hull_path}/{criteria}/{kin_name}.png"
    plt = convex_hull_utils.save_convex_hull_from_points(pnts, png_path)
    
    return plt, batch_substrate_old, prediction_old, batch_substrate_new, prediction_new, batch_subs_uniprot    

        
available_criterias = ["NO_CRITERIA", "GERP_BIGGER_THAN_4", "MIN_SIFT_SCORE_less_than_5_percent", "Pathogenic", "Lung_Cancer", "Ovarian_Cancer", "EGFR_Gene", "Is_In_A_Set_Of_Genes", "Random"]
def create_folder_for_criterias():
    for criteria in available_criterias:
        new_dir = os.path.join(convex_hull_path, criteria)

        if not os.path.exists(new_dir):
            os.makedirs(new_dir)

    
if __name__ == "__main__":
    #create_folder_for_criterias()
    #inspect_change_in_substrate_specificity_tyrosine('EGFR', data_path, "NO_CRITERIA")
    uniprot_id = well_studied_kinase_utils.get_well_studied_human_st_kinase_ids()[0]
    inspect_change_in_substrate_specificity_ser_thr(uniprot_id, data_path, "Is_In_A_Set_Of_Genes")
    print(uniprot_id)