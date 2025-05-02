import os
import sys
sys.path.append('/scratch/rm54254/BioInfo/kinase-library/src')
import kinase_library as kl
from tqdm import tqdm
#import phosformer_utils
from cms_utils import phosformer_utils

#import well_studied_kinase_utils
from cms_utils import well_studied_kinase_utils


def is_tyrosine_kinsase(uniprot_id):
    kinase_name = get_kin_name_from_kl_lib(uniprot_id)
    return kinase_name in kl.get_kinase_list('Tyrosine')

def get_uniprot_from_kl_lib(kinase_name):
    df = kl.get_kinome_info()
    id = df[df['KINASE'] == kinase_name]['UNIPROT_ID'].tolist()
    if(len(id) == 0):
        raise AssertionError("UniprotID for the Kinase not found")
    if(len(id) > 1):
        raise AssertionError("More than one UniprotID found for the Kinase")

    return id[0]

def get_kin_name_from_kl_lib(uniprot_id):
    df = kl.get_kinome_info()
    name = df[df['UNIPROT_ID'] == uniprot_id].tolist()
    if(len(name) == 0):
        raise AssertionError("Name for the Kinase not found")
    if(len(id) > 1):
        raise AssertionError("More than one name found for the Kinase")    
        
    return name[0]

def predict_phosformer(uniprot_ids, substrates, model, tokenizer, k_value, domain_number = 1):    
    dom_seq = [well_studied_kinase_utils.get_domain_seq_from_id(uniprot_ids[0])[domain_number - 1]] * len(uniprot_ids)
    return phosformer_utils.predict_many(dom_seq, substrates, model, tokenizer, k_value)
    
def predict_kin_lib(kin_names, substrates):
    if(len(list(set(kin_names))) != 1):
        raise AssertionError("Not alll kinases are the same")

    _map = dict()
    curated_subs = list()

    for sub in substrates:
        if sub[7:8].lower() != "y":
            _map[sub] = 0.0
        else:
            curated_subs.append(sub)

    kin_obj = kl.get_kinase(kin_names[0])
    percentiles = kin_obj.percentile(curated_subs).values.tolist()

    for index in range(0, len(percentiles)):
        _map[curated_subs[index]] = (percentiles[index]/100.00)
    
    ret = list()
    for sub in substrates:
        ret.append(_map[sub])
    
    return ret 


if __name__ == "__main__":
    df = kl.get_kinome_info()
    
    print(df.shape)
    #num_unique = df['UNIPROT_ID'].nunique()
    #print(num_unique)

    duplicate_values = df['KINASE'][df['KINASE'].duplicated()].unique()
    print(duplicate_values)

    #print(get_uniprot_from_kl_lib('ACVR2B'))
    sys.exit(0)

    print(kl.get_kinase_list('tyrosine', subtype='nRTK', non_canonical=True))
    sys.exit(0)
    
    preds = (predict_many_quicker(['BLK'], ["PSVEPPLyQETFSDL"] * 1000))
    print(preds)
    sys.exit(0)

    for i in tqdm(range(1000)):
        s = kl.Substrate('PSVEPPLsQETFSDL') #p53 S33
        df = s.predict(kinases=['ATM'])["Percentile"]['ATM']
        print(type(df))

    