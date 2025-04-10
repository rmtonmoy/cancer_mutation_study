import os
import sys
sys.path.append('/scratch/rm54254/BioInfo/kinase-library/src')
import kinase_library as kl
from tqdm import tqdm

def predict_many_quicker(kinase, substrates):
    if(len(list(set(kinase))) != 1):
        raise AssertionError("Not alll kinases are the same")
    
    _map = dict()
    curated_subs = list()

    for sub in substrates:
        if sub[7:8].lower() != "y":
            _map[sub] = 0.0
        else:
            curated_subs.append(sub)

    kin_obj = kl.get_kinase(kinase[0])
    percentiles = kin_obj.percentile(curated_subs).values.tolist()

    for index in range(0, len(percentiles)):
        _map[curated_subs[index]] = (percentiles[index]/100.00)
    
    ret = list()
    for sub in substrates:
        ret.append(_map[sub])
    
    return ret 

def predict_many(kinase, substrates):
    if len(list(set(kinase))) != 1:
        raise AssertionError("Not all kinases are the same")

    preds = list()
    for sub in substrates:
        if sub[7:8].lower() != "y":
            preds.append(0)
        else:
            sub_obj = kl.Substrate(sub[:7] + sub[7:8].lower() + sub[8:])         
            preds.append(((sub_obj.predict(kinases=[kinase[0]])['Percentile'])/100.00)[kinase[0]])
        
    return preds

if __name__ == "__main__":
    print(kl.get_kinase_list('tyrosine', subtype='nRTK', non_canonical=True))
    sys.exit(0)
    
    preds = (predict_many_quicker(['BLK'], ["PSVEPPLyQETFSDL"] * 1000))
    print(preds)
    sys.exit(0)

    for i in tqdm(range(1000)):
        s = kl.Substrate('PSVEPPLsQETFSDL') #p53 S33
        df = s.predict(kinases=['ATM'])["Percentile"]['ATM']
        print(type(df))

    