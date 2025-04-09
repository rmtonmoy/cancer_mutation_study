import os
import sys
sys.path.append('/scratch/rm54254/BioInfo/kinase-library/src')
import kinase_library as kl

def predict_many(kinase, substrates):
    if len(list(set(kinase))) != 1:
        raise AssertionError("Not all kinases are the same")

    preds = list()
    for sub in substrates:
        sub_obj = kl.Substrate(sub[:7] + sub[7:8].lower() + sub[8:]) 
        preds.append((sub_obj.predict(kinases=[kinase[0]])['Percentile'])/100.00)
    return preds

if __name__ == "__main__":
    print(kl.get_kinase_list('tyrosine', subtype='nRTK', non_canonical=True))


    s = kl.Substrate('PSVEPPLsQETFSDL') #p53 S33
    df = s.predict(kinases=['ATM','atr','SmG1','DNApk','CHK1','rsk4','mTOR','PDK1','BRAF','p70S6K'])
    print(df)