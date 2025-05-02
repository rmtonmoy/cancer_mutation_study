import sys
import os
import hashlib
import multiprocessing
import numpy as np 

import os
import sys
import hashlib
import warnings
sys.dont_write_bytecode=True

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import torch
import copy

#import cache_manager
#from tokenization_esm import EsmTokenizer
#from modeling_esm import EsmForSequenceClassificationMHACustom


from cms_utils import cache_manager
from cms_utils.tokenization_esm import EsmTokenizer
from cms_utils.modeling_esm import EsmForSequenceClassificationMHACustom
from cms_utils import configuration_esm


import cache_manager
#from cms_utils import cache_manager
import copy

def hash_string(s, algorithm='sha256'):
    hash_object = hashlib.new(algorithm)
    hash_object.update(s.encode())
    return hash_object.hexdigest()


model_dir = '/scratch/rm54254/BioInfo/phosformer/Phosformer-ST/multitask_MHA_esm2_t30_150M_UR50D_neg_ratio_8+8_shift_30_mask_0.2_2023-03-25_90'


'''         PHOSFORMER_ST Helper Functions      '''
def run_model(peptides, kinases, model, tokenizer, device, batch_size, output_hidden_states=True, output_attentions=True):
    torch.cuda.empty_cache()
    
    model.eval()
    model = model.to(device)
    
    size = len(peptides)
    breaks = set(np.cumsum([batch_size]*(size//batch_size)+[size%batch_size])-1)

    pairs = []
    for n, pair in enumerate(zip(peptides, kinases)):
        sys.stderr.write(f'processing: {1+n}\r')
        pairs += [pair]
        if n in breaks:
            
            output = dict(zip(('peptide','kinase'),zip(*pairs)))
            ids = tokenizer(pairs, padding=True, return_tensors='pt')
            ids = ids.to(device)
            
            with torch.no_grad():
                results, classifier_attn_outputs, classifier_attn_output_weights = model(ids['input_ids'], 
                                attention_mask=ids['attention_mask'], 
                                output_hidden_states=output_hidden_states, 
                                output_attentions=output_attentions)
                
                attention_mask = ids['attention_mask'].cpu().type(torch.bool)

                output['probability'] = results['logits'].softmax(1)[:,1].cpu().numpy()
                
                if output_hidden_states:
                    last_embeddings = results['hidden_states'][-1].cpu().numpy()
                    output['embedding'] = [i[m] for i, m in zip(last_embeddings, attention_mask)]
                    
                if output_attentions:
                    last_attentions = results['attentions'][-1].cpu().numpy()
                    output['attention'] = [i[:,m,:][:,:,m] for i, m in zip(last_attentions, attention_mask)]
                
                classifier_attn_outputs = classifier_attn_outputs.cpu()
                output['classifier_attn_outputs'] = classifier_attn_outputs

                classifier_attn_output_weights = classifier_attn_output_weights.cpu()
                output['classifier_attn_output_weights'] = [i[:,m[16:]] for i, m in zip(classifier_attn_output_weights, attention_mask)]
                
            keys = output.keys()
            for data in zip(*(output[k] for k in keys)):
                yield dict(zip(keys, data))
            
            pairs = []


# this could be modified to take in a list of substrate and kinase domains
# just drop the square brackets on the kinaseDomainSeq variable and substrate15mer variable around the job fuction's 1st and 2nd argument
def phosST(kinaseDomainSeq,substrate15mer, model, tokenizer, device_num):
    job = run_model(
        substrate15mer,
        kinaseDomainSeq,
        model=model, 
        tokenizer=tokenizer, 
        device=f"cuda:{device_num}", 
        batch_size=60,
        output_hidden_states=False,
        output_attentions=False,
    )
    
    #total = dataset.shape[0]
    results = {
        'prob' : [],
    }

    
    for n, i in enumerate(job):
        #sys.stderr.write(f'{n+1} / {total}\r')
        results['prob'   ] += [i['probability']]
    
    result = pd.DataFrame(results)
    #print("The Predictive score is "+str(i['probability']))
    
    return result['prob'].to_numpy()    

'''         PHOSFORMER_ST Helper Functions      '''

def init_phosformer():
    # load Phosformer model and tokenizer
    model = EsmForSequenceClassificationMHACustom.from_pretrained(model_dir, num_labels=2)
    tokenizer = EsmTokenizer.from_pretrained(model_dir)

    # disables dropout for deterministic results
    model.eval()
    return model, tokenizer


def get_verdict(confidence):
    if confidence > 0.95:
        return "Positive"
    elif confidence < 0.50:
        return "Negative"
    else:
        return "Uncertain"

def get_stat_dict():
    ret = dict()

    labels = ["Uncertain", "Positive", "Negative"]
    for x in labels:
        for y in labels:
            ret[(x,y)] = 0
    return ret

def get_precomputed_data(kinase, substrate):
    # Waste of time. Not needed. Feeling lazy to change cache_manager
    lock = multiprocessing.Lock() 
    
    if(len(kinase) == 0):
        raise AssertionError("Empty kianse list")

    kinase_seq = kinase[0]
    for seq in kinase:
        if(seq != kinase_seq):
            raise AssertionError("Not all kinases of a batch are same")
    
    output_path = 'phosformer_st_outputs/' + hash_string(kinase_seq)
    cache_manager.create_if_not_exists(lock, output_path)    
    mapping = cache_manager.read_whole_json(lock, output_path)

    ret = []
    for q in substrate:
        if(q not in mapping.keys()):
            return False, None
        else:
            ret.append(mapping[q])
    
    return True, ret


def predict_one(kinase, substrate, model, tokenizer):
    #print(model)
    return phosST([kinase], [substrate], model=model, tokenizer=tokenizer)


'''both kinase and substrate must be a list of strings'''
def predict_many(kinase, substrate, model, tokenizer, pep_length, device_num):
    # Waste of time. Not needed. Feeling lazy to change cache_manager
    lock = multiprocessing.Lock() 

    ''' IMPORTANT NOTICE

        The following two deepcopies are created because:
        - Phosformer does not work when the middle amino
          acid is not an S or T. 
        - But the mutations may change the middle amino
        - So I initially marked those substrates and passed
          dummy data to phosformer in their place(all S)
        - Then when Phosformer returned its predictions, I
          looped through the marked positions and made those
          predictions 0 regardless  of what phosformer said
        - But in the process, I modified the substrates
        - At the beginning, it was fine because it didn't matter
        - But later on, when I am making logos, it matters
        - To make my life easy, I decided to create deepcopies here
        - A bad engineering choice, but excusable while doing PhD
        - Thank you for your attention.  
    '''

    kinase = copy.deepcopy(kinase)
    substrate = copy.deepcopy(substrate)

    # phosformer only works if there is an STY in the middle of a substrate
    # This is a way around to that
    faulty_idx = [idx for idx in range(0, len(substrate)) if substrate[idx][len(substrate[idx])//2] not in ["S", "T"]]
    for idx in faulty_idx:
        substrate[idx] = "S" * pep_length
    
    found, precomputed_data = get_precomputed_data(kinase, substrate)
    if found:
        return precomputed_data

    print("Phosformer: Cache Miss!")
    print("Okay, switching to GPU power")
    preds = phosST(kinase, substrate, model,tokenizer, device_num)
    print("Okay, I'm back")


    for idx in faulty_idx:
        preds[idx] = 0.0

    kinase_seq = kinase[0]
    output_path = 'phosformer_st_outputs/' + hash_string(kinase_seq)
    mapping = cache_manager.read_whole_json(lock, output_path)

    for index, sub in enumerate(substrate):
        mapping[sub] = float(preds[index])

    cache_manager.write_whole_json(lock, output_path, mapping)

    return preds


if __name__ == "__main__":
    #print(hash_string("VTVDEVLAEGGFAIVFLVRTSNGMKCALKRMFVNNEHDLQVCKREIQIMRDLSGHKNIVGYIDSSINNVSSGDVWEVLILMDFCRGGQVVNLMNQRLQTGFTENEVLQIFCDTCEAVARLHQCKTPIIHRDLKVENILLHDRGHYVLCDFGSATNKFQNPQTEGVNAVEDEIKKYTTLSYRAPEMVNLYSGKIITTKADIWALGCLLYKLCYFTLPFGESQVAICDGNFTIPDNSRYSQDMHCLIRYMLEPDPDKRPDIYQVSYFSFK"))
    #sys.exit(0)

    model, tokenizer = init_phosformer()
    #print(predict_one("FERIKTLGTGSFGRVMLVKHKETGNHYAMKILDKQKVVKLKQIEHTLNEKRILQAVNFPFLVKLEFSFKDNSNLYMVMEYVPGGEMFSHLRRIGRFSEPHARFYAAQIVLTFEYLHSLDLIYRDLKPENLLIDQQGYIQVTDFGFAKRVKGRTWTLCGTPEYLAPEIILSKGYNKAVDWWALGVLIYEMAAGYPPFFADQPIQIYEKIVSGKVRFPSHFSSDLKDLLRNLLQVDLTKRFGNLKNGVNDIKNHKWF", "LARKRRNSRDGDPLP", model, tokenizer))

    list_kinDomain = []
    list_substrate = []

    kinDomain="FERIKTLGTGSFGRVMLVKHKETGNHYAMKILDKQKVVKLKQIEHTLNEKRILQAVNFPFLVKLEFSFKDNSNLYMVMEYVPGGEMFSHLRRIGRFSEPHARFYAAQIVLTFEYLHSLDLIYRDLKPENLLIDQQGYIQVTDFGFAKRVKGRTWTLCGTPEYLAPEIILSKGYNKAVDWWALGVLIYEMAAGYPPFFADQPIQIYEKIVSGKVRFPSHFSSDLKDLLRNLLQVDLTKRFGNLKNGVNDIKNHKWF"
    substrate="LARKRRNSRDGDPLP"
    list_kinDomain.append(kinDomain)
    list_substrate.append(substrate)

    kinDomain="FERIKTLGTGSFGRVMLVKHKETGNHYAMKILDKQKVVKLKQIEHTLNEKRILQAVNFPFLVKLEFSFKDNSNLYMVMEYVPGGEMFSHLRRIGRFSEPHARFYAAQIVLTFEYLHSLDLIYRDLKPENLLIDQQGYIQVTDFGFAKRVKGRTWTLCGTPEYLAPEIILSKGYNKAVDWWALGVLIYEMAAGYPPFFADQPIQIYEKIVSGKVRFPSHFSSDLKDLLRNLLQVDLTKRFGNLKNGVNDIKNHKWF"
    substrate="PVEIEIETPEQAKTR"
    list_kinDomain.append(kinDomain)
    list_substrate.append(substrate)

    print(predict_many(list_kinDomain, list_substrate, model, tokenizer, 15))