import sys
import os
import hashlib
import multiprocessing
import numpy as np 

# Add location of the github repo
PHOSPHORMER_PATH = '/scratch/rm54254/BioInfo/phosformer'
sys.path.append(PHOSPHORMER_PATH)

import Phosformer

import cache_manager
#from cms_utils import cache_manager
import copy

def hash_string(s, algorithm='sha256'):
    hash_object = hashlib.new(algorithm)
    hash_object.update(s.encode())
    return hash_object.hexdigest()


def init_phosformer():
    # load Phosformer model and tokenizer
    model = Phosformer.RobertaForSequenceClassification.from_pretrained('waylandy/phosformer')
    tokenizer = Phosformer.RobertaTokenizer.from_pretrained('waylandy/phosformer')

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
    
    output_path = 'phosformer_outputs/' + hash_string(kinase_seq)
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
    return Phosformer.predict_one(kinase, substrate, model=model, tokenizer=tokenizer)


'''both kinase and substrate must be a list of strings'''
def predict_many(kinase, substrate, model, tokenizer, pep_length):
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
    preds = Phosformer.predict_many(kinase, substrate, model=model, tokenizer=tokenizer)
    print("Okay, I'm back")


    for idx in faulty_idx:
        preds[idx] = 0.0

    kinase_seq = kinase[0]
    output_path = 'phosformer_outputs/' + hash_string(kinase_seq)
    mapping = cache_manager.read_whole_json(lock, output_path)

    for index, sub in enumerate(substrate):
        mapping[sub] = float(preds[index])

    cache_manager.write_whole_json(lock, output_path, mapping)

    return preds


if __name__ == "__main__":
    #print(hash_string("VTVDEVLAEGGFAIVFLVRTSNGMKCALKRMFVNNEHDLQVCKREIQIMRDLSGHKNIVGYIDSSINNVSSGDVWEVLILMDFCRGGQVVNLMNQRLQTGFTENEVLQIFCDTCEAVARLHQCKTPIIHRDLKVENILLHDRGHYVLCDFGSATNKFQNPQTEGVNAVEDEIKKYTTLSYRAPEMVNLYSGKIITTKADIWALGCLLYKLCYFTLPFGESQVAICDGNFTIPDNSRYSQDMHCLIRYMLEPDPDKRPDIYQVSYFSFK"))
    #sys.exit(0)

    model, tokenizer = init_phosformer()
    print(predict_one("YTNLSYIGEGAYGMVCSAYDNVNKVRVAIKKISPFEHQTYCQRTLREIKILLRFRHENIIGINDIIRAPTIEQMKDVYIVQDLMETDLYKLLKTQHLSNDHICYFLYQILRGLKYIHSANVLHRDLKPSNLLLNTTCDLKICDFGLARVADPDHDHTGFLTEYVATRWYRAPEIMLNSKGYTKSIDIWSVGCILAEMLSNRPIFPGKHYLDQLNHILGILGSPSQEDLNCIINLKARNYLLSLPHKNKVPWNRLFPNADSKALDLLDKMLTFNPHKRIEVEQALAHPYL", "DEKGDSNDDYD", model, tokenizer))