import sys
import os

# Add location of the github repo
PHOSPHORMER_PATH = '/scratch/rm54254/BioInfo/phosformer'
sys.path.append(PHOSPHORMER_PATH)

import Phosformer


def init_phosformer():
    # load Phosformer model and tokenizer
    model = Phosformer.RobertaForSequenceClassification.from_pretrained('waylandy/phosformer')
    tokenizer = Phosformer.RobertaTokenizer.from_pretrained('waylandy/phosformer')

    # disables dropout for deterministic results
    model.eval()
    return model, tokenizer


def get_verdict(confidence):
    if confidence > 0.95:
        return "yes"
    elif confidence < 0.05:
        return "no"
    else:
        return "idk"


def predict(kinase, substrate, model, tokenizer):
    return Phosformer.predict_one(kinase, substrate, model=model, tokenizer=tokenizer)


def predict_many(kinase, substrate, model, tokenizer):
    return Phosformer.predict_many([kinase] * 30000, [substrate] * 30000, model=model, tokenizer=tokenizer)



if __name__ == "__main__":
    model, tokenizer = init_phosformer()
    print(predict_many("YTNLSYIGEGAYGMVCSAYDNVNKVRVAIKKISPFEHQTYCQRTLREIKILLRFRHENIIGINDIIRAPTIEQMKDVYIVQDLMETDLYKLLKTQHLSNDHICYFLYQILRGLKYIHSANVLHRDLKPSNLLLNTTCDLKICDFGLARVADPDHDHTGFLTEYVATRWYRAPEIMLNSKGYTKSIDIWSVGCILAEMLSNRPIFPGKHYLDQLNHILGILGSPSQEDLNCIINLKARNYLLSLPHKNKVPWNRLFPNADSKALDLLDKMLTFNPHKRIEVEQALAHPYL", "DEKGDSNDDYD", model, tokenizer))