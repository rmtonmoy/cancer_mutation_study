
from cms_utils import uniprot_utils


class mutation:

    def __init__(self, mt_id : str, uniprot_id : str, pos: int, prev: str, mttd: str):        
        self.id = id 
        self.uniprot_id = uniprot_id 
        self.pos = pos 
        self.prev = prev
        self.mttd = mttd

        

    @staticmethod
    def create_mutation_from_CMC_entry(api, data):
        if(data["Mutation Description AA"] != "Substitution - Missense"):
            return None
        if(data["Mutation Description CDS"] == "Complex - compound substitution"):
            return None

        _id = data["MUTATION_URL"]
        _uniprot_id = list(api.get_uniprot_ids_from_estn([data["ACCESSION_NUMBER"].split('.')[0]]).values())[0]
        if(_uniprot_id == "Invalid"):
            return None
        #p. A 327 T
        #01 2 345 ....
        mutation_desc = data["Mutation AA"]

        try:
            _pos = int(mutation_desc[3:len(mutation_desc) - 1])
            _prev = mutation_desc[2]
            _mttd = mutation_desc[-1]
        except Exception as e:
            return None         

        return  mutation(_id, _uniprot_id, _pos, _prev, _mttd)

    def get_old_peptide(self, start_pos, k, api):
        start_pos = start_pos - 1 # coverting to 0-based indexing
        seq = api.get_seq_from_uniprot_id(self.uniprot_id)


        pep = ""
        counter = 0
        while(counter != k):
            if(start_pos < 0):
                pep = pep + "-"
            elif(start_pos >= len(seq)):
                pep = pep + "-"
            else:
                pep = pep + seq[start_pos]

            start_pos = start_pos+1
            counter = counter + 1
        
        return pep
    
    '''Returns 0-based location'''
    def get_mod_loc(self, start_pos):
        return self.pos - start_pos 

    def get_new_peptide(self, start_pos, k, api):
        old_pep = self.get_old_peptide(start_pos, k, api)
        mod_loc = self.get_mod_loc(start_pos)

        new_pep = ""
        if(mod_loc != 0):
            new_pep = new_pep + old_pep[ : mod_loc]
        new_pep = new_pep + self.mttd 
        if(mod_loc != k - 1):
            new_pep = new_pep + old_pep[mod_loc + 1 : ]
        return new_pep
    
    '''Looking for nearby S/T'''
    def find_interesting_peptides_start_locs(self, api, peptide_length):
        uniprot_id, pos, prev, mttd = self.uniprot_id, self.pos, self.prev, self.mttd

        seq = api.get_seq_from_uniprot_id(uniprot_id)
        peptide_info = []

        if pos - 1 < 0 or pos - 1 >= len(seq):
            return []

        if(seq[pos - 1] != prev):
            #raise AssertionError("Information mismatch between COSMIC and Uniprot")
            return []
        
        # This can be negative
        # This accounts for the peptides that needs padding
        # Also, the 11 in the next call should be explained
        # I am trying to compare phosformer_st with phosformer
        # phosformer works with 11 mers but phosformer_st needs 15
        # So while getting the peptide, I cut a part of length 15
        # but only counted the mutations interesting if phosformer
        # also considered that interesting. 
        # Hence hardcoded 11 instaed of peptide_length
        # If you look at the other calls when I got the peptide,
        # you will see that I used 15
        leftMost_pos = pos - 11 + 1 # 1-based indexing      
        
        for L in range(leftMost_pos, pos + 1):
            #R = L + peptide_length - 1
            #old_seq = seq[L : R + 1]
            #upd_idx = pos - L
            #new_seq = old_seq[0:upd_idx-1] + mttd + old_seq[upd_idx: len(old_seq)]
            mid_pos = L + int(peptide_length/2) - 1
            if(mid_pos <  0 or mid_pos >= len(seq) or seq[mid_pos] not in ["Y"]):
                continue
            
            peptide_info.append(L)

        return peptide_info