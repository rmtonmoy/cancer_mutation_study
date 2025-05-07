from main import  inspect_change_in_substrate_specificity_tyrosine
from main import  inspect_change_in_substrate_specificity_ser_thr
import pickle
from cms_utils.cytoscape_util import cyto_graph     #Importing the class
from cms_utils import uniprot_utils
import multiprocessing
import matplotlib as plt
from cms_utils import well_studied_kinase_utils
from tqdm import tqdm
import hashlib
import os
import json

data_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/data/cmc_export.tsv'
#data_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/data/sample.tsv'

kin_gene_pair_output_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/results/gene_analysis/csvs'

# Show logo
# Show logo
#northwest_rect
#polygon = [(0,0.6), (0.3, 0.6), (0.3, 1), (0, 1)]

#northwest_tri
polygon = [(0,0.5), (0.5, 1), (0, 1)]

#southeast_rect
#polygon = [(0.6, 0), (0.6, 0.3), (1, 0.3), (1, 0)]

#southeast_tri
#polygon = [(0.5,0), (1, 0.5), (1, 0)]


def inside(point, polygon):
    """
    Determines if a point is inside a polygon using the Ray Casting algorithm.
    Corrects for cases where the ray intersects a polygon vertex.

    Parameters:
    - point: Tuple (x, y) representing the point.
    - polygon: List of tuples [(x1, y1), (x2, y2), ..., (xn, yn)] defining the polygon.

    Returns:
    - True if the point is inside the polygon, False otherwise.
    """
    x, y = point
    n = len(polygon)
    inside = False

    for i in range(n):
        x1, y1 = polygon[i]
        x2, y2 = polygon[(i + 1) % n]  # Next vertex (loops back to first vertex at the end)

        # Ensure y1 is always the lower y-value to avoid counting a vertex twice
        if y1 > y2:
            x1, y1, x2, y2 = x2, y2, x1, y1

        # Check if the point's y-coordinate is within the edge's y-range
        if y1 <= y < y2:  # Strictly less than y2 to avoid vertex double counting
            # Compute intersection x-coordinate
            intersect_x = x1 + (y - y1) * (x2 - x1) / (y2 - y1)

            if x < intersect_x:  # Point is to the left of the intersection
                inside = not inside  # Toggle inside status

    return inside

def is_phosformer_output_ready(uni_id):
    def hash_string(s, algorithm='sha256'):
        hash_object = hashlib.new(algorithm)
        hash_object.update(s.encode())
        return hash_object.hexdigest()
        
    dir_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/cms_utils/temp_cache/phosformer_st_outputs'
    api = uniprot_utils.UniProtAPI(multiprocessing.Lock())    

    kin_seq = api.get_domain_seq(uni_id)[0]
    file_name = f"{hash_string(kin_seq)}.json"
    file_path = os.path.join(dir_path, file_name)
    
    if os.path.isfile(file_path):
        with open(file_path, 'r') as f:
            try:
                data = json.load(f)
                if isinstance(data, dict) and len(data) >= 10000:
                    return True
            except json.JSONDecodeError:
                pass  # Handle malformed JSON gracefully
    return False


if __name__ == "__main__":
    plt.rcParams['font.family'] = 'DejaVu Sans'
    api = uniprot_utils.UniProtAPI(multiprocessing.Lock())    
    criteria = "Ovarian_Cancer"

    # Only working with the 1st domain as of now [as per the curated .ha file]
    for kin_id in tqdm(well_studied_kinase_utils.get_well_studied_human_st_kinase_ids()): 
        if is_phosformer_output_ready(kin_id) == False:
            continue
        
        graph, substrate_old, prediction_old, substrate_new, prediction_new , uniprot_ids = inspect_change_in_substrate_specificity_ser_thr(kin_id, data_path, criteria)
        g_change = cyto_graph()


        in_poly_uni_ids = []
        for index in range(0, len(substrate_old)):
            (x,y) = (prediction_old[index], prediction_new[index])
            
            if inside((x,y), polygon):
                uni_id = uniprot_ids[index]
                in_poly_uni_ids.append(uni_id)

        # Get gene names
        gene_name_generator = api.get_gene_names_from_uniprot_id(list(set(in_poly_uni_ids)))
        

        hit = 0
        for index in range(0, len(substrate_old)):
            (x,y) = (prediction_old[index], prediction_new[index])

            # To unify substrates
            protein = uniprot_ids[index]
            
            old_sub = substrate_old[index]
            new_sub = substrate_new[index]
            
            if inside((x,y), polygon):
                gene_name = "Invalid"
                if protein in gene_name_generator.keys():
                    gene_name = gene_name_generator[protein]

                if gene_name == "Invalid":
                    print("ALAS")
                else:
                    g_change.add_edge(uni_id, gene_name, x, y,  old_sub + ">" + new_sub)
                    hit = hit + 1
        
        kin_name = well_studied_kinase_utils.get_formal_name(kin_id)        
        print(f"Found {hit} relations for Kinase: {kin_name}")
        g_change.save_to_csv(f"{kin_gene_pair_output_path}/{criteria}/{kin_name}|1_nw.csv")


        