from main import  inspect_change_in_substrate_specificity
import pickle
from cms_utils.cytoscape_util import cyto_graph     #Importing the class
from cms_utils import uniprot_utils
import multiprocessing
import matplotlib as plt

data_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/data/cmc_export.tsv'
#data_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/data/sample.tsv'

cyto_output_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/results/cytoscape'

# Show logo
polygon =[(-0.04480519480519507, 0.6058441558441559),(0.12402597402597382, 0.6285714285714286),(0.12402597402597382, 0.6285714285714286),(0.25064935064935046, 0.8850649350649351),(-0.0642857142857145, 0.8883116883116884)]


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


if __name__ == "__main__":
    plt.rcParams['font.family'] = 'DejaVu Sans'

    api = uniprot_utils.UniProtAPI(multiprocessing.Lock())    
    kin_name = "SRC" 

    graph, substrate_old, prediction_old, substrate_new, prediction_new , uniprot_ids = inspect_change_in_substrate_specificity(kin_name, data_path, "NO_CRITERIA")
    g_old, g_new, g_change = cyto_graph(), cyto_graph(), cyto_graph()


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
                g_change.add_edge("SRC", gene_name, y,  old_sub + ">" + new_sub)
                hit = hit + 1
    
    print(f"Found {hit} relations")
    g_change.save_to_csv(f"{cyto_output_path}/SRC_Change.csv")


    