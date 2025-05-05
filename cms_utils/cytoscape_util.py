import networkx as nx
import csv

class cyto_graph:
    def __init__(self):
        # Initialize an empty graph
        self.graph = nx.MultiGraph()

    def add_edge(self, node1, node2, weight_old=1.0, weight_new = 1.0, desc =""):
        self.graph.add_edge(node1, node2, weight_old=weight_old, weight_new=weight_new, desc=desc)

    def save_to_csv(self, filename="graph.csv"):
        """Save the graph edges to a CSV file in the format: source_node, destination_node, weight, edge_color."""
        with open(filename, mode='w', newline='') as file:
            writer = csv.writer(file)
            writer.writerow(["Kinase_Name", "Gene_Name", "Before_Confidence", "After_Confidence", "Peptides"])  # Header
            for u, v, data in self.graph.edges(data=True):
                weight_old = data['weight_old']
                weight_new = data['weight_new']
                desc = data.get('desc', '')  # Default to 'black' if no color specified
                writer.writerow([u, v, weight_old, weight_new, desc])
        print(f"Graph saved to {filename}.")