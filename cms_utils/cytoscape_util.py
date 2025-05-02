import networkx as nx
import csv

class cyto_graph:
    def __init__(self):
        # Initialize an empty graph
        self.graph = nx.Graph()

    def add_edge(self, node1, node2, weight=1.0, desc =""):
        """Add an edge between two nodes with a specified weight and edge color."""
        self.graph.add_edge(node1, node2, weight=weight, desc=desc)
        #print(f"Edge added between '{node1}' and '{node2}' with weight {weight} and color {edge_color}.")

    def save_to_csv(self, filename="graph.csv"):
        """Save the graph edges to a CSV file in the format: source_node, destination_node, weight, edge_color."""
        with open(filename, mode='w', newline='') as file:
            writer = csv.writer(file)
            writer.writerow(["source_node", "destination_node", "weight", "desc"])  # Header
            for u, v, data in self.graph.edges(data=True):
                weight = data['weight']
                desc = data.get('desc', '')  # Default to 'black' if no color specified
                writer.writerow([u, v, weight, desc])
        print(f"Graph saved to {filename}.")

# Example usage:
if __name__ == "__main__":
    # Create an instance of cyto_graph
    cyto_graph = cyto_graph()

    # Add edges
    cyto_graph.add_edge("Node1", "Node2", weight=1.0, desc="red")
    cyto_graph.add_edge("Node2", "Node3", weight=2.5, desc="blue")
    cyto_graph.add_edge("Node3", "Node4", weight=0.8, desc="green")
    cyto_graph.add_edge("Node1", "Node4", weight=1.2, desc="purple")

    # Save the graph to a CSV file
    cyto_graph.save_to_csv("graph.csv")
