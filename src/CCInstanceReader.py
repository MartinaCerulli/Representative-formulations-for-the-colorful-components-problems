import networkx as nx

class CCInstanceReader:

    def __init__(self):
        pass

    def read_instance(self, filepath: str):
        with open(filepath, 'r') as file:
            instancegraph = nx.Graph()
            nodes_colors = {}
            edges = []
            for line in file:
                line = line.strip()
                if line.startswith('v'):
                    _, label, nodecolor = line.split()
                    label = int(label)
                    nodecolor = int(nodecolor)
                    nodes_colors[label] = nodecolor
                    instancegraph.add_node(label, color=nodecolor)
                elif line.startswith('e'):
                    _, node1, node2 = line.split()
                    node1 = int(node1)
                    node2 = int(node2)
                    edges.append((node1, node2))
                    instancegraph.add_edge(node1, node2)
            num_colors = len({nodes_colors[node] for node in nodes_colors})
            return instancegraph, num_colors