import networkx as nx


class CCInstance:

    def __init__(
            self,
            name: str,
            graph: nx.Graph,
    ):
        self.instance_name = name
        self.graph = graph
        self.colors = set()
        for vertex in self.graph.nodes:
            self.colors.add(self.graph.nodes[vertex]["color"])
        self.idx_color = {idx: color for idx, color in enumerate(self.colors)}
        self.color_idx = {self.idx_color[idx]: idx for idx in self.idx_color}
        for vertex in self.graph.nodes:
            self.graph.nodes[vertex]["coloridx"] = self.color_idx[self.graph.nodes[vertex]["color"]]