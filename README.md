# Representative formulations for the colorful components problems

This repository contains the complete computational results obtained by testing the formulations proposed in the paper *“Representative Formulations for the Colorful Components Problems”* by C. Sorgente, M. Cerulli, C. Archetti, and D. Delle Donne.

The paper studies representative formulations for three variants of the colorful components problems, namely MEC, MCC, and MOP. The computational experiments are performed on two sets of instances.

The first dataset consists of 409 BHK benchmark instances, originally generated from multiple alignment instances of the BAliBASE 3.0 benchmark. These instances contain up to 210 nodes, 248 edges, and 9 colors. They are used to compare the proposed formulations and preprocessing strategy, and to identify the best-performing configuration.

The second dataset consists of 50 graphs taken from the DIMACS coloring challenge and colored using the heuristic described in the paper. These instances are substantially larger and denser, with up to 377 nodes, 27897 edges, and 96 colors. They are used to assess the scalability of the best-performing method on larger colored graphs.

The repository reports the results for the following configurations:

* **RC**: representative formulation with connectivity constraints.
* **RC+**: RC enhanced with the warm-start procedures and upper bounds used in the literature.
* **RCP+**: RC+ combined with the preprocessing procedure that filters the set of representable nodes.
* **RF**: representative formulation in which connectivity is enforced through flow variables and constraints.
* **RFP**: RF combined with the preprocessing procedure that filters the set of representable nodes.

