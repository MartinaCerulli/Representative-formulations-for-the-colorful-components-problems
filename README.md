# Representative flow-based formulations for the colorful components problems

This repository contains the source code, the instances and the complete computational results obtained by testing the formulations proposed in the paper *“Representative flow-based formulations for the colorful components problems”* by C. Sorgente, M. Cerulli, C. Archetti, and D. Delle Donne.

The paper studies representative formulations for three variants of the colorful components problems, namely MEC, MCC, and MOP. The computational experiments are performed on two sets of instances.

The first dataset consists of 409 BHK benchmark instances, originally generated from multiple alignment instances of the BAliBASE 3.0 benchmark. These instances contain up to 210 nodes, 248 edges, and 9 colors. They are used to compare the proposed formulations and preprocessing strategy, and to identify the best-performing configuration.

The second dataset consists of 50 graphs taken from the DIMACS coloring challenge and colored using the heuristic described in the paper. These instances are substantially larger and denser, with up to 377 nodes, 27897 edges, and 96 colors. They are used to assess the scalability of the best-performing method on larger colored graphs.

The [src](https://github.com/MartinaCerulli/Representative-formulations-for-the-colorful-components-problems/tree/main/src) folder contains the source code of the representative formulations presented in the paper, the [instances/BHK](https://github.com/MartinaCerulli/Representative-formulations-for-the-colorful-components-problems/tree/main/instances/BHK) and [instances/DIMACS](https://github.com/MartinaCerulli/Representative-formulations-for-the-colorful-components-problems/tree/main/instances/DIMACS) folders contain the instances belonging to the above mentioned datasets, while the [results](https://github.com/MartinaCerulli/Representative-formulations-for-the-colorful-components-problems/tree/main/results) folder contain detailed result files for each of the following configurations:
* **RC**: representative formulation with connectivity constraints.
* **RC+**: RC enhanced with the warm-start procedures and upper bounds used in the literature.
* **RCP+**: RC+ combined with the preprocessing procedure that filters the set of representable nodes.
* **RF**: representative formulation in which connectivity is enforced through flow variables and constraints.
* **RFP**: RF combined with the preprocessing procedure that filters the set of representable nodes.

