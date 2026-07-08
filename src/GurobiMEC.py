import os
import time
from datetime import datetime
import networkx as nx
import pandas as pd
from CCInstance import CCInstance
from CCInstanceReader import CCInstanceReader
import gurobipy as gp
from gurobipy import GRB, LinExpr, quicksum
import argparse
from itertools import combinations

from ColorfulPath import ColorfulPathMIP

class MECRepresentativeFormulation:

    def __init__(
            self,
            instance: CCInstance,
            timelimit: int,
            memlimit: int,
            preprocessing=False,
            verbose=True
    ):
        self.date_time = datetime.now().strftime("%Ym%md%dh%Hm%M")
        self.instance = instance
        self.timelimit = timelimit
        self.memlimit = memlimit
        self.preprocessing = preprocessing
        self.preprocessing_time = 0

        self.P_num_times = 0
        self.P_sum_runtimes = 0
        self.P_avg_runtime = 0
        self.P_max_runtime = 0

        self.verbose = verbose

    def compute_representable_sets_v2(self):
        self.representable_matrix = {u:
            {
                v: True if u == v
                else False if u > v or self.instance.graph.nodes[u]['color'] == self.instance.graph.nodes[v]['color']
                else True if not self.preprocessing
                else None
                for v in self.instance.graph.nodes
            }
            for u in self.instance.graph.nodes
        }

        if self.preprocessing:
            p_time = time.time()
            self.all_sh_paths = {
                node: nx.single_source_shortest_path(
                    nx.subgraph(self.instance.graph, [node] + [n for n in self.instance.graph
                                                      if self.instance.graph.nodes[n]['color'] != self.instance.graph.nodes[node]['color']
                                                               and n > node]),
                    source=node,
                    cutoff=len(self.instance.colors) - 1
                )
                for node in self.instance.graph.nodes
            }

            for u in self.representable_matrix:
                for w in set(self.instance.graph.nodes).difference(set([v for v in self.all_sh_paths[u]])):
                    if u <= w and self.representable_matrix[u][w] is None:
                        self.representable_matrix[u][w] = False
                unknown_targets = [v for v in self.representable_matrix[u] if self.representable_matrix[u][v] is None]
                sorted_unknown_targets = sorted(unknown_targets, key=lambda x: len(self.all_sh_paths[u][x]), reverse=True)
                for v in sorted_unknown_targets:
                    if self.representable_matrix[u][v] is not None:
                        continue
                    colors_in_this_path = set([self.instance.graph.nodes[w]['color'] for w in self.all_sh_paths[u][v]])
                    if len(colors_in_this_path) == len(self.all_sh_paths[u][v]):
                        for w1, w2 in list(combinations(self.all_sh_paths[u][v], 2)):
                            self.representable_matrix[min(w1, w2)][max(w1, w2)] = True

            for u in self.instance.graph.nodes:
                existing_MIP = False
                unknown_targets = [v for v in self.representable_matrix[u] if self.representable_matrix[u][v] is None]
                sorted_unknown_targets = sorted(unknown_targets, key=lambda x: len(self.all_sh_paths[u][x]), reverse=True)
                for v in sorted_unknown_targets:
                    if self.representable_matrix[u][v] is not None:
                        continue
                    if not existing_MIP:
                        instance_Vu = CCInstance(graph=nx.subgraph(
                            self.instance.graph, [u] + [n for n in self.instance.graph
                                                           if self.instance.graph.nodes[n]['color'] !=
                                                           self.instance.graph.nodes[u]['color']
                                                           and n > u]),
                            name=instance.instance_name+f"-{u}")
                        colpathMIP = ColorfulPathMIP(
                            instance=instance_Vu,
                            timelimit=-1,
                            memlimit=self.memlimit,
                            source=u,
                            target=v
                        )
                        colpathMIP.build()
                        existing_MIP = True
                    else:
                        colpathMIP.update(u, v)
                    colpathMIPres = colpathMIP.solve()

                    self.P_num_times += 1
                    self.P_sum_runtimes += colpathMIPres.get('Runtime')
                    self.P_avg_runtime = self.P_sum_runtimes/self.P_num_times
                    if colpathMIPres.get('Runtime') > self.P_max_runtime:
                        self.P_max_runtime = colpathMIPres.get('Runtime')

                    if colpathMIPres.get('Status') == 3:
                        self.representable_matrix[u][v] = False
                        continue
                    elif colpathMIPres.get('Status') in [2, 9]:
                        col_path = colpathMIPres.get('PathNodes')
                        for w1, w2 in list(combinations(col_path, 2)):
                            self.representable_matrix[min(w1, w2)][max(w1, w2)] = True

            self.preprocessing_time += time.time() - p_time

        self.representable_by = dict()
        self.can_represent = dict()
        for u in self.instance.graph.nodes:
            self.representable_by[u] = []
            self.can_represent[u] = []
        for u in self.representable_matrix:
            for v in self.representable_matrix[u]:
                if self.representable_matrix[u][v]:
                    self.representable_by[u].append(v)
                    self.can_represent[v].append(u)

    def build(self):
        try:
            self.modelID = "GurobiMEC-RF"
            if self.preprocessing:
                self.modelID = self.modelID + "-PP"

            if not os.path.exists(f"./logs/{self.modelID}"):
                os.makedirs(f"./logs/{self.modelID}")
            self.logid = f"./logs/{self.modelID}/{self.modelID}-{self.date_time}-{self.instance.instance_name}"
            e = gp.Env(f"{self.logid}.log", params={'MemLimit': self.memlimit})
            self.grb = gp.Model(env=e)

            self.compute_representable_sets_v2()

            z_pairs = [(u, v) for u in self.instance.graph.nodes for v in self.representable_by[u]]
            self.z = self.grb.addVars(
                [(u, v) for (u, v) in z_pairs],
                lb=[0.0 for _ in z_pairs],
                ub=[1.0 for _ in z_pairs],
                vtype=GRB.BINARY,
                name=["z({},{})".format(u, v) for (u, v) in z_pairs]
            )

            f_tuples = []
            for u in self.instance.graph.nodes:
                for (v, w) in self.instance.graph.edges:
                    if v in self.representable_by[u] and w in self.representable_by[u]:
                        if u == v:
                            f_tuples.extend([(u, v, w)])
                        elif u == w:
                            f_tuples.extend([(u, w, v)])
                        else:
                            f_tuples.extend([(u, v, w), (u, w, v)])

            self.f = self.grb.addVars(
                [(u, v, w) for (u, v, w) in f_tuples],
                lb=[0.0 for _ in f_tuples],
                ub=[len(self.representable_by[u]) for (u, _, _) in f_tuples],
                vtype=GRB.CONTINUOUS,
                name=["f({},{},{})".format(u, v, w) for (u, v, w) in f_tuples]
            )

            x_pairs = [(v, w) for v in self.instance.graph.nodes for w in self.instance.graph.nodes if v < w]
            self.x = self.grb.addVars(
                [(v, w) for (v, w) in x_pairs],
                lb=[0.0 for _ in x_pairs],
                ub=[1.0 for _ in x_pairs],
                vtype=GRB.BINARY,
                name=["x({},{})".format(v, w) for (v, w) in x_pairs]
            )

            self.grb._G = self.instance.graph
            self.grb._x = self.x
            self.grb._f = self.f
            self.grb._z = self.z

            obj = LinExpr()
            for (v,w) in x_pairs:
                obj += self.x[(v, w)]
            self.grb.setObjective(obj, GRB.MAXIMIZE)

            self.grb.addConstrs(
                (
                    quicksum(self.z[(u, v)] for u in self.can_represent[v]) == 1
                    for v in self.instance.graph.nodes
                ),
                name="zConstr1" 
            )

            self.grb.addConstrs(
                (
                    quicksum(self.z[(u, v)] for v in self.representable_by[u] if self.instance.graph.nodes[v]["color"] == c) <= self.z[(u, u)]
                    for u in self.instance.graph.nodes for c in self.instance.color_idx
                ),
                name="zConstr2"
            )

            self.grb.addConstrs(
                (
                    quicksum(self.f[(u,u,v)] for v in self.instance.graph[u] if v in self.representable_by[u]) ==
                    quicksum(self.z[(u, v)] for v in self.representable_by[u] if v!= u)
                    for u in self.instance.graph.nodes
                ),
                name="fConstr1"
            )

            self.grb.addConstrs(
                (
                    quicksum(self.f[(u,w,v)] for w in self.instance.graph[v]
                             if v in self.representable_by[u] and w in self.representable_by[u])
                    - self.z[(u, v)] ==
                    quicksum(self.f[(u,v,w)] for w in self.instance.graph[v]
                             if w!=u and v in self.representable_by[u] and w in self.representable_by[u])
                    for u in self.instance.graph.nodes 
                    for v in self.representable_by[u] if v!=u
                ),
                name="fConstr2"
            )

            self.grb.addConstrs(
                (
                    quicksum(self.f[(u,w,v)] for w in self.instance.graph[v]
                             if v in self.representable_by[u] and w in self.representable_by[u])
                    <= (len(self.representable_by[u])-1)*self.z[(u, v)]
                    for u in self.instance.graph.nodes 
                    for v in self.representable_by[u] if v!=u
                ),
                name="fConstr3"
            )

            self.grb.addConstrs(
                (
                    self.x[min(v, w), max(v, w)] <= 1 + self.z[(u, v)] - self.z[(u, w)]
                    for u in self.instance.graph.nodes
                    for v in self.representable_by[u]
                    for w in self.representable_by[u]
                    if u <= v and v < w
                ),
                name="xConstr1"
            )

            self.grb.addConstrs(
                (
                    self.x[min(v, w), max(v, w)] <= 1 + self.z[(u, w)] - self.z[(u, v)]
                    for u in self.instance.graph.nodes
                    for v in self.representable_by[u]
                    for w in self.representable_by[u]
                    if u <= v and v < w
                ),
                name="xConstr2"
            )

            self.grb.addConstrs(
                (
                    self.x[min(v, w), max(v, w)] <= 1 - self.z[(u, v)]
                    for u in self.instance.graph.nodes
                    for v in self.representable_by[u]
                    for w in self.instance.graph.nodes
                    if w not in self.representable_by[u] and u <= v and v < w
                ),
                name="yConstr3"
            )

            self.grb.addConstrs(
                (
                    self.x[min(v, w), max(v, w)] <= 1 - self.z[(u, w)]
                    for u in self.instance.graph.nodes
                    for v in self.instance.graph.nodes
                    for w in self.representable_by[u]
                    if v not in self.representable_by[u] and u <= v and v < w
                ),
                name="yConstr4"
            )
            return "OK"

        except gp.GurobiError as e:
            print('Error code ' + str(e.errno) + ': ' + str(e))
            return str(e.errno)

        except AttributeError as ae:
            print('Encountered an attribute error' + str(ae.errno) + ': ' + str(ae))
            return str(ae.errno)

    def solve(self):
        try:
            self.grb.setParam('TimeLimit', self.timelimit)
            self.grb.setParam('Threads', 1)

            self.grb.optimize()

            nSolutions = self.grb.SolCount
            if nSolutions > 0:
                if self.verbose:
                    print('Optimal value:  %f' % self.grb.ObjVal)

            return {
                'Instance': self.instance.instance_name,
                'Status': self.grb.status,
                'Obj': self.grb.ObjVal,
                'Runtime': self.grb.runtime,
                'NodeCount': self.grb.NodeCount,
                'OpenNodeCount': self.grb.OpenNodeCount,
                'ObjBound': self.grb.ObjBound,
                'MIPGap': self.grb.MIPGap,
                'ZPairs': len(self.z),
                'PreprocessTime': self.preprocessing_time
            }
        except gp.GurobiError as e:
            print('Error code ' + str(e.errno) + ': ' + str(e))
            return 'Error code ' + str(e.errno) + ': ' + str(e) + '(Status {})'.format(self.grb.status)
        except AttributeError as er:
            print('Encountered an attribute error', er)
            print("Status", self.grb.status)
            return 'Encountered an attribute error' + str(er)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Process command-line parameters")

    parser.add_argument('--instance_path', type=str, required=True, help='Instance file path')
    parser.add_argument('--time_limit', type=int, default=3600, help='Time limit in seconds')
    parser.add_argument('--mem_limit', type=int, default=10, help='Memory limit in GB')
    parser.add_argument('--preprocessing', type=bool, default=False, help='Enable preprocessing')

    args = parser.parse_args()

    instance_path = args.instance_path
    time_limit = args.time_limit
    mem_limit = args.mem_limit
    preprocessing = args.preprocessing

    print(f'Running MEC formulation on instance {instance_path}')
    print(f'Time limit: {time_limit}')
    print(f'Memory limit: {mem_limit}')
    print(f"Preprocessing: {preprocessing}")

    instanceG, _ = CCInstanceReader().read_instance(filepath=instance_path)
    instance = CCInstance(graph=instanceG, name=instance_path.split("/")[-1])
    lf = MECRepresentativeFormulation(
        instance=instance,
        timelimit=time_limit,
        memlimit=mem_limit,
        preprocessing=preprocessing
    )
    buildoutcome = lf.build()

    day = datetime.now().strftime("%Ym%md%d")
    out_path = f'./results/{day}-{lf.modelID}.csv'
    expected_headers = ['formulation', 'instance_path', 'time_limit', 'mem_limit',
                        'status', 'LB', 'UB', 'runtime', 'nodes', 'z_pairs', 'preprocessing_time',
                        'P_num_times', 'P_sum_runtimes', 'P_avg_runtime', 'P_max_runtime']

    if os.path.exists(out_path):
        existing_df = pd.read_csv(out_path)
        existing_headers = existing_df.columns.tolist()

        if existing_headers == expected_headers:
            mode = 'a'
            header = False
        else:
            mode = 'w'
            header = True
    else:
        if not os.path.exists("./results"):
            os.makedirs("./results")
        mode = 'w'
        header = True

    res_dataframe = pd.DataFrame(columns=expected_headers)

    if buildoutcome == "OK":
        res = lf.solve()
        if isinstance(res, dict):
            for key in res:
                print(f"{key}: {res[key]}")

            this_row = [lf.modelID, args.instance_path, args.time_limit, args.mem_limit,
                        res.get('Status'), res.get('Obj'), res.get('ObjBound'),
                        res.get('Runtime'), res.get('NodeCount'),
                        len(lf.z), res.get('PreprocessTime'), lf.P_num_times,
                        lf.P_sum_runtimes, lf.P_avg_runtime, lf.P_max_runtime]
        else:
            this_row = [lf.modelID, args.instance_path, args.time_limit, args.mem_limit,
                        str(res), -1, -1, -1, -1, -1, -1, -1, -1, -1, -1]
    else:
        this_row = [lf.modelID, args.instance_path, args.time_limit, args.mem_limit,
                    buildoutcome, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1]

    res_dataframe.loc[0] = this_row
    res_dataframe.to_csv(out_path, mode=mode, header=header, index=False)