import os
from datetime import datetime
import gurobipy as gp
from gurobipy import GRB, LinExpr, quicksum
from CCInstance import CCInstance


class ColorfulPathMIP:

    def __init__(
            self,
            instance: CCInstance,
            source: int,
            target: int,
            timelimit: int,
            memlimit: int,
            verbose=False
    ):
        self.date_time = datetime.now().strftime("%Ym%md%dh%Hm%M")
        self.instance = instance
        self.source = source
        self.target = target
        self.timelimit = timelimit
        self.memlimit = memlimit
        self.verbose = verbose

    def build(self):
        try:
            if not os.path.exists("./logs/COLPATH"):
                os.makedirs("./logs/COLPATH")
            e = gp.Env(f"logs/COLPATH/COLPATH-{self.date_time}-{self.instance.instance_name}.log",
                       params={'MemLimit': 10, 'LogToConsole': 0, 'MIPFocus': 1})
            self.grb = gp.Model(env=e)

            self.x = self.grb.addVars(
                [(min(i,j), max(i,j)) for (i, j) in self.instance.graph.edges],
                lb=[0.0 for _ in self.instance.graph.edges],
                ub=[1.0 if self.instance.graph.nodes[i]["color"] != self.instance.graph.nodes[j]["color"]
                            else 0.0 for (i, j) in self.instance.graph.edges],
                vtype=GRB.BINARY,
                name=["x({},{})".format(min(i,j), max(i,j)) for (i, j) in self.instance.graph.edges]
            )

            self.y = self.grb.addVars(
                [v for v in self.instance.graph.nodes if v != self.source and v != self.target],
                lb=[0.0 for v in self.instance.graph.nodes if v != self.source and v != self.target],
                ub=[1.0 if (self.instance.graph.nodes[v]['color'] != self.instance.graph.nodes[self.source]['color'] and
                           self.instance.graph.nodes[v]['color'] != self.instance.graph.nodes[self.target]['color'] and
                            v >= self.source) else 0.0
                    for v in self.instance.graph.nodes if v != self.source and v != self.target],
                vtype=GRB.BINARY,
                name=["y({})".format(v) for v in self.instance.graph.nodes if v != self.source and v != self.target]
            )

            obj = LinExpr()
            self.grb.setObjective(obj, GRB.MINIMIZE)

            self.colorconstrs = self.grb.addConstrs(
                (
                    quicksum(self.y[v] for v in self.instance.graph.nodes
                        if self.instance.graph.nodes[v]["color"] == c and v != self.source and v != self.target) <= 1
                    for c in self.instance.color_idx
                ),
                name="color"
            )

            self.sourceconstr = self.grb.addConstr(
                quicksum(self.x[(i, j)] for (i, j) in [
                    (min(ii, jj), max(ii, jj)) for (ii, jj) in self.instance.graph.edges
                    if ii == self.source or jj == self.source
                ]) == 1,
                name="source"
            )

            self.targetconstr = self.grb.addConstr(
                quicksum(self.x[(i, j)] for (i, j) in [
                    (min(ii, jj), max(ii, jj)) for (ii, jj) in self.instance.graph.edges
                    if ii == self.target or jj == self.target
                ]) == 1,
                name="target"
            )

            self.othersconstrs = self.grb.addConstrs(
                (
                    quicksum(self.x[(i, j)] for (i, j) in [
                        (min(ii, jj), max(ii, jj)) for (ii, jj) in self.instance.graph.edges
                        if ii == v or jj == v
                    ]) == 2 * self.y[v]
                    for v in self.instance.graph.nodes if v != self.source and v != self.target
                ),
                name="others"
            )

        except gp.GurobiError as e:
            print('Error code ' + str(e.errno) + ': ' + str(e))
        except AttributeError as ae:
            print('Encountered an attribute error' + str(ae.errno) + ': ' + str(ae))

    def update(self, n_source, n_target):
        o_source = self.source
        o_target = self.target
        self.source = n_source
        self.target = n_target

        if self.source in self.y:
            self.grb.remove(self.y[self.source])
            del self.y[self.source]
        if self.target in self.y:
            self.grb.remove(self.y[self.target])
            del self.y[self.target]
        if o_source not in self.y:
            self.y[o_source] = self.grb.addVar(
                lb=0.0,
                ub=1.0 if (self.instance.graph.nodes[o_source]['color'] != self.instance.graph.nodes[self.source]['color'] and
                      self.instance.graph.nodes[o_source]['color'] != self.instance.graph.nodes[self.target]['color']) else 0.0,
                obj=0,
                vtype=GRB.BINARY,
                name="y({})".format(o_source)
            )
        if o_target not in self.y:
            self.y[o_target] = self.grb.addVar(
                lb=0.0,
                ub=1.0 if (self.instance.graph.nodes[o_target]['color'] != self.instance.graph.nodes[self.source]['color'] and
                      self.instance.graph.nodes[o_target]['color'] != self.instance.graph.nodes[self.target]['color']) else 0.0,
                obj=0,
                vtype=GRB.BINARY,
                name="y({})".format(o_target)
            )

        for v in self.instance.graph.nodes:
            if v != self.source and v != self.target:
                if v >= self.source and self.instance.graph.nodes[v]['color'] != self.instance.graph.nodes[self.source]['color'] and\
                      self.instance.graph.nodes[v]['color'] != self.instance.graph.nodes[self.target]['color']:
                    self.y[v].UB = 1.0
                else:
                    self.y[v].UB = 0.0

        self.grb.chgCoeff(self.colorconstrs[self.instance.graph.nodes[o_source]["color"]], self.y[o_source], 1)
        self.grb.chgCoeff(self.colorconstrs[self.instance.graph.nodes[o_target]["color"]], self.y[o_target], 1)

        for v in self.instance.graph[o_source]:
            self.grb.chgCoeff(self.sourceconstr, self.x[(min(o_source, v), max(o_source, v))], 0.0)
        for v in self.instance.graph[self.source]:
            self.grb.chgCoeff(self.sourceconstr, self.x[(min(self.source, v), max(self.source, v))], 1.0)

        for v in self.instance.graph[o_target]:
            self.grb.chgCoeff(self.targetconstr, self.x[(min(o_target, v), max(o_target, v))], 0.0)
        for v in self.instance.graph[self.target]:
            self.grb.chgCoeff(self.targetconstr, self.x[(min(self.target, v), max(self.target, v))], 1.0)

        self.othersconstrs[o_source] = self.grb.addConstr(
            quicksum(self.x[(i, j)] for (i, j) in [
                (min(ii, jj), max(ii, jj)) for (ii, jj) in self.instance.graph.edges
                if ii == o_source or jj == o_source
            ]) == 2 * self.y[o_source],
            name=f"source[{o_source}]"
        )
        self.othersconstrs[o_target] = self.grb.addConstr(
            quicksum(self.x[(i, j)] for (i, j) in [
                (min(ii, jj), max(ii, jj)) for (ii, jj) in self.instance.graph.edges
                if ii == o_target or jj == o_target
            ]) == 2 * self.y[o_target],
            name=f"source[{o_target}]"
        )
        self.grb.remove(self.othersconstrs[self.source])
        self.grb.remove(self.othersconstrs[self.target])
        del self.othersconstrs[self.source]
        del self.othersconstrs[self.target]
        self.grb.update()

    def solve(self):
        try:
            if self.timelimit > 0:
                self.grb.setParam('TimeLimit', self.timelimit)
            self.grb.setParam('Threads', 1)

            self.grb.optimize()

            nSolutions = self.grb.SolCount
            if nSolutions > 0:
                pnodes = [self.source, self.target]
                for v in self.y:
                    if self.y[v].X > 0.5:
                        pnodes.append(v)

                return {
                    'Instance': self.instance.instance_name,
                    'Status': self.grb.status,
                    'Obj': self.grb.ObjVal,
                    'Runtime': self.grb.runtime,
                    'NodeCount': self.grb.NodeCount,
                    'OpenNodeCount': self.grb.OpenNodeCount,
                    'ObjBound': self.grb.ObjBound,
                    'MIPGap': self.grb.MIPGap,
                    'PathNodes': pnodes
                }
            return {
                'Instance': self.instance.instance_name,
                'Runtime': self.grb.runtime,
                'Status': self.grb.status
            }
        except gp.GurobiError as e:
            print('Error code ' + str(e.errno) + ': ' + str(e))
            return 'Error code ' + str(e.errno) + ': ' + str(e) + '(Status {})'.format(self.grb.status)
        except AttributeError as er:
            print('Encountered an attribute error', er)
            print("Status", self.grb.status)
            return 'Encountered an attribute error' + str(er)