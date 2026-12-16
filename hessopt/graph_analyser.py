#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Mar 23 16:41:48 2020

@author: michal
"""
import networkx as nx
from copy import deepcopy


class GraphAnalyser:
    def analyse_subgraph_overlapping(self):
        total_nodes_no = len(list(self.graph.nodes))

        report = open("subgraphReport.dat", 'w')
        output_to_node_set = {}

        for output_name in self.outputs_to_nodes:
            output_node = self.outputs_to_nodes[output_name]

            output_to_node_set[output_name] = self.get_sub_nodes(output_node)
            sub_nodes_no = len(output_to_node_set[output_name])
            percentage = float(sub_nodes_no) * 100 / total_nodes_no

            report.write(
                output_name +
                ";" +
                str(sub_nodes_no) +
                ";" +
                str(total_nodes_no) +
                ";" +
                str(percentage) +
                "\n")

        report.close()

        report = open("subgraphOverlapping.dat", 'w')

        output_names = list(output_to_node_set.keys())

        for index, key1 in enumerate(output_names):
            for key2 in output_names[index + 1:]:
                overlapping = output_to_node_set[key1] & output_to_node_set[key2]

                percentage1 = float(len(overlapping)) * 100 / len(output_to_node_set[key1])
                percentage2 = float(len(overlapping)) * 100 / len(output_to_node_set[key2])

                report.write(key1 + " ; " + str(len(output_to_node_set[key1])) + " ; " +
                             str(percentage1) + " ; " + key2 + " ; " + str(len(output_to_node_set[key2])) +
                             " ; " + str(percentage2) + " ; " + str(max(percentage1, percentage2)) + "\n")

        report.close()

        report = open("subgraphOperators.dat", 'w')
        report.write("out name ; + ; * ; - ; / \n")

        for key in output_to_node_set:
            node_set = output_to_node_set[key]

            plus_no = 0
            mult_no = 0
            sub_no = 0
            dev_no = 0

            for node in node_set:
                if "operator" not in self.graph.nodes[node]:
                    continue

                operator = self.graph.nodes[node]["operator"]

                if operator == "+":
                    plus_no += 1
                elif operator == "*":
                    mult_no += 1
                elif operator == "-":
                    sub_no += 1
                elif operator == "/":
                    dev_no += 1

            report.write(
                key +
                " ; " +
                str(plus_no) +
                " ; " +
                str(mult_no) +
                " ; " +
                str(sub_no) +
                " ; " +
                str(dev_no) +
                "\n")

        report.close()

    def analyse_pools(self):
        graph_temp = deepcopy(self.graph)

        nodes_to_remove = []
        for node in graph_temp.nodes:
            if "operator" not in graph_temp.nodes[node]:
                continue

            if graph_temp.nodes[node]["operator"] == "/":
                nodes_to_remove.append(node)

        graph_temp.remove_nodes_from(nodes_to_remove)

        print("Niezalezne komponenty po usunieciu dzielenia:")
        i = 0
        for component in nx.weakly_connected_components(graph_temp):
            print(len(component))
            i += 1

        print("Liczba wszystkich niezależnych komponentow: ", i)

    def dump_output_canonical_form(self, file_to_write):
        f2w = open(file_to_write, 'w')

        for key in self.key_to_unique_operator_nodes:
            node = self.key_to_unique_operator_nodes[key]
            kind = self.graph.nodes[node]["kind"]
            if kind == "output" and self.graph.nodes[node]["operator"] != "/":
                #                f2w.write(self.graph.nodes[node]["variable"])
                f2w.write("\n")
                f2w.write(key)
                f2w.write("\n")
            elif kind != "input":
                for succ in self.graph.successors(node):
                    if self.graph.nodes[succ]["operator"] == "/":
                        f2w.write(key)
                        f2w.write("\n")
                        break

        f2w.close()

    def histogram_of_levels(self, operator):
        import matplotlib.pyplot as plt  # optional dependency, only needed for plotting
        levels_list = []
#        outputLevelsFile = open("outputLevels.log", 'w')

        for node in self.graph.nodes:
            if "operator" in self.graph.nodes[node]:
                if self.graph.nodes[node]["operator"] == operator:
                    levels_list.append(self.graph.nodes[node]["level"])

#            if self.graph.nodes[node]["kind"] == "output":
#                outputLevelsFile.write(  self.graph.nodes[node]["variable"] + " ; " +str( self.graph.nodes[node]["level"] )+"\n" )


#        outputLevelsFile.close()
        plt.figure()
        n, bins, patches = plt.hist(levels_list, 150, density=False, facecolor='g', alpha=0.75)

        plt.xlabel('Level')
        plt.ylabel('Probability')
        plt.title('Histogram of levels for operator ' + operator)
        plt.grid(True)
        plt.show()

    def histogram_of_divide_inputs(self):
        import matplotlib.pyplot as plt  # optional dependency, only needed for plotting
        levels_list = []
        unique_dividers = set([])
        divides_no = 0
        for node in self.graph.nodes:
            if "operator" in self.graph.nodes[node]:
                if self.graph.nodes[node]["operator"] == "/":
                    divides_no += 1
                    pred = list(self.graph.predecessors(node))
                    order1 = self.graph[pred[0]][node]["order"]
                    order2 = self.graph[pred[1]][node]["order"]

                    divider = None
                    if order1 > order2:
                        divider = pred[0]
                    else:
                        divider = pred[1]

                    unique_dividers.add(divider)
                    levels_list.append(self.graph.nodes[divider]["level"])

        print("Devides no: ", divides_no)
        print("Number of unique deviders: ", len(unique_dividers))
        plt.figure()
        n, bins, patches = plt.hist(levels_list, 150, density=False, facecolor='g', alpha=0.75)

        plt.xlabel('Level')
        plt.ylabel('Probability')
        plt.title('Histogram of levels for operator ')
        plt.grid(True)
        plt.show()

    def histogram_of_successors(self):
        import matplotlib.pyplot as plt  # optional dependency, only needed for plotting
        successors_no_list = []

        for node in self.graph.nodes:
            successors_no_list.append(len(list(self.graph.successors(node))))

        n, bins, patches = plt.hist(successors_no_list, 50, density=True, facecolor='g', alpha=0.75)

        plt.xlabel('SuccesorsNo')
        plt.ylabel('Probability')
        plt.title('Histogram of succesors')
        plt.grid(True)
        plt.show()
