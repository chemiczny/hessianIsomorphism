#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Apr 11 15:58:16 2019

@author: michal
"""
from .graph_optimizer import GraphOptimizer
# from isomorphCollection import IsomorphCollection
from itertools import combinations
import pickle
# from random import random

# import sys


class CppParser:
    # The standard procedure runs the second pass (strong_division_reduction: a / b -> a * (1 / b)) only for graphs
    # with fewer nodes than this after the first pass; None = always (default). The old limit (300000) dates from the
    # expanded canonical forms, when this pass was too slow/memory-hungry on the biggest (dddd) files; with fingerprint
    # keys the largest file (dddd_AC) takes ~2 min and ~1.8 GB.
    division_reduction_node_limit = None
    # After the standard procedure, redefine nodes as one operation on two existing nodes where that saves work
    # (GraphOptimizer.resubstitute, resubstitution.py). Needs numpy (extra "resub"). Works best with
    # GraphParser.reciprocal_keys.
    resubstitution = False

    def __init__(self, cpp_file, variables_to_freeze=[], graph_pickle="test.pickle",
                 frequent_subgraph_pickle="frequent.pickle"):
        self.cpp_file = cpp_file
        self.function = None
        self.graph_pickle = graph_pickle
        self.frequent_subgraphs_pickle = frequent_subgraph_pickle

        self.isomorphs = None
        self.variables_to_freeze = variables_to_freeze

    def parse(self):
        cpp_f = open(self.cpp_file, 'r')

        line = cpp_f.readline()
        while "void" not in line:
            line = cpp_f.readline()

#            if "void" in line :
        new_function = GraphOptimizer(cpp_f, line, self.variables_to_freeze)
        self.function = new_function

        cpp_f.close()
#        new_function.find_cluster_subgraphs(acceptable_operators = [ "+", "-", "*", "/", None ], acceptable_kinds = [ "middle"  ] )
#        new_function.greedy_scheme()
#        print("szukam klastrow ")
#        new_function.find_cluster_subgraphs(acceptable_operators = [ "*" ], acceptable_kinds = [ "middle" ] )
#        new_function.find_cluster_subgraphs(acceptable_operators = [ "+" ], acceptable_kinds = [ "middle" ] )
#        new_function.find_cluster_subgraphs(acceptable_operators = [ "+" , "*" ], acceptable_kinds = [ "middle" ] )
#        new_function.find_cluster_subgraphs( )
#        new_function.rebuild_graph()
#        new_function.find_clusters()
#        print("przebudowuje graf ", len(new_function.graph.nodes))
#        new_function.rebuild_graph()
#        print("Done ",len(new_function.graph.nodes) )
#        new_function.analyse_pools()
#        new_function.find_dead_ends()
#        new_function.rebuild_graph()
#        new_function.greedy_scheme_sum()
#        new_function.rebuild_graph()
#        new_function.strong_division_reduction = True
#        new_function.find_dead_ends()

#        new_function.rebuild_graph()

        # standard procedure start
        new_function.rebuild_graph()
        new_function.find_dead_ends()
        limit = self.division_reduction_node_limit
        if limit is None or len(new_function.graph.nodes) < limit:
            new_function.strong_division_reduction = True
            new_function.rebuild_graph()
            new_function.find_dead_ends()
#        new_function.rebuild_graph()
        # standard procedure ends
        if self.resubstitution:
            new_function.resubstitute()


#        new_function.greedy_scheme_global()
#        new_function.greedy_scheme_sum()
#        new_function.greedy_scheme()

#        new_function.dump_node_form_data('+175op', "beforeRebuild.log")
#        new_function.clean_forms()

#        new_function.find_dead_ends()
#        new_function.rebuild_graph()
#        new_function.find_alternative_path_prot()
#        new_function.find_cluster_subgraphs(acceptable_operators = [ "+", "-", "*", None ], acceptable_kinds = [ "middle"  ] )
#        print("szukam slepych uliczek")
#        new_function.find_dead_ends()
#        new_function.rebuild_graph()
#        print("Analizuje nawiasy: ")
#        new_function.simplify_brackets()
#        new_function.rebuild_graph()
#        new_function.histogram_of_divide_inputs()
#        new_function.dump_output_canonical_form("canonicalOutputs.dat")
#        new_function.find_clusters()
#        new_function.rebuild_graph()
#        new_function.simplify_brackets()
#        new_function.rebuild_graph()
#        print("znowu szukam klastrów")
#        new_function.find_clusters()
#        new_function.rebuild_graph()
#        new_function.multiply_nodes()
#        new_function.rebuild_graph()
#        new_function.histogram_of_successors()
#        print("szukam klastrow ")
#        new_function.find_clusters()
#        print("przebudowuje graf ", len(new_function.graph.nodes))
#        new_function.rebuild_graph()
#        print("Done ",len(new_function.graph.nodes) )

    def rewrite_cpp_file(self, destiny):
        if not self.function:
            return

        destiny_file = open(destiny, 'w')

        cpp_f = open(self.cpp_file, 'r')

        line = cpp_f.readline()
        while "void" not in line:
            if '//#pragma GCC optimize ("O0")' in line:
                destiny_file.write('#pragma GCC optimize ("O0")\n')
            else:
                destiny_file.write(line)

            line = cpp_f.readline()

        cpp_f.close()

        function = self.function

        function.write_function_from_graph(function.name, destiny_file)

        destiny_file.close()

    def write_test(self, test_filename, variables_values, test_case="prediction"):
        if self.function is None:
            print("No function to test")
            return

        var_names = list(variables_values.keys())
        for var1, var2 in combinations(var_names, 2):
            if var1 in var2 or var2 in var1:
                print("Variables overlapping!")
                print(var1, var2)
                return

        new_function = self.function
        optimized_name = new_function.name + "_optimized"

        test_file = open(test_filename, 'w')

        test_file.write("#include <cmath>\n")
        test_file.write("#include <iostream>\n")
        test_file.write("#include <cstdlib>\n")
        test_file.write("namespace {\n")
        test_file.write("   const double Pi = M_PI;\n")
        test_file.write("} \n\n")

        cpp_f = open(self.cpp_file, 'r')

        line = cpp_f.readline()
        while "void" not in line:
            line = cpp_f.readline()

        while "}" not in line:
            test_file.write(line)
            line = cpp_f.readline()

        test_file.write(line)
        cpp_f.close()

        new_function.write_function_from_graph(optimized_name, test_file)
#        new_function.histogram_of_levels("+")
#        new_function.histogram_of_levels("*")
#        new_function.histogram_of_levels("/")
#        new_function.histogram_of_levels("-")
#        new_function.analyse_subgraph_overlapping()
#        arraysSize = str(new_function.maxOutputSize+1)
#        print("najwiekszy wymiar tablicy wyjsciowej: ",new_function.maxOutputSize+1)
        test_file.write("\n\nint main() { \n")

#        array_size = "[27]"

        for var_name in new_function.inputs:
            if var_name not in variables_values:
                print("Missing variable!")
                print(var_name)
            variable_type = new_function.inputs[var_name].type
            if "double*" in variable_type:
                test_file.write("\tdouble " + var_name + "[] = " + str(variables_values[var_name]) + " ;\n")
            else:
                test_file.write("\t" + variable_type + " " + var_name + " = " +
                                str(variables_values[var_name]) + " ;\n")

        test_file.write("\n")
        for var_name in new_function.outputs:
            max_index = 0
            for value in new_function.output_indexes[var_name]:
                value_replaced = value
                for var_nam in variables_values:
                    value_replaced = value_replaced.replace(var_nam, str(variables_values[var_nam]))
                integer_value = eval(value_replaced)

                max_index = max(max_index, integer_value)
            array_size = str(max_index + 1)

            test_file.write("\tdouble " + var_name + "_ref[" + array_size + "] = {0};\n")
            test_file.write("\tdouble " + var_name + "_2test[" + array_size + "] = {0};\n")

        test_file.write("\n")

        reference_arguments_list = []
        test_arguments_list = []

        for argument in new_function.arguments:
            var_name = argument.name
            if var_name in new_function.outputs:
                reference_arguments_list.append(var_name + "_ref")
                test_arguments_list.append(var_name + "_2test")
            else:
                reference_arguments_list.append(var_name)
                test_arguments_list.append(var_name)

        if test_case == "prediction":

            test_file.write("\t" + new_function.name + "(" + " , ".join(reference_arguments_list) + " );\n")
            test_file.write("\t" + optimized_name + "( " + " , ".join(test_arguments_list) + " );\n\n")

            test_file.write("\tint testsFailed = 0;\n")
            test_file.write("\tint testsExecuted = 0;\n")
            test_file.write("\tint allValues = 0;\n")
            test_file.write("\tdouble diff;\n\n")
            for var_name in new_function.outputs:
                index_values = []

                for value in new_function.output_indexes[var_name]:
                    value_replaced = value
                    for var_nam in variables_values:
                        value_replaced = value_replaced.replace(var_nam, str(variables_values[var_nam]))

                    index_values.append(str(eval(value_replaced)))

                test_file.write("\tint indexes_" + var_name + "[] = {" + " , ".join(index_values) + " };\n")
                test_file.write("\tallValues += " + str(len(index_values)) + ";\n")
                test_file.write("\tfor ( int i = 0; i < " + str(len(index_values)) + "; i++) {\n")

                reference_var = var_name + "_ref[indexes_" + var_name + "[i]]"
                test_var = var_name + "_2test[indexes_" + var_name + "[i]]"

                test_file.write("\t\tdiff = std::abs(" + reference_var + " - " + test_var + " );\n ")
                test_file.write("\t\tif ( std::abs(" + reference_var + ") >  1e-8 ) {\n")
                test_file.write("\t\t\ttestsExecuted += 1;\n")
                test_file.write("\t\t\tif ( diff > 0.000001*std::abs(" + reference_var + ")  ) { \n")
                test_file.write("\t\t\t\ttestsFailed += 1;\n")
                test_file.write('\t\t\t\tstd::cout<<"obtained vs reference"<<std::endl;\n')
                test_file.write('\t\t\t\tstd::cout<<' + test_var + '<<" "<<' + reference_var + '<<std::endl;\n')
                test_file.write('\t\t\t\tstd::cout<<"' + var_name + '"<<" "<<i<<std::endl;\n')
                test_file.write("\t\t}}\n")
                test_file.write("\t}\n\n")

            test_file.write("""
                std::cout<<"Values checked: "<<allValues<<" of: "<<allValues<<std::endl;
                std::cout<<"Tests failed: "<<testsFailed<<::std::endl;
                """)
        else:
            test_file.write("""
            const clock_t begin_old_time = clock();
            for( int i = 0; i < 1000000 ; i ++ )\n""")
            test_file.write("     " + new_function.name + "(" + " , ".join(reference_arguments_list) + " );\n")
            test_file.write("""
            const clock_t old_time = clock() - begin_old_time;
            const clock_t begin_new_time = clock();
            for( int i = 0; i < 1000000 ; i ++ )\n""")
            test_file.write("     " + optimized_name + "( " + " , ".join(test_arguments_list) + " );\n")
            test_file.write("""
            const clock_t new_time = clock() - begin_new_time;
            std::cout<<"stary czas: "<<old_time<<std::endl;
            std::cout<<"nowy  czas: "<<new_time<<std::endl;
            """)
        test_file.write("return 0;\n}\n")

        test_file.close()

    def save_graph_function(self):
        file_to_dump = open(self.graph_pickle, 'wb')
        pickle.dump(self.function, file_to_dump)
        file_to_dump.close()

    def load_graph_function(self):
        infile = open(self.graph_pickle, 'rb')
        self.function = pickle.load(infile)
        infile.close()

#    def initSubgraphs(self, minSup):
#        self.isomorphs = IsomorphCollection(self.functions[0], minSup)

    def get_occurrence(self):
        return self.isomorphs.get_occurrence()

    def subgraphs_growth(self):
        self.isomorphs.isomorphs_growth()

    def replace_isomorph_with_function(self, isomorph_key, function_name):
        actual_function = self.functions[0]
        for isomorph in self.isomorphs.isomorphs[isomorph_key]:
            all_nodes = set(isomorph.selected_nodes)
            output_nodes = set(isomorph.output_nodes)
            input_nodes = set(isomorph.input_nodes)

            nodes_to_delete = all_nodes - output_nodes
            nodes_to_delete -= input_nodes

            if len(output_nodes) > 1:
                raise Exception("Inserting subgraph with more than one output is not yet implemented")

            actual_function.graph.remove_nodes_from(nodes_to_delete)

            output_node = isomorph.output_nodes[0]
            actual_function.change_node_operator(output_node, function_name, isomorph.input_nodes, "prefix_brackets")


#        actual_function.rebuild_graph()

if __name__ == "__main__":
    #    test_file = "testData/short.cpp"
    #    test_file = "testData/d2_ne_ss_AA.ey.cpp"
    #    test_file = "testData/automateusz_cpp_backup_low_level_optimized_ey/d2_ee_pdpd_AB.ey.cpp"
    test_file = "testData/automateusz_cpp_backup_low_level_optimized_ey/d2_ee_psss_AC.ey.cpp"
#    test_file = "testData/overlapGradients/d_overlap10.ey.cpp"
#    test_file = "overlapGradientParsedForm/d_overlap10.ey.cpp"
#    test_file = "testData/d1_ee/d_ee_ddps_A4.ey.cpp"
#    test_file = "/home/michal/Projects/hessianIsomorphism/testData/gto_d1_kit/d_ee_dddd.ey.cpp"
#    test_file = "/home/michal/Projects/hessianIsomorphism/testData/vneGradients/d_ne_dd_A0.ey.cpp"
#    test_file = "/home/michal/Projects/niedoida/gto_d1_kit/src/d_ee_dddd_A3.ey.cpp"
#    test_file = "testData/d2_ee_ppps_AA.ey.cpp"
#    frozen_variables = set([ "xAB", "yAB", "zAB", "xCD", "yCD", "zCD" ])
#    frozen_variables = []
    frozen_variables = set(["xAB", "yAB", "zAB", "xCD", "yCD", "zCD", "xP", "yP", "zP", "xQ", "yQ", "zQ", "p", "q"])
    cpp_parser = CppParser(test_file, variables_to_freeze=frozen_variables)
    cpp_parser.parse()
#    cpp_parser.save_graph_function()
#    cpp_parser.load_graph_function()
    var_values = {"ae": 1.1, "xA": 1.1, "yA": 3.3, "zA": 1.6, "be": 1.7,
                  "xB": -0.9, "yB": 0.3, "zB": 0.6, "ce": 1.3, "xC": 1.4,
                  "yC": 1.8, "zC": 1.2, "de": 1.3, "xD": -1.1, "yD": 1.9,
                  "zD": 1.3, "bs": "{ 0.7, 1.3, 1.5, 1.1, 0.8, 0.2, 0.15, 0.12, 0.1, 0.05}"}

#    var_values  = { "ae" : 1.1, "xAB" : 1.1, "yAB" : 3.3, "zAB" : 1.6, "be" : 1.7,
#                  "cc" : 1.3, "matrix_size" : 3, "Ai" : 0, "Bi" : 1}
    cpp_parser.write_test("optimized_test.cpp", var_values, test_case="prediction")
#    cpp_parser.write_test("optimized_test.cpp", test_case="performance")


#    test = Function()
#    test.arguments += test.get_args_from_line(" const double* bs")
#    test.split_arguments()
#    print(test.inputs, test.inputs["bs"].type)
#    test.insert_expression_to_graph( "1-3*2/Pi*(bs[0]+std::pow(5*(3+4)*3*3*3*4, 2))")
#    test.insert_expression_to_graph( "1+3*2+std::sqrt(Pi)*((2+3)*3*9)")
#    test.insert_expression_to_graph( "2*3*4*5+1")
#    print(test.get_next_node(["(", "2", ")"]))
#    test.plot_graph()
