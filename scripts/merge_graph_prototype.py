#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sat Mar  6 11:51:48 2021

@author: michal
"""
from os.path import isdir, join, basename
from os import makedirs
from hessopt.cpp_parser import CppParser
from collections import defaultdict

def get_canonical_keys_from_parser(parser):
    keys = set([])
    total_form_no = 0
    for node in parser.function.graph.nodes:
        if "form" in parser.function.graph.nodes[node]:
            keys.add( parser.function.graph.nodes[node]["form"].generate_key() )
            total_form_no += 1
            
    return keys, total_form_no

parsed_dir = "mergedParsedForm"

if not isdir(parsed_dir):
    makedirs(parsed_dir)
    
#file_a = "/home/michal/Projects/hessianIsomorphism/testData/mergingData/d_ne_dd_A0.ey.cpp"
#file_b = "/home/michal/Projects/hessianIsomorphism/testData/mergingData/d_ne_dd_B0.ey.cpp"
    
file_a = "testData/automateusz_cpp_backup_low_level_optimized_ey/d2_ee_psss_AC.ey.cpp"
file_b = "testData/automateusz_cpp_backup_low_level_optimized_ey/d2_ee_ppss_AC.ey.cpp"
#file_b = "testData/automateusz_cpp_backup_low_level_optimized_ey/d2_ee_psss_ACrenamed.ey.cpp"

result_file = join( parsed_dir, "merged.cpp" )

cpp_parser_a = CppParser( file_a )
cpp_parser_a.parse()
orig_name = cpp_parser_a.function.name 
cpp_parser_a.function.name = "A"
cpp_parser_a.function.mark_nodes_origin()

cpp_parser_b = CppParser( file_b )
cpp_parser_b.parse()
cpp_parser_b.function.name = "B"
cpp_parser_b.function.mark_nodes_origin()

cpp_parser_b.function.analyse_origin()
cpp_parser_a.function.analyse_origin()

keys_a, form_no_a = get_canonical_keys_from_parser(cpp_parser_a)
keys_b, form_no_b = get_canonical_keys_from_parser(cpp_parser_b)

cpp_parser_a.function.merge_with_external_graph( cpp_parser_b.function.graph, cpp_parser_b.function.name )
#print(cpp_parser_a.function.not_canonical_key_to_node.keys())
keys_merge, form_no_merge = get_canonical_keys_from_parser(cpp_parser_a)
cpp_parser_a.function.analyse_origin()

cpp_parser_a.function.rebuild_graph()
#cpp_parser_a.function.find_dead_ends()
keys_merge2, form_no_merge2 = get_canonical_keys_from_parser(cpp_parser_a)
nodes_no = len(cpp_parser_a.function.graph.nodes)
iters = 0
while True:
    cpp_parser_a.function.rebuild_graph()
    iters += 1
    new_nodes_no = len(cpp_parser_a.function.graph.nodes)
    if new_nodes_no >= nodes_no:
        break
    else:
        nodes_no = new_nodes_no

print("uzbiezniono po ", iters)
cpp_parser_a.function.analyse_origin()

#mergedCpp = open(join(parsed_dir, "test.cpp"), 'w')
#merged_cpp = open("optimized_test.cpp", 'w')
#cpp_parser_a.function.write_function_from_graph("test", mergedCpp)
#mergedCpp.close()
var_values  = { "ae" : 1.1, "xA" : 1.1, "yA" : 3.3, "zA" : 1.6, "be" : 1.7,
                  "xB" : -0.9, "yB" : 0.3, "zB" : 0.6, "ce" : 1.3, "xC" : 1.4, 
                  "yC" : 1.8, "zC" : 1.2, "de" : 1.3, "xD" : -1.1, "yD" : 1.9, 
                  "zD" : 1.3, "bs" : "{ 0.7, 1.3, 1.5, 1.1, 0.8, 0.2, 0.15, 0.12, 0.1, 0.05}" }
cpp_parser_a.function.name  = orig_name
cpp_parser_a.write_test("optimized_test.cpp", var_values, test_case="prediction")

print("klucze A", len(keys_a), form_no_a)
print("klucze B", len(keys_b), form_no_b)
print("A i B", len(keys_a & keys_b))
print(len(keys_a-keys_b))
print(len(keys_b - keys_a))

print("zaraz po mergu ", len(keys_merge), form_no_merge)
print("zaraz po mergu ", len(keys_merge2), form_no_merge2)