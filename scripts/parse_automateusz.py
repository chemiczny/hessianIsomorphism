#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Feb 12 15:50:23 2020

@author: michal
"""

from glob import glob
from os.path import isdir, join, basename, isfile
from os import makedirs, remove
from hessopt.cpp_parser import CppParser

automateusz_files = glob("testData/automateusz_cpp_backup_low_level_optimized_ey/d2_ee*ey.cpp")
parsed_dir = "automateuszParsedForm"
pickle_dir = "pickled"

if not isdir(parsed_dir):
    makedirs(parsed_dir)
    
if not isdir(pickle_dir):
    makedirs(pickle_dir)
    
if isfile('divisionReductionStatus.log'):
    remove('divisionReductionStatus.log')
    
for automateusz_file in sorted(automateusz_files, reverse = True):
    print(automateusz_file)
    pickle_file = join(pickle_dir, basename(automateusz_file).replace("ey.cpp", "pickle")  )
    new_file = join( parsed_dir, basename(automateusz_file) )
    frozen_variables = set([ "xAB", "yAB", "zAB", "xCD", "yCD", "zCD", "xP" , "yP", "zP", "xQ", "yQ", "zQ", "p", "q" ])
    cpp_parser = CppParser( automateusz_file, frozen_variables, pickle_file  )
    cpp_parser.parse()
    cpp_parser.rewrite_cpp_file(new_file)
    cpp_parser.save_graph_function()
    
    log_name = open('divisionReductionStatus.log', "a+")
    log_name.write( "{name} {status}\n".format( name = pickle_file, status = cpp_parser.function.strong_division_reduction ))
    log_name.close()