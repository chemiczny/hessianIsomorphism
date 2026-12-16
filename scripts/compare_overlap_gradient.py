#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Feb 12 15:50:23 2020

@author: michal
"""

from glob import glob
from os.path import isdir, join, basename
from collections import defaultdict

def operations_in_file(filename):
    operators = defaultdict(int)
    
    cpp_f = open(filename, 'r')

    line = cpp_f.readline()
    line_no = 0
    
    while line and not "void" in line:
        line = cpp_f.readline()
    
    while line:
        line = cpp_f.readline()
        
        plus_no = line.count("+")
        minus_no = line.count("-")
        mult_no = line.count("*")
        dev_no = line.count("/")
        
        operators["+"] += plus_no
        operators["-"] += minus_no
        operators["*"] += mult_no
        operators["/"] += dev_no
#        operators["sqrt"] += line.count("sqrt")
#        operators["pow"] += line.count("pow")
#        operators["exp"] += line.count("exp")
    #    operators["double"] +=  line.count("double")
        line_no += 1
    
    cpp_f.close()
    
    total = 0
    for key in operators:
#        print(key, operators[key])
        total += operators[key]
        
    print(total)

automateusz_files = glob("/home/michal/Projects/hessianIsomorphism/testData/overlapGradients/d_overlap*.ey.cpp")
parsed_dir = "overlapGradientParsedForm"

#automateusz_files = glob("/home/michal/Projects/hessianIsomorphism/testData/kineticGradients/d_kinetic*.ey.cpp")
#parsed_dir = "kineticGradientParsedForm"
    
for automateusz_file in automateusz_files:
    parsed_file = join( parsed_dir, basename(automateusz_file)  )
    
    print(basename(automateusz_file))
    operations_in_file(automateusz_file)
    
#    print(parsed_file)
    operations_in_file(parsed_file)
    
    