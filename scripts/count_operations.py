#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Nov 22 16:03:03 2019

@author: michal
"""
from collections import defaultdict

functions_to_operations = {}

cpp_f = open("optimized_test.cpp", 'r')


line = cpp_f.readline()

while line and not "void" in line:
    line = cpp_f.readline()

key = line.strip()

operators = defaultdict(int)

line = cpp_f.readline()
line_no = 0
while line and not "void" in line:
    line = cpp_f.readline()
    
    plus_no = line.count("+")
    minus_no = line.count("-")
    mult_no = line.count("*")
    dev_no = line.count("/")
    
    operators["+"] += plus_no
    operators["-"] += minus_no
    operators["*"] += mult_no
    operators["/"] += dev_no
    operators["sqrt"] += line.count("sqrt")
    operators["pow"] += line.count("pow")
    operators["exp"] += line.count("exp")
#    operators["double"] +=  line.count("double")
    line_no += 1
    
#print(key, line_no)

functions_to_operations[key] = operators

key = line.strip()

operators = defaultdict(int)

line = cpp_f.readline()
line_no = 0
while not "main" in line:
    line = cpp_f.readline()
    
    plus_no = line.count("+")
    minus_no = line.count("-")
    mult_no = line.count("*")
    dev_no = line.count("/")
    
    operators["+"] += plus_no
    operators["-"] += minus_no
    operators["*"] += mult_no
    operators["/"] += dev_no
    operators["sqrt"] += line.count("sqrt")
    operators["pow"] += line.count("pow")
    operators["exp"] += line.count("exp")
#    operators["double"] +=  line.count("double")
    line_no += 1
#print(key, line_no)

functions_to_operations[key] = operators
cpp_f.close()

for func in functions_to_operations:
    print(func)
    print(functions_to_operations[func])
    total = 0
    for key in functions_to_operations[func]:
        total += functions_to_operations[func][key]
        
    print("total: ", total)
