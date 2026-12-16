#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Nov 25 15:18:34 2019

@author: michal
"""
from collections import defaultdict

asm_to_analyse = "optimized_test.s"

asm = open(asm_to_analyse, 'r')

line = asm.readline()

functions_to_operations = {}

state = "before"

while line:
    
    if ".type" in line and "@function" in line:
        current_function_name = line.split()[1]
        functions_to_operations[current_function_name] = defaultdict(int)
        
        while not ".cfi_startproc" in line:
            line = asm.readline()
            
            
        while not ".cfi_endproc" in line:
            line_spl = line.split()
            operator = line_spl[0]
            if operator == "call":
                operator += " "+line_spl[1]
            functions_to_operations[current_function_name][operator] += 1
            line = asm.readline()
        
    line = asm.readline()

asm.close()

for key in functions_to_operations:
    print(20*"#")
    print(key)
    for op in sorted(functions_to_operations[key]):
        if functions_to_operations[key][op] > 5 :
            print( op, functions_to_operations[key][op] )