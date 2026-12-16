#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Nov 25 15:18:34 2019

@author: michal
"""
from collections import defaultdict

asm2analyse = "dupa.s"

asm = open(asm2analyse, 'r')

line = asm.readline()

functions2operations = {}

state = "before"

while line:
    
    if ".type" in line and "@function" in line:
        currentFunctionName = line.split()[1]
        functions2operations[currentFunctionName] = defaultdict(int)
        
        while not ".cfi_startproc" in line:
            line = asm.readline()
            
            
        while not ".cfi_endproc" in line:
            lineSpl = line.split()
            operator = lineSpl[0]
            if operator == "call":
                operator += " "+lineSpl[1]
            functions2operations[currentFunctionName][operator] += 1
            line = asm.readline()
        
    line = asm.readline()

asm.close()

for key in functions2operations:
    print(20*"#")
    print(key)
    for op in sorted(functions2operations[key]):
        if functions2operations[key][op] > 5 :
            print( op, functions2operations[key][op] )