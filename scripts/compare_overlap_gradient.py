#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Feb 12 15:50:23 2020

@author: michal
"""

from glob import glob
from os.path import isdir, join, basename
from collections import defaultdict

def operationsInFile(filename):
    operators = defaultdict(int)
    
    cppF = open(filename, 'r')

    line = cppF.readline()
    lineNo = 0
    
    while line and not "void" in line:
        line = cppF.readline()
    
    while line:
        line = cppF.readline()
        
        plusNo = line.count("+")
        minusNo = line.count("-")
        multNo = line.count("*")
        devNo = line.count("/")
        
        operators["+"] += plusNo
        operators["-"] += minusNo
        operators["*"] += multNo
        operators["/"] += devNo
#        operators["sqrt"] += line.count("sqrt")
#        operators["pow"] += line.count("pow")
#        operators["exp"] += line.count("exp")
    #    operators["double"] +=  line.count("double")
        lineNo += 1
    
    cppF.close()
    
    total = 0
    for key in operators:
#        print(key, operators[key])
        total += operators[key]
        
    print(total)

automateuszFiles = glob("/home/michal/Projects/hessianIsomorphism/testData/overlapGradients/d_overlap*.ey.cpp")
parsedDir = "overlapGradientParsedForm"

#automateuszFiles = glob("/home/michal/Projects/hessianIsomorphism/testData/kineticGradients/d_kinetic*.ey.cpp")
#parsedDir = "kineticGradientParsedForm"
    
for automateuszFile in automateuszFiles:
    parsedFile = join( parsedDir, basename(automateuszFile)  )
    
    print(basename(automateuszFile))
    operationsInFile(automateuszFile)
    
#    print(parsedFile)
    operationsInFile(parsedFile)
    
    