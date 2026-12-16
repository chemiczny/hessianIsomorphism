#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sat Jun 12 15:47:58 2021

@author: michal
"""

from glob import glob
from os.path import join, basename

d1_original_dir = "/home/michal/Projects/niedoida/gto_d1_kit/src"
d1_destiny_dir = "/home/michal/Projects/hessianIsomorphism/testData/d1_ee"

original_cpp = glob(join(d1_original_dir, "d_ee*"))

functionDef2file = {}
file2funtionExec = {}

files2expand = []

for cpp in original_cpp:
    cppF = open(cpp, 'r')
    
    file2funtionExec[cpp] = []
    
    line = cppF.readline()
    ifFound = False
    while line:
        
        if "void" in line:
            functionName = line.split("(")[0].replace("void", "").strip()
            functionDef2file[functionName] = cpp
        elif "eri" in line:
            functionName = line.split("(")[0].strip()
            file2funtionExec[cpp].append(functionName)
            
        if "if" in line:
            ifFound = True
        
        line = cppF.readline()
        
    if len( file2funtionExec[cpp] ) > 1  and not ifFound:
        files2expand.append(cpp)
    
    cppF.close()
    
    
def copyAndExpand(source, dest, includeAll, alreadyDefined ):
    line = source.readline()
    while not "void" in line:
        if includeAll:
            dest.write(line)
        line = source.readline()
    
    while not "{" in line:
        if includeAll:
            dest.write(line)
        line = source.readline()
        
    if not includeAll:
        line = source.readline()
        
    while not "}" in line:
        afterEq = line.split("=")[-1]
        beforeEq = line.split("=")[0]
        varName = beforeEq.split("[")[0].split()[-1]
        if varName in alreadyDefined and not varName in [ "gx" , "gy" , "gz" ] and "=" in line:
            pass
        elif "[" in line and "]" in line and not "=" in line:
            pass
        elif "[" in afterEq and "]" in afterEq and not "bs" in afterEq:
            pass
        elif "[" in beforeEq and "]" in beforeEq and not "gx" in beforeEq and not "gy" in beforeEq and not "gz" in beforeEq:
            pass
        elif "eri" in line:
            eriName = line.split("(")[0].strip()
            while not ";" in line:
                line = source.readline()
                
            nextSource = open(functionDef2file[eriName] )
            copyAndExpand( nextSource, dest, False, alreadyDefined )
            nextSource.close()
            
            
        else:
            alreadyDefined.add(varName)
            dest.write(line)
        line = source.readline()
        
    if includeAll:
        dest.write(line)
        
    
for cpp in files2expand:
    destiny = join( d1_destiny_dir, basename(cpp) )
    alreadDefined = set([])
    dest = open( destiny, 'w' )
    source = open(cpp, 'r')
    
    copyAndExpand(source, dest, True, alreadDefined)
        
    source.close()
    dest.close()
    