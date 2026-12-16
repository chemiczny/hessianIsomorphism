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

function_def_to_file = {}
file_to_function_exec = {}

files_to_expand = []

for cpp in original_cpp:
    cpp_f = open(cpp, 'r')
    
    file_to_function_exec[cpp] = []
    
    line = cpp_f.readline()
    if_found = False
    while line:
        
        if "void" in line:
            function_name = line.split("(")[0].replace("void", "").strip()
            function_def_to_file[function_name] = cpp
        elif "eri" in line:
            function_name = line.split("(")[0].strip()
            file_to_function_exec[cpp].append(function_name)
            
        if "if" in line:
            if_found = True
        
        line = cpp_f.readline()
        
    if len( file_to_function_exec[cpp] ) > 1  and not if_found:
        files_to_expand.append(cpp)
    
    cpp_f.close()
    
    
def copy_and_expand(source, dest, include_all, already_defined ):
    line = source.readline()
    while not "void" in line:
        if include_all:
            dest.write(line)
        line = source.readline()
    
    while not "{" in line:
        if include_all:
            dest.write(line)
        line = source.readline()
        
    if not include_all:
        line = source.readline()
        
    while not "}" in line:
        after_eq = line.split("=")[-1]
        before_eq = line.split("=")[0]
        var_name = before_eq.split("[")[0].split()[-1]
        if var_name in already_defined and not var_name in [ "gx" , "gy" , "gz" ] and "=" in line:
            pass
        elif "[" in line and "]" in line and not "=" in line:
            pass
        elif "[" in after_eq and "]" in after_eq and not "bs" in after_eq:
            pass
        elif "[" in before_eq and "]" in before_eq and not "gx" in before_eq and not "gy" in before_eq and not "gz" in before_eq:
            pass
        elif "eri" in line:
            eri_name = line.split("(")[0].strip()
            while not ";" in line:
                line = source.readline()
                
            next_source = open(function_def_to_file[eri_name] )
            copy_and_expand( next_source, dest, False, already_defined )
            next_source.close()
            
            
        else:
            already_defined.add(var_name)
            dest.write(line)
        line = source.readline()
        
    if include_all:
        dest.write(line)
        
    
for cpp in files_to_expand:
    destiny = join( d1_destiny_dir, basename(cpp) )
    already_defined = set([])
    dest = open( destiny, 'w' )
    source = open(cpp, 'r')
    
    copy_and_expand(source, dest, True, already_defined)
        
    source.close()
    dest.close()
    