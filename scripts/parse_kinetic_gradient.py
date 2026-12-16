#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Feb 12 15:50:23 2020

@author: michal
"""

from glob import glob
from os.path import isdir, join, basename
from os import makedirs
from hessopt.cpp_parser import CppParser

automateusz_files = glob("/home/michal/Projects/hessianIsomorphism/testData/kineticGradients/d_kinetic*.ey.cpp")
parsed_dir = "kineticGradientParsedForm"

if not isdir(parsed_dir):
    makedirs(parsed_dir)
    
for automateusz_file in automateusz_files:
    print(automateusz_file)
    new_file = join( parsed_dir, basename(automateusz_file)  )
    
    cpp_parser = CppParser( automateusz_file )
    cpp_parser.parse()
    cpp_parser.rewrite_cpp_file(new_file)
    