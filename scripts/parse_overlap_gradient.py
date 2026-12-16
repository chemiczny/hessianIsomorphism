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

automateuszFiles = glob("/home/michal/Projects/hessianIsomorphism/testData/overlapGradients/d_overlap*.ey.cpp")
parsedDir = "overlapGradientParsedForm"

if not isdir(parsedDir):
    makedirs(parsedDir)
    
for automateuszFile in automateuszFiles:
    newFile = join( parsedDir, basename(automateuszFile)  )
    
    cppParser = CppParser( automateuszFile )
    cppParser.parse()
    cppParser.rewriteCppFile(newFile)
    