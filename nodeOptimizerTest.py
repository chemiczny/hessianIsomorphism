#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sun Feb 28 19:31:44 2021

@author: michal
"""

from nodeOptimizer import NodeOptimizer
from canonical import CanonicalForm

sumSquare = CanonicalForm()
sumSquare.subforms = { 4 : 1, 6: 2 , 9: 1 }
#sumSquare.subforms = { 10 : 1,  14: 1 , 15: 1, 21: 1 }

nodeOptim = NodeOptimizer(sumSquare, "sumSquareTest.log", {})
#optimized = nodeOptim.optimize()


#for optimized in nodeOptim.potentialSolutions:
#    print("W = R + V*U")
#    print("R")
#    print(optimized.remainderForm.subforms)
#    print("V*U")
#    print(optimized.divisibleForm.subforms)
#    print("V")
#    print(optimized.deviderForm.subforms)
#    print("U")
#    print(optimized.quotientForm.subforms )
    
nodeOptim.findPotentialSolutions()

for optimized in nodeOptim.potentialSolutions:
    quotientForm, dividerForm, divisibleForm, remainderForm = optimized.getForms()
    print(40*"#")
    print("W = R + V*U")
    print("R")
    print(remainderForm.subforms)
    print("V*U")
    print(divisibleForm.subforms)
    print("V")
    print(dividerForm.subforms)
    print("U")
    print(quotientForm.subforms )
    
    print("profit", optimized.calcProfit() )

