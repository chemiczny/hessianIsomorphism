#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Jan 31 14:19:26 2020

@author: michal
"""
import pickle

primeFile = open("P-1000000.txt",'r')
primes = []
line = primeFile.readline()
while line:
    primes.append(int(line.split(",")[1]))
    line = primeFile.readline()

primeFile.close()

file2dump = open("hessopt/data/primes.pickle", 'wb')
pickle.dump(primes, file2dump)
file2dump.close()