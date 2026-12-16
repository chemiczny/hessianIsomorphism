#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Jan 31 14:19:26 2020

@author: michal
"""
import pickle

prime_file = open("P-1000000.txt", 'r')
primes = []
line = prime_file.readline()
while line:
    primes.append(int(line.split(",")[1]))
    line = prime_file.readline()

prime_file.close()

file_to_dump = open("hessopt/data/primes.pickle", 'wb')
pickle.dump(primes, file_to_dump)
file_to_dump.close()
