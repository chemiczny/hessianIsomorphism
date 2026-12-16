#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sat Mar 28 12:23:44 2020

@author: michal
"""
from collections import defaultdict
from .canonical import CanonicalForm
import math
from functools import reduce

def prime_factorization(number, primes_list):
    factors = defaultdict(int)
    
    temp = number
    prime_index = 0
    while temp != 1:
        prime = primes_list[prime_index]
        
        while temp % prime == 0:
            factors[prime] += 1
            temp = temp//prime
            
        prime_index += 1
    
    return factors

def generate_sub_key_to_atom_dist(form, primes_list,  atom_distribution = None):
    subform_key_to_atom_distribution = {}
    if atom_distribution:
        subform_key_to_atom_distribution = atom_distribution
    else:
        for sub_key in form.subforms:
            subform_key_to_atom_distribution[sub_key] = prime_factorization(sub_key, primes_list)
            
    return subform_key_to_atom_distribution

def cauchy_schwarz_test(subforms1, subforms2, subforms1norm = -1 ):
    if subforms1norm < 0:
        subforms1norm = subform_inner_product( subforms1, subforms1 )

    subforms_to_norm = subform_inner_product(subforms2, subforms2)

    inner_prod = subform_inner_product(subforms1, subforms2)

    if inner_prod*inner_prod == subforms1norm*subforms_to_norm:
        return True

    return False

def subform_inner_product(subforms1, subforms2):
    inner_prod = 0
    keys = set(subforms1.keys()) & set(subforms2.keys())

    for key in keys:
        inner_prod += subforms1[key] * subforms2[key]

    return inner_prod 

def reduce_form(form):
    gcd = reduce(math.gcd, list(form.subforms.keys()))
    
    if gcd == 1:
        return form
    
    reduced_form = CanonicalForm()
    
    for sub_key in form.subforms:
        reduced_form.subforms[sub_key] = form.subforms[sub_key]//gcd
        
    return reduced_form