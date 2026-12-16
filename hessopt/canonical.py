#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Nov 29 11:01:07 2019

@author: michal
"""
import pickle
import hashlib 
from pathlib import Path

PRIMES_PICKLE = Path(__file__).resolve().parent / "data" / "primes.pickle"
#from collections import OrderedDict
#import json

class CanonicalSubformFactory:
    def __init__(self):
        self.subform_id_to_node = {}
        self.node_to_subform_id = {}
        infile = open(PRIMES_PICKLE,'rb')
        self.primes = pickle.load(infile)
        infile.close()
        self.current_prime = 0
        
    def clean(self):
        self.subform_id_to_node = {}
        self.node_to_subform_id = {}
        self.current_prime = 0
        
    def create_subform(self, node):
        key = self.primes[self.current_prime]
        self.current_prime += 1
        self.subform_id_to_node[key] = node
        self.node_to_subform_id[node] = key
                  
        return key
        

def multiply_forms(form1, form2):
    new_form = CanonicalForm()
    
    for s1key in form1.subforms:
        sub1_coeff = form1.subforms[s1key]
        for s2key in form2.subforms:
            sub2_coeff = form2.subforms[s2key]
            
            new_key = s1key*s2key
            
            if not new_key in new_form.subforms:
                new_coeff = sub1_coeff*sub2_coeff
                new_form.subforms[new_key] = new_coeff
            else:
                new_coeff = sub1_coeff*sub2_coeff  + new_form.subforms[new_key]
                new_form.subforms[new_key] = new_coeff
                
#    new_form.subforms =  OrderedDict( sorted(new_form.subforms.items()) )
    return new_form

def add_forms(form1, form2):
    new_form = CanonicalForm()
    
    new_form.subforms.update(form1.subforms)
    
    for sub_form_key in form2.subforms:
        if sub_form_key in new_form.subforms:
            new_form.subforms[sub_form_key] += form2.subforms[sub_form_key]
        else:
            new_form.subforms[sub_form_key] = form2.subforms[sub_form_key]
           
    remove_zero_subforms(new_form)
#    new_form.subforms =  OrderedDict( sorted(new_form.subforms.items()) )
    return new_form
            
def remove_zero_subforms(form):
    for key in tuple(form.subforms.keys()):
        if form.subforms[key] == 0:
            del form.subforms[key]

def subtract_forms(form1, form2):
    new_form = CanonicalForm()
    
    new_form.subforms.update(form1.subforms)
    
    for sub_form_key in form2.subforms:
        if sub_form_key in new_form.subforms:
            new_form.subforms[sub_form_key] -= form2.subforms[sub_form_key]
        else:
            new_form.subforms[sub_form_key] = -1*form2.subforms[sub_form_key]
            
            
    remove_zero_subforms(new_form)
#    new_form.subforms =  OrderedDict( sorted(new_form.subforms.items()) )
    return new_form
            
def reverse_form_sign(form):
    new_form = CanonicalForm()
    for sub_form_key in form.subforms:
        new_form.subforms[sub_form_key] = -1*form.subforms[sub_form_key]
        
#    new_form.subforms =  OrderedDict( sorted(new_form.subforms.items()) )
    return new_form
    
def subform_mult_atom_dict( atom_dict1, atom_dict2):
    atom_dict = {}
    
    for atom_key in atom_dict1:
        atom_dict[atom_key] = atom_dict1[atom_key]
        
    for atom_key in atom_dict2:
        if atom_key in atom_dict:
            atom_dict[atom_key] += atom_dict2[atom_key]
        else:
            atom_dict[atom_key] = atom_dict2[atom_key]
            
    return atom_dict

def atom_dict_to_subform_key(atom_dict):
    atom_keys = []
    
    for atom_key in atom_dict:
        power = atom_dict[atom_key]
        
        if power == 1:
            atom_keys.append(atom_key)
        else:
            atom_keys.append(atom_key+"^"+str(power))
            
    return "*".join(sorted(atom_keys))
    

class CanonicalForm:
    def __init__(self):
        self.subforms = {}
    
    def generate_key(self):
#        return hash(frozenset(self.subforms.items()))
        return int(hashlib.md5(str(sorted(self.subforms.items())).encode()).hexdigest(), 16)
#        return int(hashlib.md5(str(self.subforms.items()).encode()).hexdigest(), 16)
#        return int(hashlib.md5(json.dumps( self.subforms ).encode()).hexdigest(), 16)
#        keyList = []
#        
#        for sub_key in self.subforms:
#            coeff = self.subforms[sub_key]
#            
#            new_key = str(sub_key)
#            
#            if coeff != 1:
#                new_key += "*"+str(coeff)
#            
#            keyList.append( new_key )
#            
#        return int(hashlib.md5(("+".join(sorted( keyList ))).encode()).hexdigest(), 16)
    
    