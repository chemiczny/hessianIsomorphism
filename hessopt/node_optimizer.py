#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Mar 24 23:05:46 2020

@author: michal
"""
#import numpy as np
import math
from functools import reduce
from .canonical import CanonicalForm, multiply_forms, add_forms, subtract_forms
#import networkx as nx
from .form_manipulation import reduce_form
from random import randint

class DivisiblePolynomial:
    def __init__(self, gcd_mat, form, key_to_existing_nodes, estimate_profit = True):
        self.gcd_matrix = gcd_mat
        self.gcd_monomials = frozenset(self.gcd_matrix.keys())
        self.intermediate_monomials = frozenset([ ])
        self.results_monomials = set([])
        self.form = form
        self.key_to_node = key_to_existing_nodes
        
        for gcd_key in self.gcd_matrix:
            self.intermediate_monomials |= set( self.gcd_matrix[gcd_key].keys() )
            self.results_monomials |= set(self.gcd_matrix[gcd_key].values())
        
        if estimate_profit:
            self.profit = self.calc_profit()
        else:
            self.profit = None
            
        self.reduced_keys = set([])
        
    """
    Zakladamy, ze wejsciowy wielomian sklada sie z wielomianow, z ktorych kazdy ma jakies dzielniki
    Koszt wejsciowego wielomianu to n-1 dodawan i n mnozen, gdzie n to liczba monomianow
    
    Analogicznie oblicza sie koszt reszty z dzielenia. W przypadku dzielnika i dzielnej 
    liczymy tylko koszt dodawania. Problematycznie jest gdy dana forma juz gdzies wystepuje - 
    wowczas obliczenia dokladnego zysku wymagaloby czasochlonnej faktoryzacji
    """
    def calc_profit(self, additional_cost_free_forms = []): 
        quotient_form, divider_form, divisible_form, rest_form = find_polynomial_coeff(self.form, self, 1)
        rest_cost = 2*len(rest_form.subforms)-1
        result_monomials_cost = 2*len(divisible_form.subforms)-1
        gcd_cost = len(quotient_form.subforms)-1
        inter_cost = len( divider_form.subforms )-1
        
        rest_form_key = rest_form.generate_key()
        if rest_form_key in self.key_to_node or rest_form_key in additional_cost_free_forms:
            rest_cost = 0
            
        quotient_form_key = quotient_form.generate_key()
        if quotient_form_key in self.key_to_node or quotient_form_key in additional_cost_free_forms:
            gcd_cost = 0
            
        divider_form_key = divider_form.generate_key()
        if divider_form_key in self.key_to_node or divider_form_key in additional_cost_free_forms:
            inter_cost = 0
            
        divisible_form_key = divisible_form.generate_key()
        if divisible_form_key in self.key_to_node or divisible_form_key in additional_cost_free_forms:
            inter_cost = 0
            gcd_cost = 0
        
        return result_monomials_cost - gcd_cost - inter_cost - rest_cost 
    
    def get_forms(self):
        return find_polynomial_coeff(self.form, self, 1)
    
    def generate_reduced_keys(self):
        self.reduced_keys = set([])
        quotient_form, divider_form, divisible_form, rest_form = find_polynomial_coeff(self.form, self, 1)
        
        if len(quotient_form.subforms) > 1:
            quotient_reduced = reduce_form(quotient_form)
            self.reduced_keys.add(quotient_form.generate_key())
            
        if len(divider_form.subforms) > 1:
            divider_reduced = reduce_form(divider_form)
            self.reduced_keys.add(divider_form.generate_key())
            
        if len(divisible_form.subforms) > 1:
            divisible_reduced = reduce_form(divisible_form)
            self.reduced_keys.add(divisible_form.generate_key())
        
        if len(rest_form.subforms) > 1:
            rest_reduced = reduce_form(rest_form)
            self.reduced_keys.add(rest_form.generate_key())
        
    
def fuse_divisible_polynomials(pol1, pol2):
    common_intermediates = pol1.intermediate_monomials & pol2.intermediate_monomials
    
    if not common_intermediates:
        return None
    
    new_gcd_matrix = {}
    
    for gcd in pol1.gcd_matrix:
        for intermediate in pol1.gcd_matrix[gcd]:
            if intermediate in common_intermediates:
                if not gcd in new_gcd_matrix:
                    new_gcd_matrix[gcd] = {}
                    
                new_gcd_matrix[gcd][intermediate] = pol1.gcd_matrix[gcd][intermediate]
                
    for gcd in pol2.gcd_matrix:
        for intermediate in pol2.gcd_matrix[gcd]:
            if intermediate in common_intermediates:
                if not gcd in new_gcd_matrix:
                    new_gcd_matrix[gcd] = {}
                    
                new_gcd_matrix[gcd][intermediate] = pol2.gcd_matrix[gcd][intermediate]
                
    return DivisiblePolynomial(new_gcd_matrix, pol1.form, pol1.key_to_node)
        
class OptimizationResult:
    def __init__(self):
        self.dividing_was_possible = False
        self.quotient_form = None
        self.divider_form = None
        self.divisible_form = None
        self.remainder_form = None
        self.relatively_primes = []
        self.gcd_keys = None

class NodeOptimizer:
    def __init__(self, node_form, log_name, key_to_existing_node):
        self.form = node_form
        self.log_name = log_name
        self.key_to_existing_node = key_to_existing_node
        #lista obiektow DivisiblePolynomial
        self.potential_solutions = []
        
    def log(self, log_text):
        lf = open(self.log_name, 'a')
        lf.write(log_text+"\n")
        lf.close()
        
    def generate_reduced_keys(self):
        for sol in self.potential_solutions:
            sol.generate_reduced_keys()
        
    def find_potential_solutions(self):
        self.log("Optimizing node: start")
        
        if len(self.form.subforms) == 1:
            self.optimize_monomial_node()
            
#            divider_form = 
        
        
#        gcdSubforms = reduce( math.gcd, list(self.form.subforms.keys()) )
        
#        if gcdSubforms != 1:
#            self.log("Common divider for all subforms! "+ str(gcdSubforms))
##            return
#        else:
#            self.log("There is no common divider for all subforms!")
        
        gcd_subforms_pairs =set([])
        subform_keys = list(self.form.subforms.keys())
        #znalezienie wszystkich najwiekszych wspolnych dzielnikow
        for i , sub_key1 in enumerate(subform_keys):
            for sub_key2 in subform_keys[i+1:]:
                gcd_subforms_pairs.add( math.gcd(sub_key1, sub_key2) )
                
        mono_gcd_dict = {}
        
        #znalezeinie co wychodzi po podzieleniu kolejnychw yrazen przez dzielniki
        for sub_gcd in gcd_subforms_pairs:
            new_row = {}
            new_row[sub_gcd] = {}
            for sub_key in subform_keys:
                if sub_key % sub_gcd == 0:
                    intermediate = sub_key // sub_gcd
                    new_row[sub_gcd][intermediate] = sub_key
                    
#                    if sub_key*sub_gcd != 
                    
            mono_gcd_dict[sub_gcd] = DivisiblePolynomial(new_row, self.form, self.key_to_existing_node) 
            
        processed_polynomials = []
        used_intermediates = set([])
        queue = list(mono_gcd_dict.values())
        self.gcd_keys = frozenset(mono_gcd_dict.keys())
        
        unit_polynomial = frozenset([1])
        
        while queue:
            new_queue = []
            for poly in queue:
                monomials_to_fuse = self.gcd_keys - poly.gcd_monomials
                
                if poly.intermediate_monomials != unit_polynomial and poly.gcd_monomials != unit_polynomial:
                    processed_polynomials.append(poly)
                
                for m in monomials_to_fuse:
                    new_poly = fuse_divisible_polynomials(poly, mono_gcd_dict[m]  )
                    if new_poly != None:
                        if not new_poly.intermediate_monomials in used_intermediates:
                            new_queue.append(new_poly)
                            used_intermediates.add(new_poly.intermediate_monomials)
#                            used_intermediates.add(new_poly.gcd_monomials)
            
            queue = new_queue
            
        self.potential_solutions = processed_polynomials
        
    """
    return: polynomial was devided, quotient form, divider form, divisible form, remainder form
    """
    def optimize(self):
        self.find_potential_solutions()
        
        unit_polynomial = frozenset([1])
        
        optimization_result = OptimizationResult()
        
        if not self.potential_solutions:
            optimization_result.dividing_was_possible = False
#            print("nie znaleziono zadnych rozwiazan!")
#            print(self.form.subforms)
            if not optimization_result.relatively_primes:
                for sub_key in self.form.subforms:
                    new_form = CanonicalForm()
                    new_form.subforms[sub_key] = self.form.subforms[sub_key]
                    optimization_result.relatively_primes.append(new_form)
                
            return optimization_result
        
        if self.gcd_keys == unit_polynomial:
            optimization_result.dividing_was_possible = False
            
            for sub_key in self.form.subforms:
                new_form = CanonicalForm()
                new_form.subforms[sub_key] = self.form.subforms[sub_key]
                optimization_result.relatively_primes.append(new_form)
                
            return optimization_result
        
        best_polynomial = max(self.potential_solutions, key = lambda item: item.profit)
        gcd_coeff = reduce(math.gcd, list(self.form.subforms.values()) )
        
        quotient_form, divider_form, divisible_form, rest_form = find_polynomial_coeff(self.form, best_polynomial, gcd_coeff)
        
        optimization_result.dividing_was_possible = True
        optimization_result.quotient_form = quotient_form
        optimization_result.divider_form = divider_form
        optimization_result.divisible_form = divisible_form
        optimization_result.remainder_form = rest_form
#        if len( best_polynomial.results_monomials ) < len(best_polynomial.gcd_monomials)*len(best_polynomial.intermediate_monomials):
#        print(15*"#")
#        print("Found best solution from ", len(processed_polynomials))
#        print("Highest profit: ", best_polynomial.profit)
#        print("Full form len: ", len(self.form.subforms))
#        print("Best poly describes: ", len(best_polynomial.results_monomials))
#        print("Using polynomials of size: ", len(best_polynomial.gcd_monomials), " and ",len(best_polynomial.intermediate_monomials))
        return optimization_result
                    
    def optimize_monomial_node(self):
        raise Exception("Not implemented!")
        
def find_polynomial_coeff(form, poly, gcd_coeff):
#        remainder_form = CanonicalForm()
    #inicjalizacja wartosci
    quotient_form = CanonicalForm()
    divider_form = CanonicalForm()
    
#    if len(poly.intermediate_monomials) > len(poly.gcd_monomials):
#        reverseGcdMat = {}
#        
#        for gcd_key in poly.gcd_matrix:
#            for inter_key in poly.gcd_matrix[gcd_key]:
#                res_key = poly.gcd_matrix[gcd_key][inter_key]
#                
#                if not inter_key in reverseGcdMat:
#                    reverseGcdMat[inter_key] = {}
#                 
#                reverseGcdMat[inter_key][gcd_key] = res_key
#                
#        poly = DivisiblePolynomial(reverseGcdMat, form)
                
    
    for sub_key in poly.gcd_monomials:
        divider_form.subforms[sub_key] = None
        
    for sub_key in poly.intermediate_monomials:
        quotient_form.subforms[sub_key] = None
        
    #znalezienie wynikow zaleznych tylko i wylacznie od pojedynczych intermediatow
    intermediate_to_results = {}
    
    for divider_key in poly.gcd_matrix:
        for inter_key in poly.gcd_matrix[divider_key]:
            if not inter_key in intermediate_to_results:
                intermediate_to_results[inter_key] = set([])
                
            intermediate_to_results[inter_key].add(poly.gcd_matrix[divider_key][inter_key])
            
    intermediate_to_unique_results ={}
    
    for inter_key in intermediate_to_results:
        unique_inters = intermediate_to_results[inter_key]
        other_inters = set(intermediate_to_results.keys())
        other_inters.remove(inter_key)
        
        for other_inter in other_inters:
            unique_inters -= intermediate_to_results[other_inter]
            
        intermediate_to_unique_results[inter_key] = unique_inters
        
    #okreslenie wartosci intermediatow
    
    for intermediate in intermediate_to_unique_results:
        unique_res_coeffs = [ form.subforms[sub_key] for sub_key in intermediate_to_unique_results[intermediate] ]
#        print(unique_res_coeffs)
        new_coeff = 1
        if unique_res_coeffs:
            new_coeff = reduce(math.gcd, unique_res_coeffs)
        quotient_form.subforms[intermediate] = new_coeff
        
    #okreslenie wartosci dzielnikow
    
    for gcd_key in poly.gcd_matrix:
        for inter_key in poly.gcd_matrix[gcd_key]:
            res_key = poly.gcd_matrix[gcd_key][inter_key]
            if res_key in intermediate_to_unique_results[inter_key]:
                b= form.subforms[res_key]//quotient_form.subforms[inter_key]
#                if b > 1:
#                    print("lol")
#                    divider_form.subforms[gcd_key] = randint( 1, b )
#                else:
                divider_form.subforms[gcd_key] = b
#                divider_form.subforms[gcd_key] = form.subforms[res_key]//quotient_form.subforms[inter_key]
        
    divisible_form = multiply_forms(quotient_form, divider_form)
    rest_form = subtract_forms(form, divisible_form)
    
#    testForm = add_forms(rest_form, divisible_form)
#    if form.generate_key() != testForm.generate_key():
#        raise Exception("Simplyfied form is not identical to source form!")
    #wiecej info
#        print(15*"#")
#        print("Full form len: ", len(self.form.subforms))
#        print("Divisible describes: ", len(divisible_form.subforms))
#        print("By multipling: ", len(quotient_form.subforms), " and ", len(divider_form.subforms))
#        print("Rest size: ", len(rest_form.subforms))
        
    return quotient_form, divider_form, divisible_form, rest_form