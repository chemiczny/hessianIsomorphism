#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Apr 24 13:07:18 2020

@author: michal
"""
import math
from functools import reduce
from .canonical import CanonicalForm

class PotentialFormAdd:
    def __init__(self):
        #zawiera tylko ta czesc subform, ktore jest zbudowana z dostepnych monomianow
        self.node_to_subforms = {}
        self.monomials = set([])
        self.nodes = set([])
        self.monomials_cost = {}
        
    #poza wartoscia zysku zwracac minimalna ilosc informacji potrzebna do
    #wykonania zmian w grafie
    def get_maximum_profit_form(self, canonical_to_node, reduced_to_nodes, graph):
        reduced_local_to_nodes, reduced_local_to_form = self.cluster_subforms()
        
        max_profit = 0
        best_key = None
        for cluster_key in reduced_local_to_nodes:
            new_profit = self.calculate_cluster_profit(cluster_key, reduced_local_to_nodes, reduced_local_to_form, canonical_to_node, reduced_to_nodes, graph )
            if new_profit > max_profit:
                max_profit = new_profit
                best_key = cluster_key
            
        return max_profit, best_key, reduced_local_to_form, reduced_local_to_nodes
    
    #wygenerowac wszystkie mozliwe zestawy form zredukowanych - zakladajac, ze zawieraja wszystkie
    #monomiany w zakresie formy potencjalnej. Czyli dzieli wspolczynniki monomianow z danego wierzcholka
    #przez ich najwiekszy wspolny dzielnik i zapisuje
    def cluster_subforms(self):
        #zmienic na generacje kluczy zredukowanych form
        reduced_key_to_nodes = {}
        sub_key_list = list( self.monomials )
        reduced_key_to_form = {}
        
        for node in self.node_to_subforms:
            coeffs = []
            for sub_key in sub_key_list:
                coeffs.append(self.node_to_subforms[node][sub_key])
                
            gcd = reduce(math.gcd, coeffs)
            if gcd != 1:
                form = CanonicalForm()
                subforms = self.node_to_subforms[node]
                for sub_key in subforms:
                    form.subforms[sub_key] = subforms[sub_key] // gcd
                    
                reduced_key = form.generate_key()
            else:
                form = CanonicalForm()
                form.subforms = self.node_to_subforms[node]
                reduced_key = form.generate_key()
                
            if reduced_key in reduced_key_to_nodes:
                reduced_key_to_nodes[reduced_key].add(node)
            else:
                reduced_key_to_nodes[reduced_key] = set([ node ])
                reduced_key_to_form[reduced_key] = form
#                
        return reduced_key_to_nodes, reduced_key_to_form
    
    def calculate_cluster_profit(self, primitive_key, reduced_local_to_nodes, reduced_local_to_form, canonical_to_node, reduced_to_nodes_ex, graph):
        all_monomial_cost = sum(self.monomials_cost.values())
        primitive_cost = 0
        primitive_source = set([])
        current_cluster = set( reduced_local_to_nodes[primitive_key] )
        clean_removals = len(current_cluster)
        
        if primitive_key in canonical_to_node:
            primitive_cost = 0
            primitive_source.add( canonical_to_node[primitive_key] )
            
            if canonical_to_node[primitive_key] in current_cluster:
                clean_removals -= 1
            
        elif primitive_key in reduced_to_nodes_ex:
            primitive_cost += 1
            primitive_source |= reduced_to_nodes_ex[primitive_key]
        else:
            primitive_cost += all_monomial_cost
            primitive_source |= current_cluster
            
        
        common_nodes = current_cluster & primitive_source
        
        actual_profit = -primitive_cost
        if common_nodes:
            base_node = common_nodes.pop()
        else:
            base_node = primitive_source.pop()
            
        actual_profit += clean_removals * all_monomial_cost
        analysed_form = reduced_local_to_form[primitive_key]
        
        highest_profit = 0
#        for reduced_key in reduced_local_to_form:
#            if reduced_key == primitive_key:
#                continue
#            
#            ratio2monomials = {}
#            
#            for key in analysed_form.subforms:
#                ratio = "{}:{}".format( analysed_form.subforms[key], reduced_local_to_form[reduced_key].subforms[key] )
#                
#                if ratio in ratio2monomials:
#                    ratio2monomials[ratio].append(key)
#                else:
#                    ratio2monomials[ratio] = [key]
#                    
#            
#            highestSubProfit = 0
#            for ratio in ratio2monomials:
#                new_profit = 0
#                for monomial in ratio2monomials[ratio]:
#                    new_profit += self.monomials_cost[monomial]
#                    
#                if new_profit > highestSubProfit:
#                    highestSubProfit = new_profit
#                    
#            highest_profit += highestSubProfit
            
        actual_profit += highest_profit
        
        return actual_profit
        
    
def merge_potential_form_add(form1, form2):
    common_monomials = form1.monomials & form2.monomials
    
    if not common_monomials:
        return None
    
    if form1.nodes <= form2.nodes:
        return form1
    elif form1.nodes >= form2.nodes:
        return form2
    
    new_potential_form = PotentialFormAdd()
    new_potential_form.monomials = common_monomials
    
    new_potential_form.nodes = form1.nodes | form2.nodes
    
    for m in common_monomials:
        new_potential_form.monomials_cost[m] = form1.monomials_cost[m]
        
    for node in form1.node_to_subforms:
        new_potential_form.node_to_subforms[node] = {}
        for sub_key in common_monomials:
            new_potential_form.node_to_subforms[node][sub_key] = form1.node_to_subforms[node][sub_key]
            
    unique_form_to_nodes = new_potential_form.nodes - form1.nodes
    
    for node in unique_form_to_nodes:
        new_potential_form.node_to_subforms[node] = {}
        for sub_key in common_monomials:
            new_potential_form.node_to_subforms[node][sub_key] = form2.node_to_subforms[node][sub_key]
    
    return new_potential_form
    
class PotentialFormMult:
    def __init__(self):
        #id uzytych wierzcholkow
        self.used_nodes = set([])
        #wartosci to obiekty DivisiblePolynomial
        self.node_to_polynomial_decomposition = {}
        self.all_reduced_keys = set([])
        
    """ Poki co szybkie i niedokladne rozwiazanie
    """
    def calc_profit(self):
        total_profit = 0
        
        for node in self.node_to_polynomial_decomposition:
            total_profit = self.node_to_polynomial_decomposition[node].calc_profit(self.all_reduced_keys)
            
        return total_profit