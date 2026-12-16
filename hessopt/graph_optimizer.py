#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon May 20 10:50:32 2019

@author: michal
"""
from .graph_parser import GraphParser
from time import time
import networkx as nx
from copy import deepcopy
#import matplotlib.pyplot as plt
#from math import ceil, sqrt
from collections import defaultdict
from .canonical import CanonicalForm
from .graph_analyser import GraphAnalyser
from .node_optimizer import NodeOptimizer
from .canonical import add_forms, multiply_forms, subtract_forms
from itertools import combinations
from collections import defaultdict
from .form_manipulation import prime_factorization, generate_sub_key_to_atom_dist, cauchy_schwarz_test
from .potential_forms import PotentialFormAdd, PotentialFormMult, merge_potential_form_add

def merge_node_optimizers(node_optimizer1, node1, node_optimizer2, node2):
    potential_forms = []
    
    for sol1 in node_optimizer1.potential_solutions:
        for sol2 in node_optimizer2.potential_solutions:
            common_reduced_keys = sol1.reduced_keys & sol2.reduced_keys
            
            if not common_reduced_keys:
                continue
            
            new_potential_form = PotentialFormMult()
            new_potential_form.used_nodes.add(node1)
            new_potential_form.used_nodes.add(node2)
            
            new_potential_form.node_to_polynomial_decomposition[node1] = sol1
            new_potential_form.node_to_polynomial_decomposition[node2] = sol2
            
            new_potential_form.all_reduced_keys = sol1.reduced_keys | sol2.reduced_keys
            
            potential_forms.append(new_potential_form)
        
    return potential_forms

def merge_node_optimizer_with_potential_form_mult(node_optimizer, node, potential_form_mult):
    if node in potential_form_mult.used_nodes:
        return
    
    potential_forms= []
    
    for sol in node_optimizer.potential_solutions:
        common_reduced_keys = sol.reduced_keys & potential_form_mult.all_reduced_keys
        
        if not common_reduced_keys:
            continue
        
        new_potential_form = PotentialFormMult()
        
        new_potential_form.used_nodes = potential_form_mult.used_nodes | set([node])
        new_potential_form.all_reduced_keys = sol.reduced_keys | potential_form_mult.all_reduced_keys
        
        new_potential_form.node_to_polynomial_decomposition[node] = sol
        for node in potential_form_mult.node_to_polynomial_decomposition:
            new_potential_form.node_to_polynomial_decomposition[node] = potential_form_mult.node_to_polynomial_decomposition[node]
            
            
        potential_forms.append(new_potential_form)
        
    return potential_forms

def merge_potential_form_mult_with_divisible_polynomial( potential_form_mult, divisible_polynomial, node ):
    common_reduced_keys = divisible_polynomial.reduced_keys & potential_form_mult.all_reduced_keys
        
    if not common_reduced_keys and len(potential_form_mult.all_reduced_keys) > 0:
        raise Exception("No common monomials!")
    
    new_potential_form = PotentialFormMult()
    
    new_potential_form.used_nodes = potential_form_mult.used_nodes | set([node])
    new_potential_form.all_reduced_keys = divisible_polynomial.reduced_keys | potential_form_mult.all_reduced_keys
    
    new_potential_form.node_to_polynomial_decomposition[node] = divisible_polynomial
    for node in potential_form_mult.node_to_polynomial_decomposition:
        new_potential_form.node_to_polynomial_decomposition[node] = potential_form_mult.node_to_polynomial_decomposition[node]
        
    return new_potential_form

class GraphOptimizer(GraphParser, GraphAnalyser):
    def __init__(self, source = None, last_line = None, variables_to_freeze = []):
        GraphParser.__init__(self, source, last_line, variables_to_freeze)
        
        self.nodes_to_expand = []
        self.monomial_key_to_node = {}
        
        self.existing_forms = {}
        self.potential_forms_add = {}
        self.node_to_potential_form_add = {}
        self.potential_forms_mult = {}
        self.monomial_cost = {}
    
    def find_cluster_subgraphs(self, acceptable_operators = [ "+", "-", "*", None ], acceptable_kinds = [ "middle" , "integer" ], minimum_size = 2, minimum_cost = 0 ):
        sorted_nodes = list(reversed(list( nx.topological_sort(self.graph) )))
        
        verified_nodes = set([])
        clusters = []
        cluster_sizes = []
        nodes_in_clusters = 0
        max_size = 0
        
        for node in sorted_nodes:
            
            node_kind = self.graph.nodes[node]["kind"]
            node_operator = None
            
            if not node_kind in [ "input", "integer" ]:
                node_operator = self.graph.nodes[node]["operator"]
                
            if not node_operator in acceptable_operators:
                continue
            
            if not node_kind in acceptable_kinds:
                continue
            
            if node in verified_nodes:
                continue
            
            new_cluster = [ node ]
            new_cluster_set = set(new_cluster)
            
            queue = list(self.graph.predecessors(node))
            cluster_cost = len(queue) -1
            
            while queue:
                cluster_candidate = queue.pop(0)
                
                candidate_kind = self.graph.nodes[cluster_candidate]["kind"]
                candidate_operator = None
                
                if not candidate_kind in [ "input", "integer"]:
                    candidate_operator = self.graph.nodes[cluster_candidate]["operator"]
                
                if not candidate_kind in acceptable_kinds:
                    continue
                
                if not candidate_operator in acceptable_operators:
                    continue
                
                candidate_successors = set( self.graph.successors(cluster_candidate) )
                candidate_predecessors = list(self.graph.predecessors(cluster_candidate))
                
                if len(candidate_successors - new_cluster_set) > 0:
                    continue
                
                if not cluster_candidate in new_cluster_set:
                    new_cluster.append(cluster_candidate)
                    new_cluster_set.add(cluster_candidate)
                    cluster_cost += len(candidate_predecessors) - 1
                
                for p in candidate_predecessors:
                    queue.append(p)
                
            if len(new_cluster) >= minimum_size and cluster_cost >= minimum_cost:
                clusters.append(new_cluster)
                cluster_sizes.append(len(new_cluster))
                verified_nodes |= new_cluster_set
                nodes_in_clusters += len(new_cluster)
                max_size = max(max_size, len(new_cluster))
                
        print("Found ", len(clusters), " clusters")
        print("Nodes in cluster: ", nodes_in_clusters)
        print("Max size: ", max_size)
        return clusters
#        plt.figure()
#        n, bins, patches = plt.hist(cluster_sizes, 150, density=False, facecolor='g', alpha=0.75)
#
#
#        plt.xlabel('Cluster size')
#        plt.ylabel('Number of occurences')
#        plt.title('Acceptable operators: '+str(acceptable_operators))
#        plt.grid(True)
#        plt.show()
        
    def find_alternative_path(self):
        print("Searching for alterntives paths...")
        clusters = self.find_cluster_subgraphs(acceptable_operators = [ "+", "-", "*" ], acceptable_kinds = [ "middle"  ], minimum_size = 1, minimum_cost = 4 )
#        allClusterNodes = set([])

        
#        for c in clusters:
#            allClusterNodes |= set(c[1:])
            
        bases_found = 0
        full_vectors_found = 0
        
        for c in clusters:
            root = c[0]
        
            root_subform_set = set(self.graph.nodes[root]["form"].subforms.keys())
            forbidden_nodes = set(c) | self.get_all_successors(root)
            
            full_vectors, potential_base = self.find_subset_forms(root_subform_set, forbidden_nodes )
            
            if potential_base or full_vectors:
                bases_found += 1
                
            if full_vectors:
                full_vectors_found += 1
                
        print("Found potential bases for ", bases_found , " of ", len(clusters))
        print("Found full vectors bases for ", full_vectors_found , " of ", len(clusters)) 
        
    def find_alternative_path_prot(self):
        self.log("Searching for alterntives paths...")
            
        bases_found = 0
        full_vectors_found = 0
        chances = 0
        linear_dependency = 0
        integer_nodes = self.get_all_integer_nodes()
        self.log("All nodes: "+str( len(self.graph.nodes()) ) )
        
        nodes_to_dependent_vectors = {}
        prime_key_to_possible_nodes = {}
        
        for i, n in enumerate(self.graph.nodes):
            if i % 200 == 0:
                self.log(str(i))
                
            
            if not "operator" in self.graph.nodes[n]:
                continue
        
            operator = self.graph.nodes[n]["operator"]
            
            if not operator in [ "+", "-", "*" ]:
                continue
        
            chances += 1
            root_subform = self.graph.nodes[n]["form"].subforms
            forbidden_nodes = set( self.graph.predecessors(n) ) | self.get_all_successors(n)
            forbidden_nodes.add(n)
            
            prime_predecessors, prime_key = self.get_prime_predecessors(n)
            
            if prime_key in prime_key_to_possible_nodes:
                possible_nodes = prime_key_to_possible_nodes[prime_key]
            else:
                prime_predecessors |= integer_nodes
                possible_nodes = self.get_all_pure_successors(prime_predecessors)
                prime_key_to_possible_nodes[prime_key ] = possible_nodes
            
            full_vectors, potential_base, linear_dependent = self.find_subset_forms(root_subform, forbidden_nodes, possible_nodes )
            
            if potential_base or full_vectors:
                bases_found += 1
                
            if full_vectors:
                full_vectors_found += 1
                
            if linear_dependent:
                nodes_to_dependent_vectors[n] = linear_dependent
                linear_dependency += 1
                # break
            
                
        self.log("Found potential bases for "+ str(bases_found) + " of " + str(chances))
        self.log("Found full vectors bases for " + str(full_vectors_found) + " of " + str(chances)) 
        self.log("Linear dependency for " + str(linear_dependency) + " of " + str(chances))
        nodes_to_dependent_vectors = self.use_linear_dependency( nodes_to_dependent_vectors, only_integers = True )
        self.use_linear_dependency( nodes_to_dependent_vectors, only_integers = False )

    def use_linear_dependency( self, node_to_linear_dependent, only_integers = False ):
        node_to_delete = []
        for node in node_to_linear_dependent:
            replacements = node_to_linear_dependent[node]

            replacement, coefficient, is_integer = self.find_best_replacement(node, replacements)

            if not replacement:
                continue

            if is_integer:
                mult_node_name = str(coefficient)
                if not mult_node_name in self.graph.nodes:
                    self.graph.add_node(mult_node_name, variable = mult_node_name, kind = "integer", level = 0)
                    self.create_integer_form(mult_node_name, coefficient)

            else:
                if only_integers:
                    continue

                mult_node_name = coefficient
                if not mult_node_name in self.graph.nodes:
                    self.graph.add_node(mult_node_name, variable = mult_node_name, kind = "input", level = 0)
                    self.create_prime_form(mult_node_name)

            new_node = self.insert_new_operator( "*", [ replacement, mult_node_name ] , "infix",force_new_node = True )
            self.replace_node( node, new_node )
            node_to_delete.append(node)

        for n in node_to_delete:
            del node_to_linear_dependent[n]

        return node_to_linear_dependent

    def get_all_integer_nodes(self):
        integer_nodes = set([])
        
        for node in self.graph.nodes:
            if self.graph.nodes[node]["kind"] == "integer":
                integer_nodes.add(node)
                
        return integer_nodes

    def find_best_replacement(self, node, replacements):
        is_integer = False

        sub_key = list(self.graph.nodes[node]["form"].subforms.keys())[0]
        sub_coeff = self.graph.nodes[node]["form"].subforms[sub_key]
        best_repl = None
        coeff = None

        for rep in replacements:
            if not rep in self.graph.nodes:
                continue

            candidate_coeff = self.graph.nodes[rep]["form"].subforms[sub_key]

            if sub_coeff % candidate_coeff == 0:
                is_integer = True
                best_repl = rep
                coeff = sub_coeff // candidate_coeff
                break

            best_repl = rep
            coeff = str(sub_coeff)+"./"+str(candidate_coeff) + "."

        return best_repl, coeff, is_integer
            
    def get_all_successors(self, node):
        queue = set(self.graph.successors(node))
        all_successors = deepcopy(queue)
        
        while queue:
            new_node = queue.pop()
            
            new_successors = set(self.graph.successors(new_node))
            all_successors |= new_successors
            queue |= new_successors
            
        return all_successors
    
    def get_all_successors_it(self, nodes):
        queue = set(nodes)
        for node in nodes:
            queue |= set(self.graph.successors(node))
        all_successors = deepcopy(queue)
        
        while queue:
            new_node = queue.pop()
            
            new_successors = set(self.graph.successors(new_node))
            all_successors |= new_successors
            queue |= new_successors
            
        return all_successors
    
    def get_all_pure_successors(self, nodes):
        queue = set(nodes)
        
        all_successors = set([])
        
        while queue:
            new_node = queue.pop()
            all_successors.add(new_node)
            
            new_successors = set(self.graph.successors(new_node))
            for s in new_successors:
                s_pred = set(self.graph.predecessors(s))
                
                if all_successors >= s_pred:
                    queue.add(s)
            
        return all_successors
    
    def get_prime_predecessors(self, node):
        form = self.graph.nodes[node]["form"]
        all_primes = set({})
        for sub_key in form.subforms:
            all_primes |= set(prime_factorization(sub_key, self.subform_factory.primes ).keys())
            
        prime_nodes = set([])
        prime_key = 1
        for p in all_primes:
            prime_nodes.add( self.subform_factory.subform_id_to_node[p] )
            prime_key *= p
            
        return prime_nodes, prime_key
        
    def find_subset_forms(self, subform_to_search, not_acceptable_nodes, possible_nodes = None ):
        perfect_match = []
        similar_nodes = []
        perfect_match = False
        all_coords = set([])
        subform_to_search_norm = self.subform_inner_product(subform_to_search, subform_to_search)
        subform_set_to_search = set( subform_to_search.keys() )
        linear_dependent_vectors = []

        if possible_nodes == None:
            possible_nodes = set(self.graph.nodes)

        acceptable_nodes = possible_nodes - not_acceptable_nodes
        for node in acceptable_nodes:
            
            subform = self.graph.nodes[node]["form"].subforms
            subform_set = set(subform.keys())
            
            if subform_set_to_search >= subform_set :
                all_coords |= subform_set
                similar_nodes.append(node)
            else:
                continue

            if cauchy_schwarz_test( subform_to_search, subform,  subform_to_search_norm):
                perfect_match = True
                linear_dependent_vectors.append(node)
                # break
        
            if len(subform_set_to_search) == len(all_coords):
                perfect_match = True
                # break
        
        return perfect_match, similar_nodes, linear_dependent_vectors
    
    def prepare_to_expand_output_nodes(self):
        self.actual_cycles = 0
        nodes_to_optimize = set([])
        nodes_to_remove = set([])
        operators_optim = set( [ "+", "-", "*" ] )
        to_stay = 0
        
        for node in self.graph.nodes:
            
            if self.graph.nodes[node]["kind"] in  [ "input", "integer" ]:
                to_stay+=1
                continue
            
            if not self.graph.nodes[node]["operator"] in operators_optim:
                to_stay+=1
                continue
            
            if self.graph.nodes[node]["kind"] == "output" :
                nodes_to_optimize.add(node)
                continue
            
            if node in self.subform_factory.node_to_subform_id:
                to_stay += 1
                continue
                
            successors = list(self.graph.successors(node))
            
            if all( [  self.graph.nodes[s]["operator"] in operators_optim for s in successors    ] ):
                nodes_to_remove.add(node)
            else:
                nodes_to_optimize.add(node)
                
        self.log("to remove: " + str( len(nodes_to_remove)) )
        self.log("to expand: " + str( len(nodes_to_optimize)) )
        self.log("to stay: "+ str(to_stay))
        
        for node in nodes_to_remove:
            canonical_key = self.graph.nodes[node]["canonical_key"]

            del self.key_to_unique_operator_nodes[canonical_key]
            
        self.graph.remove_nodes_from(nodes_to_remove)
        
        for n in nodes_to_optimize:
            predecessors = list(self.graph.predecessors(n))
            
            for p in predecessors:
                self.graph.remove_edge(p, n)
                
        return nodes_to_optimize
    
    def greedy_scheme(self):
        self.log("Greedy scheme: start")
        nodes_to_optimize = self.prepare_to_expand_output_nodes()
        
        expand_no = len(nodes_to_optimize)
        progress_step = int(0.05 * expand_no)
        next_log = 0
        for i,n in enumerate(nodes_to_optimize):
            if self.debug:
                print(40*"#")
                print("GREEDY EXPAND FOR NODE: ", n, self.graph.nodes[n]["variable"])
                
            if i >= next_log:
                self.log(str(i) + " of " + str(expand_no))
                next_log += progress_step

            self.greedy_expand(n)

        self.log("Greedy scheme: stop")
        
    def greedy_scheme_sum(self):
        self.log("Greedy scheme atom sum: start")
        nodes_to_optimize = self.prepare_to_expand_output_nodes()
        
        expand_no = len(nodes_to_optimize)
        progress_step = int(0.05 * expand_no)
        next_log = 0
        for i,n in enumerate(nodes_to_optimize):
            if self.debug:
                print(40*"#")
                print("GREEDY EXPAND FOR NODE: ", n, self.graph.nodes[n]["variable"])
                
            if i >= next_log:
                self.log(str(i) + " of " + str(expand_no))
                next_log += progress_step

            self.greedy_expand_sum(n)

        self.log("Greedy scheme atom sum: stop")
        
    def init_potential_forms_add(self):
        self.potential_forms_add = {}
        self.node_to_potential_form_add = {}
        
        node_to_primitive_potential_form = {}
        queue = []
        all_monomials = set()
        monomials_no = 0
        for node in self.nodes_to_expand:
            new_potential_form = PotentialFormAdd()
            new_potential_form.node_to_subforms[node] = self.graph.nodes[node]["form"].subforms
            new_monomials = set(self.graph.nodes[node]["form"].subforms.keys())
            new_potential_form.monomials = new_monomials
            new_potential_form.nodes.add(node)
            
            monomials_no += len(new_monomials)
            node_to_primitive_potential_form[node] = new_potential_form
            all_monomials |= new_monomials
            self.node_to_potential_form_add[node] = []
            
        print("Found ", monomials_no, " monomials")
        print("unique ones: ", len(all_monomials))
        self.monomial_cost = self.calc_cost_of_monomials_set(all_monomials)
        
        for n in node_to_primitive_potential_form:
            potential_form = node_to_primitive_potential_form[n]
            for m in potential_form.monomials:
                potential_form.monomials_cost[m] = self.monomial_cost[m]
                
            queue.append(potential_form)
            
        while queue:
            new_queue = []
            
            for potential_form in queue:
                other_nodes = self.nodes_to_expand - potential_form.nodes
                for other_node in other_nodes:
                    new_potential_form = merge_potential_form_add( potential_form, node_to_primitive_potential_form[other_node] )
                    
                    if new_potential_form != None:
                        new_queue.append(new_potential_form)
                #a moze frozenset juz w tworzenia?
                potential_form_key = frozenset(potential_form.monomials)
                if potential_form_key in self.potential_forms_add:
                    self.potential_forms_add[potential_form_key] = merge_potential_form_add( potential_form, self.potential_forms_add[potential_form_key] )
                else:
                    self.potential_forms_add[potential_form_key] = potential_form
                        
            queue = new_queue
                    
    def calc_cost_of_monomials_set(self, monomials):
        monomial_to_cost = {}
        for m in monomials:
            factors = prime_factorization(m, self.subform_factory.primes)
            cost = 0
            for f in factors:
                cost += factors[f]
                
            monomial_to_cost[m] = cost - 1
            
        return monomial_to_cost
    
    def update_potential_forms_add(self):
        pass
    
    def init_potential_forms_mult(self):
        self.potential_forms_mult = []
#        node2potentialForms = {}
#        monomialNodes2optimize = []
        node_mult_optimizers = {}
        reduced_key_to_node_to_poly = {}
        #rozklad na czynniki kazdego z wielomianow + grupowanie
        for node in self.nodes_to_expand:
            form = self.graph.nodes[node]["form"]
            if len(form.subforms) > 1:
                node_mult_optimizer = NodeOptimizer( form, self.scr_log, self.key_to_unique_operator_nodes )
                node_mult_optimizer.find_potential_solutions()
                node_mult_optimizer.generate_reduced_keys()
                if len(node_mult_optimizer.potential_solutions) > 0:
                    node_mult_optimizers[node] = {}
                
                for poly_id, poly in enumerate(node_mult_optimizer.potential_solutions):
                    node_mult_optimizers[node][poly_id] = poly
                    for key in poly.reduced_keys:
                        if not key in reduced_key_to_node_to_poly:
                            reduced_key_to_node_to_poly[key] = {}
                            
                        if not node in reduced_key_to_node_to_poly[key]:
                            reduced_key_to_node_to_poly[key][node] = set([])
                        
                        reduced_key_to_node_to_poly[key][node].add(poly_id)
                        
#            else:
#                pass
                
        available_nodes = set( node_mult_optimizers.keys() )
        actual_cluster = None
#        stats = defaultdict(int)
#        print("saldsal")
#        for key in reduced_key_to_node_to_poly:
#            stats[ len(reduced_key_to_node_to_poly[key]  ) ] += 1
#            if len(reduced_key_to_node_to_poly[key]) > 10:
#                print(key)
            
#        print(stats)
        
        queue = []
#        print("Do ogarniecia:")
#        print(len(reduced_key_to_node_to_poly))
        while reduced_key_to_node_to_poly:
            
            if actual_cluster == None:
#                print("zaczynam nowy klaster")
                selected_node = list(node_mult_optimizers.keys())[0]
                selected_poly = list(node_mult_optimizers[selected_node].keys())[0]
                
                actual_cluster = PotentialFormMult()
                seed = node_mult_optimizers[selected_node][selected_poly]
                queue = [ ( selected_node, seed) ]
                
                del node_mult_optimizers[selected_node][selected_poly]
                if not node_mult_optimizers[selected_node]:
                    del node_mult_optimizers[selected_node]
                    
                for key in seed.reduced_keys:
#                    print(key, selected_node, selected_poly)
                    reduced_key_to_node_to_poly[key][selected_node].remove(selected_poly)
                    
                    if  not reduced_key_to_node_to_poly[key][selected_node]:
                        del reduced_key_to_node_to_poly[key][selected_node]
                        
                    if not reduced_key_to_node_to_poly[key]:
                        del reduced_key_to_node_to_poly[key]
                
            used_nodes = set([])
            
            while queue:
                node, new_seed = queue.pop()
                used_nodes.add(node)
                keys_to_investigate = actual_cluster.all_reduced_keys | new_seed.reduced_keys
                actual_cluster = merge_potential_form_mult_with_divisible_polynomial(actual_cluster, new_seed, node)
                
                
                for key in keys_to_investigate:
                    if key in reduced_key_to_node_to_poly:
                        nodes_to_investigate = list(reduced_key_to_node_to_poly[key].keys())
                    else:
                        continue
                        
                    for new_node in nodes_to_investigate:
                        if new_node in used_nodes:
                            continue
                        
                        selected_poly_id = reduced_key_to_node_to_poly[key][new_node].pop()
                            
#                        print(new_node, selected_poly_id)
                        selected_poly = node_mult_optimizers[new_node][selected_poly_id]
                        del node_mult_optimizers[new_node][selected_poly_id]
                        if not node_mult_optimizers[new_node]:
                            del node_mult_optimizers[new_node]
                            
                        for key_to_delete in selected_poly.reduced_keys:
                            reduced_key_to_node_to_poly[key_to_delete][new_node].discard(selected_poly_id)
                            
                            if not reduced_key_to_node_to_poly[key_to_delete][new_node]:
                                del reduced_key_to_node_to_poly[key_to_delete][new_node]
                                
                            if not reduced_key_to_node_to_poly[key_to_delete]:
                                del reduced_key_to_node_to_poly[key_to_delete]
                            
                        queue.append( (new_node, selected_poly) )
#                        used_nodes.add(new_node)
                
            self.potential_forms_mult.append(actual_cluster)
            actual_cluster = None
#                print("queue sieze: ", len(queue))
            
        print("After clustering: ", len(self.potential_forms_mult))
                
        
    def calculate_reduced_forms(self):
        pass
    
    def update_potential_forms_mult(self):
        pass
        
    def greedy_scheme_global(self):
        self.log("Greedy scheme atom sum: start")
        self.nodes_to_expand = self.prepare_to_expand_output_nodes()
        #od razu ogarnac monomiany?
        
#        while True:
        for i in range(20):
            if len(self.nodes_to_expand) == 0:
                print("wierzcholki do ekspancji wyczerpane")
                break
            
            self.init_potential_forms_add()
            self.init_potential_forms_mult()
            
            max_add_profit = 0
            best_add_form = None
            add_cluster_key = None
            rl2form = None
            rl2nodes = None
            
            for key in self.potential_forms_add:
                max_profit, best_key, reduced_local_to_form, reduced_local_to_nodes = self.potential_forms_add[key].get_maximum_profit_form(self.key_to_unique_operator_nodes, {}, self.graph)
    
                if max_profit > max_add_profit:
#                    print("zysk")
                    max_add_profit = max_profit
                    best_add_form = key
                    add_cluster_key = best_key
                    rl2form = reduced_local_to_form
                    rl2nodes = reduced_local_to_nodes
                    
                    
            max_mult_profit = 0
            best_pot_form = None
            stats = defaultdict(int)
            for pot_form in self.potential_forms_mult:
                new_mult_profit = pot_form.calc_profit()
#                new_mult_profit = len(pot_form.used_nodes)
                stats[ len(pot_form.used_nodes) ] += 1
                if new_mult_profit > max_mult_profit:
                    max_mult_profit = new_mult_profit
                    best_pot_form = pot_form
                    
            print("STATSY!")
            print(stats)
            if max_add_profit == 0 and max_mult_profit == 0:
                print("brak profitu!")
                break
            
#            if False in self.nodes_to_expand:
#                print("dziwne rzeczy przed usem")
                
            print("add vs mult ", max_add_profit, max_mult_profit)
            if max_add_profit > max_mult_profit and False:
                self.use_potential_form_add(best_add_form,add_cluster_key, rl2form, rl2nodes )
            else:
                print("len formy mult")
                print(len(best_pot_form.used_nodes))
                self.use_potential_form_mult( best_pot_form )
            
#            if False in self.nodes_to_expand:
#                print("dziwne rzeczy po usie")
            
#        self.check_for_cycles("przed greedy expandem")
        for node in self.nodes_to_expand:
            self.greedy_expand_sum(node)
            
#        self.check_for_cycles("lol")
        
        
    def use_potential_form_add(self, potential_form_key, cluster_key, rl2form, rl2nodes):
        print("wykorzystuje znaleziony klaster sumy")
#        self.check_for_cycles("use_potential_form_add: start")
        selected_potential_form = self.potential_forms_add[potential_form_key]
        #znalezienie dobrego wierzcholka zrodloego
        print("Znaleziona forma do wyciagniecia: ")
        print( rl2form[cluster_key].subforms )
        print("wielkosc klastera: ")
        
        source_node = None
        need_to_generate_source = True
        scale = 1
        nodes_to_transform = rl2nodes[cluster_key]
        print(len(nodes_to_transform))
        
        if cluster_key in self.key_to_unique_operator_nodes:
            source_node = self.key_to_unique_operator_nodes[cluster_key]
            need_to_generate_source = False
            print("wierzcholek do uzycia")
            
            if source_node in nodes_to_transform:
                print("wierzcholek zrodlowy wsrod transformowanych!")
                nodes_to_transform.remove(source_node)
            
        elif cluster_key in rl2nodes:
            sources = rl2nodes[cluster_key]
            
            #zrodlo bez skalowania
            for s in sources:
                form = CanonicalForm()
                form.subforms = selected_potential_form.node_to_subforms[s]
                
                if form.generate_key() == cluster_key:
                    print("jest git")
                    source_node = s
                    sources.remove(s)
                    break
            else:    
                s = sources.pop()
                form = CanonicalForm()
                form.subforms = selected_potential_form.node_to_subforms[s]
                
                sub_key = list(form.subforms.keys()).pop()
                
                scale = form.subforms[sub_key] // rl2form[cluster_key].subforms[sub_key] 
                if scale < 1:
                    raise Exception("Scaling node less than 1!")
                source_node = s
                print("Wierzcholek ze skalowaniem")
                print(form.subforms[sub_key] , rl2form[cluster_key].subforms[sub_key] )
                print(scale)
#                if form.generate_key() != potential_form_key:
#                    raise Exception("Error while generating source node")
                
        print("generacje zrodla: ", need_to_generate_source)
        print("skalowanie", scale)
        if need_to_generate_source:
            if scale == 1:
                self.nodes_to_expand.remove( source_node )
                self.graph.nodes[source_node]["operator"] = "+"
                self.graph.nodes[source_node]["fix"] = "infix"
                new_canonical_form = subtract_forms( self.graph.nodes[source_node]["form"], rl2form[cluster_key] )
                new_node, already_existing = self.insert_new_operator_bottom_up( "unk", source_node, new_canonical_form )
                
                if not already_existing:
                    self.nodes_to_expand.add(new_node)
                
                source_node, rf_already_existing = self.insert_new_operator_bottom_up( "unk", source_node, rl2form[cluster_key] )
                if rf_already_existing:
                    raise Exception("This node should not exists until now!")
                else:
                    self.nodes_to_expand.add(source_node)
            else:
                reduced_form = rl2form[cluster_key]
                full_form = CanonicalForm()
                
                for key in reduced_form.subforms:
                    full_form.subforms[key] = scale * reduced_form.subforms[key]
                
                self.nodes_to_expand.remove( source_node )
                self.graph.nodes[source_node]["operator"] = "+"
                self.graph.nodes[source_node]["fix"] = "infix"
                new_canonical_form = subtract_forms( self.graph.nodes[source_node]["form"], full_form )
                new_node, already_existing = self.insert_new_operator_bottom_up( "unk", source_node, new_canonical_form )
                
                if not already_existing:
                    self.nodes_to_expand.add(new_node)
                
                full_form_node, full_already_existing = self.insert_new_operator_bottom_up( "*", source_node, full_form )
                
                if full_already_existing:
                    raise Exception("Full form exists: correct behauvior not implemented")
                    
                scale_form = self.create_integer_canonical(scale)
                scale_node = self.node_from_canonical(scale_form)
                
                if scale_node == None:
                    self.create_integer_form(str(scale), scale)
                    scale_node = str(scale)
                    
#                self.graph.add_edge( scale_node, full_form_node, fold = 1)
                self.add_edge_or_increase_fold(scale_node, full_form_node)
                
                source_node, rf_already_existing = self.insert_new_operator_bottom_up( "unk", full_form_node, rl2form[cluster_key] )
                
                if not rf_already_existing:
                    self.nodes_to_expand.add(source_node)
            
#        self.check_for_cycles("use_potential_form_add: po generacji zrodla "+str(need_to_generate_source))
        
        
        form_to_insert = rl2form[cluster_key]
        selected_key = list(form_to_insert.subforms.keys())[0]
        for n in nodes_to_transform:
            self.nodes_to_expand.remove(n)
            
            scale = selected_potential_form.node_to_subforms[n][selected_key] // form_to_insert.subforms[selected_key]
            self.graph.nodes[n]["operator"] = "+"
            self.graph.nodes[n]["fix"] = "infix"
                
            if scale == 1:
                new_form = subtract_forms(self.graph.nodes[n]["form"], form_to_insert)
                
                rest_node, rest_existing = self.insert_new_operator_bottom_up( "unk", n, new_form )
                if not rest_existing:
                    self.nodes_to_expand.add(rest_node)
                    
                self.add_edge_or_increase_fold(source_node, n)
                
                
            else:
                full_form = CanonicalForm()
                
                for key in form_to_insert.subforms:
                    full_form.subforms[key] = scale * form_to_insert.subforms[key]
                    
                rest_form =subtract_forms(self.graph.nodes[n]["form"], full_form)
                
                rest_node, rest_existing = self.insert_new_operator_bottom_up( "unk", n, rest_form )
                if not rest_existing:
                    self.nodes_to_expand.add(rest_node)  
                    
                scaled_node, scaled_exists = self.insert_new_operator_bottom_up( "*", n, full_form )
                
                if scaled_exists:
                    continue
                
                scale_form = self.create_integer_canonical(scale)
                scale_node = self.node_from_canonical(scale_form)
                
                if scale_node == None:
                    self.create_integer_form(str(scale), scale)
                    scale_node = str(scale)
                    
                self.add_edge_or_increase_fold(scale_node, scaled_node)
                self.add_edge_or_increase_fold(source_node, scaled_node)
                
#        self.check_for_cycles("use_potential_form_add: finish ")
        
    def greedy_global_iteration(self):
        pass

                
    def get_most_common_atom(self, node, form, subform_key_to_atom_distribution,  atom_distribution = None):
        atoms_occurrence = defaultdict(int)
        
        for sub_key in form.subforms:
            for atom in subform_key_to_atom_distribution[sub_key]:
                atoms_occurrence[atom] += 1
                
        if len(atoms_occurrence) == 0 and len(form.subforms) == 1:
            subform_key = list( form.subforms.keys() )[0]
            coeff = form.subforms[subform_key]
            self.create_integer_form(node, coeff)
            self.graph.nodes[node]["kind"] = "integer"
            self.graph.nodes[node]["variable"] = str(coeff)
            return
                
        if len(atoms_occurrence) == 1 and len(form.subforms) == 1:
            
            subform_key = list( form.subforms.keys() )[0]
            prime_key =  list( atoms_occurrence.keys() )[0] 
            
            atom_power = subform_key_to_atom_distribution[subform_key][prime_key]
            prime_node = self.subform_factory.subform_id_to_node[ prime_key ]
            if atom_power == 1:
                coeff = form.subforms[subform_key]
                if self.debug:
                    print("znaleziono forma skladajaca sie z dokladnie jednego atomu")
                    print(prime_key)
                    print("z wspolczynnikiem: ", coeff)
                
                if prime_key == 1:
                    raise Exception("Node with subform key equal to one!")
#                    self.create_integer_form(node, coeff)
#                    self.graph.nodes[node]["kind"] = "integer"
                    
#                if coeff == 1:
#                    return
                
                node_name = str(coeff)
                if not node_name in self.graph.nodes:
                    self.graph.add_node(node_name, variable = node_name, kind = "integer", level = 0)
                    self.create_integer_form(node_name, coeff)
                    
                self.graph.nodes[node]["operator"] = "*"
                self.graph.nodes[node]["fix"] = "infix"
                self.graph.nodes[node]["symmetric"] = True

                self.add_edge_or_increase_fold(node_name, node)
                
                if not prime_node in self.graph.nodes:
                    print("nie znaleziono formy pierwszej w grafie! ", prime_key)
                    raise Exception("nie znaleziono formy pierwszej w grafie! ")
                    
                
                
                self.add_edge_or_increase_fold(prime_node, node)
                return

        if not atoms_occurrence:
            return None
            
        return sorted(atoms_occurrence.items(), key=lambda item: item[1])[-1][0]
        
    def divide_form_by_atom(self, node, form, most_common_atom, subform_key_to_atom_distribution):
        divided_subforms = {}
        divided_atom_distribution = {}
        rest_subforms = {}
        rest_atom_distribution = {}
        quotient_subforms = {}
        quotient_atom_distribution = {}
        
        for sub_key in subform_key_to_atom_distribution:
            atom_distribution = subform_key_to_atom_distribution[sub_key]
            if most_common_atom in atom_distribution:
                quotient_atom_distribution[ sub_key ] = deepcopy(atom_distribution)
                atom_distribution[most_common_atom] -= 1
                new_key = sub_key//most_common_atom
                if atom_distribution[most_common_atom] == 0:
                    del atom_distribution[most_common_atom]
                    
                if new_key in divided_atom_distribution:
                    divided_subforms[new_key] += form.subforms[sub_key]
                else:
                    divided_atom_distribution[new_key] = atom_distribution
                    divided_subforms[new_key] = form.subforms[sub_key]
                    
                if sub_key in quotient_subforms:
                    raise Exception("Subform already exists in quotient!")
                    
                quotient_subforms[sub_key] = form.subforms[sub_key]
            else:
                if sub_key in rest_atom_distribution:
                    raise Exception("Subform already exists in rest!")
                
                rest_atom_distribution[sub_key] = atom_distribution
                rest_subforms[sub_key] = form.subforms[sub_key]
                
        self.graph.nodes[node]["symmetric"] = True
        self.graph.nodes[node]["fix"] = "infix"
        
        divided_form = CanonicalForm()
        divided_form.subforms = divided_subforms
        
        
        
        quotient_form = CanonicalForm()
        quotient_form.subforms = quotient_subforms
        
        return divided_form, divided_atom_distribution, quotient_form, quotient_atom_distribution, rest_subforms, rest_atom_distribution
    
    def greedy_expand(self, node, atom_distribution = None):    
        if self.debug:
            print("######################")
                  
        form = self.graph.nodes[node]["form"]

        subform_key_to_atom_distribution = generate_sub_key_to_atom_dist(form, self.subform_factory.primes, atom_distribution)
        most_common_atom = self.get_most_common_atom(node, form, subform_key_to_atom_distribution, atom_distribution)
        
        if most_common_atom == None:
            return
        
#        if self.debug:
#            print("ilosc cubow: ",len(form.subforms))
#            print("postac cubow: ",form.subforms)
#            print("wystepowanie atomow",atoms_occurrence)
#            print("wybrany dzielnik", most_common_atom)
        
        divider_atom_node = self.subform_factory.subform_id_to_node[most_common_atom]
        divided_form, divided_atom_distribution, quotient_form, quotient_atom_distribution, rest_subforms, rest_atom_distribution = self.divide_form_by_atom( node, form, most_common_atom, subform_key_to_atom_distribution)

        
        if not "kind" in self.graph.nodes[divider_atom_node]:
            raise Exception( "Devider atom not found in graph!!!" )
        
        if not rest_subforms:            
            if self.debug:
                print("nie ma reszty z dzielenia")
                print( "Wprowadzam nowa krawedz od:" )
                print( divider_atom_node )
                print( self.graph.nodes[divider_atom_node]["form"].subforms )            
                print("Wprowadzam nowy wierzcholek dla formy")
                print(divided_form.subforms)
            self.graph.nodes[node]["operator"] = "*"
            self.add_edge_or_increase_fold(divider_atom_node, node)
            #tu jest blad!
            new_node, present_in_graph = self.insert_new_operator_bottom_up("unk_no_rest", node, divided_form)
            if divided_form.subforms == { 5 : 1 } and not present_in_graph:
                print("nie rozpoznaje form atomowych")

            if not present_in_graph:
                if self.debug:
                    print("Greedy expand dla nowego wierzcholka")
                self.greedy_expand(new_node, divided_atom_distribution)
        else:
            if self.debug:
                print("jest reszta z dzielenia")
            self.graph.nodes[node]["operator"] = "+"
            rest_form = CanonicalForm()
            rest_form.subforms = rest_subforms
            rest_node, present_in_graph = self.insert_new_operator_bottom_up("unk_rest", node, rest_form)
            if not present_in_graph:
                self.greedy_expand(rest_node, rest_atom_distribution)

            quotient_node, present_in_graph = self.insert_new_operator_bottom_up("*", node, quotient_form )
            if not present_in_graph:
                self.greedy_expand( quotient_node, quotient_atom_distribution )
            
    
    def check_for_cycles(self, message, form_to_print = None):
        cycles_list = list(nx.simple_cycles(self.graph))
        
        if cycles_list:
            print("Cykl pojawił sie po")
            print(message)
            if form_to_print:
                print("po dodaniu wierzcholka dla formy:")
                print(form_to_print.subforms)
            plt.figure()
            graph = nx.subgraph(self.graph, cycles_list[0])
            layout = nx.spring_layout(graph)
            nx.draw_networkx(graph, layout)
            raise Exception("Cycle detected in graph")
        
    
    def greedy_expand_sum(self, node):
        form = self.graph.nodes[node]["form"]
        
        if len(form.subforms) == 1:
            self.greedy_expand(node)
#            self.check_for_cycles("stary greedy expand")
            return
        
        node_optimizer = NodeOptimizer(form, self.scr_log, self.key_to_unique_operator_nodes)
#        quotient_form, divider_form, divisible_form, rest_form  = node_optimizer.optimize()
        optimization_result = node_optimizer.optimize()
        self.graph.nodes[node]["symmetric"] = True
        self.graph.nodes[node]["fix"] = "infix"
        
        if not optimization_result.dividing_was_possible:
            self.graph.nodes[node]["operator"] = "+"
            for rel_prime in optimization_result.relatively_primes:
                new_node, present_in_graph = self.insert_new_operator_bottom_up("unk_rest", node, rel_prime)
                if not present_in_graph:
                    self.greedy_expand(new_node)
                
            return
        
        quotient_form = optimization_result.quotient_form
        divider_form = optimization_result.divider_form
        divisible_form = optimization_result.divisible_form
        rest_form = optimization_result.remainder_form
        
#        for form in [ quotient_form, divider_form, divisible_form, rest_form  ]:
#            algebraicOne = True
#            for sub_key in form.subforms:
#                if sub_key != 1:
#                    algebraicOne = False
#                    break
#                
#                if form.subforms[sub_key] != 1:
#                    algebraicOne = False
#                    break
#                
#            if algebraicOne:
#                raise Exception("Algebraic one detected!")
        
        if rest_form.subforms:
            self.graph.nodes[node]["operator"] = "+"
            rest_node, present_in_graph = self.insert_new_operator_bottom_up("unk_rest", node, rest_form)
#            self.check_for_cycles("dodanie reszty")
            if not present_in_graph:
                self.greedy_expand_sum(rest_node)
                
            divisible_node, present_in_graph = self.insert_new_operator_bottom_up("*", node, divisible_form )
#            self.check_for_cycles("dodanie podzielnego wielomianu")
            if not present_in_graph:
                quotient_node, quotient_present_in_graph = self.insert_new_operator_bottom_up("unk_rest", divisible_node, quotient_form )
#                self.check_for_cycles("expand step 1")
                
                if not quotient_present_in_graph:
                    self.greedy_expand_sum(quotient_node)
                    
                divider_node, divider_present_in_graph = self.insert_new_operator_bottom_up("unk_rest", divisible_node, divider_form )
#                self.check_for_cycles("expand step 2")
                if not divider_present_in_graph:
                    self.greedy_expand_sum(divider_node)
                
        else:
            self.graph.nodes[node]["operator"] = "*"
            
            quotient_node, quotient_present_in_graph = self.insert_new_operator_bottom_up("unk_no_rest", node, quotient_form)
#            self.check_for_cycles("expand step 3")
            if not quotient_present_in_graph:
                self.greedy_expand_sum(quotient_node)
                
            divider_node, divider_present_in_graph = self.insert_new_operator_bottom_up("unk_no_rest", node, divider_form )
#            self.check_for_cycles("expand step 4", divider_form)
            
            if not divider_present_in_graph:
                self.greedy_expand_sum(divider_node)
                
    def use_potential_form_mult(self, potential_form):
        for node in potential_form.node_to_polynomial_decomposition:
            quotient_form, divider_form, divisible_form, rest_form = potential_form.node_to_polynomial_decomposition[node].get_forms()
            self.expand_mult( node, quotient_form, divider_form, divisible_form, rest_form )
            
    def expand_mult(self, node, quotient_form, divider_form, divisible_form, rest_form ):
        
#        for form in [ quotient_form, divider_form, divisible_form, rest_form  ]:
#            algebraicOne = True
#            for sub_key in form.subforms:
#                if sub_key != 1:
#                    algebraicOne = False
#                    break
#                
#                if form.subforms[sub_key] != 1:
#                    algebraicOne = False
#                    break
#                
#            if algebraicOne:
#                raise Exception("Algebraic one detected!")
        
        self.nodes_to_expand.remove(node)
        if rest_form.subforms:
            self.graph.nodes[node]["operator"] = "+"
            rest_node, present_in_graph = self.insert_new_operator_bottom_up("unk_rest", node, rest_form)
#            self.check_for_cycles("dodanie reszty")
            if not present_in_graph:
                self.nodes_to_expand.add(rest_node)
                
            divisible_node, present_in_graph = self.insert_new_operator_bottom_up("*", node, divisible_form )
#            self.check_for_cycles("dodanie podzielnego wielomianu")
            if not present_in_graph:
                quotient_node, quotient_present_in_graph = self.insert_new_operator_bottom_up("unk_rest", divisible_node, quotient_form )
#                self.check_for_cycles("expand step 1")
                
                if not quotient_present_in_graph:
                    self.nodes_to_expand.add( quotient_node )
                    
                divider_node, divider_present_in_graph = self.insert_new_operator_bottom_up("unk_rest", divisible_node, divider_form )
#                self.check_for_cycles("expand step 2")
                if not divider_present_in_graph:
                    self.nodes_to_expand.add( divider_node )
                
        else:
            self.graph.nodes[node]["operator"] = "*"
            
            quotient_node, quotient_present_in_graph = self.insert_new_operator_bottom_up("unk_no_rest", node, quotient_form)
#            self.check_for_cycles("expand step 3")
            if not quotient_present_in_graph:
                self.nodes_to_expand.add(quotient_node)
#                self.greedy_expand_sum(quotient_node)
                
            divider_node, divider_present_in_graph = self.insert_new_operator_bottom_up("unk_no_rest", node, divider_form )
#            self.check_for_cycles("expand step 4", divider_form)
            
            if not divider_present_in_graph:
                self.nodes_to_expand.add(divider_node)
#                self.greedy_expand_sum(divider_node)
    
    def find_clusters(self):
        self.log("Searching for cluster start...")
        
        total_nodes = 0
        searching_start = time()
        max_cluster_size = 0
        
        mult_clusters = self.find_cluster_subgraphs(acceptable_operators = [ "*" ], acceptable_kinds = [ "middle" ] )
        plus_clusters = self.find_cluster_subgraphs(acceptable_operators = [ "+" ], acceptable_kinds = [ "middle" ] )
        
        all_clusters = mult_clusters + plus_clusters
        
        for cluster in all_clusters:
            cluster_size = len(cluster)
            total_nodes += cluster_size

            max_cluster_size = max(cluster_size, max_cluster_size)
                
            self.transform_cluster(cluster)
                
        time_taken = time() - searching_start
        print("znaleziono: ", len(all_clusters), " klastrow")
        print("nodes: ",total_nodes)
        print("najwiekszy: ", max_cluster_size)
        print("czas: ", time_taken)
        self.log("Searching for cluster finished.")
                
    def transform_cluster(self, cluster_list):
        cluster_list = cluster_list[1:]
        cluster_list.reverse()
        
        for node in cluster_list:
            node_predecessors = list(self.graph.predecessors( node))
            for pred in node_predecessors:
                edge_fold = self.graph[pred][node]["fold"]
                
                node_successors = list(self.graph.successors(node))
                
                for succ in node_successors:
                    if succ in self.graph[pred]:
                        self.graph[pred][succ]["fold"] += edge_fold
                    else:
                        self.graph.add_edge(pred, succ, fold = edge_fold )
                    
            self.graph.remove_node(node)
        
    def replace_node(self, node_to_remove, node_replacement):

        for succ in self.graph.successors(node_to_remove):
            edge_fold = self.graph[node_to_remove][succ]["fold"]

            if succ in self.graph[node_replacement]:
                self.graph[node_replacement][succ]["fold"] += edge_fold

            else:
                self.graph.add_edge(node_replacement, succ, fold = edge_fold)
                
            if "order" in self.graph[node_to_remove][succ]:
                self.graph[node_replacement][succ]["order"] = self.graph[node_to_remove][succ]["order"]


        self.graph.remove_node(node_to_remove)
            
    def simplify_brackets(self):
        self.log("Simplifying brackets start...")
        searching_start = time()
        sorted_nodes = list(reversed(list( nx.topological_sort(self.graph) )))
        possibilities = 0
        
        plus_nodes = []
        perfect_match = 0
        
        for node in sorted_nodes:
            if not "operator" in self.graph.nodes[node]:
                continue
            
            operator = self.graph.nodes[node]["operator"]
            
            if operator == "+":
                plus_nodes.append(node)
                
        for node in plus_nodes:
            predecessors = list(self.graph.predecessors( node))
            
            pred_to_occur = {}
            pred_to_succ = {}
            
            for pred in predecessors:
                if not "operator" in self.graph.nodes[pred]:
                    continue
                
                pred_operator = self.graph.nodes[pred]["operator"]
                
                if pred_operator != "*":
                    continue
                
                successors_no = len(list(self.graph.successors( pred)))
                if successors_no != 1:
                    continue
                
                pred_pred = set( self.graph.predecessors( pred) )
                
                for node_pred in pred_pred:
                    if not node_pred in pred_to_occur:
                        pred_to_occur[node_pred] = 1
                        pred_to_succ[node_pred] = [ pred ]
                    else:
                        pred_to_occur[node_pred] += 1
                        pred_to_succ[node_pred].append(pred)
                        
            
            best_node_to_extract = None
            maximum_edges_to_delete = 0
            
            for pred in pred_to_occur:
                if pred_to_occur[pred] > maximum_edges_to_delete:
                    maximum_edges_to_delete = pred_to_occur[pred]
                    best_node_to_extract = pred
                    
            if maximum_edges_to_delete > 1:
                possibilities += 1
            else:
                continue
                
            nodes_to_extract = [ best_node_to_extract ]
            
            for pred in pred_to_succ:
                if pred == best_node_to_extract:
                    continue
                
                if len(pred_to_succ[pred]) != len(pred_to_succ[best_node_to_extract]):
                    continue
                
                if len( set(pred_to_succ[pred]) & set(pred_to_succ[best_node_to_extract]) ) != len(pred_to_succ[best_node_to_extract]):
                    continue
                
                nodes_to_extract.append(pred)
                
            nodes_to_change = pred_to_succ[best_node_to_extract]
            
            if maximum_edges_to_delete == len(predecessors):
                perfect_match+= 1
                
            nodes_to_delete_form = []
            new_inputs = []
            for node_to_change in nodes_to_change:
                for node_to_extract in nodes_to_extract:
                    fold =  self.graph[node_to_extract][node_to_change]["fold"]
                    if fold > 1:
                        self.graph[node_to_extract][node_to_change]["fold"] -= 1
                    else:
                        self.graph.remove_edge(node_to_extract, node_to_change)
                        
                node_fold = self.graph[node_to_change][node]["fold"]
                self.graph.remove_edge(node_to_change, node)
                nodes_to_delete_form.append(node_to_change)
#                if "form" in self.graph.nodes[node_to_change]:
#                    del self.graph.nodes[node_to_change]["form"] 
                    
                new_inputs += node_fold * [ node_to_change ]
                
            new_operator_node1 = self.insert_new_operator( "+" , new_inputs, "infix", True )
            new_operator_node2 = self.insert_new_operator( "*", [ new_operator_node1 ] + nodes_to_extract , "infix" , True)
            self.graph.add_edge(new_operator_node2, node, fold = 1 )
            nodes_to_delete_form.append(node)
            nodes_to_delete_form.append(new_operator_node1)
            nodes_to_delete_form.append(new_operator_node2)
            
            nodes_to_check_for_identity =  nodes_to_change + [ node ]
            self.check_for_identity(nodes_to_check_for_identity)
            
            for n2df in nodes_to_delete_form:
                if n2df in self.graph.nodes:
                    if "form" in self.graph.nodes[n2df]:
                        del self.graph.nodes[n2df]["form"]
                
            
                
        time_taken =time() - searching_start
        print("time taken: ", time_taken)
        print("possibilities: ", possibilities)
        print("perfection: ", perfect_match)
        self.log("Simplifying brackets finished")
        
#        cycles = list(nx.simple_cycles(self.graph))
#        print("szukam cykli")
#        print(cycles)
#        print("i jak?")
        
    def check_for_identity(self, nodes_list):
        for node in nodes_list:
            operator = self.graph.nodes[node]["operator"]
            
            if operator == "-":
                continue
            
            prececessors = list(self.graph.predecessors(node))
            succesors = list(self.graph.successors(node))
            
            if len(prececessors) > 1 or len(succesors) > 1:
                continue
            
            predecessor = prececessors[0]
            succesor = succesors[0]
            
            if self.graph[predecessor][node]["fold"]  != 1:
                continue
            
            if self.graph[node][succesor]["fold"]  != 1:
                continue
            
            if "order" in self.graph[node][succesor]:
                self.graph.add_edge( predecessor, succesor, fold = 1 , order = self.graph[node][succesor]["order"])
            else:
                self.graph.add_edge( predecessor, succesor, fold = 1 )
            self.graph.remove_node(node)
    
    def multiply_nodes(self):
        sorted_nodes = list( nx.topological_sort(self.graph) )
        
        mult_nodes = []
        
        skipped_by_successors = 0
        skipped_by_operator = 0
        products_of_products = 0
        
        for node in sorted_nodes:
            if not "operator" in self.graph.nodes[node]:
                continue
            
            operator = self.graph.nodes[node]["operator"]
            
            if operator == "*":
                mult_nodes.append(node)
                
        for node in mult_nodes:
            predecessors = list(self.graph.predecessors( node))
            
            multi_stack = []
            
            for pred in predecessors:
                if not "operator" in self.graph.nodes[pred]:
                    continue
                
                pred_operator = self.graph.nodes[pred]["operator"]
                #TODO uwzglednic tez odejmowanie
                
                if pred_operator == "*":
                    products_of_products += 1
                
                if pred_operator != "+":
                    skipped_by_operator +=1
                    continue
                
                successors_no = len(list(self.graph.successors( pred)))
                if successors_no != 1:
                    skipped_by_successors += 1
                    continue
                
                
                pred_pred = list( self.graph.predecessors( pred) )
                main_fold = self.graph[pred][node]["fold"]
                
                new_stack_element = []
                
                for node_pred in pred_pred:
                    new_stack_element.append( { "node" : node_pred , "fold" : self.graph[node_pred][pred]["fold"] } )
                    
                for i in range(main_fold):
                    multi_stack.append(new_stack_element)
                    
                
            if  len(multi_stack) < 2:
                continue
            print("Expanding product of sums")
            for pred in predecessors:
                self.graph.remove_node(pred)
            
            queue = [ [] ]
            print("Stos wierzcholkow: ", multi_stack)
            for layer in multi_stack:
                new_queue = []
                for component in layer:
                    for element in queue:
                        new_queue.append(  element + [component] )
                        
                queue = new_queue
                
            print("Kolejka: ", queue)
            main_input_list = []
            for node_set in queue:
                input_list = []
                for single_node in node_set:
                    input_list += [ single_node["node"] ] * single_node["fold"]
                    
                main_input_list.append( self.insert_new_operator( "*" ,  input_list, "infix" ) )
                
            new_node = self.insert_new_operator( "+", main_input_list, "infix" )
            self.graph.add_edge(new_node, node, fold = 1)
#            self.check_for_identity([node])
            
            print("zrobiene!")
            break
#                        
#            
        print("Skipped (predecessor is not a sum): ", skipped_by_operator)
        print("Skipped (predecessor has other successors): ", skipped_by_successors)
        print("Products of products: ", products_of_products)
        

        
    def find_dead_ends(self):
        self.log("Searching for dead ends...")
        deleted_atoms = 0
        seeds = []
        for node in self.graph.nodes:
            successors_no = len(list(self.graph.successors(node)))
            
            if successors_no == 0 and self.graph.nodes[node]["kind"] != "output":
                seeds.append(node)
                
                
        while seeds:
            node = seeds.pop()
            
            predecessors = list(self.graph.predecessors(node))
            key = self.graph.nodes[node]["canonical_key"]
            self.graph.remove_node(node)
            
            del self.key_to_unique_operator_nodes[key]
            
            deleted_atoms += 1
            
            for p in predecessors:
                successors_no = len(list(self.graph.successors(p)))
                if successors_no == 0 and self.graph.nodes[p]["kind"] != "output":
                    seeds.append(p)
                    
        self.log("Deleted: "+ str(deleted_atoms))
        
            
    def get_sub_nodes(self, node):
        sub_nodes = set([])
        
        queue = [ node ]
        
        while queue:
            element = queue.pop()
            sub_nodes.add( element )
            queue += list(self.graph.predecessors(element) )
            
        return sub_nodes
            
            
    
