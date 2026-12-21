#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon May 20 10:34:48 2019

@author: michal
"""
import networkx as nx
import shlex
from collections import defaultdict

import hashlib

from .canonical import CanonicalSubformFactory
from .canonical import FORM_ALGEBRAS

from .variable import Variable
from .parsing_utilities import exact_literal, isfloat, isint

"""
name - nazwa funkcji zczytana z pliku
arguments - lista obiektów Variable
constants - dopuszczalne stale (poza numerycznymi)
inputs - słownik [nazwa zmiennej] -> obiekt variable
outputs - słownik [nazwa zmiennej] -> obiekt variable
maxOutputSize - najwiekszy wymiar tablicy wyjsciowej (wykorzystywany podczas generacji testow)
key_to_unique_operator_nodes - [klucz kanoniczny] -> odpowiadajacy wierzcholek,
    istotne podczas sprawdzania czy nowy wierzcholek juz w rzeczywistosci nie istnieje
notCanonicalNode2key - istotne dla wierzcholkow, dla ktorych generowane sa wierzcholko pierwsze (inne operatory niz +,-,*)
"""


class GraphParser:
    # std::pow(x, n) with an integer literal 2 <= n <= max_expanded_power is parsed as the product
    # x*...*x, so it takes part in canonical forms: (xA-xB)^2 and (xB-xA)^2 become the same node.
    # 0 or 1 disables this (std::pow stays an opaque atom). Class attribute: parsing happens in __init__.
    max_expanded_power = 2
    # Order in which write_function_from_graph emits the statements. Both are topological orders of the same
    # graph, so the generated code computes exactly the same values; only the line order differs.
    #   "topological": networkx topological_sort (the historic default; most outputs end up at the very end)
    #   "dfs": outputs in topological order, each preceded by its not yet emitted inputs, depth first.
    #          Values are consumed soon after they are computed, so fewer of them are live at once. In the libint
    #          (pp|ps) benchmark this is 4-12% faster at -O2/-O3 and 20-25% slower at -O0 (benchmarks/libint).
    # Read at write time, so it can also be set on an instance after parsing.
    emit_order = "topological"
    # How canonical keys are computed (hessopt/canonical.py, "Form algebras"):
    #   "fingerprint": value of the polynomial at a pseudo-random point mod 2^127-1; O(1) per node, no expansions kept
    #   "expanded": md5 of the full expanded polynomial (needed by the experimental passes that read form.subforms)
    # Both merge the same nodes (barring a ~1e-37 collision), so the generated code is the same. Class attribute:
    # parsing happens in __init__, and all forms of one graph must come from the same algebra.
    canonical_keys = "fingerprint"
    # Experimental, fingerprint keys only: 1/x gets the key inverse(key(x)) mod P instead of a fresh atom, so
    # 1/(p*p) == (1/p)*(1/p) and 1/(2p) == (1/2)*(1/p); std::pow(x, -n) (integer literal n <= max_expanded_power)
    # is parsed as (1/x)^n. Class attribute: parsing happens in __init__.
    reciprocal_keys = False

    def __init__(self, source=None, last_line=None, variables_to_freeze=[]):
        self.name = None
        self.variables_to_freeze = variables_to_freeze

        self.external_function_names = set([])
        self.arguments = []

        self.scr_log = "graph_parser.log"
        self.clean_log()

        self.subform_factory = CanonicalSubformFactory()

        self.inputs = {}
        self.outputs = {}

        self.variables_to_nodes = {}
        self.outputs_to_nodes = {}

        self.key_to_unique_operator_nodes = {}
        self.not_canonical_key_to_node = {}

        self.operators = {}

        self.output_indexes = {}

        self.graph = nx.DiGraph()
        self.graph.add_node("Pi", variable="Pi", kind="input", level=0)
        self.graph.add_node("1", variable="1", kind="integer", level=0)
        self.create_prime_form("Pi")
        self.create_integer_form("1", 1)
        self.constants = ["Pi"]

        self.debug = False

        self.force_prime_level = 0
        self.strong_division_reduction = False

        self.constant_prefix = "cnst"

        if source and last_line:
            self.read(source, last_line)

    def add_unity_node_if_not_existing(self):
        if "1" not in self.graph.nodes:
            self.graph.add_node("1", variable="1", kind="integer", level=0)
            self.create_integer_form("1", 1)

    def clean_log(self):
        log_f = open(self.scr_log, 'w')
        log_f.close()

    def log(self, data):
        log_f = open(self.scr_log, 'a')
        log_f.write(data + "\n")
        log_f.close()

    def plot_graph(self):
        import matplotlib.pyplot as plt  # optional dependency, only needed for plotting
        plt.figure()
        layout = nx.spring_layout(self.graph)
        nx.draw_networkx(self.graph, layout)

    def read(self, source, last_line):
        line_s = last_line.split("(")
        name_part = line_s[0]
        name = name_part.replace("void", "")
        name = name.strip()
        self.name = name

        self.read_arguments(source, line_s[1])
        self.read_body(source)

    def read_arguments(self, source, additional=""):
        if additional.strip():
            self.arguments += self.get_args_from_line(additional)

        line = source.readline()

        while ")" not in line:
            self.arguments += self.get_args_from_line(line)

            line = source.readline()

        self.arguments += self.get_args_from_line(line)
        self.split_arguments()

    def get_args_from_line(self, line):
        arguments = []

        for pot_arg in line.split(","):
            if not pot_arg.strip():
                continue

            pot_arg = pot_arg.replace(")", "")

            pot_arg_splitted = pot_arg.split()
            name = pot_arg_splitted[-1]
            var_type = " ".join(pot_arg_splitted[:-1])
            print("nowy argument ", var_type, name)
            arguments.append(Variable(name, var_type))

        return arguments

    def split_arguments(self):
        for arg in self.arguments:
            if arg.type == "double* const":
                self.outputs[arg.name] = arg
                print("Wykryto output: ", arg.name)
            else:
                self.inputs[arg.name] = arg

    def output_in_line(self, line):
        if not line:
            return False

        temp = line.split("[")[0]
        var_name = temp.strip()

        return var_name in self.outputs

    def read_body(self, source):
        self.log("Reading function body start...")
        line = source.readline()

        expression_parsed = 0

        if "{" not in line:
            print("cannot find body begin")

        line = source.readline()

        while "}" not in line or "//" in line:
            before_eq = ""
            after_eq = ""
            eq = ""

            if "+=" in line:
                line_s = line.split("+=")
                eq = "+="
            elif "=" in line:
                line_s = line.split("=")
                eq = "="

            before_eq = line_s[0].strip()
            after_eq = line_s[1].strip()

            output_in_line = self.output_in_line(before_eq)

            if "//" not in line and eq != "" and "double" in line and not output_in_line:

                expr = after_eq
                max_lines = 10
                line_id = 0
                while ";" not in expr and line_id < max_lines:
                    expr += source.readline()
                    line_id += 1

                if ";" not in expr:
                    raise Exception("Invalid expression!")

                expr = expr.replace(";", "")
                new_var = line_s[0]
                new_var = new_var.split()[-1]

                bottom_node = self.insert_expression_to_graph(expr)
                if not bottom_node:
                    print(line)
                self.graph.nodes[bottom_node]["variable"] = new_var

                if new_var in self.variables_to_freeze:
                    self.create_prime_form(bottom_node)
                    self.log("Atomized variable: " + new_var)

                self.variables_to_nodes[new_var] = bottom_node

            elif output_in_line:
                expr = after_eq
                max_lines = 50
                line_id = 0
                while ";" not in expr and line_id < max_lines:
                    expr += source.readline()
                    line_id += 1

                if ";" not in expr:
                    if line_id >= max_lines:
                        "za malo linii wczytao?"
                    print(expr)
                    raise Exception("Invalid expression!")
                expr = expr.replace(";", "")
                new_var = before_eq

                new_var_spl = new_var.split("[")
                output_var_name = new_var_spl[0]
                arg_number = new_var_spl[1].replace("]", "")

                if output_var_name not in self.output_indexes:
                    self.output_indexes[output_var_name] = []

                self.output_indexes[output_var_name].append(arg_number)

                bottom_node = self.insert_expression_to_graph(expr)
                if "variables" in self.graph.nodes[bottom_node]:
                    self.graph.nodes[bottom_node]["variables"].append(new_var)
                else:
                    self.graph.nodes[bottom_node]["variables"] = [new_var]

                self.graph.nodes[bottom_node]["eq"] = eq
                self.variables_to_nodes[new_var] = bottom_node

                self.outputs_to_nodes[new_var] = bottom_node

                self.graph.nodes[bottom_node]["kind"] = "output"
            elif "[" in line:
                new_variable = line.split()[1]
                new_variable = new_variable.split("[")[0]

                self.inputs[new_variable] = Variable(new_variable, "double *")

            line = source.readline()
            expression_parsed += 1

            if expression_parsed % 500 == 0:
                self.log("Parsed " + str(expression_parsed) + " expresions")

        print("stan operatorow: ")
        print(self.operators)
        self.log("Reading function body finished")

    def insert_expression_to_graph(self, expr):
        expr_split = list(shlex.shlex(expr))
#        print("jazda")
#        print(expr)
        fixed_expr_list = []

        token_index = 0
        token_index_limit = len(expr_split)

        token_stack = [[]]
        status_stack = ["low"]
        token_stack_index = 0

        high_order_operators = ["*", "/"]
        low_order_operators = ["+", "-"]

        while token_index < token_index_limit:
            token = expr_split[token_index]
            actual_status = status_stack[token_stack_index]

            if token == "std":
                for i in range(4):
                    token_index += 1
                    token += expr_split[token_index]

                token_stack_index += 1
                status_stack.append("low")
                token_stack.append([])

            elif token in self.inputs:
                input_type = self.inputs[token].type

                if "*" in input_type:
                    for i in range(3):
                        token_index += 1
                        token += expr_split[token_index]

            elif token == ".":
                next_token = expr_split[token_index + 1]
                if isfloat(next_token):
                    token_index += 1
                    token += expr_split[token_index]

                token_stack[token_stack_index][-1] += token
                token_index += 1
                continue

            if token == "(":
                token_stack_index += 1
                status_stack.append("low")
                token_stack.append([])
            elif token == ")":
                token_stack_index -= 1
                status_stack.pop()
                high_layer = token_stack.pop()
                high_layer.append(token)

                if actual_status == "high":
                    high_layer.append(")")

                high_layer = "".join(high_layer)

                token_stack[token_stack_index].append(high_layer)
                token_index += 1

                continue

            elif token == ",":
                if actual_status == "high":
                    token_stack[token_stack_index].append(")")
                status_stack[token_stack_index] = "low"

            elif token in high_order_operators:
                status_stack[token_stack_index] = "high"

                if actual_status == "low":
                    last_variable = token_stack[token_stack_index].pop()

                    token_stack[token_stack_index].append("(")
                    token_stack[token_stack_index].append(last_variable)

            elif token in low_order_operators:
                status_stack[token_stack_index] = "low"

                if actual_status == "high":
                    last_token = token_stack[token_stack_index][-1]
                    if last_token == "*" and token == "-":
                        print("cisne procedure")
                        status_stack[token_stack_index] = "high"
                        next_token = expr_split[token_index + 1]
                        after_next_token = expr_split[token_index + 2]
                        if after_next_token == ".":
                            raise Exception("Not implemented yet!")

                        if last_token == "/":
                            token_stack[token_stack_index][-1] = "*(-1)/"
                        else:
                            token_stack[token_stack_index].append("(-1)*")
                        token_index += 1
                        continue

                    token_stack[token_stack_index].append(")")

            token_stack[token_stack_index].append(token)
            token_index += 1
#        print(token_stack)
        fixed_expr_list = token_stack[0]
        if status_stack[0] == "high":
            fixed_expr_list.append(")")
        final_expr = "".join(fixed_expr_list)
        self.last_brackets = final_expr
        self.last_token_stack = token_stack
#        print(final_expr)
        expr_split = list(shlex.shlex(final_expr))

        fixed_expr_list = []

        token_index = 0
        token_index_limit = len(expr_split)

        while token_index < token_index_limit:
            token = expr_split[token_index]
            actual_status = status_stack[token_stack_index]

            if token == "std":
                for i in range(3):
                    token_index += 1
                    token += expr_split[token_index]

            elif token == ".":
                next_token = expr_split[token_index + 1]
                if isfloat(next_token):
                    token_index += 1
                    token += expr_split[token_index]

                fixed_expr_list[-1] += token
                token_index += 1
                continue

            token_index += 1
            fixed_expr_list.append(token)
        # 2. and 2.0 are the integer 2
        for i, token in enumerate(fixed_expr_list):
            value = exact_literal(token)
            if value is not None and value.denominator == 1:
                fixed_expr_list[i] = str(value)
#        print(fixed_expr_list)
        return self.parse_expression(fixed_expr_list)

    @property
    def forms(self):
        return FORM_ALGEBRAS[self.canonical_keys]

    def generate_canonical_form(self, operator, inputs):
        forms = self.forms
        new_canonical_form = self.graph.nodes[inputs[0]]["form"]
        if operator == "+":
            for inp in inputs[1:]:
                new_canonical_form = forms.add(new_canonical_form, self.graph.nodes[inp]["form"])
        elif operator == "*":
            for inp in inputs[1:]:
                new_canonical_form = forms.multiply(new_canonical_form, self.graph.nodes[inp]["form"])
        elif operator == "-":
            if len(inputs) == 1:
                new_canonical_form = forms.negate(new_canonical_form)
            elif len(inputs) == 2:
                new_canonical_form = forms.subtract(new_canonical_form, self.graph.nodes[inputs[1]]["form"])
            else:
                raise Exception("Substract operator with wrong number of arguments")
        else:
            raise Exception("Not supported operator for canonical labeling!")

        return new_canonical_form

    def create_prime_form(self, node):
        new_subform_key = self.subform_factory.create_subform(node)
        new_form = self.forms.atom(new_subform_key)

        self.graph.nodes[node]["form"] = new_form
        new_key = new_form.generate_key()
        self.graph.nodes[node]["canonical_key"] = new_key
        self.key_to_unique_operator_nodes[new_key] = node

    def create_input_form(self, node):
        """Form of a node of kind "input": the exact value of a decimal literal (0.5 is 1/2), a new atom otherwise."""
        value = exact_literal(str(self.graph.nodes[node]["variable"]))
        if value is None:
            self.create_prime_form(node)
            return

        new_form = self.forms.rational(value)
        new_key = new_form.generate_key()
        self.graph.nodes[node]["form"] = new_form
        self.graph.nodes[node]["canonical_key"] = new_key
        self.key_to_unique_operator_nodes.setdefault(new_key, node)

    def create_integer_form(self, node, value):
        new_form = self.forms.integer(value)

        self.graph.nodes[node]["form"] = new_form
        new_key = new_form.generate_key()
        self.graph.nodes[node]["canonical_key"] = new_key
        self.key_to_unique_operator_nodes[new_key] = node

    def create_integer_canonical(self, value):
        return self.forms.integer(value)

    def node_from_canonical(self, canonical_form):
        key = canonical_form.generate_key()

        if key in self.key_to_unique_operator_nodes:
            return self.key_to_unique_operator_nodes[key]

        return None

    def insert_new_operator_bottom_up(self, operator_name, output, canonical_form):
        if operator_name not in ["+", "*", "-", "unk_rest", "unk_no_rest", "unk"]:
            raise Exception("Unsupported operator in bottom up operator insert!")

        key = canonical_form.generate_key()

        if key in self.key_to_unique_operator_nodes:

            existing_node = self.key_to_unique_operator_nodes[key]
            self.add_edge_or_increase_fold(existing_node, output)
            return existing_node, True

        if operator_name not in self.operators:
            self.operators[operator_name] = -1

        self.operators[operator_name] += 1

        node_name = operator_name + str(self.operators[operator_name]) + "op"

        self.key_to_unique_operator_nodes[key] = node_name
        self.graph.add_node(
            node_name,
            variable=None,
            kind="middle",
            operator=operator_name,
            fix="infix",
            symmetric=True)

        self.graph.nodes[node_name]["form"] = canonical_form
        self.graph.nodes[node_name]["canonical_key"] = key

        self.add_edge_or_increase_fold(node_name, output)

        return node_name, False

    def insert_new_operator(self, operator_name, inputs, fix, force_new_node=False, old_canonical_form=None):
        if operator_name not in self.operators:
            self.operators[operator_name] = -1

        level = max([self.graph.nodes[inp]["level"] for inp in inputs]) + 1

        canonical_form = None
        if old_canonical_form:
            canonical_form = old_canonical_form
            key = canonical_form.generate_key()

            if key in self.key_to_unique_operator_nodes and not force_new_node:
                existing_node = self.key_to_unique_operator_nodes[key]
                self.graph.nodes[existing_node]["form"] = canonical_form
                return existing_node

        elif operator_name in ["+", "*", "-"] and level > self.force_prime_level:
            canonical_form = self.generate_canonical_form(operator_name, inputs)
            key = canonical_form.generate_key()

            if key in self.key_to_unique_operator_nodes and not force_new_node:
                existing_node = self.key_to_unique_operator_nodes[key]
                self.graph.nodes[existing_node]["form"] = canonical_form
                return existing_node
        else:
            input_keys = [str(self.graph.nodes[n]["form"].generate_key()) for n in inputs]
            input_keys.append(operator_name)
            simple_key = int(hashlib.md5(str(sorted(input_keys)).encode()).hexdigest(), 16)

            if simple_key in self.not_canonical_key_to_node and not force_new_node:
                return self.not_canonical_key_to_node[simple_key]

        inp_to_fold = {}

        for inp in inputs:
            if inp in inp_to_fold:
                inp_to_fold[inp] += 1
            else:
                inp_to_fold[inp] = 1

        self.operators[operator_name] += 1

        node_name = operator_name + str(self.operators[operator_name]) + "op"
        self.graph.add_node(
            node_name,
            variable=None,
            kind="middle",
            operator=operator_name,
            fix=fix,
            symmetric=True,
            level=level)

        if canonical_form:
            self.graph.nodes[node_name]["form"] = canonical_form
            self.graph.nodes[node_name]["canonical_key"] = key
            self.key_to_unique_operator_nodes[key] = node_name
        else:
            self.create_prime_form(node_name)
            self.not_canonical_key_to_node[simple_key] = node_name

        for inp in inp_to_fold:
            if inp not in self.graph.nodes:
                raise Exception("No node in graph! " + str(inp))
            self.graph.add_edge(inp, node_name, fold=inp_to_fold[inp])

        return node_name

    def insert_new_asymmetric_operator(self, operator_name, inputs, fix, force_new_node=False, old_canonical_form=None):
        if operator_name not in self.operators:
            self.operators[operator_name] = -1

        level = max([self.graph.nodes[inp]["level"] for inp in inputs]) + 1

        canonical_form = None
        if old_canonical_form:
            canonical_form = old_canonical_form
            key = canonical_form.generate_key()
            if key in self.key_to_unique_operator_nodes and not force_new_node:
                existing_node = self.key_to_unique_operator_nodes[key]
                self.graph.nodes[existing_node]["form"] = canonical_form
                return existing_node

        elif operator_name == "-" and level > self.force_prime_level:
            canonical_form = self.generate_canonical_form(operator_name, inputs)
            key = canonical_form.generate_key()

            if key in self.key_to_unique_operator_nodes and not force_new_node:
                existing_node = self.key_to_unique_operator_nodes[key]
                self.graph.nodes[existing_node]["form"] = canonical_form
                return existing_node

        elif operator_name == "/" and inputs[0] != "1" and level > self.force_prime_level and self.strong_division_reduction:
            devider = self.insert_new_asymmetric_operator("/", ["1", inputs[1]], "infix")
            return self.insert_new_operator("*", [inputs[0], devider], "infix")

        elif (operator_name == "/" and inputs[0] == "1" and self.reciprocal_keys
              and self.canonical_keys == "fingerprint" and level > self.force_prime_level):
            canonical_form = self.forms.reciprocal(self.graph.nodes[inputs[1]]["form"])
            key = canonical_form.generate_key()

            if key in self.key_to_unique_operator_nodes and not force_new_node:
                existing_node = self.key_to_unique_operator_nodes[key]
                self.graph.nodes[existing_node]["form"] = canonical_form
                return existing_node

        else:
            #            simple_key = "_".join(sorted(inputs)) + "_"+operator_name
            input_keys = [str(self.graph.nodes[n]["form"].generate_key()) for n in inputs]
            input_keys.append(operator_name)
            simple_key = int(hashlib.md5(str(input_keys).encode()).hexdigest(), 16)
            if simple_key in self.not_canonical_key_to_node and not force_new_node:
                return self.not_canonical_key_to_node[simple_key]

        for inp in inputs:
            level = max(level, self.graph.nodes[inp]["level"])

        self.operators[operator_name] += 1

        node_name = operator_name + str(self.operators[operator_name]) + "op"

        self.graph.add_node(
            node_name,
            variable=None,
            kind="middle",
            operator=operator_name,
            fix=fix,
            symmetric=False,
            level=level)

        if canonical_form:
            self.graph.nodes[node_name]["form"] = canonical_form
            self.graph.nodes[node_name]["canonical_key"] = key
            self.key_to_unique_operator_nodes[key] = node_name
        else:
            self.create_prime_form(node_name)
            self.not_canonical_key_to_node[simple_key] = node_name

        only_unique = 0 == len(set(inputs)) - len(inputs)

        if only_unique:
            for index, inp in enumerate(inputs):
                self.graph.add_edge(inp, node_name, fold=1, order=index)
        else:
            if len(inputs) != 2:
                raise Exception("Weird assymetrix operator")

            if operator_name in ["-", "/"]:
                raise Exception("Zero or one value node!")
            self.graph.add_edge(inputs[0], node_name, fold=2, order=0)

        return node_name

    def change_node_operator(self, node_name, new_operator, inputs, fix):
        self.graph.nodes[node_name]["symmetric"] = False
        self.graph.nodes[node_name]["operator"] = new_operator
        self.graph.nodes[node_name]["fix"] = fix

        only_unique = 0 == len(set(inputs)) - len(inputs)

        if only_unique:
            for index, inp in enumerate(inputs):
                self.graph.add_edge(inp, node_name, fold=1, order=index)
        else:
            self.graph.add_edge(inputs[0], node_name, fold=2, order=0)

    def parse_expression(self, expr_split):
        #        print("Parsuje wyrazenie: ","".join(expr_split))
        token_index = 0
        token_limit = len(expr_split)
        current_node = None

        while token_index < token_limit:
            token = expr_split[token_index]

            if token == "-" and not current_node:
                sub_expr = self.get_next_node(expr_split[token_index + 1:])
                token_index += len(sub_expr)

                node = self.parse_expression(sub_expr)

                current_node = self.insert_new_operator(token, [node], "prefix")

            elif token in ["std::exp", "std::sqrt"]:
                sub_expr = self.get_next_node(expr_split[token_index + 1:])
                token_index += len(sub_expr)

                node = self.parse_expression(sub_expr)

                current_node = self.insert_new_operator(token, [node], "prefix_brackets")
            elif token in ["std::pow"]:
                sub_expr = self.get_next_node(expr_split[token_index + 1:])
                token_index += len(sub_expr)
                sub_expr = sub_expr[1:-1]

                part1, part2 = [], []
                comma = False

                for element in sub_expr:
                    if element == ",":
                        comma = True
                    elif not comma:
                        part1.append(element)
                    else:
                        part2.append(element)

                node1 = self.parse_expression(part1)

                if len(part2) == 1 and isint(part2[0]) and 2 <= int(part2[0]) <= self.max_expanded_power:
                    current_node = self.insert_new_operator("*", [node1] * int(part2[0]), "infix")
                elif (self.reciprocal_keys and len(part2) == 2 and part2[0] == "-" and isint(part2[1])
                      and 1 <= int(part2[1]) <= max(1, self.max_expanded_power)):
                    reciprocal = self.insert_new_asymmetric_operator("/", ["1", node1], "infix")
                    n = int(part2[1])
                    current_node = reciprocal if n == 1 else self.insert_new_operator("*", [reciprocal] * n, "infix")
                else:
                    node2 = self.parse_expression(part2)
                    current_node = self.insert_new_asymmetric_operator(token, [node1, node2], "prefix_brackets")

            elif token in ["+", "*"]:
                if not current_node:
                    print("Two argument operator with only one argument! " + str(expr_split))
                    raise Exception("Two argument operator with only one argument! " + str(expr_split))

                sub_expr = self.get_next_node(expr_split[token_index + 1:])
                token_index += len(sub_expr)

                node = self.parse_expression(sub_expr)

#                print(expr_split)
#                print(expr_split[token_index+1:])
#                print(token, sub_expr)
                current_node = self.insert_new_operator(token, [current_node, node], "infix")

            elif token in ["-", "/"]:
                if not current_node:
                    print("Two argument operator with only one argument! " + str(expr_split))
                    raise Exception("Two argument operator with only one argument! " + str(expr_split))

                sub_expr = self.get_next_node(expr_split[token_index + 1:])
                token_index += len(sub_expr)

                node = self.parse_expression(sub_expr)
                if not node:
                    print("Brak drugiego argumentu dla operatora! ")
                    print(expr_split)
                    print(sub_expr)

                current_node = self.insert_new_asymmetric_operator(token, [current_node, node], "infix")

            elif token in self.inputs:
                input_type = self.inputs[token].type
#                print(token)
                operator = ""
                if "*" in input_type:
                    for i in range(3):
                        token_index += 1
                        operator += expr_split[token_index]

                if token not in self.graph.nodes:
                    self.graph.add_node(token, variable=token, kind="input", level=0)
                    self.create_prime_form(token)

                if operator:
                    current_node = self.insert_new_operator(operator, [token], "postfix")
                else:
                    current_node = token

            elif token in self.constants:
                current_node = token
            elif token in self.variables_to_nodes:
                current_node = self.variables_to_nodes[token]
            elif token == "(":
                sub_expr = self.get_next_node(expr_split[token_index:])
                token_index += len(sub_expr) - 1
                sub_expr = sub_expr[1:-1]
#                print(sub_expr)
                node = self.parse_expression(sub_expr)

                if not current_node:
                    current_node = node
                else:
                    print("No operator found! " + str(expr_split))
                    raise Exception("No operator found! " + str(expr_split))

            elif isint(token):
                current_node = token
                if token not in self.graph.nodes:
                    self.graph.add_node(token, variable=token, kind="integer", level=0)
                    self.create_integer_form(token, int(token))

            elif isfloat(token):
                current_node = token
                if token not in self.graph.nodes:
                    self.graph.add_node(token, variable=token, kind="input", level=0)
                    self.create_input_form(token)
            else:
                print("Unknown token! " + token + " in " + str(expr_split))
                raise Exception("Unknown token! " + token + " in " + str(expr_split))

            token_index += 1

        return current_node

    def get_next_node(self, expr_list):
        token_index = 0
        token_limit = len(expr_list)

        internal_expression = []
        bracket_stack = []

        while token_index < token_limit:
            token = expr_list[token_index]
            internal_expression.append(token)

#            tokenRecognized = False

            if token == "(":
                bracket_stack.append("(")
            elif token == ")":
                if bracket_stack[-1] == "(":
                    bracket_stack.pop()
                else:
                    print("Brackets error!")
                    raise Exception("Brackets error!")

            elif token in ["std::exp", "std::sqrt", "std::pow", "-"]:
                token_index += 1
                continue

            elif token in self.inputs:
                input_type = self.inputs[token].type

                if "*" in input_type:

                    for i in range(3):
                        token_index += 1
                        token = expr_list[token_index]
                        internal_expression.append(token)

            if not bracket_stack and token not in ("+", "-"):
                break

            token_index += 1

        return internal_expression

    def get_next_operator_and_node(self, expr_list):
        internal_expression = []
        next_token = expr_list[0]

        if next_token not in ["+", "*", "-", "/"]:
            print("No operator after variable")
            raise Exception("No operator after variable")

        internal_expression.append(next_token)
        return internal_expression + self.get_next_node(expr_list[1:])

    def rebuild_variable_names(self, sorted_nodes):

        constant_index = 0
        variables_to_reuse = []

        for node in sorted_nodes:

            if self.graph.nodes[node]["kind"] != "middle":
                continue

            node_variable = self.graph.nodes[node]["variable"]
            predecessors_no = len(list(self.graph.predecessors(node)))

            if not variables_to_reuse or predecessors_no == 1:
                self.graph.nodes[node]["new_definition"] = True
                if not node_variable or self.constant_prefix in str(
                        node_variable):  # zeby nie powtorzyc nazwy zmiennych np podczas rebuildu grafu
                    self.graph.nodes[node]["variable"] = self.constant_prefix + str(constant_index)
                    constant_index += 1

            else:
                self.graph.nodes[node]["variable"] = variables_to_reuse.pop()
                self.graph.nodes[node]["new_definition"] = False

    def add_edge_or_increase_fold(self, node_from, node_to):
        if node_to in self.graph[node_from]:
            self.graph[node_from][node_to]["fold"] += 1
        else:
            self.graph.add_edge(node_from, node_to, fold=1)

    def emission_order(self):
        """All graph nodes in the order write_function_from_graph emits them (see emit_order)."""
        nodes = list(nx.topological_sort(self.graph))
        if self.emit_order == "topological":
            return nodes
        if self.emit_order != "dfs":
            raise ValueError("Unknown emit_order: " + str(self.emit_order))

        position = {node: index for index, node in enumerate(nodes)}

        def sorted_inputs(node):
            return iter(sorted(self.graph.predecessors(node), key=position.__getitem__))

        emitted = set()
        order = []
        roots = [node for node in nodes if self.graph.nodes[node].get("kind") == "output"] + nodes
        for root in roots:
            if root in emitted:
                continue
            emitted.add(root)
            stack = [(root, sorted_inputs(root))]
            while stack:  # iterative post-order DFS: graphs have up to ~300k nodes
                node, inputs = stack[-1]
                for input_node in inputs:
                    if input_node not in emitted:
                        emitted.add(input_node)
                        stack.append((input_node, sorted_inputs(input_node)))
                        break
                else:
                    stack.pop()
                    order.append(node)
        return order

    def is_integer_expression(self, node):
        """Would C++ give the expression written for the node an integer type (and so truncate a division)?"""
        data = self.graph.nodes[node]
        if data["kind"] == "integer":
            return True
        return data.get("operator") in ("+", "-", "*") and all(
            self.is_integer_expression(pred) for pred in self.graph.predecessors(node))

    def write_function_from_graph(self, function_name, file):
        cycles = list(nx.simple_cycles(self.graph))

        for cycle in cycles:
            print("########### Znaleziono cykl ############")
            print("ilosc wierzcholkow: ", len(cycle))
#            for node in cycle:
#                print()

        nodes = self.emission_order()

        self.rebuild_variable_names(nodes)

        file.write("void " + function_name + "(\n")

        for arg in self.arguments[:-1]:
            file.write(arg.type+" " + arg.name + " , \n")

        last_argument = self.arguments[-1]
        file.write(last_argument.type +" " + last_argument.name + " ) \n")
        file.write("{\n")

        constant_res_index = 0
        for node in nodes:
            if "kind" not in self.graph.nodes[node]:
                print("nie ma rodzaju!", node)
                print(self.graph.nodes[node])
                raise Exception("Node without a kind!")

            if self.graph.nodes[node]["kind"] == "input":
                print("wejsciowy", node, self.graph.nodes[node])
                continue

            elif self.graph.nodes[node]["kind"] == "integer":
                print("liczba calkowita", node, self.graph.nodes[node])
                self.graph.nodes[node]["variable"] = str(self.forms.integer_value(self.graph.nodes[node]["form"]))
                continue

            else:
                input_list = self.prepare_input_list(self.graph, node)

                succesors = list(self.graph.successors(node))
                successors_no = len(succesors)
                first_fold = 0  # useful only if successors_no == 1
                if succesors:
                    first_fold = self.graph[node][succesors[0]]["fold"]

                fix_type = self.graph.nodes[node]["fix"]

                if fix_type == "prefix" and len(input_list) > 1:
                    raise Exception(
                        "One argument prefix operator with more arguments! Operator:" +
                        self.graph.nodes[node]["operator"])

#                realArgNo = 0
#                print("node: ", node, " inputs: ", input_list)

#                for inp in input_list:
#                    realArgNo += self.graph[inp][node]["fold"]

#                if fix_type == "infix" and realArgNo <= 1:
#                    raise Exception("Infix operator with one or less arguments! Operator:"+self.graph.nodes[node]["operator"] +
#                                    " number of inputs: "+str(realArgNo) + " node: "+node )

                operator = self.graph.nodes[node]["operator"]
                command = ""
                if fix_type == "prefix":
                    command = operator + input_list[0]
                elif fix_type == "prefix_brackets":
                    input_str = " , ".join(input_list)
                    command = operator + "(" + input_str + ")"
                elif fix_type == "infix":
                    if operator == "/" and all(self.is_integer_expression(n) for n in self.graph.predecessors(node)):
                        input_list[0] = "1.0*" + input_list[0] if input_list[0] != "1" else "1.0"
                    command = operator.join(input_list)
                elif fix_type == "postfix":
                    command = input_list[0] + operator
                else:
                    raise Exception("Uknown operator type")
                # TODO poprawic czytelnosc
                if successors_no != 1 or len(
                        command) > 80 or first_fold != 1 or self.graph.nodes[node]["kind"] == "output":
                    if self.graph.nodes[node]["kind"] == "middle":
                        if self.graph.nodes[node]["new_definition"]:
                            file.write("    double " + self.graph.nodes[node]["variable"] + " = " + command + ";\n")
                        else:
                            file.write("    " + self.graph.nodes[node]["variable"] + " = " + command + ";\n")
                    elif self.graph.nodes[node]["kind"] == "output":
                        eq_op = self.graph.nodes[node]["eq"]
                        if len(self.graph.nodes[node]["variables"]) == 1 and successors_no == 0:
                            file.write("    " + self.graph.nodes[node]["variables"]
                                       [0] + " " + eq_op + " " + command + ";\n")
                        else:
                            if not self.graph.nodes[node]["variable"]:
                                new_constant = "res" + str(constant_res_index)
                            else:
                                new_constant = self.graph.nodes[node]["variable"]

                            file.write("    const double " + new_constant + " = " + command + ";\n")
                            constant_res_index += 1

                            for output_var in self.graph.nodes[node]["variables"]:
                                file.write("    " + output_var + " " + eq_op + " " + new_constant + ";\n")
                    else:
                        raise Exception("Unknown kind of node!")

                else:
                    self.graph.nodes[node]["variable"] = " ( " + command + " ) "

        file.write("}\n")

    def dump_node_form_data(self, node, file_to_write):
        form = self.graph.nodes[node]["form"]
        subform_key_to_atom_distribution = {}
        for sub_key in form.subforms:
            subform_key_to_atom_distribution[sub_key] = self.prime_factorization(sub_key)

        sorted_subform_keys = sorted(list(subform_key_to_atom_distribution.keys()))

        f2w = open(file_to_write, 'w')

        for sub_key in sorted_subform_keys:
            f2w.write(80 * "#" + "\n")
            f2w.write("Subform Key: " + str(sub_key) + "\n")
            f2w.write("Subform coeff: " + str(form.subforms[sub_key]) + "\n")
            f2w.write("Atom distribution:\n")

            sorted_atoms = sorted(list(subform_key_to_atom_distribution[sub_key].keys()))
            for atom in sorted_atoms:
                f2w.write(str(atom) + "[" + self.subform_factory.subform_id_to_node[atom] +
                          "] : " + str(subform_key_to_atom_distribution[sub_key][atom]) + "\n")

        f2w.close()

    def clean_forms(self):
        for node in self.graph.nodes:
            kind = self.graph.nodes[node]["kind"]

            if kind == "input" or kind == "integer":
                continue

            operator = self.graph.nodes[node]["operator"]

            if operator not in ["+", "-", "*"]:
                continue

            if "form" in self.graph.nodes[node]:
                del self.graph.nodes[node]["form"]

    """Po zmianach w grafie, ktore mogły spowodować powstanie rownowartosciowych wierzcholkow,
    ta funkcja powinna je usunac. Kazdy wierzcholek starego grafu ma modyfikowany atrybut variable -> nazwa wierzcholka w nowym grafie.
    Czy moze zmienic sie znaczenie liczb pierwszych w subform factory? Inputy i asymetryczne operatory rowniez powinny miec kopiowane formy?
    """

    def rebuild_graph(self, delete_unnecessary_forms=True):
        # variable w external_graph - sluzy do przechowania nazw wierzcholkow
        self.log("Rebuild graph start...")
        old_graph, self.graph = self.graph, nx.DiGraph()
#        oldVariables2nodes = deepcopy(self.variables_to_nodes)
        self.log("Nodes to process: " + str(len(old_graph.nodes)))
        self.add_unity_node_if_not_existing()

        self.variables_to_nodes = {}
        self.key_to_unique_operator_nodes = {}
        self.not_canonical_key_to_node = {}
        self.operators = {}
#        self.subform_factory.subform_id_to_node = {}
        self.subform_factory.clean()
        old_node_to_subform_id, self.subform_factory.node_to_subform_id = self.subform_factory.node_to_subform_id, {}
#        self.subform_factory.clean()

        nodes = list(nx.topological_sort(old_graph))

        node_to_expected_successors_no = defaultdict(int)
        nodes_processed = 0

        for node in nodes:
            kind = old_graph.nodes[node]["kind"]

            if kind == "input":
                new_node = node
                self.graph.add_node(new_node, variable=old_graph.nodes[node]["variable"], kind="input", level=0)
                self.create_input_form(new_node)
                self.key_to_unique_operator_nodes[old_graph.nodes[node]["form"].generate_key()] = new_node

                if "origin" in old_graph.nodes[node]:
                    self.graph.nodes[new_node]["origin"] = old_graph.nodes[node]["origin"]

            elif kind == "integer":
                new_node = old_graph.nodes[node]["variable"]
                self.graph.add_node(
                    new_node,
                    variable=old_graph.nodes[node]["variable"],
                    kind="integer",
                    level=0,
                    form=old_graph.nodes[node]["form"],
                    canonical_key=old_graph.nodes[node]["form"].generate_key())
                self.key_to_unique_operator_nodes[old_graph.nodes[node]["form"].generate_key()] = new_node
                if "origin" in old_graph.nodes[node]:
                    self.graph.nodes[new_node]["origin"] = old_graph.nodes[node]["origin"]
            else:
                symmetry = old_graph.nodes[node]["symmetric"]
                inputs_list = self.prepare_input_list(old_graph, node)

                if symmetry:
                    new_node = self.insert_new_operator(old_graph.nodes[node]["operator"],
                                                        inputs_list, old_graph.nodes[node]["fix"])
                else:
                    new_node = self.insert_new_asymmetric_operator(old_graph.nodes[node]["operator"],
                                                                   inputs_list, old_graph.nodes[node]["fix"])

                node_to_expected_successors_no[new_node] += len(list(old_graph.successors(node)))

                for pred in self.graph.predecessors(new_node):
                    if self.graph.nodes[pred]["kind"] in ["input", "output", "integer"]:
                        continue

                    if not self.graph.nodes[pred]["operator"] in ["+", "-", "*"]:
                        continue

                    successors_no = len(list(self.graph.successors(pred)))
                    if successors_no == node_to_expected_successors_no[pred] and "form" in self.graph.nodes[pred] and delete_unnecessary_forms:
                        del self.graph.nodes[pred]["form"]

                if (self.graph.nodes[new_node]["kind"] in ("input", "integer")
                        and old_graph.nodes[node]["kind"] == "middle"):
                    # the node turned out to equal an input or a literal, e.g. (a * b) / b: use that one unchanged
                    old_graph.nodes[node]["variable"] = new_node
                    continue

                self.graph.nodes[new_node]["variable"] = old_graph.nodes[node]["variable"]

                force_new_prime = False
                if self.graph.nodes[new_node]["variable"] in self.variables_to_freeze:
                    force_new_prime = True

                self.graph.nodes[new_node]["kind"] = old_graph.nodes[node]["kind"]

                if "variables" in old_graph.nodes[node]:
                    if "variables" in self.graph.nodes[new_node]:
                        self.graph.nodes[new_node]["variables"] += old_graph.nodes[node]["variables"]
                    else:
                        self.graph.nodes[new_node]["variables"] = old_graph.nodes[node]["variables"]

                    for var in self.graph.nodes[new_node]["variables"]:
                        if var in self.variables_to_freeze:
                            force_new_prime = True
                            break

                if force_new_prime:
                    self.create_prime_form(new_node)

                if "origin" in old_graph.nodes[node]:
                    self.graph.nodes[new_node]["origin"] = old_graph.nodes[node]["origin"]

                if "eq" in old_graph.nodes[node]:
                    self.graph.nodes[new_node]["eq"] = old_graph.nodes[node]["eq"]

                old_graph.nodes[node]["variable"] = new_node

            if "form" in old_graph.nodes[node]:
                del old_graph.nodes[node]["form"]

            if node in old_node_to_subform_id:
                subform_id = old_node_to_subform_id[node]

                self.subform_factory.subform_id_to_node[subform_id] = new_node
                self.subform_factory.node_to_subform_id[new_node] = subform_id

            nodes_processed += 1

            if nodes_processed % 500 == 0:
                self.log("Nodes processed: " + str(nodes_processed))

        print("stan operatorow: ")
        print(self.operators)
        self.log("Rebuild graph finished")

    def mark_nodes_origin(self):
        for node in self.graph.nodes:
            self.graph.nodes[node]["origin"] = set([self.name])

    def analyse_origin(self):
        origin_dict = defaultdict(int)
        interface_dict = defaultdict(int)

        kinds_without_origin = set([])
        for node in self.graph.nodes:
            if "origin" in self.graph.nodes[node]:
                origin_set = self.graph.nodes[node]["origin"]
                key = self.graph.nodes[node]["kind"] + "-".join(sorted(list(origin_set)))

                origin_dict[key] += 1

                successors = list(self.graph.successors(node))

                if not successors:
                    continue

                s_keys = set([])
                for s in successors:
                    origin_set = self.graph.nodes[s]["origin"]
                    SKey = self.graph.nodes[node]["kind"] + "-".join(sorted(list(origin_set)))
                    s_keys.add(SKey)

                if len(s_keys) == 1 and list(s_keys)[0] == key:
                    continue

                s_keys.discard(key)
                interface_key = key + "->" + "+".join(sorted(list(s_keys)))
                interface_dict[interface_key] += 1

            else:
                kinds_without_origin.add(self.graph.nodes[node]["kind"])

        print("Origin status:")
        total = 0
        for key in sorted(list(origin_dict.keys())):
            print(key, origin_dict[key])
            total += origin_dict[key]
        print("total: ", total, len(self.graph.nodes))
        print("node without origin: ", kinds_without_origin)

        print("Interface nodes status:")
        for key in interface_dict:
            print(key, interface_dict[key])

    def merge_with_external_graph(self, external_graph, external_name):
        # variable w external_graph - sluzy do przechowania nazw wierzcholkow
        self.log("Merging graph start...")

        self.external_function_names.add(external_name)
        nodes = list(nx.topological_sort(external_graph))
#        external2internalNode = {}

#        nodes_no = len(self.graph.nodes)

        for node in nodes:
            kind = external_graph.nodes[node]["kind"]

            if kind == "input":
                new_node = node
                variable = external_graph.nodes[node]["variable"]
                float_node = isfloat(variable)
#                external2internalNode[node] = node
                if new_node not in self.graph.nodes and not float_node:
                    raise Exception("Not recognised input node from external graph")

                elif new_node not in self.graph.nodes and float_node:
                    self.graph.add_node(variable, variable=variable, kind="input", level=0)
                    self.create_input_form(variable)

                if variable in self.graph.nodes:
                    if "origin" in self.graph.nodes[new_node]:
                        self.graph.nodes[variable]["origin"].add(external_name)
                    else:
                        self.graph.nodes[variable]["origin"] = set([external_name])
#                    external2internalNode[node] = variable

            elif kind == "integer":
                new_node = external_graph.nodes[node]["variable"]
                variable = external_graph.nodes[node]["variable"]
#                external2internalNode[node] = new_node

                if new_node not in self.graph.nodes:
                    self.graph.add_node(variable, variable=variable, kind="integer", level=0)
                    self.create_integer_form(variable, int(variable))
                    print("tworzony integer")

                if new_node in self.graph.nodes:
                    if "origin" in self.graph.nodes[new_node]:
                        self.graph.nodes[variable]["origin"].add(external_name)
                    else:
                        self.graph.nodes[variable]["origin"] = set([external_name])
#                    external2internalNode[node] = variable
            else:
                symmetry = external_graph.nodes[node]["symmetric"]

#                internalPrecessors = []
#                for externalPredecessor in external_graph.predecessors(node):
#                    internalPrecessors.append( external2internalNode[externalPredecessor] )

#                inputs_list = self.prepare_input_list_for_external(self.graph, external_graph, external2internalNode, node)
                inputs_list = self.prepare_input_list(external_graph, node)


#                if None in inputs_list:
#                    raise Exception("None among inputs")

#                new_nodes_no = len(self.graph.nodes)
#                if new_nodes_no > nodes_no:
#                    print(symmetry)
#                    raise Exception("tego nie rozumiem")

                if symmetry:
                    new_node = self.insert_new_operator(external_graph.nodes[node]["operator"],
                                                        inputs_list, external_graph.nodes[node]["fix"])
                else:
                    new_node = self.insert_new_asymmetric_operator(external_graph.nodes[node]["operator"],
                                                                   inputs_list, external_graph.nodes[node]["fix"])

#                external2internalNode[node] = new_node
#                new_nodes_no = len(self.graph.nodes)
#                if new_nodes_no > nodes_no:
#                    print(symmetry)
#                    print(new_node)
#                    print("poziom: ", self.graph.nodes[new_node]["level"])
#                    allPredecessors = set([])
#                    allPredecessorsKinds = set([])
#                    predecessors2analyse = set(self.graph.predecessors(new_node) )
#                    while predecessors2analyse:
#                        newPredecessor = predecessors2analyse.pop()
#                        allPredecessors.add(newPredecessor)
#                        allPredecessorsKinds.add( str(self.graph.nodes[newPredecessor]["origin"]) )
#                        predecessors2analyse |= set(self.graph.predecessors(newPredecessor) )
#
#                    print("all predecessors ", allPredecessors)
#                    print("kinds", allPredecessorsKinds)
#                    print(list(self.graph.predecessors(new_node)))
#
#                    actualPredecessors = list(self.graph.predecessors(new_node))
#                    siblings = set( self.graph.successors( actualPredecessors.pop() ) )
#
#                    while actualPredecessors:
#                        siblings &= set( self.graph.successors( actualPredecessors.pop() ) )
#
#                    print("blizniaki: ", siblings)
#                    for s in siblings:
#                        print( self.graph.nodes[s]["form"].subforms )
#

                kind = external_graph.nodes[node]["kind"]
                self.graph.nodes[new_node]["kind"] = kind
                if kind == "output":
                    self.graph.nodes[new_node]["variable"] = external_graph.nodes[node]["variable"]

                if "variables" in external_graph.nodes[node]:
                    self.graph.nodes[new_node]["variables"] = external_graph.nodes[node]["variables"]

                if "origin" in self.graph.nodes[new_node]:
                    self.graph.nodes[new_node]["origin"].add(external_name)
                else:
                    self.graph.nodes[new_node]["origin"] = set([external_name])

                if "eq" in external_graph.nodes[node]:
                    self.graph.nodes[new_node]["eq"] = external_graph.nodes[node]["eq"]

                external_graph.nodes[node]["variable"] = new_node

        print("stan operatorow: ")
        print(self.operators)
        self.log("Merging graphs finished")

    def prepare_input_list(self, graph, node):
        # hehe w variable musi byc nazwa odpowiednich wierzcholkow
        predecessors = list(graph.predecessors(node))

        if not predecessors:
            print(node)
            raise Exception("Node without predecessors!")

        order_to_predecessor = {}

        if not graph.nodes[node]["symmetric"]:
            for pred in predecessors:
                order_to_predecessor[graph[pred][node]["order"]] = pred

        predecessor_to_fold = {}
        for pred in predecessors:
            predecessor_to_fold[pred] = graph[pred][node]["fold"]

        input_list = []

        if order_to_predecessor:
            for order in sorted(list(order_to_predecessor.keys())):
                pred = order_to_predecessor[order]
                input_list += predecessor_to_fold[pred] * [graph.nodes[pred]["variable"]]

        else:
            for pred in predecessor_to_fold:
                input_list += predecessor_to_fold[pred] * [graph.nodes[pred]["variable"]]

        return input_list

    def prepare_input_list_for_external(self, graph, external_graph, external_to_internal, node):
        predecessors = list(external_graph.predecessors(node))

        if not predecessors:
            print(node)
            raise Exception("Node without predecessors!")

        order_to_predecessor = {}

        if not external_graph.nodes[node]["symmetric"]:
            for pred in predecessors:
                order_to_predecessor[external_graph[pred][node]["order"]] = external_to_internal[pred]

        predecessor_to_fold = {}
        for pred in predecessors:
            predecessor_to_fold[external_to_internal[pred]] = external_graph[pred][node]["fold"]

        input_list = []

        if order_to_predecessor:
            for order in sorted(list(order_to_predecessor.keys())):
                pred = order_to_predecessor[order]
                input_list += predecessor_to_fold[pred] * [pred]

        else:
            for pred in predecessor_to_fold:
                input_list += predecessor_to_fold[pred] * [pred]

        return input_list
