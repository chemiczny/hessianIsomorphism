"""Resubstitution: redefine a node as one operation on two nodes that already exist, if that saves work.

CSE merges nodes with equal values, but it does not notice that e.g. a sum equals the product of two nodes
computed for another output. For every node N this pass looks for existing nodes A, B with N = A + B, A - B or
A * B. The gain is the cost of everything that is no longer needed once N drops its old inputs (N's private
cone, minus what A and B still use), minus the one new operation. Hits are applied at once and the dead nodes
removed, so later searches see the current graph and no saving is counted twice.

Nodes are compared by their value at a random point of the field of integers mod p (as in the fingerprint keys,
canonical.py). A numpy search mod a 31-bit prime preselects the pairs; it cannot miss an identity, and the
few accidental matches are rejected by an independent evaluation mod 2^127 - 1.
"""
import random
from collections import Counter

import networkx as nx

from .canonical import FINGERPRINT_MODULUS, rational_residue
from .parsing_utilities import exact_literal

SMALL_PRIME = (1 << 31) - 1  # products of two residues fit in 64 bits
FILTER_BITS = 24
ARITHMETIC = ("+", "-", "*", "/")
REPLACEABLE = ("+", "-", "*")


def ordered_inputs(graph, node):
    """[(input, multiplicity)], in operand order for the asymmetric operators."""
    edges = [(data.get("order", 0), pred, data["fold"]) for pred, _, data in graph.in_edges(node, data=True)]
    return [(pred, fold) for _, pred, fold in sorted(edges, key=lambda edge: edge[0])]


def evaluate(graph, modulus, seed):
    """Value of every node mod `modulus`; inputs and non-arithmetic results get random values."""
    values = {}
    for node in nx.topological_sort(graph):
        data = graph.nodes[node]
        operator = data.get("operator")
        if data["kind"] == "integer":
            values[node] = int(data["variable"]) % modulus
        elif data["kind"] == "input" and exact_literal(str(data["variable"])) is not None:
            values[node] = rational_residue(exact_literal(str(data["variable"])), modulus)
        elif data["kind"] == "input" or operator not in ARITHMETIC:
            values[node] = random.Random(f"{seed}/{node}").randrange(2, modulus)
        else:
            inputs = ordered_inputs(graph, node)
            first = values[inputs[0][0]]
            if operator == "+":
                values[node] = sum(values[n] * fold for n, fold in inputs) % modulus
            elif operator == "*":
                product = 1
                for n, fold in inputs:
                    product = product * pow(values[n], fold, modulus) % modulus
                values[node] = product
            elif operator == "-":
                values[node] = (-first if len(inputs) == 1 else first - values[inputs[1][0]]) % modulus
            else:
                values[node] = first * pow(values[inputs[1][0]], -1, modulus) % modulus
    return values


def node_cost(graph, node):
    """Number of operations the node takes; inputs and constants are free."""
    data = graph.nodes[node]
    if data["kind"] in ("input", "integer"):
        return 0
    if data["operator"] in ("+", "*"):
        return sum(edge["fold"] for _, _, edge in graph.in_edges(node, data=True)) - 1
    return 1


def total_cost(graph):
    return sum(node_cost(graph, node) for node in graph)


def private_cone(graph, node, keep=()):
    """(cost, nodes): `node` and everything that is used only through it, except what `keep` needs."""
    lost, cone, stack = Counter(), {node}, [node]
    while stack:
        for pred in graph.predecessors(stack.pop()):
            lost[pred] += 1
            if lost[pred] == graph.out_degree(pred) and pred not in keep and graph.nodes[pred]["kind"] == "middle":
                cone.add(pred)
                stack.append(pred)
    return sum(node_cost(graph, n) for n in cone), cone


class Resubstitution:
    def __init__(self, graph):
        import numpy  # optional dependency (extra "resub"), needed only by this pass
        self.np = numpy
        self.graph = graph
        self.replaced = Counter()  # operator -> number of redefined nodes
        self.removed = []

        self.exact = evaluate(graph, FINGERPRINT_MODULUS, "exact")
        for attempt in range(5):
            try:
                small = evaluate(graph, SMALL_PRIME, f"small{attempt}")
                break
            except ValueError:  # a denominator is 0 mod the small prime at this point (chance ~1e-9 each)
                continue
        else:
            raise ZeroDivisionError("a denominator of the graph is identically zero")
        # output nodes are never operands: they are written as `out[i] += ...`
        self.nodes = [n for n in graph if graph.nodes[n]["kind"] != "output"]
        self.small = small
        self.values = numpy.array([small[n] for n in self.nodes], dtype=numpy.uint64)
        # the inverse of 0 is 0: such a node never passes the exact check as a factor
        self.inverses = numpy.array([pow(small[n], -1, SMALL_PRIME) if small[n] else 0 for n in self.nodes],
                                    dtype=numpy.uint64)
        self.small_to_nodes = {}
        for n in self.nodes:
            self.small_to_nodes.setdefault(small[n], []).append(n)
        self.present = numpy.zeros(1 << FILTER_BITS, dtype=bool)
        self.present[self.values & numpy.uint64((1 << FILTER_BITS) - 1)] = True

    def pairs(self, node):
        """All (operator, A, B) of existing nodes with node = A operator B."""
        np, prime = self.np, self.np.uint64(SMALL_PRIME)
        target = np.uint64(self.small[node])
        mask = np.uint64((1 << FILTER_BITS) - 1)
        exact, wanted = self.exact, self.exact[node]
        for operator, partners in (("*", target * self.inverses % prime),
                                   ("+", (target + prime - self.values) % prime),
                                   ("-", (self.values + prime - target) % prime)):
            for index in np.flatnonzero(self.present[partners & mask]).tolist():
                a = self.nodes[index]
                for b in self.small_to_nodes.get(int(partners[index]), ()):
                    if a not in self.graph or b not in self.graph:
                        continue
                    if operator == "*":
                        value = exact[a] * exact[b]
                    else:
                        value = exact[a] + exact[b] if operator == "+" else exact[a] - exact[b]
                    if value % FINGERPRINT_MODULUS == wanted:
                        yield operator, a, b

    def best_replacement(self, node):
        best_gain, best = 0, None
        if private_cone(self.graph, node)[0] < 2:
            return best_gain, best
        descendants = None
        for operator, a, b in self.pairs(node):
            if node in (a, b):
                continue
            if operator == "-" and self.graph.nodes[b]["kind"] == "integer":
                continue  # would be written as a--1 for a negative constant
            gain = private_cone(self.graph, node, (a, b))[0] - 1
            if gain <= best_gain:
                continue
            if descendants is None:
                descendants = nx.descendants(self.graph, node)
            if a not in descendants and b not in descendants:
                best_gain, best = gain, (operator, a, b)
        return best_gain, best

    def replace(self, node, operator, a, b):
        dead = private_cone(self.graph, node, (a, b))[1] - {node}
        self.graph.remove_edges_from(list(self.graph.in_edges(node)))
        self.graph.remove_nodes_from(dead)
        self.removed += dead
        self.graph.nodes[node].update(operator=operator, fix="infix", symmetric=operator != "-")
        if a == b:
            self.graph.add_edge(a, node, fold=2, order=0)
        else:
            self.graph.add_edge(a, node, fold=1, order=0)
            self.graph.add_edge(b, node, fold=1, order=1)
        self.replaced[operator] += 1

    def run_pass(self):
        """Visit every node once, outputs first; return the number of operations saved."""
        saved = 0
        for node in reversed(list(nx.topological_sort(self.graph))):
            if node in self.graph and self.graph.nodes[node].get("operator") in REPLACEABLE:
                gain, replacement = self.best_replacement(node)
                if replacement:
                    self.replace(node, *replacement)
                    saved += gain
        return saved
