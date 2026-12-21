#!/usr/bin/env python3
"""Replace nodes by ONE or TWO operations on existing nodes (hessopt's resubstitution tries one), and count the saving.

usage: two_op_search.py [--resubstitution] [--workers N] [--limit SECONDS]
                        [--min-cone N] [--max-cone N] [--shuffle] FILE.cpp

An experiment, not an optimizer: it reports the operation count and writes no C++. The values of all pairs of nodes are
indexed (2 n^2 entries: about 2 GB at the peak for n = 6600), then N = B op C and N = A op (B op C) are lookups.
Matches are found mod two 31-bit primes and confirmed mod 2^127 - 1. Outputs may be operands too.
With --limit the search stops early and says PARTIAL; --shuffle makes the visited part a random sample."""
import argparse
import random
import time
from multiprocessing import get_context

import networkx as nx
import numpy as np

from common import is_output, load, node_cost
from hessopt.canonical import FINGERPRINT_MODULUS
from hessopt.resubstitution import evaluate, private_cone, total_cost

PRIMES = ((1 << 31) - 1, (1 << 31) - 19)
MODULI = [np.uint64(prime) for prime in PRIMES]


def combine(residues):
    return residues[0] | (residues[1] << np.uint64(31))


class PairIndex:
    def __init__(self, graph):
        self.graph = graph
        self.nodes = list(graph)
        self.position = {node: i for i, node in enumerate(self.nodes)}
        exact = evaluate(graph, FINGERPRINT_MODULUS, "exact")
        self.exact = [exact[node] for node in self.nodes]
        small = [evaluate(graph, prime, f"small{prime}") for prime in PRIMES]
        self.values = [np.array([s[node] for node in self.nodes], dtype=np.uint64) for s in small]
        self.inverses = [np.array([pow(int(x), -1, prime) if x else 0 for x in v], dtype=np.uint64)
                         for v, prime in zip(self.values, PRIMES)]
        n = len(self.nodes)
        # row i: i + j (j >= i), i * j (j >= i), i - j (all j)
        self.offsets = np.array([0] + [3 * n - 2 * i for i in range(n)], dtype=np.int64).cumsum()
        self.keys = np.empty(self.offsets[-1], dtype=np.uint64)
        for i in range(n):
            start, middle = self.offsets[i], n - i
            x = [v[i] for v in self.values]
            rest = [v[i:] for v in self.values]
            row = self.keys[start:self.offsets[i + 1]]
            row[:middle] = combine([(b + a) % m for a, b, m in zip(x, rest, MODULI)])
            row[middle:2 * middle] = combine([(b * a) % m for a, b, m in zip(x, rest, MODULI)])
            row[2 * middle:] = combine([(a + m - b) % m for a, b, m in zip(x, self.values, MODULI)])
        self.order = np.argsort(self.keys).astype(np.uint32)
        self.keys.sort()

    def decode(self, entry):
        k = int(self.order[entry])
        i = int(np.searchsorted(self.offsets, k, side="right")) - 1
        k -= int(self.offsets[i])
        middle = len(self.nodes) - i
        if k < middle:
            return "+", i, i + k
        return ("*", i, i + k - middle) if k < 2 * middle else ("-", i, k - 2 * middle)

    def lookup(self, wanted):
        """(i, pair) for every indexed pair whose value is wanted[i]"""
        first = np.searchsorted(self.keys, wanted)
        found = self.keys[np.minimum(first, len(self.keys) - 1)] == wanted
        for i in np.flatnonzero(found).tolist():
            entry = int(first[i])
            while entry < len(self.keys) and self.keys[entry] == wanted[i]:
                yield i, self.decode(entry)
                entry += 1

    def pair_value(self, operator, b, c):
        b, c = self.exact[b], self.exact[c]
        return (b * c if operator == "*" else b + c if operator == "+" else b - c) % FINGERPRINT_MODULUS

    def replacements(self, node, keep_best=200):
        """[(gain, cost, first, second)]: node = b op c (cost 1) or a op (b op c) (cost 2); op "r" is pair - a."""
        n, target = self.position[node], self.exact[self.position[node]]
        forbidden = {self.position[x] for x in nx.descendants(self.graph, node)} | {n}
        t = [v[n] for v in self.values]
        found, needed_cost = [], {}

        def add(cost, first, second, operands):
            if operands & forbidden:
                return
            if operands not in needed_cost:
                needed_cost[operands] = private_cone(self.graph, node, {self.nodes[i] for i in operands})[0]
            if needed_cost[operands] >= cost:
                found.append((needed_cost[operands] - cost, cost, first, second))

        for _, pair in self.lookup(combine([x[None] for x in t])):
            if self.pair_value(*pair) == target:
                add(1, pair, None, frozenset(pair[1:]))
        if private_cone(self.graph, node)[0] >= 3:
            for operator, partner in (
                    ("+", [(x + m - v) % m for x, v, m in zip(t, self.values, MODULI)]),
                    ("-", [(v + m - x) % m for x, v, m in zip(t, self.values, MODULI)]),
                    ("r", [(v + x) % m for x, v, m in zip(t, self.values, MODULI)]),
                    ("*", [x * v % m for x, v, m in zip(t, self.inverses, MODULI)])):
                for a, pair in self.lookup(combine(partner)):
                    if a in forbidden or pair[1] in forbidden or pair[2] in forbidden:
                        continue
                    x, y = self.exact[a], self.pair_value(*pair)
                    value = {"+": x + y, "-": x - y, "r": y - x, "*": x * y}[operator]
                    if value % FINGERPRINT_MODULUS == target:
                        add(2, (operator, a), pair, frozenset((a, *pair[1:])))
        return sorted(found, key=lambda r: -r[0])[:keep_best]


def scan(node):
    return node, INDEX.replacements(node)


def wire(graph, node, operator, a, b):
    graph.nodes[node].update(operator=operator)
    if a == b:
        graph.add_edge(a, node, fold=2, order=0)
    else:
        graph.add_edge(a, node, fold=1, order=0)
        graph.add_edge(b, node, fold=1, order=1)


def apply_best(graph, nodes, node, candidates):
    """Apply the best candidate that is still valid; return the operations saved."""
    best_gain, best, descendants = 0, None, None
    for _, cost, first, second in candidates:
        operands = {nodes[i] for i in first[1:] + (second[1:] if second else ())}
        if any(operand not in graph for operand in operands):
            continue
        gain = private_cone(graph, node, operands)[0] - cost
        if gain <= best_gain:
            continue
        descendants = descendants or nx.descendants(graph, node)
        if not operands & descendants:
            best_gain, best = gain, (first, second, operands)
    if best is None:
        return 0
    first, second, operands = best
    dead = private_cone(graph, node, operands)[1] - {node}
    graph.remove_edges_from(list(graph.in_edges(node)))
    graph.remove_nodes_from(dead)
    if second is None:
        wire(graph, node, first[0], nodes[first[1]], nodes[first[2]])
        return best_gain
    pair, a = f"pair of {node}", nodes[first[1]]
    graph.add_node(pair, kind="middle")
    wire(graph, pair, second[0], nodes[second[1]], nodes[second[2]])
    if first[0] == "r":
        wire(graph, node, "-", pair, a)
    else:
        wire(graph, node, first[0], a, pair)
    return best_gain


def main():
    global INDEX
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("file")
    parser.add_argument("--resubstitution", action="store_true", help="set CppParser.resubstitution")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--limit", type=float, default=float("inf"), help="seconds for the search")
    parser.add_argument("--min-cone", type=int, default=2, help="only nodes whose private cone costs at least this")
    parser.add_argument("--max-cone", type=int, default=10**9)
    parser.add_argument("--shuffle", action="store_true")
    args = parser.parse_args()

    graph = load(args.file, args.resubstitution)
    start = total_cost(graph)
    INDEX = PairIndex(graph)
    size = {node: private_cone(graph, node)[0] for node in graph if node_cost(graph, node)}
    targets = [node for node in size if graph.nodes[node]["operator"] in ("+", "-", "*")
               and max(2, args.min_cone) <= size[node] <= args.max_cone]
    if args.shuffle:
        random.Random(3).shuffle(targets)
    candidates, began = {}, time.time()
    with get_context("fork").Pool(args.workers) as pool:
        for node, found in pool.imap_unordered(scan, targets, 4):
            candidates[node] = found
            if time.time() - began > args.limit:
                break
    replaceable = sum(bool(found) and found[0][0] > 0 for found in candidates.values())
    print(f"{'complete' if len(candidates) == len(targets) else 'PARTIAL'}: {len(candidates)} of {len(targets)} nodes "
          f"searched, {replaceable} replaceable with a gain", flush=True)

    outputs = {node: INDEX.exact[INDEX.position[node]] for node in graph if is_output(graph, node)}
    saved = True
    while saved:
        saved = 0
        for node in reversed(list(nx.topological_sort(graph))):
            if node in graph and candidates.get(node):
                gain = apply_best(graph, INDEX.nodes, node, candidates[node])
                if gain:
                    saved += gain
                    candidates[node] = []
    values = evaluate(graph, FINGERPRINT_MODULUS, "exact")
    assert all(values[node] == value for node, value in outputs.items()), "an output changed"
    end = total_cost(graph)
    print(f"{start} -> {end} operations ({100 * (end / start - 1):.1f}%), outputs unchanged")


if __name__ == "__main__":
    main()
