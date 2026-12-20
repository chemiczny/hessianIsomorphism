"""The quartets the Hessian benchmark supports, and how automateusz computes their 10 Hessian blocks.

generated: the generated functions needed (testData/automateusz_cpp_backup_low_level_optimized_ey).
derived:   the hand-written blocks (automateusz_gto_d2/src/d2_ee_<shells>_<XY>.cpp) that call a generated
           function with permuted centers and remap the elements.
copies:    the 6 independent blocks (AA AB AC BB BC CC) as calls of generated functions, for the merged
           variant: (block, generated file, center order it is called with). The D blocks come from
           translational invariance.
"""
import itertools
import math

CENTERS = "ABCD"
L = {"s": 0, "p": 1}

QUARTETS = {
    "ppps": dict(
        shells="ppps",
        generated=["ppps_AA", "ppps_AB", "ppps_AC", "ppsp_AC", "pspp_AA", "pspp_AB", "sppp_AA"],
        derived=["AD", "BB", "BC", "BD", "CC", "CD", "DD"],
        copies=[("AA", "ppps_AA", "ABCD"), ("AB", "ppps_AB", "ABCD"), ("AC", "ppps_AC", "ABCD"),
                ("BB", "ppps_AA", "BACD"), ("BC", "ppps_AC", "BACD"), ("CC", "pspp_AA", "CDAB")]),
    "ppss": dict(
        shells="ppss",
        generated=["ppss_AA", "ppss_AB", "ppss_AC", "sspp_AA", "sspp_AB"],
        derived=["AD", "BB", "BC", "BD", "CC", "CD", "DD"],
        copies=[("AA", "ppss_AA", "ABCD"), ("AB", "ppss_AB", "ABCD"), ("AC", "ppss_AC", "ABCD"),
                ("BB", "ppss_AA", "BACD"), ("BC", "ppss_AC", "BACD"), ("CC", "sspp_AA", "CDAB")]),
    "pppp": dict(
        shells="pppp",
        generated=["pppp_AA", "pppp_AB", "pppp_AC"],
        derived=["AD", "BB", "BC", "BD", "CC", "CD", "DD"],
        copies=[("AA", "pppp_AA", "ABCD"), ("AB", "pppp_AB", "ABCD"), ("AC", "pppp_AC", "ABCD"),
                ("BB", "pppp_AA", "BACD"), ("BC", "pppp_AC", "BACD"), ("CC", "pppp_AA", "CDAB")]),
}


def angular_momenta(shells):
    return [L[s] for s in shells]


def nelem(shells):
    return math.prod(3 if s == "p" else 1 for s in shells)  # cartesian s and p shells only


def element_permutation(shells, order):
    """perm[e] = ABCD element index of element e of a function called with the centers in `order`
    (row-major element order over the function's own arguments)."""
    dims = [3 if s == "p" else 1 for s in shells]
    pos = {c: i for i, c in enumerate(order)}
    fdims = [dims[CENTERS.index(c)] for c in order]
    perm = []
    for idx in itertools.product(*[range(d) for d in fdims]):
        e = 0
        for i, c in enumerate(CENTERS):
            e = e * dims[i] + idx[pos[c]]
        perm.append(e)
    return perm
