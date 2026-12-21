#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Nov 29 11:01:07 2019

@author: michal
"""
import pickle
import hashlib
from fractions import Fraction
from pathlib import Path

PRIMES_PICKLE = Path(__file__).resolve().parent / "data" / "primes.pickle"
# from collections import OrderedDict
# import json


class CanonicalSubformFactory:
    def __init__(self):
        self.subform_id_to_node = {}
        self.node_to_subform_id = {}
        infile = open(PRIMES_PICKLE, 'rb')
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

            new_key = s1key * s2key

            if new_key not in new_form.subforms:
                new_coeff = sub1_coeff * sub2_coeff
                new_form.subforms[new_key] = new_coeff
            else:
                new_coeff = sub1_coeff * sub2_coeff + new_form.subforms[new_key]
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
            new_form.subforms[sub_form_key] = -1 * form2.subforms[sub_form_key]

    remove_zero_subforms(new_form)
#    new_form.subforms =  OrderedDict( sorted(new_form.subforms.items()) )
    return new_form


def reverse_form_sign(form):
    new_form = CanonicalForm()
    for sub_form_key in form.subforms:
        new_form.subforms[sub_form_key] = -1 * form.subforms[sub_form_key]

#    new_form.subforms =  OrderedDict( sorted(new_form.subforms.items()) )
    return new_form


def subform_mult_atom_dict(atom_dict1, atom_dict2):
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
            atom_keys.append(atom_key + "^" + str(power))

    return "*".join(sorted(atom_keys))


class CanonicalForm:
    def __init__(self):
        self.subforms = {}

    def generate_key(self):
        #        return hash(frozenset(self.subforms.items()))
        # Fractions come from decimal literals; a whole one must give the same key as the int
        items = [(key, int(c) if isinstance(c, Fraction) and c.denominator == 1 else c)
                 for key, c in self.subforms.items()]
        return int(hashlib.md5(str(sorted(items)).encode()).hexdigest(), 16)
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


# ---------------------------------------------------------------------------------------------------------------------
# Form algebras: how GraphParser builds the canonical form (and key) of a node from the forms of its inputs.
#
# ExpandedAlgebra keeps the full expanded polynomial ({monomial: coeff}) and hashes it (md5): exact, but the forms grow
# to ~10^4 terms on larger inputs, and computing the key of every node from scratch dominates the parse time and memory.
#
# FingerprintAlgebra keeps only a fingerprint: the value of the polynomial at a fixed pseudo-random point modulo the
# Mersenne prime P = 2^127 - 1. Every atom gets a deterministic value in [2, P); the key of a sum / difference /
# product is the sum / difference / product of the input keys mod P, so it costs O(1) per node. Equal polynomials
# always get equal keys. Two different polynomials of degree <= d collide with probability <= d / P (Schwartz-Zippel
# lemma), about 1e-37 per pair for d ~ 20; md5 of the expansion is a probabilistic 128-bit key as well.
# Without collisions both algebras merge exactly the same nodes, so the generated code is identical.
# The experimental passes (node_optimizer, form_manipulation, potential_forms, greedy schemes) need ExpandedAlgebra.
# ---------------------------------------------------------------------------------------------------------------------

FINGERPRINT_MODULUS = (1 << 127) - 1


def atom_fingerprint(atom_id):
    """Deterministic pseudo-random value in [2, P) for the atom with this id (its prime from the factory)."""
    digest = hashlib.blake2b(str(atom_id).encode(), digest_size=16, person=b"hessopt-atom").digest()
    return 2 + int.from_bytes(digest, "little") % (FINGERPRINT_MODULUS - 2)


def rational_residue(value, modulus):
    """The Fraction `value` as an element of the integers mod the prime `modulus`."""
    return value.numerator * pow(value.denominator, -1, modulus) % modulus


class FingerprintForm:
    __slots__ = ("key", "integer_value")

    def __init__(self, key, integer_value=None):
        self.key = key
        self.integer_value = integer_value  # only for integer constants (written into the generated code)

    def generate_key(self):
        return self.key


class ExpandedAlgebra:
    name = "expanded"

    @staticmethod
    def atom(atom_id):
        form = CanonicalForm()
        form.subforms[atom_id] = 1
        return form

    @staticmethod
    def integer(value):
        form = CanonicalForm()
        form.subforms[1] = value
        return form

    rational = integer

    @staticmethod
    def integer_value(form):
        return form.subforms[1]

    add = staticmethod(add_forms)
    subtract = staticmethod(subtract_forms)
    multiply = staticmethod(multiply_forms)
    negate = staticmethod(reverse_form_sign)


class FingerprintAlgebra:
    name = "fingerprint"

    @staticmethod
    def atom(atom_id):
        return FingerprintForm(atom_fingerprint(atom_id))

    @staticmethod
    def integer(value):
        return FingerprintForm(value % FINGERPRINT_MODULUS, value)

    @staticmethod
    def rational(value):
        return FingerprintForm(rational_residue(value, FINGERPRINT_MODULUS))

    @staticmethod
    def integer_value(form):
        return form.integer_value

    @staticmethod
    def add(form1, form2):
        return FingerprintForm((form1.key + form2.key) % FINGERPRINT_MODULUS)

    @staticmethod
    def subtract(form1, form2):
        return FingerprintForm((form1.key - form2.key) % FINGERPRINT_MODULUS)

    @staticmethod
    def multiply(form1, form2):
        return FingerprintForm(form1.key * form2.key % FINGERPRINT_MODULUS)

    @staticmethod
    def negate(form):
        return FingerprintForm(-form.key % FINGERPRINT_MODULUS)

    @staticmethod
    def reciprocal(form):
        """Key of 1/form: the inverse mod P, so forms become rational functions (1/(p*p) == (1/p)*(1/p))."""
        if form.key == 0:
            raise ZeroDivisionError("reciprocal of a zero fingerprint")
        return FingerprintForm(pow(form.key, FINGERPRINT_MODULUS - 2, FINGERPRINT_MODULUS))


FORM_ALGEBRAS = {algebra.name: algebra for algebra in (ExpandedAlgebra, FingerprintAlgebra)}
