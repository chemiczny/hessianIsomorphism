#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon May 20 10:38:00 2019

@author: michal
"""
import re
from fractions import Fraction


def exact_literal(value):
    """The exact value (Fraction) of an integer or decimal literal such as 2, 2. or 0.5625; None for anything else."""
    if not re.fullmatch(r"\d+\.?\d*|\.\d+", value):
        return None
    return Fraction(value)


def isfloat(value):
    try:
        float(value)
        return True
    except ValueError:
        return False


def isint(value):
    try:
        int(value)
        return True
    except ValueError:
        return False
