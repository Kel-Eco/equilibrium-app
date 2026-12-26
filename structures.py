"""Flat structure drawings and bonding notes for the chemicals in the locker.

DRAW holds one drawing per ion or molecule: atoms (symbol, x, y, formal charge, lone pairs) and bonds (atom, atom, order), in bond lengths.
The coordinates were made once with RDKit from the structures (the antimony dimer was laid out by hand); the app itself does not need RDKit.
MADE_OF lists what each chemical contains. check() confirms that the pieces add up to the chemical's formula with no net charge.
"""
import html
import math
import urllib.parse

import compounds

DRAW = {
    'NH4+': ([('N', 0.0, 0.0, 1, 0), ('H', 1.0, 0.0, 0, 0), ('H', -1.0, -0.0, 0, 0), ('H', 0.0, -1.0, 0, 0), ('H', -0.0, 1.0, 0, 0)],
        [(0, 1, 1), (0, 2, 1), (0, 3, 1), (0, 4, 1)]),
    'OH-': ([('O', -0.5, -0.0, -1, 3), ('H', 0.5, 0.0, 0, 0)],
        [(0, 1, 1)]),
    'Li+': ([('Li', 0.0, -0.0, 1, 0)],
        []),
    'Na+': ([('Na', 0.0, -0.0, 1, 0)],
        []),
    'K+': ([('K', 0.0, -0.0, 1, 0)],
        []),
    'Mg+2': ([('Mg', 0.0, -0.0, 2, 0)],
        []),
    'Ca+2': ([('Ca', 0.0, -0.0, 2, 0)],
        []),
    'F-': ([('F', 0.0, -0.0, -1, 4)],
        []),
    'Cl-': ([('Cl', 0.0, -0.0, -1, 4)],
        []),
    'Br-': ([('Br', 0.0, -0.0, -1, 4)],
        []),
    'I-': ([('I', 0.0, -0.0, -1, 4)],
        []),
    'NO3-': ([('O', 0.87, -0.5, 0, 2), ('N', -0.0, 0.0, 1, 0), ('O', -0.87, -0.5, -1, 3), ('O', -0.0, 1.0, -1, 3)],
        [(0, 1, 2), (1, 2, 1), (1, 3, 1)]),
    'ClO4-': ([('O', -0.87, 0.5, -1, 3), ('Cl', 0.0, 0.0, 0, 0), ('O', 0.87, -0.5, 0, 2), ('O', 0.5, 0.87, 0, 2), ('O', -0.5, -0.87, 0, 2)],
        [(0, 1, 1), (1, 2, 2), (1, 3, 2), (1, 4, 2)]),
    'SO4-2': ([('O', -0.87, 0.5, 0, 2), ('S', 0.0, 0.0, 0, 0), ('O', 0.87, -0.5, 0, 2), ('O', 0.5, 0.87, -1, 3), ('O', -0.5, -0.87, -1, 3)],
        [(0, 1, 2), (1, 2, 2), (1, 3, 1), (1, 4, 1)]),
    'CO3-2': ([('O', 0.87, -0.5, 0, 2), ('C', -0.0, 0.0, 0, 0), ('O', -0.87, -0.5, -1, 3), ('O', -0.0, 1.0, -1, 3)],
        [(0, 1, 2), (1, 2, 1), (1, 3, 1)]),
    'HCO3-': ([('O', 1.21, 0.5, 0, 2), ('C', 0.35, -0.0, 0, 0), ('O', 0.35, -1.0, -1, 3), ('O', -0.52, 0.5, 0, 2), ('H', -1.39, -0.0, 0, 0)],
        [(0, 1, 2), (1, 2, 1), (1, 3, 1), (3, 4, 1)]),
    'PO4-3': ([('O', -0.87, 0.5, 0, 2), ('P', 0.0, 0.0, 0, 0), ('O', 0.87, -0.5, -1, 3), ('O', 0.5, 0.87, -1, 3), ('O', -0.5, -0.87, -1, 3)],
        [(0, 1, 2), (1, 2, 1), (1, 3, 1), (1, 4, 1)]),
    'HPO4-2': ([('O', -0.79, -0.87, 0, 2), ('P', -0.29, 0.0, 0, 0), ('O', 0.58, -0.5, 0, 2), ('O', 0.21, 0.87, -1, 3), ('O', -1.15, 0.5, -1, 3), ('H', 1.44, 0.0, 0, 0)],
        [(0, 1, 2), (1, 2, 1), (1, 3, 1), (1, 4, 1), (2, 5, 1)]),
    'H2PO4-': ([('O', 0.0, -1.25, 0, 2), ('P', -0.0, -0.25, 0, 0), ('O', -1.0, -0.25, 0, 2), ('O', 1.0, -0.25, 0, 2), ('O', 0.0, 0.75, -1, 3), ('H', -1.5, 0.62, 0, 0), ('H', 1.5, 0.62, 0, 0)],
        [(0, 1, 2), (1, 2, 1), (1, 3, 1), (1, 4, 1), (2, 5, 1), (3, 6, 1)]),
    'MoO4-2': ([('O', -0.87, 0.5, 0, 2), ('Mo', 0.0, 0.0, 0, 0), ('O', 0.87, -0.5, 0, 2), ('O', 0.5, 0.87, -1, 3), ('O', -0.5, -0.87, -1, 3)],
        [(0, 1, 2), (1, 2, 2), (1, 3, 1), (1, 4, 1)]),
    'acetate-': ([('C', 0.43, 0.0, 0, 0), ('C', -0.57, -0.0, 0, 0), ('O', -1.07, -0.87, 0, 2), ('O', -1.07, 0.87, -1, 3), ('H', 1.43, 0.0, 0, 0), ('H', 0.43, 1.0, 0, 0), ('H', 0.43, -1.0, 0, 0)],
        [(0, 1, 1), (1, 2, 2), (1, 3, 1), (0, 4, 1), (0, 5, 1), (0, 6, 1)]),
    'formate-': ([('H', -0.0, 1.0, 0, 0), ('C', -0.0, 0.0, 0, 0), ('O', 0.87, -0.5, 0, 2), ('O', -0.87, -0.5, -1, 3)],
        [(0, 1, 1), (1, 2, 2), (1, 3, 1)]),
    'citrate-3': ([('O', 0.61, 0.86, 0, 2), ('C', 0.04, -0.0, 0, 0), ('C', 1.07, 0.02, 0, 0), ('C', 1.59, 0.85, 0, 0), ('O', 2.59, 0.8, 0, 2), ('O', 1.14, 1.74, -1, 3), ('C', -0.89, 0.51, 0, 0), ('C', -1.75, -0.01, 0, 0), ('O', -2.63, 0.48, 0, 2), ('O', -1.74, -1.01, -1, 3), ('C', 0.01, -1.07, 0, 0), ('O', -0.88, -1.54, 0, 2), ('O', 0.84, -1.63, -1, 3), ('H', 0.23, 1.77, 0, 0), ('H', 1.11, -0.85, 0, 0), ('H', 1.93, -0.49, 0, 0), ('H', -0.47, 1.36, 0, 0), ('H', -1.42, 1.36, 0, 0)],
        [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 4, 2), (3, 5, 1), (1, 6, 1), (6, 7, 1), (7, 8, 2), (7, 9, 1), (1, 10, 1), (10, 11, 2), (10, 12, 1), (0, 13, 1), (2, 14, 1), (2, 15, 1), (6, 16, 1), (6, 17, 1)]),
    'HPhth-': ([('O', -0.36, -1.63, 0, 2), ('C', 0.51, -1.12, 0, 0), ('O', 1.37, -1.62, 0, 2), ('C', 0.51, -0.12, 0, 0), ('C', 1.37, 0.38, 0, 0), ('C', 1.37, 1.38, 0, 0), ('C', 0.5, 1.88, 0, 0), ('C', -0.36, 1.37, 0, 0), ('C', -0.36, 0.37, 0, 0), ('C', -1.23, -0.13, 0, 0), ('O', -1.22, -1.13, 0, 2), ('O', -2.09, 0.37, -1, 3), ('H', 1.38, -2.62, 0, 0), ('H', 2.24, -0.12, 0, 0), ('H', 2.23, 1.88, 0, 0), ('H', 0.5, 2.88, 0, 0), ('H', -1.23, 1.87, 0, 0)],
        [(0, 1, 2), (1, 2, 1), (1, 3, 1), (3, 4, 2), (4, 5, 1), (5, 6, 2), (6, 7, 1), (7, 8, 2), (8, 9, 1), (9, 10, 2), (9, 11, 1), (8, 3, 1), (2, 12, 1), (4, 13, 1), (5, 14, 1), (6, 15, 1), (7, 16, 1)]),
    'trisH+': ([('O', -1.73, 0.25, 0, 2), ('C', -0.94, -0.24, 0, 0), ('C', -0.01, 0.24, 0, 0), ('N', -0.54, 1.3, 1, 0), ('C', 0.94, 0.73, 0, 0), ('O', 1.76, 0.24, 0, 2), ('C', 0.52, -0.83, 0, 0), ('O', -0.0, -1.69, 0, 2), ('H', -2.57, -0.22, 0, 0), ('H', -0.55, -1.09, 0, 0), ('H', -1.49, -1.05, 0, 0), ('H', -1.42, 0.97, 0, 0), ('H', -1.34, 1.86, 0, 0), ('H', -0.04, 2.12, 0, 0), ('H', 0.55, 1.58, 0, 0), ('H', 1.48, 1.56, 0, 0), ('H', 2.61, 0.73, 0, 0), ('H', 1.41, -0.46, 0, 0), ('H', 1.33, -1.39, 0, 0), ('H', 0.46, -2.57, 0, 0)],
        [(0, 1, 1), (1, 2, 1), (2, 3, 1), (2, 4, 1), (4, 5, 1), (2, 6, 1), (6, 7, 1), (0, 8, 1), (1, 9, 1), (1, 10, 1), (3, 11, 1), (3, 12, 1), (3, 13, 1), (4, 14, 1), (4, 15, 1), (5, 16, 1), (6, 17, 1), (6, 18, 1), (7, 19, 1)]),
    'Sb2tart2-2': ([('Sb', -3.3, 0.0, -1, 1), ('Sb', 3.3, 0.0, -1, 1), ('O', -3.05, -1.6, 0, 2), ('C', -1.95, -2.4, 0, 0), ('O', -2.05, -3.5, 0, 2), ('C', -0.8, -1.65, 0, 0), ('O', -1.75, -0.68, 0, 2), ('H', -0.5, -2.65, 0, 0), ('O', 3.05, -1.6, 0, 2), ('C', 1.95, -2.4, 0, 0), ('O', 2.05, -3.5, 0, 2), ('C', 0.8, -1.65, 0, 0), ('O', 1.75, -0.68, 0, 2), ('H', 0.5, -2.65, 0, 0), ('O', -3.05, 1.6, 0, 2), ('C', -1.95, 2.4, 0, 0), ('O', -2.05, 3.5, 0, 2), ('C', -0.8, 1.65, 0, 0), ('O', -1.75, 0.68, 0, 2), ('H', -0.5, 2.65, 0, 0), ('O', 3.05, 1.6, 0, 2), ('C', 1.95, 2.4, 0, 0), ('O', 2.05, 3.5, 0, 2), ('C', 0.8, 1.65, 0, 0), ('O', 1.75, 0.68, 0, 2), ('H', 0.5, 2.65, 0, 0)],
        [(0, 2, 1), (2, 3, 1), (3, 4, 2), (3, 5, 1), (5, 6, 1), (6, 0, 1), (5, 7, 1), (1, 8, 1), (8, 9, 1), (9, 10, 2), (9, 11, 1), (11, 12, 1), (12, 1, 1), (11, 13, 1), (5, 11, 1), (0, 14, 1), (14, 15, 1), (15, 16, 2), (15, 17, 1), (17, 18, 1), (18, 0, 1), (17, 19, 1), (1, 20, 1), (20, 21, 1), (21, 22, 2), (21, 23, 1), (23, 24, 1), (24, 1, 1), (23, 25, 1), (17, 23, 1)]),
    'H2O': ([('O', -0.0, 0.33, 0, 2), ('H', 0.87, -0.17, 0, 0), ('H', -0.87, -0.17, 0, 0)],
        [(0, 1, 1), (0, 2, 1)]),
    'NH3': ([('N', -0.0, 0.0, 0, 1), ('H', 0.87, -0.5, 0, 0), ('H', -0.87, -0.5, 0, 0), ('H', -0.0, 1.0, 0, 0)],
        [(0, 1, 1), (0, 2, 1), (0, 3, 1)]),
    'HF': ([('F', -0.5, -0.0, 0, 3), ('H', 0.5, 0.0, 0, 0)],
        [(0, 1, 1)]),
    'HCl': ([('Cl', -0.5, -0.0, 0, 3), ('H', 0.5, 0.0, 0, 0)],
        [(0, 1, 1)]),
    'HBr': ([('Br', -0.5, -0.0, 0, 3), ('H', 0.5, 0.0, 0, 0)],
        [(0, 1, 1)]),
    'HNO3': ([('O', 1.21, 0.5, 0, 2), ('N', 0.35, -0.0, 1, 0), ('O', 0.35, -1.0, -1, 3), ('O', -0.52, 0.5, 0, 2), ('H', -1.39, -0.0, 0, 0)],
        [(0, 1, 2), (1, 2, 1), (1, 3, 1), (3, 4, 1)]),
    'HClO4': ([('O', 0.58, -0.5, 0, 2), ('Cl', -0.29, 0.0, 0, 0), ('O', -0.79, -0.87, 0, 2), ('O', 0.21, 0.87, 0, 2), ('O', -1.15, 0.5, 0, 2), ('H', 1.44, 0.0, 0, 0)],
        [(0, 1, 1), (1, 2, 2), (1, 3, 2), (1, 4, 2), (0, 5, 1)]),
    'H2SO4': ([('O', -0.0, -1.25, 0, 2), ('S', -0.0, -0.25, 0, 0), ('O', 0.0, 0.75, 0, 2), ('O', -1.0, -0.25, 0, 2), ('O', 1.0, -0.25, 0, 2), ('H', -1.5, 0.62, 0, 0), ('H', 1.5, 0.62, 0, 0)],
        [(0, 1, 2), (1, 2, 2), (1, 3, 1), (1, 4, 1), (3, 5, 1), (4, 6, 1)]),
    'H3PO4': ([('O', -0.53, -1.31, 0, 2), ('P', -0.22, -0.35, 0, 0), ('O', 0.08, 0.6, 0, 2), ('O', -1.18, -0.05, 0, 2), ('O', 0.73, -0.65, 0, 2), ('H', 1.05, 0.82, 0, 0), ('H', -1.39, 0.92, 0, 0), ('H', 1.47, 0.02, 0, 0)],
        [(0, 1, 2), (1, 2, 1), (1, 3, 1), (1, 4, 1), (2, 5, 1), (3, 6, 1), (4, 7, 1)]),
    'H3BO3': ([('O', 1.12, -0.48, 0, 2), ('B', 0.17, -0.18, 0, 0), ('O', -0.57, -0.86, 0, 2), ('O', -0.05, 0.79, 0, 2), ('H', 1.86, 0.2, 0, 0), ('H', -1.52, -0.56, 0, 0), ('H', -1.01, 1.09, 0, 0)],
        [(0, 1, 1), (1, 2, 1), (1, 3, 1), (0, 4, 1), (2, 5, 1), (3, 6, 1)]),
    'acetic': ([('C', 0.69, 0.09, 0, 0), ('C', -0.27, -0.19, 0, 0), ('O', -0.5, -1.17, 0, 2), ('O', -0.99, 0.49, 0, 2), ('H', 1.65, 0.38, 0, 0), ('H', 0.4, 1.05, 0, 0), ('H', 0.97, -0.87, 0, 0), ('H', -1.95, 0.21, 0, 0)],
        [(0, 1, 1), (1, 2, 2), (1, 3, 1), (0, 4, 1), (0, 5, 1), (0, 6, 1), (3, 7, 1)]),
    'formic': ([('H', 0.35, 1.0, 0, 0), ('C', 0.35, 0.0, 0, 0), ('O', 1.21, -0.5, 0, 2), ('O', -0.52, -0.5, 0, 2), ('H', -1.39, -0.0, 0, 0)],
        [(0, 1, 1), (1, 2, 2), (1, 3, 1), (3, 4, 1)]),
    'oxalic': ([('O', -0.63, -1.16, 0, 2), ('C', -0.47, -0.17, 0, 0), ('O', -1.24, 0.46, 0, 2), ('C', 0.47, 0.17, 0, 0), ('O', 0.63, 1.16, 0, 2), ('O', 1.24, -0.46, 0, 2), ('H', -2.18, 0.11, 0, 0), ('H', 2.18, -0.11, 0, 0)],
        [(0, 1, 2), (1, 2, 1), (1, 3, 1), (3, 4, 2), (3, 5, 1), (2, 6, 1), (5, 7, 1)]),
    'citric': ([('O', 0.4, 0.96, 0, 2), ('C', -0.05, 0.02, 0, 0), ('C', -0.61, 0.96, 0, 0), ('C', -0.11, 1.83, 0, 0), ('O', -0.61, 2.69, 0, 2), ('O', 0.88, 1.83, 0, 2), ('C', 0.89, -0.5, 0, 0), ('C', 0.89, -1.49, 0, 0), ('O', 1.76, -1.98, 0, 2), ('O', 0.04, -1.98, 0, 2), ('C', -0.9, -0.58, 0, 0), ('O', -0.82, -1.57, 0, 2), ('O', -1.76, -0.21, 0, 2), ('H', 1.38, 1.1, 0, 0), ('H', -1.48, 0.54, 0, 0), ('H', -1.46, 1.49, 0, 0), ('H', 1.38, 2.68, 0, 0), ('H', 1.4, 0.3, 0, 0), ('H', 1.89, -0.52, 0, 0), ('H', 0.03, -2.96, 0, 0), ('H', -2.55, -0.8, 0, 0)],
        [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 4, 2), (3, 5, 1), (1, 6, 1), (6, 7, 1), (7, 8, 2), (7, 9, 1), (1, 10, 1), (10, 11, 2), (10, 12, 1), (0, 13, 1), (2, 14, 1), (2, 15, 1), (5, 16, 1), (6, 17, 1), (6, 18, 1), (9, 19, 1), (12, 20, 1)]),
    'tartaric': ([('O', -0.93, -1.12, 0, 2), ('C', -0.43, -0.25, 0, 0), ('C', 0.43, 0.25, 0, 0), ('O', 0.93, 1.12, 0, 2), ('C', 1.3, -0.25, 0, 0), ('O', 1.3, -1.25, 0, 2), ('O', 2.17, 0.25, 0, 2), ('C', -1.3, 0.25, 0, 0), ('O', -1.3, 1.25, 0, 2), ('O', -2.17, -0.25, 0, 2), ('H', -0.43, -1.98, 0, 0), ('H', 0.07, -1.12, 0, 0), ('H', -0.07, 1.12, 0, 0), ('H', 1.93, 1.11, 0, 0), ('H', 3.03, -0.25, 0, 0), ('H', -3.03, 0.25, 0, 0)],
        [(0, 1, 1), (1, 2, 1), (2, 3, 1), (2, 4, 1), (4, 5, 2), (4, 6, 1), (1, 7, 1), (7, 8, 2), (7, 9, 1), (0, 10, 1), (1, 11, 1), (2, 12, 1), (3, 13, 1), (6, 14, 1), (9, 15, 1)]),
    'ascorbic': ([('O', -2.97, -0.04, 0, 2), ('C', -2.09, -0.54, 0, 0), ('C', -1.2, -0.0, 0, 0), ('O', -1.81, 0.83, 0, 2), ('C', -0.03, -0.53, 0, 0), ('O', 0.73, -1.15, 0, 2), ('C', 1.55, -0.61, 0, 0), ('O', 2.47, -0.96, 0, 2), ('C', 1.3, 0.33, 0, 0), ('O', 1.91, 1.1, 0, 2), ('C', 0.32, 0.38, 0, 0), ('O', -0.17, 1.18, 0, 2), ('H', -3.84, -0.53, 0, 0), ('H', -1.61, -1.37, 0, 0), ('H', -2.59, -1.38, 0, 0), ('H', -0.91, 0.92, 0, 0), ('H', -2.81, 0.75, 0, 0), ('H', -0.54, -1.37, 0, 0), ('H', 2.87, 0.97, 0, 0), ('H', 0.3, 2.03, 0, 0)],
        [(0, 1, 1), (1, 2, 1), (2, 3, 1), (2, 4, 1), (4, 5, 1), (5, 6, 1), (6, 7, 2), (6, 8, 1), (8, 9, 1), (8, 10, 2), (10, 11, 1), (10, 4, 1), (0, 12, 1), (1, 13, 1), (1, 14, 1), (2, 15, 1), (3, 16, 1), (4, 17, 1), (9, 18, 1), (11, 19, 1)]),
    'tris': ([('O', 0.56, -1.78, 0, 2), ('C', 1.01, -0.88, 0, 0), ('C', 0.4, 0.13, 0, 0), ('N', 1.29, 0.7, 0, 1), ('C', -0.24, 1.07, 0, 0), ('O', -1.23, 1.01, 0, 2), ('C', -0.47, -0.37, 0, 0), ('O', -1.32, 0.13, 0, 2), ('H', 1.12, -2.62, 0, 0), ('H', 1.85, -0.44, 0, 0), ('H', 1.87, -1.37, 0, 0), ('H', 2.13, 0.29, 0, 0), ('H', 1.26, 1.64, 0, 0), ('H', 0.48, 1.66, 0, 0), ('H', -0.35, 2.06, 0, 0), ('H', -1.77, 1.85, 0, 0), ('H', -0.02, -1.2, 0, 0), ('H', -0.96, -1.21, 0, 0), ('H', -2.17, -0.36, 0, 0)],
        [(0, 1, 1), (1, 2, 1), (2, 3, 1), (2, 4, 1), (4, 5, 1), (2, 6, 1), (6, 7, 1), (0, 8, 1), (1, 9, 1), (1, 10, 1), (3, 11, 1), (3, 12, 1), (4, 13, 1), (4, 14, 1), (5, 15, 1), (6, 16, 1), (6, 17, 1), (7, 18, 1)]),
}
LABEL = {"NH4+": "NH\u2084\u207a", "OH-": "OH\u207b", "Li+": "Li\u207a", "Na+": "Na\u207a", "K+": "K\u207a", "Mg+2": "Mg\u00b2\u207a", "Ca+2": "Ca\u00b2\u207a", "F-": "F\u207b", "Cl-": "Cl\u207b",
         "Br-": "Br\u207b", "I-": "I\u207b", "NO3-": "NO\u2083\u207b", "ClO4-": "ClO\u2084\u207b", "SO4-2": "SO\u2084\u00b2\u207b", "CO3-2": "CO\u2083\u00b2\u207b", "HCO3-": "HCO\u2083\u207b", "PO4-3": "PO\u2084\u00b3\u207b",
         "HPO4-2": "HPO\u2084\u00b2\u207b", "H2PO4-": "H\u2082PO\u2084\u207b", "MoO4-2": "MoO\u2084\u00b2\u207b", "Mo7O24-6": "Mo\u2087O\u2082\u2084\u2076\u207b", "acetate-": "acetate\u207b", "formate-": "formate\u207b",
         "citrate-3": "citrate\u00b3\u207b", "HPhth-": "hydrogen phthalate\u207b", "trisH+": "tris-H\u207a", "Sb2tart2-2": "antimony tartrate dimer\u00b2\u207b", "H2O": "water", "NH3": "NH\u2083",
         "HF": "HF", "HCl": "HCl", "HBr": "HBr", "HNO3": "HNO\u2083", "HClO4": "HClO\u2084", "H2SO4": "H\u2082SO\u2084", "H3PO4": "H\u2083PO\u2084", "H3BO3": "B(OH)\u2083", "acetic": "acetic acid", "formic": "formic acid",
         "oxalic": "oxalic acid", "citric": "citric acid", "tartaric": "tartaric acid", "ascorbic": "ascorbic acid", "tris": "tris"}
CATIONS = ("NH4+", "Li+", "Na+", "K+", "Mg+2", "Ca+2", "trisH+")
MADE_OF = {
    "L-ascorbic acid": {"ascorbic": 1}, "acetic acid (glacial)": {"acetic": 1}, "ammonia solution (28 wt% as NH3)": {"NH3": 1}, "ammonium acetate": {"NH4+": 1, "acetate-": 1},
    "ammonium bicarbonate": {"NH4+": 1, "HCO3-": 1}, "ammonium carbonate": {"NH4+": 2, "CO3-2": 1}, "ammonium chloride": {"NH4+": 1, "Cl-": 1}, "ammonium fluoride": {"NH4+": 1, "F-": 1},
    "ammonium heptamolybdate tetrahydrate": {"NH4+": 6, "Mo7O24-6": 1, "H2O": 4}, "ammonium nitrate": {"NH4+": 1, "NO3-": 1}, "ammonium sulfate": {"NH4+": 2, "SO4-2": 1}, "boric acid": {"H3BO3": 1},
    "calcium chloride dihydrate": {"Ca+2": 1, "Cl-": 2, "H2O": 2}, "calcium nitrate tetrahydrate": {"Ca+2": 1, "NO3-": 2, "H2O": 4}, "citric acid (anhydrous)": {"citric": 1}, "citric acid monohydrate": {"citric": 1, "H2O": 1},
    "diammonium phosphate": {"NH4+": 2, "HPO4-2": 1}, "dipotassium phosphate": {"K+": 2, "HPO4-2": 1}, "disodium phosphate (anhydrous)": {"Na+": 2, "HPO4-2": 1}, "formic acid": {"formic": 1},
    "hydrobromic acid (48 wt%)": {"HBr": 1}, "hydrochloric acid (37 wt%)": {"HCl": 1}, "hydrofluoric acid (48 wt%)": {"HF": 1}, "lithium chloride": {"Li+": 1, "Cl-": 1}, "lithium hydroxide": {"Li+": 1, "OH-": 1},
    "magnesium chloride hexahydrate": {"Mg+2": 1, "Cl-": 2, "H2O": 6}, "magnesium sulfate (anhydrous)": {"Mg+2": 1, "SO4-2": 1}, "monoammonium phosphate": {"NH4+": 1, "H2PO4-": 1}, "monopotassium phosphate": {"K+": 1, "H2PO4-": 1},
    "monosodium phosphate (anhydrous)": {"Na+": 1, "H2PO4-": 1}, "nitric acid (69 wt%)": {"HNO3": 1}, "oxalic acid dihydrate": {"oxalic": 1, "H2O": 2}, "perchloric acid (70 wt%)": {"HClO4": 1}, "phosphoric acid (85 wt%)": {"H3PO4": 1},
    "potassium acetate": {"K+": 1, "acetate-": 1}, "potassium antimonyl tartrate hemihydrate": {"K+": 1, "Sb2tart2-2": 0.5, "H2O": 1.5}, "potassium bicarbonate": {"K+": 1, "HCO3-": 1}, "potassium bromide": {"K+": 1, "Br-": 1},
    "potassium carbonate": {"K+": 2, "CO3-2": 1}, "potassium chloride": {"K+": 1, "Cl-": 1}, "potassium hydrogen phthalate": {"K+": 1, "HPhth-": 1}, "potassium hydroxide": {"K+": 1, "OH-": 1}, "potassium iodide": {"K+": 1, "I-": 1},
    "potassium nitrate": {"K+": 1, "NO3-": 1}, "potassium sulfate": {"K+": 2, "SO4-2": 1}, "sodium acetate (anhydrous)": {"Na+": 1, "acetate-": 1}, "sodium bicarbonate": {"Na+": 1, "HCO3-": 1}, "sodium bromide": {"Na+": 1, "Br-": 1},
    "sodium carbonate": {"Na+": 2, "CO3-2": 1}, "sodium chloride": {"Na+": 1, "Cl-": 1}, "sodium fluoride": {"Na+": 1, "F-": 1}, "sodium formate": {"Na+": 1, "formate-": 1}, "sodium hydroxide": {"Na+": 1, "OH-": 1},
    "sodium iodide": {"Na+": 1, "I-": 1}, "sodium molybdate dihydrate": {"Na+": 2, "MoO4-2": 1, "H2O": 2}, "sodium nitrate": {"Na+": 1, "NO3-": 1}, "sodium perchlorate": {"Na+": 1, "ClO4-": 1}, "sodium sulfate": {"Na+": 2, "SO4-2": 1},
    "sodium sulfate decahydrate": {"Na+": 2, "SO4-2": 1, "H2O": 10}, "sulfuric acid (98 wt%)": {"H2SO4": 1}, "tartaric acid": {"tartaric": 1}, "tripotassium phosphate": {"K+": 3, "PO4-3": 1}, "tris base": {"tris": 1},
    "tris hydrochloride": {"trisH+": 1, "Cl-": 1}, "trisodium citrate dihydrate": {"Na+": 3, "citrate-3": 1, "H2O": 2}, "trisodium phosphate (anhydrous)": {"Na+": 3, "PO4-3": 1},
}
SHARED = {"NO3-", "CO3-2", "HCO3-", "SO4-2", "ClO4-", "PO4-3", "HPO4-2", "H2PO4-", "MoO4-2", "acetate-", "formate-", "citrate-3", "HPhth-"}
LARGE_ACIDS = ("SO4-2", "ClO4-", "PO4-3", "HPO4-2", "H2PO4-", "H2SO4", "HClO4", "H3PO4", "MoO4-2")
IN_WATER = {
    "HCl": "Splits completely into H\u207a and Cl\u207b.", "HBr": "Splits completely into H\u207a and Br\u207b.", "HNO3": "Splits completely into H\u207a and NO\u2083\u207b.", "HClO4": "Splits completely into H\u207a and ClO\u2084\u207b.",
    "H2SO4": "Gives up its first H\u207a completely, forming HSO\u2084\u207b. Part of that splits again into H\u207a and SO\u2084\u00b2\u207b.",
    "HF": "A weak acid: only part of it splits into H\u207a and F\u207b.", "H3PO4": "Loses its three H\u207a one at a time: H\u2082PO\u2084\u207b, then HPO\u2084\u00b2\u207b, then PO\u2084\u00b3\u207b. The pH decides how far.",
    "H3BO3": "Does not give up its own H\u207a. It takes OH\u207b from water, forming B(OH)\u2084\u207b, and leaves H\u207a behind.", "NH3": "Takes H\u207a from some of the water, forming NH\u2084\u207a and OH\u207b. Most stays as NH\u2083.",
    "tris": "The nitrogen's lone pair takes up H\u207a, forming tris-H\u207a.",
}
WEAK_ACID = "Dissolves as whole molecules. Some then give up H\u207a from their acid groups; the pH decides how many."
COLOR = {"O": "#d1242f", "N": "#2563eb", "F": "#15803d", "Cl": "#15803d", "Br": "#b45309", "I": "#7e22ce", "S": "#a16207", "P": "#c2410c", "Mo": "#0f766e", "Sb": "#7e22ce", "B": "#b45309"}
ION_COLOR = {"Li", "Na", "K", "Mg", "Ca"}
R = 30                     # pixels per bond length


def _pair_angles(taken, n):
    """Directions for n lone pairs, spread through the gaps between the bonds."""
    if not n:
        return []
    if not taken:
        return [2 * math.pi * i / n - math.pi / 2 for i in range(n)]
    t = sorted(a % (2 * math.pi) for a in taken)
    gaps = [(t[(i + 1) % len(t)] - a) % (2 * math.pi) or 2 * math.pi for i, a in enumerate(t)]
    put = [0] * len(t)
    for _ in range(n):
        i = max(range(len(t)), key=lambda k: gaps[k] / (put[k] + 1))
        put[i] += 1
    return [t[i] + gaps[i] * (j + 1) / (put[i] + 1) for i in range(len(t)) for j in range(put[i])]


def _free_angle(taken, prefer=-math.pi / 4):
    """Direction for the charge: up and to the right if that is clear, otherwise the clearest one."""
    dist = lambda a, b: abs((a - b + math.pi) % (2 * math.pi) - math.pi)
    options = [prefer + k * math.pi / 12 for k in range(24)]
    clear = lambda a: min((dist(a, b) for b in taken), default=math.pi)
    return max(options, key=lambda a: min(clear(a), 0.6) - 0.05 * dist(a, prefer))


def molecule_svg(key):
    if key == "Mo7O24-6":
        return _cage_svg()
    atoms, bonds = DRAW[key]
    P = [(x * R, y * R) for _, x, y, _, _ in atoms]
    lines, marks = [], []
    dirs = {i: [] for i in range(len(atoms))}
    rad = lambda s: 6.5 if s == "H" else 8.5 if len(s) == 1 else 11
    for i, j, order in bonds:
        (x1, y1), (x2, y2) = P[i], P[j]
        L = math.hypot(x2 - x1, y2 - y1) or 1
        ux, uy = (x2 - x1) / L, (y2 - y1) / L
        dirs[i].append(math.atan2(uy, ux))
        dirs[j].append(math.atan2(-uy, -ux))
        a, b = rad(atoms[i][0]), rad(atoms[j][0])
        if a + b > L - 5:
            a, b = (L - 5) * a / (a + b), (L - 5) * b / (a + b)
        for k in range(order):
            o = (k - (order - 1) / 2) * 4.2
            lines.append(f'<line x1="{x1 + ux * a - uy * o:.1f}" y1="{y1 + uy * a + ux * o:.1f}" x2="{x2 - ux * b - uy * o:.1f}" y2="{y2 - uy * b + ux * o:.1f}"/>')
    for i, (s, _, _, q, lp) in enumerate(atoms):
        x, y = P[i]
        c = COLOR.get(s, "currentColor")
        size = 12 if s == "H" else 15
        marks.append(f'<text x="{x:.1f}" y="{y + size * .36:.1f}" font-size="{size}" font-weight="600" text-anchor="middle" fill="{c}">{s}</text>')
        ang = _pair_angles(dirs[i], lp)
        d = rad(s) + 3
        for a in ang:
            for e in (-2.6, 2.6):
                marks.append(f'<circle cx="{x + d * math.cos(a) - e * math.sin(a):.1f}" cy="{y + d * math.sin(a) + e * math.cos(a):.1f}" r="1.3" fill="{c}"/>')
        if q:
            a = _free_angle(dirs[i] + ang)
            txt = ("" if abs(q) == 1 else str(abs(q))) + ("+" if q > 0 else "\u2212")
            marks.append(f'<text x="{x + (d + 3) * math.cos(a):.1f}" y="{y + (d + 3) * math.sin(a) + 4:.1f}" font-size="12" font-weight="700" text-anchor="middle" fill="{c}">{txt}</text>')
    x0, x1 = min(p[0] for p in P) - 20, max(p[0] for p in P) + 20
    y0, y1 = min(p[1] for p in P) - 20, max(p[1] for p in P) + 20
    return _wrap(x0, y0, x1 - x0, y1 - y0, f'<g stroke="currentColor" stroke-width="1.6" stroke-linecap="round">{"".join(lines)}</g>{"".join(marks)}', LABEL[key])


def _wrap(x, y, w, h, inner, label):
    return (f'<svg viewBox="{x:.0f} {y:.0f} {w:.0f} {h:.0f}" width="{w * 1.15:.0f}" style="max-width:100%;height:auto" xmlns="http://www.w3.org/2000/svg" role="img" '
            f'aria-label="Structure of {html.escape(label)}" font-family="sans-serif">{inner}</svg>')


# Heptamolybdate: seven MoO6 octahedra sharing edges, on an idealized lattice. Oxygens: 12 at ends, 8 shared by two, 2 by three, 2 by four Mo.
CAGE = ((0, 0, 0), (1, 1, 0), (-1, -1, 0), (1, 0, 1), (1, 0, -1), (0, -1, -1), (0, -1, 1))
_AXES = ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))


def cage_oxygens():
    o = {}
    for m in CAGE:
        for a in _AXES:
            o.setdefault(tuple(p + q for p, q in zip(m, a)), []).append(m)
    return o


def _cage_svg():
    # view down a direction that keeps every octahedron visible: rotate, then drop depth
    az, el = math.radians(28), math.radians(24)

    def view(p):
        # u along the row of three, v up out of its plane towards the other four, w across
        u, v, w = (p[0] + p[1]) / math.sqrt(2), (p[0] - p[1]) / math.sqrt(2), p[2]
        x, z = u * math.cos(az) + w * math.sin(az), -u * math.sin(az) + w * math.cos(az)
        return x * 46, -(v * math.cos(el) - z * math.sin(el)) * 46, v * math.sin(el) + z * math.cos(el)

    faces = []
    for m in CAGE:
        for sx in (1, -1):
            for sy in (2, -2):
                for sz in (3, -3):
                    tri = []
                    for s in (sx, sy, sz):
                        a = [0, 0, 0]
                        a[abs(s) - 1] = 1 if s > 0 else -1
                        tri.append(view(tuple(p + q for p, q in zip(m, a))))
                    faces.append((sum(t[2] for t in tri) / 3, tri))
    faces.sort(key=lambda f: f[0])
    lo, hi = faces[0][0], faces[-1][0]
    out = []
    for z, tri in faces:
        t = (z - lo) / (hi - lo)
        out.append(f'<polygon points="{" ".join(f"{a:.1f},{b:.1f}" for a, b, _ in tri)}" fill="hsl(174 45% {38 + 32 * t:.0f}%)" fill-opacity=".72" stroke="#0b4f4a" stroke-width=".9" stroke-linejoin="round"/>')
    out += [f'<circle cx="{a:.1f}" cy="{b:.1f}" r="4.2" fill="#d1242f" stroke="#fff" stroke-width=".8"/>' for a, b, _ in sorted((view(p) for p in cage_oxygens()), key=lambda q: q[2])]
    pts = [view(p) for p in cage_oxygens()]
    x0, x1, y0, y1 = min(p[0] for p in pts) - 12, max(p[0] for p in pts) + 12, min(p[1] for p in pts) - 12, max(p[1] for p in pts) + 12
    return _wrap(x0, y0, x1 - x0, y1 - y0, "".join(out), LABEL["Mo7O24-6"])


def _counts(key):
    if key == "Mo7O24-6":
        return {"Mo": len(CAGE), "O": len(cage_oxygens())}, -6
    c = {}
    for s, *_ in DRAW[key][0]:
        c[s] = c.get(s, 0) + 1
    return c, sum(a[3] for a in DRAW[key][0])


def check(name, formula):
    """True if the pieces add up to the formula and to zero charge."""
    want, got, q = compounds.formula_counts(formula), {}, 0
    for key, n in MADE_OF[name].items():
        c, z = _counts(key)
        q += n * z
        for e, k in c.items():
            got[e] = got.get(e, 0) + n * k
    return abs(q) < 1e-9 and set(want) == set(got) and all(abs(want[e] - got[e]) < 1e-9 for e in want)


def _and(items):
    items = list(items)
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


def _bonds_in(key):
    sym = {1: "\u2013", 2: "=", 3: "\u2261"}
    atoms, bonds = DRAW[key]
    seen = []
    order = "MoSbSPClBCNOFBrIH"
    for i, j, o in bonds:
        a, b = sorted((atoms[i][0], atoms[j][0]), key=order.index)
        t = f"{a}{sym[o]}{b}"
        if t not in seen:
            seen.append(t)
    return seen


def bonding(name):
    """[(heading, sentence)] about the bonds in a chemical."""
    parts = MADE_OF[name]
    cat = [k for k in parts if k in CATIONS]
    rest = [k for k in parts if k not in CATIONS and k != "H2O"]
    out = []
    if cat:
        out.append(("Ionic", f"The solid is a crystal held together by the attraction between {_and(LABEL[k] for k in cat)} and {_and(LABEL[k] for k in rest)}. It has no separate molecules, "
                             "so the ions are drawn apart."))
    cov = [k for k in cat + rest if k == "Mo7O24-6" or DRAW[k][1]]
    for k in cov:
        if k == "Mo7O24-6":
            out.append(("Cluster", "Mo\u2087O\u2082\u2084\u2076\u207b is seven MoO\u2086 octahedra sharing edges. Each red dot is an oxygen, and a molybdenum sits inside each octahedron. This is an idealized shape; "
                                   "the real one is slightly distorted. Single and double bonds do not describe it well, so none are drawn."))
        else:
            inside = f"Inside {LABEL[k]}: " if cat else ""
            out.append(("Covalent", f"{inside}{_and(_bonds_in(k))} bonds, which are shared electron pairs."))
    if any(k in SHARED or k in ("HNO3",) for k in rest):
        out.append(("Shared equally", "Where one oxygen has a double bond and another has a minus charge, the real bonds are alike: the electrons and the charge are spread over those oxygens."))
    if any(k in LARGE_ACIDS for k in rest):
        out.append(("Another way to draw it", "Some textbooks draw only single bonds here, with more charges on the atoms. Both describe the same ion or molecule."))
    if "Sb2tart2-2" in parts:
        out.append(("In the crystal", "Two antimony atoms are held between two tartrates. The formula in the locker is half of this unit, which is why it is counted as \u00bd."))
    if parts.get("H2O"):
        out.append(("Crystal water", f"{_num(parts['H2O'])} water{'s' if parts['H2O'] > 1 else ''} per formula unit, held in the crystal by weaker attractions. It joins the rest of the water when the solid dissolves."))
    return out


def _num(n):
    whole, half = int(n), n % 1 >= 0.5
    return (str(whole) if whole or not half else "") + ("\u00bd" if half else "")


def in_water(name):
    parts = {k: n for k, n in MADE_OF[name].items() if k != "H2O"}
    if len(parts) == 1:
        return IN_WATER.get(next(iter(parts)), WEAK_ACID)
    if "Sb2tart2-2" in parts:
        return "Splits into K\u207a and the antimony tartrate ion. The app treats that ion as one piece that does not react further."
    txt = "Splits into " + _and((f"{_num(n)} " if n != 1 else "") + LABEL[k] for k, n in parts.items()) + "."
    if set(parts) & {"CO3-2", "HCO3-", "PO4-3", "HPO4-2", "H2PO4-", "acetate-", "formate-", "citrate-3", "HPhth-", "F-", "NH4+", "trisH+"}:
        txt += " The pH then decides how much H\u207a the weak acids and bases among them hold."
    if set(parts) & {"Mo7O24-6", "MoO4-2"}:
        txt += " The pH and concentration then decide how much is MoO\u2084\u00b2\u207b and how much is the Mo\u2087 cluster."
    return txt


def mass_steps(formula):
    """'Ca 40.08 + 2 Cl 70.90 + 2 H2O 36.03' for a formula."""
    out = []
    for part, mult in compounds.formula_parts(formula):
        if part == "H2O":
            out.append(f"{_num(mult) + ' ' if mult != 1 else ''}H\u2082O {mult * compounds._mass({'H': 2, 'O': 1}):.2f}")
        else:
            out += [f"{n * mult:g} {e} {n * mult * compounds.ATOMIC[e]:.2f}" if n * mult != 1 else f"{e} {compounds.ATOMIC[e]:.2f}" for e, n in compounds._parse(part).items()]
    return " + ".join(out)


def html_for(name, zoom=1.0):
    """All drawings for a chemical, each with its count and name, as one HTML block without blank lines."""
    cells = []
    for k, n in MADE_OF[name].items():
        count = f"{_num(n)} \u00d7 " if n != 1 else ""
        cells.append(f'<div style="text-align:center;margin:4px 10px"><div style="zoom:{zoom}">{molecule_svg(k)}</div><div style="font-size:.85rem">{count}{LABEL[k]}</div></div>')
    return f'<div style="display:flex;flex-wrap:wrap;align-items:center;justify-content:center">{"".join(cells)}</div>'


def links(name):
    out = [("PubChem", "https://pubchem.ncbi.nlm.nih.gov/#query=" + urllib.parse.quote(name.split(" (")[0]))]
    if "Mo7O24-6" in MADE_OF.get(name, {}):
        out.append(("Crystal structure of heptamolybdate (Evans and others, 1975)", "https://doi.org/10.1039/DT9750000505"))
    if "Sb2tart2-2" in MADE_OF.get(name, {}):
        out.append(("Crystal structure of tartar emetic (1970)", "https://doi.org/10.1107/s0567740870002133"))
    return out
