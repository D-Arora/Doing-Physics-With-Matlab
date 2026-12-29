# -*- coding: utf-8 -*-
"""
py100.py     Dec 2026

Solving algebraic eqautions

 
Ian Cooper
    https://d-arora.github.io/Doing-Physics-With-Matlab/

Documentation
    https://d-arora.github.io/Doing-Physics-With-Matlab/pyDocs/py101.pdf

https://docs.sympy.org/latest/guides/solving/solve-system-of-equations-algebraically.html

"""

import numpy as np
from numpy import pi, sin, cos, exp, linspace, zeros, amax, array, fill_diagonal, ones
import matplotlib.pyplot as plt
from scipy.linalg import *
from scipy.optimize import fsolve
import time
import sympy as sym

tStart = time.time()
plt.close('all')

#%% CELL 1: Solution of a set of linear simulataneous equations
A = array([ [-5,-13,2], [-10,2,-11], [5,4,6] ])
b = array([4,6,15])
x1 = inv(A)@b
x2 = solve(A,b)

print('\n A = \n ',A)
print('\n b= \n ',b)
print('\n Inverse method x1 = \n ',x1)
print('\n Solve   method x2 = \n ',x2)

#%% CELL2: Symbolic soltion of a set of nonlinear equations
#from sympy.abc import x, y, z
x, y = sym.symbols('x y')
eq1 = sym.Eq(x + y, 5)
eq2 = sym.Eq(x**2 + y**2, 17)
# Returns a list of dictionaries or tuples
solutions0 = sym.solve((eq1, eq2), (x, y), dict=True)
solutions1 = sym.solve((eq1, eq2), (x, y), set=True)
print(solutions0)  # Output: [{x: 1, y: 4}, {x: 4, y: 1}]
print(solutions1)

# You can then extract solutions by indexing (specifying in brackets)
# the solution number, and then the symbol. 
# For example solutions[0][x] gives the result for x in the first solution.
x01 = solutions0[0][x]
x02 = solutions0[1][x]
y01 = solutions0[0][y]
yS0 = solutions0[1][y]

x11 = solutions1[0][0]
x12 = solutions1[0][1]
xy11 = solutions1[1]

#%% CELL 3  No algebraic solution
def equations(vars):
    x, y = vars
    eq1 = x + cos(y) - 2
    eq2 = x**2 + y - 3
    return [eq1, eq2]

initial_guess = [1.0, 1.0]
solution = fsolve(equations, initial_guess)
print(solution)

#%%
tExe = time.time() - tStart
print('  ')
print('Execution time')
print(tExe)