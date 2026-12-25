# -*- coding: utf-8 -*-
"""
em200.py           Dec 2026

ELECTROMAGNETISM
 
Ian Cooper
    https://d-arora.github.io/Doing-Physics-With-Matlab/

Documentation
    https://d-arora.github.io/Doing-Physics-With-Matlab/pyDocs/op210.pdf
"""

import numpy as np
from numpy import pi, sin, cos, exp, linspace, zeros, amax, array, dot, cross 
import matplotlib.pyplot as plt
import time
from mpl_toolkits.mplot3d import axes3d
import sympy as sym


tStart = time.time()
plt.close('all')


# Define symbolic variables
x, y, z = sym.symbols('x y z', real=True)
variables = sym.Matrix([x, y, z])

# Define the scalar function
#f = (x**2 + y**2 + z**2)**0.5
#f = x**2 + y**3 + z**4
#f = x**2 * y**3 * z**4
f = sym.exp(x) * sym.sin(y) * sym.log(z)

# Compute the gradient (transpose of the Jacobian)
grad_f = sym.Matrix([f]).jacobian(variables).T
print(grad_f)
print('  ')

# Compute partial derivatives as a list or Matrix
grad_list = [sym.diff(f, var) for var in (x, y, z)]
grad_matrix = sym.Matrix(grad_list)
print(grad_matrix)


#%%
tExe = time.time() - tStart
print('  ')
print('Execution time')
print(tExe)
