# -*- coding: utf-8 -*-
"""
py100P.py     Dec 2026

Solving algebraic equations
    POLYNOMIALS

 
Ian Cooper
    https://d-arora.github.io/Doing-Physics-With-Matlab/

Documentation
    https://d-arora.github.io/Doing-Physics-With-Matlab/pyDocs/py100.pdf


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

#%%

# >>> INPUT MATRICES
A1 = array([ [-6,3],[4,5] ])

A2 = array([[2,2],[1,3]])

A3 = array([ [-3,5,-5], [-7,9,-5], [-7,7,-3] ])

A4 = array([ [4,0,1,0], [2,2,3,0], [-1,0,2,0], [4,0,1,2], ])

# [2D] rotation of vecctors by 30 deg
Theta = 30; theta = Theta*pi/180
A5 = array([ [cos(theta),-sin(theta)], [sin(theta),cos(theta)] ])


A = A5

#%% Compute eigenvalues k and eigenvectors x (normalized)
k, x = eig(A)

L = len(k)
for c in range(L):
    x[:,c] = x[:,c] / max(x[:,c])
    
print('Eigenvector k and eigenvector x')
for c in range(L):
    print('  k%0.0f' %c + ' = %0.2f'%np.real(k[c]) + ' j %0.2f' %np.imag(k[c]))   
    print('  x%0.0f = ' %c)
    print('    ',np.round(x[:,c],2))
    print('  ')

#CHECK A x (lhs) = k x (rhs)
print('  ')
print('CHECK lhs = rhs')
for c in range(L):
    lhs = A@x[:,c]
    rhs = k[c] * x[:,c]
    print(c)
    print('lhs = ',np.round(lhs,2),  '   rhs = ',np.round(rhs,2))
    



#%%
tExe = time.time() - tStart
# print('  ')
# print('Execution time')
# print(tExe)