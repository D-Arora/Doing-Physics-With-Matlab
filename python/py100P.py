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
from numpy.polynomial import Polynomial

tStart = time.time()
plt.close('all')

#%% Define polynomial
#  P(x) = p[0] + p[1]*x + p[2]x^2 + p[3]*x^3 + ...  (coeff from lowest to highest degree)

#p = array([-6,-1,1])      # <<<< input coefficients
p = array([48,-4,-10,2])

P = Polynomial(p) 

# Find roots P(x) = 0
roots = P.roots()          

# Calculus: derivatives and integrals
dP = P.deriv()              
iP = P.integ()     

# Evaluate polynomial as a function of x
N = 599
x1 = -3; x2 = 5
x = linspace(x1,x2,N)

#%% GRAPHICS
plt.rcParams['font.size'] = 12
plt.rcParams["figure.figsize"] = (4,3)
fig1, ax = plt.subplots(nrows=1, ncols=1)

xP = x; yP = P(x); ax.plot(xP,yP,'b',lw = 2)
xP = roots;
yP = zeros(len(roots));
ax.plot(xP,yP,'ro',ms = 5)
ax.grid()
ax.set_xlabel('x'); ax.set_ylabel('P')
ax.set_title(P,fontsize = 10)
fig1.tight_layout()
fig1.savefig('a1.png')

#%%
tExe = time.time() - tStart
print('  ')
print('Execution time')
print(tExe)