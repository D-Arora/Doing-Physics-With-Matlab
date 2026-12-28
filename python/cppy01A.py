# -*- coding: utf-8 -*-
"""
cppy01A.py     Dec 2026

Matrix applications:
    First ad Second Derivatives

 
Ian Cooper
    https://d-arora.github.io/Doing-Physics-With-Matlab/

Documentation
    https://d-arora.github.io/Doing-Physics-With-Matlab/pyDocs/py101.pdf
"""

import numpy as np
from numpy import pi, sin, cos, exp, linspace, zeros, amax, array, fill_diagonal, ones
import matplotlib.pyplot as plt
import time

tStart = time.time()
plt.close('all')

#%%
N = 99
M = M = zeros((N,N),dtype=float)
y = ones((N,1))

x = linspace(1,3*pi,N+2); dx = x[2] - x[1]
y = sin(x)
mE = cos(x)

# First derivative: Forward approximation
fill_diagonal(M, -1)           # fill diagonal with -1
fill_diagonal(M[:,1:], 1)      # fill +1 offset with +1
mF = (M@y[1:-1])/dx           

# First derivative:Central approximation
fill_diagonal(M, 0)             # fill diagonal with 0
fill_diagonal(M[:,1:], 1)       # fill +1 offset with 1
fill_diagonal(M[1:,:], -1)      # fill -1 offset with -1
mC = (M@y[1:-1])/(2*dx)

# Second derivative
fill_diagonal(M, -2)             # fill diagonal with -2
fill_diagonal(M[:,1:], 1)        # fill +1 offset with +1
fill_diagonal(M[1:,:], 1)        # fill -1 offset with +1
m2 = (M@y[1:-1])/dx**2

#%% GRAPHICS
plt.rcParams['font.size'] = 12
plt.rcParams["figure.figsize"] = (5,4)
fig1, ax = plt.subplots(nrows=1, ncols=1)

xP = x[1:-1]
yP = y[1:-1]; ax.plot(xP,yP,'b',lw = 2, label = 'y')
yP = mF; ax.plot(xP,yP,'r',lw = 3, label = 'mF')
xP = x[2:-2]; yP = mC[1:-1]; ax.plot(xP,yP,'g', lw = 1, label = 'mC')
xP = x; yP = mE; ax.plot(xP,yP,'k', lw = 1, label = 'mE')
xP = x[2:-2]; yP = m2[1:-1]; ax.plot(xP,yP,'m', lw = 2, label = 'm2')

ax.set_xlabel('x')
ax.grid()
ax.legend(fontsize = 10)
fig1.tight_layout()
fig1.savefig('a1.png')

#%%
tExe = time.time() - tStart
print('  ')
print('Execution time')
print(tExe)