# -*- coding: utf-8 -*-
"""
py100R.py     Dec 2026

Find zero crossings of a function y(x)
 
Ian Cooper
    https://d-arora.github.io/Doing-Physics-With-Matlab/

Documentation
    https://d-arora.github.io/Doing-Physics-With-Matlab/pyDocs/py100.pdf
"""

import numpy as np
from numpy import pi, sin, cos, exp, linspace, zeros, amax, array, ones
import matplotlib.pyplot as plt
from scipy.linalg import *
from scipy.optimize import fsolve
from scipy.signal import find_peaks
import time

tStart = time.time()
plt.close('all')

#%% FUNCTION TO FIND INDICES Z FOR FUNCTION y ~ 0
def zeroCrossings(f):
    for c in range(N-2):
        q = f[c]*f[c+1]
        if q <= 0:
           Z.append(c)
    return Z

# Define function y(x)
N = 9999; x1 = 0; x2 = 50
wL = 10
x = linspace(x1,x2,N)
y = sin(2*pi*x/wL)

# Find zero crossings of the function y ~ 0
# Z indices when y ~ 0
Z = []
Z = zeroCrossings(y)

#  dx: Computuation of the discrete difference between consecutive
#  elements along the X axis
dx = np.diff(x[Z])

# Find peaks y ~ y_max: indices Zmax
Zmax, _ = find_peaks(y)
xMax = x[Zmax]
# Find troughs y _y_min
Zmin, _ = find_peaks(-y)
xMin = x[Zmin]

#%% GRAPHICS
plt.rcParams['font.size'] = 12
plt.rcParams["figure.figsize"] = (5,3)
fig1, ax = plt.subplots(nrows=1, ncols=1)

xP = x; yP = y; ax.plot(xP,yP,'b',lw = 2)
xP = x[Z]; yP = y[Z]; ax.plot(xP,yP,'ro',ms = 5)
xP = x[Zmax]; yP = y[Zmax]; ax.plot(xP,yP,'mo',ms = 5)
xP = x[Zmin]; yP = y[Zmin]; ax.plot(xP,yP,'go',ms = 5)
ax.grid()
ax.set_xlabel('x'); ax.set_ylabel('y')
fig1.tight_layout()
fig1.savefig('a1.png')

#%%
tExe = time.time() - tStart
print('  ')
print('Execution time')
print(round(tExe,1))