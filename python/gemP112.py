# -*- coding: utf-8 -*-
"""
gemP112.py           Dec 2026

COMPUTATIONAL ELECTROMAGNETISM
 
Ian Cooper
    https://d-arora.github.io/Doing-Physics-With-Matlab/

Documentation
    https://d-arora.github.io/Doing-Physics-With-Matlab/pyDocs/gemP112.pdf


D.J Griffiths: Introduction to Electrodynamics Problem 1.12

"""
import numpy as np
from numpy import pi, sin, cos, exp, linspace, zeros, amax, array, dot, cross
from numpy import sqrt, arctan2, where 
import matplotlib.pyplot as plt
import time
from mpl_toolkits.mplot3d import axes3d
import sympy as sym

tStart = time.time()
plt.close('all')

#%% SYMBOLIC SOLUTION

# Define symbolic variables
x, y, z = sym.symbols('x y z', real=True)
variables = sym.Matrix([x, y, z])

# Define the scalar function
h = 10*(2*x*y - 3*x**2 - 4*y**2 - 18*x + 28*y + 12)

# Compute the gradient (transpose of the Jacobian)
grad_f = sym.Matrix([h]).jacobian(variables).T
print(grad_f)
print('  ')

# Compute partial derivatives as a list or Matrix
grad_list = [sym.diff(h, var) for var in (x, y, z)]
grad_matrix = sym.Matrix(grad_list)
print(grad_matrix)

# Find the max height: At peak dH/dx =0 and dH/dy = 0
# Solve the pair of equations to find the location of the peak
# Equations from Python Console
eq1 = sym.Eq(-60*x + 20*y - 180,0)
eq2 = sym.Eq(20*x - 80*y + 280,0)
solution = sym.solve((eq1, eq2), (x, y))
# Convert solution (dictionary) to an array
SOL = np.array(list(solution.values()))
# Compute max height
hMax = h.evalf(subs={x: SOL[0], y: SOL[1]})

# Compute the slope of the hill at (xS,yS)
xS = 20; yS = -30              # x,y coordinates
mX = -60*xS + 20*yS - 180      # slope dH/dx
mY = 20*xS - 80*yS + 280       # slope dH/dx
m = sqrt(mX**2 + mY**2)        # magnitude of slope
angleS = arctan2(mY,mX)*180/pi        # angle of max slope
hS = h.evalf(subs={x: xS, y: yS})

print('  ')
print('SYMBOLIC SOLUTION  ')
print('Location of hill peak')
print(solution)
print('Max hill height hMax = %0.0f m' % hMax)
print('Slope of hill at (20,-30)' )
print('   slope mX = %0.0f m/km' %mX)
print('   slope mY = %0.0f m/km' %mY)
print('   slope m = %0.0f m/km' %m)
print('angle of greatest decent %0.0f deg' %angleS)
print('angle of greatest decent 33 deg W of N')
print('hill height (20,-30) = %0.0f m' % hS)


#%% NUMERICAL SOLUTION
# Height of hill function
N = 999
X = linspace(-50,50,N); Y = X
xx, yy = np.meshgrid(X,Y)
H = 10*(2*xx*yy - 3*xx**2 - 4*yy**2 - 18*xx + 28*yy + 12)

# Max hill height and location
Hmax = amax(H)
row, col = np.unravel_index(np.argmax(H), H.shape)
# Hill gradient dH/dx and dH/dy
s = X[2] - X[1]
dHdx, dHdy = np.gradient(H,s,s)
dHdx = -dHdx; dHdy = -dHdy


xInd = where(X>20)[0][0]; yInd = np.where(Y>-30)[0][0]
slopeY = -dHdx[yInd,xInd]
slopeX = -dHdy[yInd,xInd]
slope = sqrt(slopeX**2 + slopeY**2)
angle = arctan2(slopeY,slopeX)*180/pi
xP = X[xInd]; yP = Y[yInd]
Hp = 10*(2*xP*yP - 3*xP**2 - 4*yP**2 - 18*xP + 28*yP + 12)

print('  ')
print('NUMERICAL SOLUTION')
print('Slope of hill at (20,-30)' )
print('   slope mX = %0.0f m/km' %slopeX)
print('   slope mY = %0.0f m/km' %slopeY)
print('   slope m = %0.0f m/km' % slope)
print('angle of greatest decent %0.0f deg' %angle)
print('angle of greatest decent 33 deg W of N')
print('hill height (20,-30) = %0.0f m' % hS)


#%% GRAPHICS
plt.rcParams['font.size'] = 12
plt.rcParams["figure.figsize"] = (5,4)
fig1, ax = plt.subplots(nrows=1, ncols=1)
im = ax.pcolor(xx, yy, H, cmap='viridis', shading='auto')
ax.plot(X[col],Y[row],'ro')
ax.set_xlabel('x  [km] '); ax.set_ylabel('y  [km] '); 
cbar = fig1.colorbar(im, ax=ax)

# QUIVER plot
N = 9
xQ = linspace(-50,50,N); yQ = xQ
xxQ, yyQ = np.meshgrid(xQ,yQ)
HQ = 10*(2*xxQ*yyQ - 3*xxQ**2 - 4*yyQ**2 - 18*xxQ + 28*yyQ + 12)
sQ = xQ[2] - xQ[1]

dHdxQ, dHdyQ = np.gradient(HQ,sQ,sQ)
dHdxQ = -dHdxQ; dHdyQ = -dHdyQ
sf = np.sqrt(dHdxQ**2 + dHdyQ**2)
#sf = 1
ax.quiver(xxQ, yyQ, dHdxQ/sf, dHdyQ/sf)

fig1.tight_layout()
fig1.savefig('a1.png')

#%%
plt.rcParams['font.size'] = 12
plt.rcParams["figure.figsize"] = (5,4)
fig2, ax = plt.subplots(nrows=1, ncols=1)
im = ax.contourf(xx, yy, H, levels=15, cmap='viridis')
ax.contour(xx, yy, H, levels=15, colors='black', linewidths=1)
ax.plot(X[col],Y[row],'ro')
cbar = fig2.colorbar(im, ax=ax)
ax.set_xlabel('x  [km] '); ax.set_ylabel('y  [km] '); 
fig2.tight_layout()
fig2.savefig('a2.png')

#%%
tExe = time.time() - tStart
print('  ')
print('Execution time')
print(tExe)
