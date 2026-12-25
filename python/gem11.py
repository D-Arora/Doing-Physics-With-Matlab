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

#%%  Problem 1.1
A = array([1,1,1])
B = array([0,1,1])
C = array([2,0,3])

AdotB = np.dot(A,B)
AdotC = np.dot(A,C)
RHS = AdotB + AdotC
LHS = np.dot(A,(B+C))
print('LHS = ',LHS)
print('RHS = ',RHS)

AcrossB = np.cross(A,B)
AcrossC = np.cross(A,C)
BcrossC = np.cross(B,C)
RHS = AcrossB + AcrossC
LHS = np.cross(A,B+C) 
RHS = np.cross(A,B+C) 
print('LHS = ',LHS)
print('RHS = ',RHS)


#%% Problem 1.2
A = array([1,1,1])
B = array([0,1,1])
C = array([2,0,3])
LHS = np.cross(AcrossB,C)
RHS = np.cross(A,BcrossC)
print('LHS = ',LHS)
print('RHS = ',RHS)
# The triple cross product is not associative


#%% Example 1.2
A = array([1,0,1])
B = array([0,1,1])
AdotB = np.dot(A,B)
Amag = np.linalg.norm(A)
Bmag = np.linalg.norm(B)
AB = Amag*Bmag
theta = np.arccos(AdotB/AB)
theta = np.degrees(theta)
print('theta = %0.2f deg'% theta)


#%% Problem 1.3
A = array([1,1,1])
B = array([1,1,-1])
Amag = np.linalg.norm(A)
Bmag = np.linalg.norm(B)
AB = Amag*Bmag
theta = np.arccos(AdotB/AB)
theta = np.degrees(theta)
print('theta = %0.2f deg'% theta)

#%% Problem 1.4
A = array([-1,0,3])
B = array([1,-2,0])
AcrossB = np.cross(A,B)
ABmag = np.linalg.norm(AcrossB)
n = AcrossB/ABmag
print(np.round(n,2))

#%% SCALAR TRIPLE PRODUCT
A = array([1,1,1])
B = array([0,1,1])
C = array([2,0,3])
STP = np.dot(A,np.cross(B,C))
STP = np.dot(B,np.cross(C,A))
STP = np.dot(C,np.cross(A,B))


#%% VECTOR TRIPLE PRODUCT
A = array([1,1,1])
B = array([0,1,1])
C = array([2,0,3])
VTP = cross(A,cross(B,C))
VTP = B*dot(A,C) - C*dot(A,B)
VTP = cross(cross(A,B),C)

#%% Problem 1.6
A = array([1,1,1])
B = array([0,1,1])
C = array([2,0,3])
T1 = cross(A,cross(B,C))
T2 = cross(B,cross(C,A))
T3 = cross(C,cross(A,B))
T = T1 + T2 + T3

#%% problem 1.7
S = array([2,8,7])
P = array([4,6,8])
r = P - S
print(r)
rMag = np.linalg.norm(r)
rUnit = r/rMag
print(rUnit)


#%%
tExe = time.time() - tStart
print('  ')
print('Execution time')
print(tExe)
