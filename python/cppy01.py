# -*- coding: utf-8 -*-
"""
cppy01A.py     Dec 2026

Introduction to matrix and arrays for physics
 
Ian Cooper
    https://d-arora.github.io/Doing-Physics-With-Matlab/

Documentation
    https://d-arora.github.io/Doing-Physics-With-Matlab/pyDocs/py101.pdf
"""


# cppy01.py

import numpy
from numpy import *
from scipy.linalg import *
import sympy as smp
from sympy import *
import scipy.special as sps
import math
import matplotlib.pyplot as plt


#%%  cell 1
A = zeros(4,5)
A[0,:] = array([0,1,4,5,6])
A[1,:] = array([4,4,5,3,1])
A[2,:] = array([1,3,1,8,4])
A[3,:] = array([6,5,9,2,0])

# Alternatively:
A = array([ [0,1,4,5,6],[4,4,5,3,1],[1,3,1,8,4],[6,5,9,2,0] ])

#%% cell 2
print('\n ccpy01.py / cell 2')
A = array([ [1,2,3],[4,4,5],[7,7,8] ])
B = array([ [0,0],[2,2],[3,3] ])
R = array([ [1,2,3,4,5] ])
C = array([ [1],[2],[3],[4],[5] ])

Z = np.zeros((3,2))
Z = np.zeros([3,2])
Z = np.ones([2,3])
Z = np.eye(3)


#%%    cell 3
A = array([ [1,2,3],[4,4,5],[7,7,8] ])
AT = A.T 
AI = inv(A) 
print(round(AI,4))
detA = np.linalg.det(A)

Z = AI@A
print(round(Z,2))


#%%   cell 4
A = array([ [1,2,3],[4,4,5],[7,7,8] ])
B = array([ [6,1,1],[4,-2,5],[2,8,7] ])

Aplus2 = A+2
A2 = 2*A
AplusB = A + B
AsubB = A - B
multiply(A,B)
multiply(B,A)
#AB = A*B
#BA = B*A



#%% cell 4A
A = np.array([[1, 2], [3, 4]])

B = np.array([[5, 6], [7, 8]])

# Element-wise multiplication (*)
# Multiplies matching positions: [[1*5, 2*6], [3*7, 4*8]]
print(A * B)
# Output:
# [[ 5 12]
#  [21 32]]

# Matrix multiplication (@)
# Rows of A dot columns of B: [[1*5 + 2*7, 1*6 + 2*8], [3*5 + 4*7, 3*6 + 4*8]]
print(A @ B)
# Output:
# [[19 22]
#  [43 50]]

#%%  cell 5
R = array([1,2,3])              
C = array([2,4,6])           r

DOT = dot(R,C)




#%% cell 6
# solution of linear simulataneous equations
import time
from numpy import *
from scipy.linalg import *


A = matrix([ [-5,-13,2], [-10,2,-11], [5,4,6] ])
b = matrix([4,6,15]).T

x1 = inv(A)*b
x2 = solve(A,b)

print('\n A = \n ',A)
print('\n b= \n ',b)
print('\n Inverse method x1 = \n ',x1)
print('\n Solve   method x2 = \n ',x2)




#%%   cell 6
# eigenvalues for pair of coupled oscillators
M = matrix([[-3,2],[2,-5]])
c = eig(M)
z = (-c[0])**0.5
print('\n M = \n',M)
print('\n c = \n',c) 
print('\n eigenvalues = \n', c[0])
print('\n eigenfunction = \n',c[1])
print('\n normal frequency coefficients = \n', z)
          

#%%  cell 7
#eigenvalues and eigenfunctions
#A = matrix([ [4,0,1,0], [2,2,3,0], [-1,0,2,0], [4,0,1,2], ])
A = matrix([ [2,2,1,0], [0,2,-1,0], [0,0,2,0], [0,0,0,1] ])
K = eig(A)
eV = K[0]
eF = K[1] 
print('\n operator A  \n', A)   
print('\n eigenvalues & eigenfunctions  \n',K) 
print('\n eigenvalues \n',K[0])  
print('\n eigenfunctions \n', K[1]) 

print('\n Eigenvalues ')
for c in range(4):
   x = eV[c]
   print(c+1,'    ' f'{ x:3.4f}')
print('\n Eigenfunctions')   
for c in range(4):
   y = eF[:,c]
   print(c+1, '   ', y)  
    

#%% cell 8
N = 5
M = zeros((N,N),dtype=float)
fill_diagonal(M, 2)
fill_diagonal(M[:,1:],3)
fill_diagonal(M[1:,:],5)

  



