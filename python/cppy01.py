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



import scipy.special 
import scipy.special as sps

import math

import matplotlib.pyplot as plt


pi = np.pi
from pylab import figure, plot,show,legend,xlabel,ylabel,title,grid
from pylab import ylim,xlim
from numpy import linspace,sin,cos,exp

#%%  cell 1
print('cppy.py / cell 1')
A = zeros(4,5)
#A = matrix([ [0,1,4,5,6],[4,4,5,3,1],[1,3,1,8,4],[6,5,9,2,0] ])
A[0,:] = matrix([0,1,4,5,6])
A[1,:] = matrix([4,4,5,3,1])
A[2,:] = matrix([1,3,1,8,4])
A[3,:] = matrix([6,5,9,2,0])

print('A = ',A)
print('A[2,3] = ',A[2,3])
print('A[3,2] = ',A[3,2])

#%% cell 2
print('\n ccpy01.py / cell 2')
A = matrix([ [1,2,3],[4,4,5],[7,7,8] ])
B = matrix([ [0,0],[2,2],[3,3] ])
R = matrix([ [1,2,3,4,5] ])
C = matrix([ [1],[2],[3],[4],[5] ])
print('\n A(3x3) \n', A)
print(' \n B(3x2) \n',B)
print('\n Row vector \n',R)
print('\n Column vector \n',C)

M = np.zeros([5,4])
N = np.ones([3,3])
U = np.eye(3)
print('\n Zero matrix \n', M)
print('\n Ones matrix \n', N)
print('\n Identity matrix \n',U)


#%%    cell 3
print('\n ccpy01.py / cell 3')
A = matrix([ [1,2,3],[4,4,5],[7,7,8] ])
AT = A.T 
AI = inv(A) 
detA = np.linalg.det(A)
print('\n A  \n', A)
print('\n transpose A \n', AT)
print('\n inverse A) \n', round(AI,3))
print('\n check 1  A*AI = 1 \n', round(A*AI,2))
print('\n check 2  A*AI = 1 \n', round(AI*A,2))
print('\n determinant A = ', '%.5f' % detA)  

#%%   cell 4
print('\n ccpy01.py / cell 4')
A = matrix([ [1,2,3],[4,4,5],[7,7,8] ])
B = matrix([ [6,1,1],[4,-2,5],[2,8,7] ])

Aplus2 = A+2
A2 = 2*A
AplusB = A + B
AsubB = A - B
AB = A*B
BA = B*A

print('\n A  \n', A)
print('\n B  \n', B)
print('\n A+2  \n', Aplus2)
print('\n 2*A  \n', A2)
print('\n A+B  \n', AplusB)
print('\n A-B  \n', AsubB)
print('\n A*B  \n', AB)
print('\n B*A  \n', BA)
print('\n element by element matrix multiplication: \n',multiply(A,B))


#%%  cell 5
print('\n ccpy01.py / cell 5')
R = matrix([1,2,3])             # row vector
C = matrix([2,4,6]).T           # column vector
DOT = dot(R,C)
print('\n row vector = ',R)
print('\n column vector =  \n ',C)
print('\n col vector * row vector = \n', C*R)
print('\n row vector * col vector = \n', R*C)
print('\n dot product = \n',DOT)  
print()    
print('\n element by element matrix multiplication for column vectors: \n',multiply(C,R.T)) 
print('\n element by element matrix multiplication for row vectors: \n',multiply(C.T,R)) 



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

  



