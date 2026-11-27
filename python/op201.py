# -*- coding: utf-8 -*-
"""
Nov 2026         op200.py

OPTICS
    LAW OF REFRACTION Snell's Law
    Critical angle
    

Ian Cooper
 https://d-arora.github.io/Doing-Physics-With-Matlab/

Documentation
    https://d-arora.github.io/Doing-Physics-With-Matlab/pyDocs/op200.pdf

"""
import numpy as np
import matplotlib.pyplot as plt
from scipy import signal
import time
from scipy.integrate import solve_ivp, odeint, simpson
from numpy import pi, linspace, zeros, array, ones, sqrt, cos, sin, exp, real, imag

tStart = time.time()
plt.close('all')

#%% FUNCTION
def Snell(n2):
    R = n1/n2
    fn = np.arcsin(R*sin(theta1))
    return fn

#%% SETUP
n1 = 1
theta1 = linspace(0,pi/2,999)
k = 180/pi   # radians to degrees

#%% REFLECTION  OPL
txtX = r'$\theta_1$' ; txtY = r'$\theta_3$'
plt.rcParams['font.size'] = 12
fig1, ax = plt.subplots(nrows=1, ncols=1,figsize = (5,4))
ax.set_xlabel(txtX)
ax.set_ylabel(txtY)
ax.set_title('n$_1$ = 1')
ax.grid()
xP = theta1*k
n3 = 1; theta2 = Snell(n3); yP = theta2*k; ax.plot(xP,yP,'b',lw = 2,label = 1)
n3 = 3/2; theta2 = Snell(n3); yP = theta2*k; ax.plot(xP,yP,'r',lw = 2,label = 3/2)

n3 = 2/3
thetaC = np.arcsin(n3/n1)
theta1 = linspace(0,thetaC,999); xP = theta1*k
theta3 = Snell(n3); yP = theta3*k; ax.plot(xP,yP,'m',lw = 2,label = '2/3')

xP = [thetaC*k, thetaC*k]; yP = [0,90]
ax.plot(xP,yP,'k',lw = 1)
ax.legend(title = 'n$_3$')
ax.axis('square') 
q = thetaC*k; ax.text(45,83,r'$\theta_C$ = %0.1f $^o$' % q,color = 'm')
ax.set_xticks(np.arange(0,100,10))
ax.set_xlim([0,90]); ax.set_ylim([0,90])
ax.set_xticks(np.arange(0,100,10)); ax.set_yticks(np.arange(0,100,10))
fig1.tight_layout()
fig1.savefig('a1.png')

#%%
tExe = time.time() - tStart
print('  ')
print('Execution time = %0.2f s' %tExe)


