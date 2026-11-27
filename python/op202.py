# -*- coding: utf-8 -*-
"""
Nov 2026         op202.py

OPTICS
     REFLECTION and REFRACTION Snell's Law'
     TOTAL INTERNAL REFLECTION
    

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
from numpy import pi, linspace, zeros, array, ones, sqrt, cos, sin, tan

tStart = time.time()
plt.close('all')


#%% FUNCTIONS
def Rays(A):
    YB = tan(k*A)
    YC = 2*YB
    B = np.arcsin(R * sin(k*A))
    YD = YB + tan(B)
    return [YB,YC,YD,B]

#%% SETUP
# >>>>> INPUT: flag = 1  n3 > n1  / flag = 2   n3 < n1 flag = 1
flag = 1

n1 = 1
k = pi/180    # degrees to radians
# (x,y) coordinates of points A B C D 
xA = -1; yA = 0; xB = 0; xC = -1; xD = 6.8

if flag == 1:  # n3 > n1
   n3 = 3/2; txt = 'n$_1$ = 1  <  n$_3$ = 3/2'
   theta1 = array([15,30,45,60,75,80])
   
if flag == 2:
   n3 = 2/3; txt = 'n$_1$ = 1 >  n$_3$ = 2/3'
   thetaC = np.arcsin(n3/n1)
   q = thetaC/k; print('  Critical Angle, thetaC = %0.2f deg' % q )
   theta1 = array([15,30,40,41.4,41.8,60])
R = n1/n3

#%%  REFLECTION RAY DIAGRAM
txtX = 'x' ; txtY = 'y'
#plt.rcParams['font.size'] = 12
fig1, ax = plt.subplots(nrows=1, ncols=1,figsize = (5.5,5.5))
ax.set_xlabel(txtX)
ax.set_ylabel(txtY)
ax.set_title(txt)
ax.grid()

for c in range(6):
     [yB,yC,yD,theta3] = Rays(theta1[c])
     xP = [xA,xB]; yP = [yA,yB]; ax.plot(xP,yP,'b',lw = 2)
     xP = [xB,xC]; yP = [yB,yC]; ax.plot(xP,yP,'r',lw = 2)
     xP = [xB,xD]; yP = [yB,yD]; ax.plot(xP,yP,'m',lw = 2)
     if flag == 1:
        xP = [xA,xD]; yP = [yB,yB]; ax.plot(xP,yP,'k',lw = 0.5)
     
     q = theta1[c]; print('  Angle of incidence, theta1 = %0.1f deg' % q)
     q = theta1[c]; print('  Angle of reflection, theta2 = %0.1f deg' % q)
     q = theta3/k;  print('  Angle of refraction, theta3 = %0.1f deg' % q)
     print('  ')

ax.axis('square') 
ax.set_xlim([-1,7]); ax.set_ylim([0,8])
ax.axvspan(0,7, color="orange", alpha=0.2)  # Vertical band from x=1 to x=2
fig1.tight_layout()
fig1.savefig('a1.png')

#%%
tExe = time.time() - tStart
print('  ')
print('Execution time = %0.2f s' %tExe)


