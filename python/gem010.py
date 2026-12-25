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
from numpy import sqrt, arctan2, where, arccos, degrees, tan
import matplotlib.pyplot as plt
import time
from mpl_toolkits.mplot3d import axes3d
import sympy as sym

tStart = time.time()
plt.close('all')


#%% Conversions: Cartesian (x, y, z), Cylindical (r, theta, z) and
#   Spherical (R, phi,theta)
#   theta is returned in radians in the range [-pi, pi].

def cart2CylSph(V):
    x = V[0]; y = V[1]; z = V[2] 
    rho = sqrt(x**2 + y**2)
    R = sqrt(x**2 + y**2 + z**2)
    phi = arctan2(y, x)
    theta =  arccos(z/R)
    print(' ')
    print('Cart to Cyl / Sph')
    print('Vx = %0.2f' %x + '   Vy = %0.2f' %y + '   Vz = %0.2f' %z)
    print('rho = %0.2f' % rho + '    R = %0.2f ' % R)
    print('phi = %0.2f rad' % phi + '   theta = %0.2f rad' % theta)
    print('phi = %0.2f deg' % degrees(phi) + '  theta = %0.2f deg' % degrees(theta))
    return x, y, z,rho, phi, R, theta

def cyl2CartSph(V):
    rho = V[0]; phi = V[1]; z = V[2] 
    x = rho*cos(phi); y = rho*sin(phi)
    R = sqrt(x**2 + y**2 + z**2)
    theta =  arccos(z/R)
    print(' ')
    print('Cyl to Cart / Sph')
    print('Vx = %0.2f' %x + '   Vy = %0.2f' %y + '   Vz = %0.2f' %z)
    print('rho = %0.2f' % rho + '    R = %0.2f ' % R)
    print('phi = %0.2f rad' % phi + '   theta = %0.2f rad' % theta)
    print('phi = %0.2f deg' % degrees(phi) + '  theta = %0.2f deg' % degrees(theta))
    return x, y, z,rho, phi, R, theta

def sph2CartCyl(V):
    R = V[0]; phi = V[1]; theta = V[2] 
    z = R*cos(theta)
    x = R*cos(phi)*sin(theta); y = R*sin(phi)*sin(theta)
    rho = z*tan(theta)
    print(' ')
    print('Sph to Cart / Cyl2 ')
    print('Vx = %0.2f' %x + '   Vy = %0.2f' %y + '   Vz = %0.2f' %z)
    print('rho = %0.2f' % rho + '    R = %0.2f ' % R)
    print('phi = %0.2f rad' % phi + '   theta = %0.2f rad' % theta)
    print('phi = %0.2f deg' % degrees(phi) + '  theta = %0.2f deg' % degrees(theta))
    return x, y, z,rho, phi, R, theta

# V(x,y,z):  Cartesian to Cylindrical and Spherical
V = array([3,5,-6])
x, y, z,rho, phi, R, theta = cart2CylSph(V)

# V(rho,phi,z): Cylindical to Catesian and Spherical
V = array([5.83,1.03,-6])
x, y, z,rho, phi, R, theta = cyl2CartSph(V)

# V(R,phi,theta): Spherical to cartesian and Cylindical
V = array([8.37, 1.03,2.37])
x, y, z,rho, phi, R, theta = sph2CartCyl(V)

#%%
# x = 1; y = 1; z = 1

# plt.rcParams['font.size'] = 12
# plt.rcParams["figure.figsize"] = (5,4)

fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')

# Define start point (x1, y1, z1) and end point (x2, y2, z2)
p1 = [0,0,0]; p2 = [1.22,0.7,1.4]
ax.plot3D([p1[0], p2[0]], [p1[1], p2[1]], [p1[2], p2[2]], color='blue', linewidth=2)
p1 = [0,0,0]; p2 = [1.22,0,0]
ax.plot3D([p1[0], p2[0]], [p1[1], p2[1]], [p1[2], p2[2]], color='magenta', linewidth=2)
p1 = [0,0,0]; p2 = [0,0.7,0]
ax.plot3D([p1[0], p2[0]], [p1[1], p2[1]], [p1[2], p2[2]], color='magenta', linewidth=2)
p1 = [0,0,0]; p2 = [0,0,1.4]
ax.plot3D([p1[0], p2[0]], [p1[1], p2[1]], [p1[2], p2[2]], color='magenta', linewidth=2)
#xP = array([0,1]); yP = array([0,1]); zP = array([0,1])
#ax.plot3D(xP.ravel(), yP.ravel(), zP.ravel())
ax.set_xlabel('X')
ax.set_ylabel('Y')
ax.set_zlabel('Z')
#ax.set_xlim([0,3]); ax.set_ylim([0,5]); ax.set_zlim([-6,6])

# fig1 = plt.figure(figsize=(5,4))
# ax = plt.axes(projection='3d')
# #ax = fig1.add_subplot(111, projection='3d')
# xP = array([0,1]); yP = array([0,0]); zP = array([0,0])
# ax.plot3D(xP,yP,zP,'m',lw = 2)
#xP = 0; yP = 0; zP = 0
#ax.plot3D(xP,yP,zP,'ro')
# # ax.plot(0,[0,y],0,'m',lw = 2)
# # ax.plot(0,0,[0,z],'m',lw = 2)
# # ax.plot([0,x],[0,y],[0,z],'b',lw = 3)
# ax.set_xlabel('x'); ax.set_ylabel('y'); ax.set_zlabel('z');
# fig1.tight_layout()
# fig1.savefig('a1.png')

# # QUIVER plot
# N = 9
# xQ = linspace(-50,50,N); yQ = xQ
# xxQ, yyQ = np.meshgrid(xQ,yQ)
# HQ = 10*(2*xxQ*yyQ - 3*xxQ**2 - 4*yyQ**2 - 18*xxQ + 28*yyQ + 12)
# sQ = xQ[2] - xQ[1]

# dHdxQ, dHdyQ = np.gradient(HQ,sQ,sQ)
# dHdxQ = -dHdxQ; dHdyQ = -dHdyQ
# sf = np.sqrt(dHdxQ**2 + dHdyQ**2)
# #sf = 1
# ax.quiver(xxQ, yyQ, dHdxQ/sf, dHdyQ/sf)

# fig1.tight_layout()
# fig1.savefig('a1.png')

# #%%
# plt.rcParams['font.size'] = 12
# plt.rcParams["figure.figsize"] = (5,4)
# fig2, ax = plt.subplots(nrows=1, ncols=1)
# im = ax.contourf(xx, yy, H, levels=15, cmap='viridis')
# ax.contour(xx, yy, H, levels=15, colors='black', linewidths=1)
# ax.plot(X[col],Y[row],'ro')
# cbar = fig2.colorbar(im, ax=ax)
# ax.set_xlabel('x  [km] '); ax.set_ylabel('y  [km] '); 
# fig2.tight_layout()
# fig2.savefig('a2.png')

#%%
tExe = time.time() - tStart
print('  ')
print('Execution time')
print(tExe)
