# 5 by 5 grid
# 4 fixed light locations (1,1),(1,3),(3,1),(3,3), index starting from 0

# Calculate the brightness contributed by each light
# Use the formula b=L/(4*pi*d^2) where b is brightness, L is luminosity (unknown),
# and d is distance

# Want uniform brightness 
# Assume the distance between one square and another is the distance between their centers

import numpy as np
from math import sqrt,pi
import matplotlib.pyplot as plt

l1=np.zeros((25,1)) # starting from top left. First count row then count column.
l2=np.zeros((25,1))
l3=np.zeros((25,1))
l4=np.zeros((25,1))

# Construct the 25 by 4 matrix that A multiplies the luminosity
for i in range(25):
    # Column and row numbers should be between 0 and 4    
    col_num=i%5
    row_num=(i-col_num)/5
    d1=sqrt((row_num-1)**2+(col_num-1)**2)
    d2=sqrt((row_num-1)**2+(col_num-3)**2)
    d3=sqrt((row_num-3)**2+(col_num-1)**2)
    d4=sqrt((row_num-3)**2+(col_num-3)**2)
    l1[i]=1/(d1**2+16)/4/pi
    l2[i]=1/(d2**2+16)/4/pi
    l3[i]=1/(d3**2+16)/4/pi
    l4[i]=1/(d4**2+16)/4/pi
A=np.array([l1,l2,l3,l4]).reshape(4,25)
A=A.T

# Desired brightness
b=[1]*25
b=np.array(b,dtype='float')

L=np.linalg.lstsq(A,b,rcond=-1)[0]
ans=(A@L).reshape(5,5)
print(ans)

# It is difficult to achieve uniform brightness if we only have 4 light sources, as you can
# see from the output



xlfull.pdf (minrank.org) page 6 for XL algorithm (overdetermined system of multivariate quadratic equations)



def find_luminosity(light_coord, grid_size, height):
    
    m = grid_size[0]
    n = grid_size[1]
    
    lights = len(light_coord)
    
    A = np.zeros((m*n,lights))

    for i in range(lights):
        for j in range(m*n):
            col_num=j%5
            row_num=(j-col_num)/5
            d=(row_num-light_coord[i][0])**2+(col_num-light_coord[i][1])**2+height**2
            A[j][i] = 1/d

    # Desired brightness
    b=[1]*(m*n)
    b=np.array(b,dtype='float')

    L=np.linalg.lstsq(A,b,rcond=-1)[0]
    print(L)

    dx, dy = m/500, n/500
    y, x = np.mgrid[slice(0, (n-1) + dy, dy), slice(0, (m-1) + dx, dx)]
    
    z=x-x
    
    for i in range(len(L)):
        dist2 = (light_coord[i][0]-x)**2+(light_coord[i][1]-y)**2+height**2
        z -= L[i]/dist2
    
    z = z[:-1, :-1]
    
    z_min, z_max = -np.abs(z).max(), np.abs(z).max()
     
    c = plt.pcolormesh(x, y, z, cmap ='Greys', vmin = z_min, vmax = z_max)

    plt.colorbar(c)
    
    plt.axis('scaled')

    plt.show()   


coords = [[2,6],[6,6],[8,9],[3,7]]
find_luminosity(coords, [10,15], 1)






























Can change m,n (numbers of rows and columns), light_coord (list of lists with light coordinates), lumen (list whose length is one more than that of light_coord), h (height), b (desired brightness).
The following code finds the best location for the last light source to fit the desired brightness given everything else.
root gives the location
ans gives the brightness of the m by n grid
This demo uses a 5 by 5 grid with 2 known, 1 unknown light locations, all with luminosity 40, and desired brightness of 10 at grid points. 

# Given everything except for the location of last light source

import numpy as np
from math import pi
from scipy.optimize import fsolve

m=5
n=5
h=1
#h=4

light_coord=[[1,1],[1,3],[3,1]]
lumen=[40,40,40,40]
#lumen=[65.74426578721307,65.74426578721307,65.74426578721307,65.74426578721307]
l=len(light_coord)
D=np.zeros((m*n,1)) # D is distance squared
bright=np.zeros((m*n,1)) # Cumulative brightness
b=5*np.ones((m*n,1)) # b is desired brightness
#b=np.array([0.8469721,  0.94655838, 0.9837502,  0.94655838, 0.8469721, \
#            0.94655838, 1.0681515,  1.11376455, 1.0681515,  0.94655838, \
#            0.9837502,  1.11376455, 1.16261388, 1.11376455, 0.9837502, \
#            0.94655838, 1.0681515,  1.11376455, 1.0681515,  0.94655838, \
#            0.8469721,  0.94655838, 0.9837502,  0.94655838, 0.8469721 ])

# These record all x,y coordinates of the grid
x=np.zeros((m*n,1))
y=np.zeros((m*n,1))

for i in range(l):
    xlight=light_coord[i][0]
    ylight=light_coord[i][1]
    llight=lumen[i]
    for j in range(m*n):
        col_num=j%n
        row_num=(j-col_num)/n
        D[j]=(xlight-row_num)**2+(ylight-col_num)**2+h**2
        bright[j]+=llight/D[j]/(4*pi)
        # The following are used in finding the coefficients
        x[j]=row_num
        y[j]=col_num

llast=lumen[-1]
k=np.zeros((m*n,1)) # k is the constant in the quadratic equation
for i in range(m*n):
    k[i]=-llast/(b[i]-bright[i])/(4*pi)+h**2

# The following are the coefficients of the two equations
# x^3,x^2,x,constant,xy^2,y^2,xy,y for partial x equation
x3=0
x2=0
x1=0
x0=0
xy2=0
y2_x=0
xy=0
y1_x=0
# y^3,y^2,y,constant,x^2y,x^2,x^2,xy,x for partial y equation
y3=0
y2=0
y1=0
y0=0
x2y=0
x2_y=0
xy_y=0
x1_y=0
for i in range(m*n):
    # partial x equation coefficients
    x3+=4
    x2+=float(-12*x[i])
    x1+=float(12*x[i]**2+4*k[i]+4*y[i]**2)
    x0+=float(-4*x[i]**3-4*k[i]*x[i]-4*x[i]*y[i]**2)
    xy2+=4
    y2_x+=float(-4*x[i])
    xy+=float(-8*y[i])
    y1_x+=float(8*x[i]*y[i])
    # partial y equation coefficients
    y3+=4
    y2+=float(-12*y[i])
    y1+=float(12*y[i]**2+4*k[i]+4*x[i]**2)
    y0+=float(-4*y[i]**3-4*k[i]*y[i]-4*x[i]**2*y[i])
    x2y+=4
    x2_y+=float(-4*y[i])
    xy_y+=float(-8*x[i])
    x1_y+=float(8*x[i]*y[i])

def equations(p):
    x=p[0]
    y=p[1]
    return [x3*x**3 + x2*x**2 + x1*x + x0 + xy2*x*y**2 + y2_x*y**2 + xy*x*y + y1_x*y,
            y3*y**3 + y2*y**2 + y1*y + y0 + x2y*x**2*y + x2_y*x**2 + xy_y*x*y + x1_y*x]

root=fsolve(equations,[1,1])

# Check answer
A = np.zeros((m*n,l+1))
light_coord.append([root[0],root[1]])

for i in range(l+1):
    for j in range(m*n):
        col_num=j%n
        row_num=(j-col_num)/n
        d=(row_num-light_coord[i][0])**2+(col_num-light_coord[i][1])**2+h**2
        A[j][i] = 1/(4*pi*d)

ans=(A@lumen).reshape(m,n)

















# To get all outputs, 1. Run the program once 2. Uncomment lines 26-28, 42-45
# 3. Comment lines 36-39 4. Run the program again

import numpy as np
from math import pi

def find_luminosity(light_coord, grid_size, height):
    
    m = grid_size[0]
    n = grid_size[1]
    
    lights = len(light_coord)
    
    A = np.zeros((m*n,lights))

    for i in range(lights):
        for j in range(m*n):
            col_num=j%n
            row_num=(j-col_num)/n
            d=(row_num-light_coord[i][0])**2+(col_num-light_coord[i][1])**2+height**2
            A[j][i] = 1/(4*pi*d)

    # Uniform brightness
    b=[3]*(m*n)
    # Uncomment for non-uniform brightness
    for i in range(2):
        b[i::n]=[4]*m
        b[n-i-1::n]=[4]*m
    b=np.array(b,dtype='float')

    L=np.linalg.lstsq(A,b,rcond=-1)[0]
    ans=(A@L).reshape(m,n)
    return ans,L

# These three lines are for uniform brightness
#ans1,L1=find_luminosity([[1.5,2.5],[1.5,4],[1.5,5.5],[2.5,2.5],[2.5,4],[2.5,5.5],\
#                 [3.5,2.5],[3.5,4],[3.5,5.5]],[6,9],3)
#ans2,L2=find_luminosity([[1.5,2.5],[1.5,5.5],[2.5,4],[3.5,2.5],[3.5,5.5]],[6,9],3)
#ans3,L3=find_luminosity([[1.5,2.5],[1.5,5.5],[3.5,2.5],[3.5,5.5]],[6,9],3)

# These three lines are for non-uniform brightness
ans11,L11=find_luminosity([[1.5,2.5],[1.5,4],[1.5,5.5],[2.5,2.5],[2.5,4],[2.5,5.5],\
                 [3.5,2.5],[3.5,4],[3.5,5.5]],[6,9],3)
ans22,L22=find_luminosity([[1.5,2.5],[1.5,5.5],[2.5,4],[3.5,2.5],[3.5,5.5]],[6,9],3)
ans33,L33=find_luminosity([[1.5,2.5],[1.5,5.5],[3.5,2.5],[3.5,5.5]],[6,9],3)

# What if lights are differently placed?

