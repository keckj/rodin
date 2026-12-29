# Distributed under the Boost Software License, Version 1.0.
"""Reproduce the chart bounds and estimate the pressure drop across a curved moving layer."""
import math

def end(start,step,threshold,limit):
    x = start
    while x<limit:
        x += step
        if x>=threshold:
            step *= 1.16
    return x

for h in [.04,.05,.06667]:
    for box in [4,6,8]:
        for chart in [2.4,3.2]:
            radius = end(1,2*h,1,box)
            side = end(0,h,1.6,chart)
            alpha = 2*math.atan(side/2)
            print("h,box,chart,r,side,polar deg,z/R at inner port,plane width in R at z=1",
                  h,box,chart,radius,side,math.degrees(alpha),-math.cos(alpha),2*math.sqrt(radius**2-1))
for u,deg in [(58.41,2.60),(56.69,4.53)]:
    dx = u*math.cos(math.radians(deg))
    print("u,dx,-vz,Re_D,sigma,delta_99_um,drop_140_kPa",u,dx,u*math.sin(math.radians(deg)),7000*u,
          99000/(500*u*u),3500*99/dx**2,.04*dx**2)
