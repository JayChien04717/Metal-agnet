"""Rough Biot-Savart check of the Design3 TC flux line (T of r14 and the L control).

Thin filaments in free space; coordinates in um, results in pH. No ground return currents, so this is only an
order-of-magnitude check and not a validation of the HFSS values (hfss_mutual_matrix.py).
Usage: python Design3_FTF_NTHU/simulation/flux/biot_savart_tc.py
"""
import numpy as np
def B(p,a,b):   # Bz (T per A) at points p from segment a->b, all in plane z=0, coordinates in m
    d=b-a; L=np.hypot(*d); u=d/L; r=p-a; s=r@u; h=u[0]*r[:,1]-u[1]*r[:,0]
    return 1e-7/h*(s/np.hypot(s,h)+(L-s)/np.hypot(L-s,h))
def M(segs,x0,x1,y0,y1,n=200):
    X=x0+(np.arange(n)+.5)*(x1-x0)/n; Y=y0+(np.arange(n)+.5)*(y1-y0)/n
    P=np.array(np.meshgrid(X,Y)).reshape(2,-1).T*1e-6
    return sum(I*B(P,np.array(a)*1e-6,np.array(b)*1e-6) for I,a,b in segs).mean()*(x1-x0)*(y1-y0)*1e-12*1e12
yb=-1098.5; y0=-1264
T=[(1,(-30,y0),(-30,yb)),(.5,(-30,yb),(-80,yb)),(.5,(-30,yb),(20,yb))]
xl=-(45/2+5+12); xs=45/2+10-12      # mirrored L: feed leg centre, shorted end
L=[(1,(xl,y0),(xl,yb)),(1,(xl,yb),(xs,yb))]
for nm,w in(('inner opening 20 x 24',(-10,10,-1073,-1049)),('junction-centre width 30 x 24',(-15,15,-1073,-1049))):
    print(nm,'T',round(abs(M(T,*w)),3),'L',round(abs(M(L,*w)),3),'T/L',round(abs(M(T,*w)/M(L,*w)),3))
print('--- CPW feed field cancelled by its side returns (bar / arms only)')
for nm,w in(('inner opening 20 x 24',(-10,10,-1073,-1049)),('junction-centre width 30 x 24',(-15,15,-1073,-1049))):
    t,l=abs(M(T[1:],*w)),abs(M(L[1:],*w)); print(nm,'T',round(t,3),'L',round(l,3),'T/L',round(t/l,3))
