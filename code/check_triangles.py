"""Finite-element checks of the even/odd split and exact projection order tests."""
from fractions import Fraction as F
from itertools import product
from math import pi, tan
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh


def spectrum(angle,n,full=False):
    a,b=.5,.5/tan(angle*pi/360)
    faces=[]
    for sign in ([1,-1] if full else [1]):
        for i in range(n):
            for j in range(n-i):
                faces.append([(sign*i,j),(sign*(i+1),j),(sign*i,j+1)])
                if i+j+1<n:
                    faces.append([(sign*(i+1),j),(sign*(i+1),j+1),(sign*i,j+1)])
    nodes=sorted(set(p for f in faces for p in f))
    index={p:i for i,p in enumerate(nodes)}
    row,col,stiff,mass=[],[],[],[]
    for face in faces:
        pts=np.array([(i*a/n,j*b/n) for i,j in face]); mat=np.column_stack((np.ones(3),pts))
        grads=np.linalg.inv(mat)[1:,:]
        area=abs(np.linalg.det(mat))/2
        A=area/2*(grads.T @ grads); B=area/12*(np.ones((3,3))+np.eye(3))
        for i in range(3):
            for j in range(3):
                row.append(index[face[i]]);col.append(index[face[j]])
                stiff.append(A[i,j]);mass.append(B[i,j])
    A,B=[coo_matrix((vals,(row,col)),shape=(len(nodes),len(nodes))).tocsr() for vals in [stiff,mass]]
    def eig(a,b,k):
        return np.sort(eigsh(a,k=k,M=b,sigma=-.01,which='LM',tol=1e-11,
                             v0=np.random.default_rng(10).normal(size=a.shape[0]),return_eigenvectors=False))
    gap=eig(A,B,3)[1]
    if full:
        return gap
    keep=[i for i,(x,y) in enumerate(nodes) if x]
    return gap,eig(A[keep][:,keep],B[keep][:,keep],2)[0]


def project(p):
    # Triangle with vertices (0,0), (3,0), (0,-2).
    x,y=p
    if x>=0 and y<=0 and 2*x-3*y<=6:
        return p
    points=[(F(0),F(0)),(F(3),F(0)),(F(0),F(-2))]
    def on_side(a,b):
        dx,dy=b[0]-a[0],b[1]-a[1]
        t=max(0,min(1,((x-a[0])*dx+(y-a[1])*dy)/(dx*dx+dy*dy)))
        return a[0]+t*dx,a[1]+t*dy
    nearby=[on_side(a,b) for a,b in zip(points,points[1:]+points[:1])]
    return min(nearby,key=lambda q:(x-q[0])**2+(y-q[1])**2)


if __name__=='__main__':
    grid=list(product([F(i,2) for i in range(-4,11)],[F(i,2) for i in range(-8,5)]))
    lookup={p:project(p) for p in grid};checks=0
    for p in grid:
        for q in grid:
            if p[0]<=q[0] and p[1]<=q[1]:
                assert all(x<=y for x,y in zip(lookup[p],lookup[q]));checks+=1
    print('ordered projections checked exactly',checks)
    for angle in [35,60,80]:
        for n in [12,24,48]:
            even,odd=spectrum(angle,n);full=spectrum(angle,n,True)
            assert abs(full-min(even,odd))<3e-9
            print('apex, subdivisions, even, odd, full',angle,n,*[format(y,'.9f') for y in (even,odd,full)])
    print('equilateral exact (generator Delta/2)',8*pi*pi/9)
