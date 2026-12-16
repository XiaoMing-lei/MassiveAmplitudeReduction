"""Exact rational checks of the manuscript's three-vector and trace conventions."""
import numpy as np
import itertools as it
from fractions import Fraction as F
from pathlib import Path
import json
E=np.array([[0,1],[-1,0]],dtype=object)
def det(a):return a[0,0]*a[1,1]-a[0,1]*a[1,0]
def bar(a):return -E@a.T@E
def check(p,m):
    L={i:np.diag(np.array([1,m[i]],dtype=object)) for i in p}
    R={i:(bar(L[i]@E)@p[i]*F(1,m[i])).T for i in p}
    A={(i,j):L[i].T@E@L[j] for i in p for j in p}
    S={(i,j):R[i].T@E@R[j] for i in p for j in p}
    assert not sum(p.values()).any()
    for i in p:
        assert det(p[i])==m[i]**2 and det(R[i])==det(L[i])==m[i]
        assert (L[i]@E@R[i].T==p[i]).all()
        assert (A[i,i]==m[i]*E).all() and (S[i,i]==m[i]*E).all()
        assert (A[i,i]@E@S[i,i]==-m[i]**2*E).all()
        for j in p:
            assert not sum(A[i,k]@E@S[k,j] for k in p).any()
            assert np.trace(A[i,j]@E@S[j,i]@E)==np.trace(p[i]@bar(p[j]))==det(p[i]+p[j])-det(p[i])-det(p[j])
    return A,S

P={1:np.eye(2,dtype=object),2:np.array([[0,-4],[1,11]],dtype=object)}
P[3]=-P[1]-P[2]
A,S=check(P,{1:1,2:2,3:4})
def three(z):
    a=lambda i,j:z[i]@A[i,j]@z[j]
    s=lambda i,j:z[i]@S[i,j]@z[j]
    h=lambda i,k,j:z[i]@A[i,k]@E@S[k,j]@z[j]
    H=a(3,1)*h(2,3,2)*s(3,1)
    u3=s(1,2)*a(2,3)*a(3,1)
    u4=a(1,2)*s(2,3)*a(3,1)
    u5=a(1,2)*a(2,3)*s(3,1)
    u6=a(1,2)*s(2,3)*s(3,1)
    u7=s(1,2)*a(2,3)*s(3,1)
    u8=s(1,2)*s(2,3)*a(3,1)
    assert H+a(3,1)*h(2,3,1)*s(2,3)-4*u3==H+a(2,3)*h(1,3,2)*s(3,1)+4*u6==0
    assert H==u4+2*u8+4*u3==-u7-2*u5-4*u6
    assert u4+2*u5+4*u3 == -(u7+2*u8+4*u6)
    return H,u4+2*u5+4*u3
values=[three({i:np.array([1,t[i-1]],dtype=object) for i in P}) for t in it.product(range(3),repeat=3)]
print('All 27 spin projections passed. Nonzero H:',sum(bool(x) for x,y in values), 'nonzero angle group:',sum(bool(y) for x,y in values))
print('H,A for all t=1:',values[13])
Q={1:P[1],2:P[2],3:-P[1],4:-P[2]}
A,S=check(Q,{1:1,2:2,3:1,4:2})
for i,j,k,l in it.product(Q,repeat=4):
    assert np.trace(A[i,j]@E@S[j,k]@E@A[k,l]@E@S[l,i]@E)==np.trace(Q[j]@bar(Q[k])@Q[l]@bar(Q[i]))
    if i==k:
        assert np.trace(Q[i]@bar(Q[j])@Q[i]@bar(Q[l]))==np.trace(Q[i]@bar(Q[j]))*np.trace(Q[i]@bar(Q[l]))-det(Q[i])*np.trace(Q[j]@bar(Q[l]))
print('Momentum, determinant, two- and four-momentum trace tests passed.')
