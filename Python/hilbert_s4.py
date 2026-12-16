"""Four massive vectors with S4 projection in four spacetime dimensions.
Only the final comparison reads the paper's p-basis data. Use Python 3.10+.
q grades derivatives. Multiply by q^4 for canonical operator dimension.
"""
from collections import defaultdict
import argparse
from itertools import product
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError('Verification requires assertions.')
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--out',type=Path)
args=parser.parse_args()
LIMIT=10
cycles=[(1,1,1,1),(2,1,1),(2,2),(3,1),(4,)]
sizes=[1,6,3,8,6]
characters={
    '[4]':        (1,1,1,1,1),
    '[3,1]':      (3,1,-1,0,-1),
    '[2,2]':      (2,0,2,-1,0),
    '[2,1,1]':    (3,-1,-1,0,1),
    '[1,1,1,1]':  (1,-1,1,1,-1),
}
# Monomials q^d x^i y^j in SU(2)_L x SU(2)_R torus variables
one={(0,0,0):1}
weights=list(product((-1,1),repeat=2))
def mult(a,b):
    z=defaultdict(int)
    for (d,i,j),c in a.items():
        for (e,k,l),h in b.items():
            if d+e<=LIMIT:z[d+e,i+k,j+l]+=c*h
    return {m:c for m,c in z.items() if c}
def cycle(a,r):
    return {(r*d,r*i,r*j):c for (d,i,j),c in a.items() if r*d<=LIMIT}

P=ibp=one
for i,j in weights:
    P=mult(P,{(d,d*i,d*j):1 for d in range(LIMIT+1)})
    ibp=mult(ibp,one|{(1,i,j):-1})
assert mult(ibp,P)==one
# Gráf et al., arXiv:2211.06275, Eq. (3.21), removing the field's q.
v=mult(mult(P,one|{(2,0,0):-1}),{(0,i,j):1 for i,j in weights}|{(1,0,0):-1})
def trace(c):
    terms=ibp
    for r in sorted(c,reverse=True):terms=mult(terms,cycle(v,r))
    # Lorentz singlet by the two SU(2) Weyl projections. Keep both parities.
    return [sum(sign*terms.get((d,i,j),0) for i,j,sign in
                [(0,0,1),(2,0,-1),(0,2,-1),(2,2,1)]) for d in range(LIMIT+1)]
def project(tr):
    out=[]
    for chi in characters.values():
        num=sum(w*a*b for w,a,b in zip(sizes,chi,tr))
        assert num%24==0 and num>=0
        out.append(num//24)
    assert tr==[sum(m*c[k] for c,m in zip(characters.values(),out)) for k in range(5)]
    return out

# Arzate, Chang and Jacobo, arXiv:2312.03821 Eq. (9). Derivatives only.
def series(p,den):
    v=(p+[0]*LIMIT)[:LIMIT//2+1]
    for w in den:
        for j in range(w//2,len(v)):v[j]+=v[j-w//2]
    return v
zzzz=series([1,4,8,11,5,-2],[4,6])
wwww=series([2,16,22,7,-2],[2,4])
wwzz=series([2,27,40,14,-2],[2,4])
result={}
for d,t in enumerate(zip(*(trace(c) for c in cycles))):
    m=project(list(t))
    if d%2:
        assert not any(m)
        continue
    a,b,c,e,f=m
    test=[a,a+b+c,a+2*b+c+e]
    assert test==[zzzz[d//2],wwww[d//2],wwzz[d//2]],(d,t,m,test)
    result[str(d)]=dict(traces=t,multiplicities=m,ZZZZ_WWWW_WWZZ=test)
    print('D',d,'traces',t,'multiplicities',m,'ZZZZ, WWWW, WWZZ',test)
print('All three Hilbert series in Eq. (9) agree through D =',LIMIT)
# Only now read the output of amplitude reduction.
root=Path(__file__).resolve().parents[1]
p=json.loads((root/'FourVector/p_basis.json').read_bytes())
assert p['class_order']==['1','(12)','(12)(34)','(123)','(1234)']
assert p['shape_order']==[[4],[3,1],[2,2],[2,1,1],[1,1,1,1]]
for d in ('0','2','4'):
    assert result[d]['multiplicities']==p['multiplicities_by_new_derivative_order'][d]
    assert list(result[d]['traces'])==p['characters_by_new_derivative_order'][d]
report=dict(cycles=cycles,class_sizes=sizes,characters=characters,results=result)
assert json.loads(json.dumps(report))==json.loads((root/'FourVector/hilbert_s4.json').read_bytes())
print('All 15 multiplicities and all 15 traces agree with the independent amplitude computation.')
if args.out:
    args.out.write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
