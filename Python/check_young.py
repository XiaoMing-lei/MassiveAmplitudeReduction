"""Verify the group algebra normalizations in the p-basis examples of the End Matter."""
import json,sys
import numpy as np
from pathlib import Path
sp=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(sp/'Python/source'))
import four_vector_p_basis as pb
r=pb.reduction
r.latest.minimal.c.base.old.configure(4,16)
fr=r.bp.freeze
basis=list(map(fr,r.read(sp/'FourVector/basis.json')))
R,k=pb.action_matrices(basis,sp/'FourVector')
def projector(shape):
    rows=pb.tableau_rows(shape,pb.LEGS)
    cols = [tuple(row[j] for row in rows if len(row)>j) for j in range(shape[0])]
    h=1
    for i,row in enumerate(rows):
        for j,_ in enumerate(row):
            h*=len(row)+len(cols[j])-i-j-1
    Q=sum(pb.parity(c)*R[pb.compose(c,a)] for c in pb.GROUP if pb.preserves(cols,c)
          for a in pb.GROUP if pb.preserves(rows,a))
    assert np.array_equal(Q@Q,h*k*Q)
    return Q,h*k
def sparse(z):return {int(i+1):int(z[i]) for i in np.flatnonzero(z)}
Y,H=projector((4,))
assert sparse(3*Y[:,14]) == {15:2*H,16:-H,28:-H,29:2*H}
print('[4] projection verified',H,sparse(Y[:,14]))
# Scan each derivative order in the file order, retaining lower orders.
grades = np.array([r.physical_degree(m) for m in basis])
rank = pb.physical.Rank()
selected = []
for d in (0,2,4):
    for pos,j in enumerate(np.flatnonzero(grades==d),1):
        if rank.add([Y[:,j]]) > len(selected):
            selected.append((d,pos,int(j+1)))
assert selected[:5] == [(0,1,15),(2,1,2),(2,4,7),(2,12,17),(2,53,125)]
assert [v[2] for v in selected] == [v["seed_basis_index"] for v in r.read(sp/'FourVector/p_basis.json')["multiplets"] if v["shape"]==[4]]
low = np.where(grades == 0, Y[:,124], 0)
assert sparse(3*low) == {15:3*H,16:-H,28:-2*H}
assert np.array_equal(Y @ Y[:,124], H*Y[:,124])
assert not np.array_equal(Y @ low,H*low)
print('[4] independent columns (D, position within D, basis index)',selected)
print('The projection of B125 needs its D=0 terms for Bose symmetry.')
A,h=projector((2,2))
assert sparse(3*A[:,14])=={16:2*h,28:2*h,29:-2*h}
assert np.array_equal(A[:,14],-2*A[:,28])
assert sparse(3*R[pb.SWAPS[1]]@A[:,14])=={15:-2*h*k,16:2*h*k,28:2*h*k}
print('[2,2] projection verified',h,sparse(A[:,14]),sparse(A[:,28]))
print('partner',sparse(R[pb.SWAPS[1]]@A[:,14]))
print('Basis element 97',basis[96],sparse(R[pb.SWAPS[2]][:,96]))
assert sparse(R[pb.SWAPS[2]][:,96])=={28:k,30:k,31:k,49:k,81:-k,96:-k}
for sh in pb.CHARACTERS:
    a,t=projector(sh)
    print(sh,'trace divided by normalization',np.trace(a)//t)
