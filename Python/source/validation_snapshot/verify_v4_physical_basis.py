"""Independent fixed-mass physical validation of the tensor-produced V4 basis.

Finite-field component evaluation validates the full tensor list. It does not
select basis columns, generate identities, or modify the reduction catalog.
"""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt
from pathlib import Path
from time import perf_counter
import json
import random
import numpy as np
import strategy_bprime as bp
import build_bounded_four_point as b
import check_four_point_contextual_spairs as v
import verify_bounded_four_point as verify
from check_bprime_interreduced import load_engine
from v4_physical_basis import physical_degree
from benchmark_bprime import grouped_tex

PRIME=1000003
E=np.array([[0,1],[-1,0]],dtype=np.int64)


def modfraction(x):
    x=Fraction(x);return x.numerator*pow(x.denominator,-1,PRIME)%PRIME


def initial_point(seed=20261023):
    rng=random.Random(seed)
    while True:
        masses={i:Fraction(rng.randint(1,5)) for i in range(1,4)}
        left={i:v.random_frame(rng,masses[i]) for i in masses}
        right={i:v.random_frame(rng,masses[i]) for i in masses}
        ps=[v.mul(left[i],v.E,v.trans(right[i])) for i in masses]
        fourth=v.scale(-1,v.add(*ps));d=v.det(fourth)
        if d<=0 or d.denominator!=1 or isqrt(d.numerator)**2!=d.numerator:continue
        masses[4]=Fraction(isqrt(d.numerator));ps.append(fourth)
        return np.array([[[modfraction(x) for x in row] for row in a] for a in ps],dtype=np.int64),[int(masses[i]) for i in range(1,5)]


def det(a):return int(a[0,0]*a[1,1]-a[0,1]*a[1,0])%PRIME
def bilinear(a,c):return int(a[0,0]*c[1,1]+a[1,1]*c[0,0]-a[0,1]*c[1,0]-a[1,0]*c[0,1])%PRIME


def move_pair(ps,rng):
    ps=ps.copy()
    while True:
        i,j=rng.sample(range(4),2);k=(ps[i]+ps[j])%PRIME
        c=np.array([k[1,1],-k[1,0],-k[0,1],k[0,0]],dtype=np.int64)%PRIME
        nonzero=np.flatnonzero(c)
        if not len(nonzero):continue
        pivot=int(nonzero[0]);nn=np.array([rng.randrange(PRIME) for _ in range(4)],dtype=np.int64)
        nn[pivot]=0;nn[pivot]=-int(c@nn)*pow(int(c[pivot]),-1,PRIME)%PRIME;nn=nn.reshape(2,2)
        dn=det(nn)
        if not dn:continue
        t=-bilinear(ps[i],nn)*pow(dn,-1,PRIME)%PRIME
        if not t:continue
        ps[i]=(ps[i]+t*nn)%PRIME;ps[j]=(ps[j]-t*nn)%PRIME
        return ps


def frames(ps,masses):
    left=[np.diag([1,m]).astype(np.int64) for m in masses]
    right=[]
    for m,a in zip(masses,ps):
        # inverse(L E), L=diag(1,m).
        inv=np.array([[0,-pow(m,-1,PRIME)],[1,0]],dtype=np.int64)%PRIME
        right.append((inv@a%PRIME).T)
    return left,right


def block(mons,ps,masses,polarizations=None):
    left,right=frames(ps,masses)
    brackets={(c,i,j):(aa[i].T@E@aa[j])%PRIME
              for c,aa in ((1,left),(0,right)) for i in range(4) for j in range(4)}
    if polarizations is None:polarizations=list(product(range(3),repeat=4))
    ts=np.array(polarizations,dtype=np.int64);units={u for m in mons for u in m};vals={}
    for u in units:
        d,kind,ll,cc=u;mat=np.eye(2,dtype=np.int64)
        for j,c in enumerate(cc):
            mat=mat@brackets[c,ll[j]-1,ll[(j+1)%len(ll)]-1]%PRIME
            if kind or j<d-1:mat=mat@E%PRIME
        if kind:vals[u]=np.full(len(ts),-int(np.trace(mat))%PRIME,dtype=np.int64)
        else:
            x=ts[:,ll[0]-1];y=ts[:,ll[-1]-1]
            vals[u]=(mat[0,0]+mat[1,0]*x+mat[0,1]*y+mat[1,1]*x%PRIME*y)%PRIME
    result=np.ones((len(ts),len(mons)),dtype=np.int64)
    for j,m in enumerate(mons):
        for u in m:result[:,j]=result[:,j]*vals[u]%PRIME
    return result


class Rank:
    def __init__(self):self.pivots={}
    def add(self,matrix):
        for row in matrix:
            row=row.copy()
            for j,vv in sorted(self.pivots.items()):
                if row[j]:row=(row-int(row[j])*vv)%PRIME
            nz=np.flatnonzero(row)
            if len(nz):
                j=int(nz[0]);self.pivots[j]=row*pow(int(row[j]),-1,PRIME)%PRIME
        return len(self.pivots)


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--directory',required=True)
    ap.add_argument('--seconds',type=float,default=0);a=ap.parse_args();overall_start=perf_counter()
    out=Path(a.directory);data=json.loads((out/'reductions.json').read_text())
    degree=data['summary'].get('bracket_degree_bound',6);bp.configure(4,degree)
    cutoff=data['summary'].get('physical_cutoff')
    def deadline():
        if a.seconds and perf_counter()-overall_start>=a.seconds:
            bp.save(out/'validation_partial.json',{'status':'time_limit_partial','seconds':perf_counter()-overall_start})
            raise TimeoutError('Validation time limit reached; no additional claims made.')
    mons=list(map(bp.freeze,data['monomials']));basis=list(map(bp.freeze,data['irreducibles']))
    ps,masses=initial_point();rng=random.Random(20261024);rank=Rank();blocks=[];points=[];ranks=[]
    tick=perf_counter();direct_check=False
    for trial in range(12):
        deadline()
        for _ in range(3):ps=move_pair(ps,rng)
        assert np.all(np.sum(ps,axis=0)%PRIME==0)
        assert [det(x) for x in ps]==[m*m%PRIME for m in masses]
        gradient=[[int(x[1,1]),-int(x[1,0]),-int(x[0,1]),int(x[0,0])] for x in ps]
        jac=np.zeros((4,12),dtype=np.int64)
        for i in range(3):jac[i,4*i:4*i+4]=gradient[i]
        jac[3]=np.tile(-np.array(gradient[3]),3);assert Rank().add(jac%PRIME)==4
        matrix=block(basis,ps,masses);blocks.append(matrix);points.append(ps.tolist())
        ranks.append(rank.add(matrix))
        if not direct_check:
            ll,rr=frames(ps,masses)
            spin=v.Spinors({i+1:Fraction(m) for i,m in enumerate(masses)},
                {i+1:tuple(tuple(Fraction(int(x)) for x in row) for row in z) for i,z in enumerate(ll)},
                {i+1:tuple(tuple(Fraction(int(x)) for x in row) for row in z) for i,z in enumerate(rr)})
            ev=verify.evaluator(spin,{i:(Fraction(1),Fraction(2)) for i in range(1,5)})
            assert all(modfraction(ev({m:b.ONE}))==int(matrix[-1,j]) for j,m in enumerate(basis))
            direct_check=True
        print(json.dumps({'point':trial+1,'rank':ranks[-1],'columns':len(basis)}),flush=True)
        if ranks[-1]==len(basis):break
    physical_seconds=perf_counter()-tick
    assert ranks[-1]==len(basis),'Deficient sample rank is inconclusive, not proof of dependence.'
    # Check every saved reduction at three fixed-mass points and three free
    # polarizations, independently of the tensor replacement implementation.
    tick=perf_counter();index={m:i for i,m in enumerate(mons)};coeff_cache={}
    def coefficient(co):
        key=tuple((tuple(e),v) for e,v in co)
        if key not in coeff_cache:
            value=0
            for powers,c in key:
                for m,e in zip(masses,powers):c=c*pow(m,e,PRIME)%PRIME
                value=(value+c)%PRIME
            coeff_cache[key]=value
        return coeff_cache[key]
    for saved in points[:3]:
        deadline()
        values=block(mons,np.array(saved,dtype=np.int64),masses,[(0,1,2,0),(2,0,1,2),(1,2,0,1)])
        for rec in data['reductions']:
            denominator=coefficient(rec['denominator']);assert denominator
            answer=np.zeros(3,dtype=np.int64)
            for m,co in rec['numerator']:
                answer=(answer+coefficient(co)*values[:,index[bp.freeze(m)]])%PRIME
            assert np.all(answer==denominator*values[:,rec['input_index']]%PRIME),rec['input_index']
    equality_seconds=perf_counter()-tick
    # All allowed first replacements, not just the default path.
    catalog=json.loads(Path(data['summary']['catalog']).read_text());engine=load_engine(catalog)
    tick=perf_counter();action_count=0;raising=[]
    for i,m in enumerate(mons):
        if i%100==0:deadline()
        for row,source in engine.actions(m):
            action_count+=1
            if any(physical_degree(t)>physical_degree(m) for t in row):
                raising.append({'input_index':i,'identity':row,'source':source})
        if (i+1)%1000==0:print(json.dumps({'all_actions_audit':i+1,'raising':len(raising)}),flush=True)
    report={'basis_columns':len(basis),'fixed_masses':masses,'prime':PRIME,'ranks_by_point':ranks,
            'full_column_rank':True,'component_evaluation_only_validates_no_column_selection':True,
            'constraints_and_mass_fiber_jacobian_pass':True,'rational_evaluator_crosscheck':direct_check,
            'independence_seconds':physical_seconds,'all_saved_reductions_physical_checks':len(mons),
            'equality_check_seconds':equality_seconds,'physical_degree_all_actions_seconds':perf_counter()-tick,
            'all_permitted_actions_checked':action_count,'degree_raising_actions':len(raising)}
    bp.save(out/'independence.json',report)
    combined={**data['summary'],'independence':'certified generically by full column rank at fixed masses',
              'physical_validation':report}
    bp.save(out/'report.json',combined)
    bp.save(out/'physical_validation_certificate.json',{'summary':report,'points':points,
            'evaluation_matrix':np.vstack(blocks).tolist(),'basis':basis,'degree_raising_actions':raising})
    text=['# Independent four-vector basis\n',
          'The columns below are all tensor-irreducible monomials returned by the frozen universal catalog. '
          'They span every enumerated tensor candidate by exact recorded reductions. No numerical pivot selection was used to choose them.\n',
          'Their fixed-mass evaluation matrix has full column rank modulo a prime; hence its nonzero minor certifies generic independence.\n',
          '```json\n'+json.dumps(report,indent=2)+'\n```']
    for grade in sorted(set(map(physical_degree,basis))):
        subset=[m for m in basis if physical_degree(m)==grade]
        text.append(f'## Physical derivative degree {grade}: {len(subset)} monomials\n')
        for j,m in enumerate(subset,1):text.append(f'{j}.\n\n$$\n'+grouped_tex({m:b.ONE})+'\n$$\n')
    (out/'BASIS.md').write_text('\n\n'.join(text)+'\n',encoding='utf-8')
    counts=dict(Counter(map(physical_degree,basis)))
    (out/'PHYSICAL_DEGREE.md').write_text(
        '# Four-vector physical-degree audit\n\n'
        f'Completed for four distinguishable massive vectors through bracket degree {degree}'
        +(f' and physical derivative degree {cutoff}' if cutoff is not None else '')+'. '
        'All free indices on each leg are symmetrized; masses are coefficients.\n\n'
        '$$\n\\delta=d-r=q+n_F,\\qquad\\Delta_{\\rm operator}=4+\\delta.\n$$\n\n'
        'Here r counts mixed-chirality free pairs, q counts momentum insertions, '
        'and n_F counts same-chirality free pairs. A mixed free pair represents '
        'a dimensionless polarization; a same-chirality pair contributes one derivative.\n\n'
        f'The default reductions of {len(mons):,} candidates use {data["summary"]["steps"]:,} replacements. '
        f'There are {data["summary"]["stepwise_degree_raising_replacements"]} degree-raising default replacements '
        f'and {data["summary"]["final_degree_raising_inputs"]} inputs with a higher-degree final term. '
        f'The separate check of all {action_count:,} permitted replacement choices finds {len(raising)} degree increases. '
        'This is an exhaustive bounded-sector check, not an all-degree or all-spin theorem.\n\n'
        f'The {len(basis)} independent monomials have derivative-degree counts {dict(sorted(counts.items()))}. '
        f'The subset through {degree-4} derivatives is complete when included: '
        f'delta<={degree-4} implies q<={degree-4}, hence d=4+q<={degree}. '
        'Counts at higher physical degree cover only the stated bracket window. '
        'See [every basis monomial](BASIS.md).\n\n'
        'Exact spanning plus independent physical columns also establishes unique '
        'coordinates for this bounded four-vector sector: every terminating permitted '
        'reduction ends in the same independent set and preserves the amplitude. '
        'This sector-specific conclusion does not assert universal tensor confluence.\n\n'
        '```json\n'+json.dumps(combined,indent=2)+'\n```\n',encoding='utf-8')
    print(json.dumps(report),flush=True)


if __name__=='__main__':main()
