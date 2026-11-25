"""Enumerate V4 candidates and apply supplied prepared contextual rules."""
import argparse, gzip, json, sys
from pathlib import Path
from time import perf_counter
from collections import Counter
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'source'))
import run_v3_2 as runtime
b,bp,p=runtime.b,runtime.bp,runtime.p
import v4_candidates as basis

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,required=True);ap.add_argument('--generate-candidates',action='store_true');a=ap.parse_args()
 a.out.mkdir(parents=True,exist_ok=False);bp.configure(4,16)
 t=perf_counter()
 with gzip.open(HERE/'data.json.gz','rt') as f:data=json.load(f)
 mons=[bp.freeze(m) for m in data['monomials']]
 replacements={bp.freeze(r['head']):bp.read_row(r['identity']) for r in data['applied_replacements']}
 terminal=set(map(bp.freeze,data['irreducibles']))
 loading=perf_counter()-t
 t=perf_counter()
 if a.generate_candidates:
  generated=[m for m in basis.candidates(8) if basis.physical_degree(m)<=4]
  assert set(generated)==set(mons)
 enumeration=perf_counter()-t
 results=[];support=set();t=perf_counter()
 for i,m in enumerate(mons):
  pending={m:b.ONE};out={};den=b.ONE;steps=0
  while pending:
   head=max(pending,key=b.mkey);co=pending[head]
   if head in terminal:
    b.add_term(out,head,pending.pop(head));continue
   if head not in replacements:raise RuntimeError('Uncovered contraction context')
   rule=replacements[head];h=rule[head]
   assert all(b.mkey(x)<b.mkey(head) for x in rule if x!=head)
   pending=p.subtract(pending,co,rule,h)
   if h!=b.ONE:
    out=bp.poly_scale(out,h);den=b.pmul(den,h)
   steps+=1
  out,den=bp.cancel_denominator(out,den);support.update(out);results.append((out,den))
 reduction=perf_counter()-t;t=perf_counter()
 for (out,den),reference in zip(results,data['reductions']):
  assert not p.subtract(out,den,bp.read_row(reference['numerator']),{tuple(e):v for e,v in reference['denominator']})
 validation=perf_counter()-t
 counts=Counter(basis.physical_degree(m) for m in support)
 assert len(mons)==39945 and len(support)==201 and counts=={0:4,2:56,4:141}
 report=dict(candidates=len(mons),basis=len(support),new_counts=dict(counts),loading_seconds=loading,enumeration_seconds=enumeration,reduction_seconds=reduction,exact_comparison_seconds=validation,new_preparations=0,all_saved_reductions_match=True)
 (a.out/'report.json').write_text(json.dumps(report,indent=2))
 with gzip.open(a.out/'reductions.json.gz','wt') as f:json.dump(bp.serial([{'numerator':r,'denominator':d} for r,d in results]),f)
 (a.out/'basis.json').write_text(json.dumps(bp.serial(sorted(support,key=b.mkey))))
 print(json.dumps(report,indent=2))
if __name__=='__main__':main()
