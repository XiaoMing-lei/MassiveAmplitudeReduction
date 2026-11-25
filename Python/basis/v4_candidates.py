"""Apply a frozen universal catalog to four vectors; never generate sector rules.

delta = bracket degree - number of opposite-chirality free pairs.
Masses are coefficients. Both stepwise and final physical degrees are audited.
"""
import argparse
from collections import Counter
from functools import lru_cache
from pathlib import Path
from time import perf_counter
import json
import strategy_bprime as bp
import build_bounded_four_point as b
import construct_parent_descendants as p
from check_bprime_interreduced import load_engine
from benchmark_bprime import grouped_tex


@lru_cache(None)
def physical_degree(mon):
    ends=[[] for _ in range(4)]
    for d,kind,ll,cc in mon:
        if not kind:
            ends[ll[0]-1].append(cc[0]);ends[ll[-1]-1].append(cc[-1])
    assert all(len(x)==2 for x in ends),ends
    return p.degree(mon)-sum(x[0]!=x[1] for x in ends)


def candidates(bound=6):
    # Eight free spinors require four open paths. Each other bracket is a
    # momentum insertion or belongs to a closed trace. Therefore no open
    # path can exceed bound-3 and no trace can exceed bound-4.
    units=[u for u in b.alphabet(bound-3) if not u[1] or u[0]<=bound-4]
    profiles=[b.sector((u,)) for u in units]
    out=[]
    def visit(start,remaining,profile,prefix):
        if profile==(2,2,2,2):
            out.append(prefix)
        for i in range(start,len(units)):
            u=units[i]
            if u[0]>remaining:break
            q=tuple(a+c for a,c in zip(profile,profiles[i]))
            if max(q)>2:continue
            # Every missing pair of free spinors needs at least one bracket.
            if (8-sum(q))//2>remaining-u[0]:continue
            visit(i,remaining-u[0],q,prefix+(u,))
    visit(0,bound,(0,0,0,0),())
    assert len(out)==len(set(out))
    return sorted(out,key=b.mkey)


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--catalog',required=True)
    ap.add_argument('--enumerate-only',action='store_true')
    ap.add_argument('--degree',type=int,default=6)
    ap.add_argument('--physical-cutoff',type=int)
    ap.add_argument('--seconds',type=float,default=0)
    a=ap.parse_args();overall_start=perf_counter()
    path=Path(a.catalog);out=path.parent/'v4_basis';out.mkdir(exist_ok=True)
    bp.configure(4,a.degree);tick=perf_counter();mons=candidates(a.degree)
    all_count=len(mons)
    if a.physical_cutoff is not None:mons=[m for m in mons if physical_degree(m)<=a.physical_cutoff]
    enum_seconds=perf_counter()-tick
    report={'candidate_count':len(mons),'candidate_physical_degrees':dict(Counter(map(physical_degree,mons))),
            'enumeration_seconds':enum_seconds,'masses_are_coefficients':True,
            'physical_degree':'d minus number of mixed-chirality free spinor pairs',
            'catalog':str(path),'no_sector_rule_generation':True,
            'bracket_degree_bound':a.degree,'physical_cutoff':a.physical_cutoff,
            'all_bracket_window_candidates':all_count}
    bp.save(out/'candidates.json',{'summary':report,'monomials':mons})
    print(json.dumps(report),flush=True)
    if a.enumerate_only:return
    data=json.loads(path.read_text())
    assert data['summary']['status']=='completed_bounded_interreduced_queue'
    tick=perf_counter();engine=load_engine(data);report['catalog_load_seconds']=perf_counter()-tick
    records=[];support=set();filtered={k:set() for k in range(0,a.degree-3,2)}
    leaks=[];raises=[];used={};steps_total=0
    tick=perf_counter()
    for i,mon in enumerate(mons):
        if a.seconds and perf_counter()-overall_start>=a.seconds:
            bp.save(out/'partial_reductions.json',{'summary':report,'completed':i,'total':len(mons),
                    'status':'time_limit_partial','monomials':mons,'reductions':records})
            print('Time limit: partial reductions saved; no basis-completion claim.',flush=True)
            return
        result,den,steps=engine.reduce({mon:b.ONE},trace=True)
        result,den=bp.cancel_denominator(result,den)
        grade=physical_degree(mon);support.update(result);steps_total+=len(steps)
        for cutoff in filtered:
            if grade<=cutoff:filtered[cutoff].update(result)
        if any(physical_degree(m)>grade for m in result):leaks.append(i)
        for step in steps:
            head=step['input'];row=step['identity'];g=physical_degree(head)
            key=p.encode(row)
            if key not in used:
                used[key]={'head':head,'identity':row,'source':step['source']}
                if any(physical_degree(m)>g for m in row):raises.append(used[key])
        records.append({'input_index':i,'numerator':result,'denominator':den,'steps':len(steps)})
        if (i+1)%100==0:
            bp.save(out/'progress.json',{'done':i+1,'total':len(mons),'seconds':perf_counter()-tick,
                    'output_monomials':len(support),'final_degree_raising_inputs':len(leaks)})
            print(json.dumps({'done':i+1,'seconds':perf_counter()-tick,'support':len(support)}),flush=True)
    report.update({'reduction_seconds':perf_counter()-tick,'steps':steps_total,
                   'distinct_applied_replacements':len(used),'stepwise_degree_raising_replacements':len(raises),
                   'final_degree_raising_inputs':len(leaks),'output_monomials':len(support),
                   'output_physical_degrees':dict(Counter(map(physical_degree,support))),
                   'filtered_support_sizes':{k:len(v) for k,v in filtered.items()}})
    tick=perf_counter();irreducibles=[m for m in mons if not engine.actions(m,first_only=True)]
    report['all_output_monomials_irreducible']=all(not engine.actions(m,first_only=True) for m in support)
    report['support_equals_irreducible_candidates']=support==set(irreducibles)
    report['irreducibility_seconds']=perf_counter()-tick
    report['independence']='not yet checked; output support is not claimed to be an independent basis'
    report['status']='all_candidates_reduced'
    bp.save(out/'reductions.json',{'summary':report,'monomials':mons,'reductions':records,
             'irreducibles':irreducibles,'filtered_support':{k:sorted(v,key=b.mkey) for k,v in filtered.items()},
             'degree_raising_replacements':raises,'final_degree_raising_indices':leaks,
             'applied_replacements':list(used.values())})
    bp.save(out/'report.json',report)
    text=['# Four-vector physical-degree audit\n',
          'A mixed-chirality free pair is a dimensionless vector polarization. '
          'For four vectors the derivative degree is \\(\\delta=d-r\\), with r the number of mixed free pairs. '
          'Masses are coefficients. These calculations apply a frozen universal catalog; they generate no sector-specific rules.\n',
          '```json\n'+json.dumps(report,indent=2)+'\n```']
    for j,w in enumerate(raises[:3],1):
        text += [f'## Degree-raising replacement {j}\n',
                 f'Input derivative degree: {physical_degree(w["head"])}. Parent record: {w["source"]["parent"]}.\n',
                 '$$\n'+grouped_tex(w['identity'],True)+'=0.\n$$',
                 'The head is\n\n$$\n'+grouped_tex({w['head']:b.ONE})+'\n$$',
                 'Other terms have degrees: '+str(sorted(set(map(physical_degree,w['identity']))))+'.']
    (out/'PHYSICAL_DEGREE.md').write_text('\n\n'.join(text)+'\n',encoding='utf-8')
    print(json.dumps(report),flush=True)


if __name__=='__main__':main()
