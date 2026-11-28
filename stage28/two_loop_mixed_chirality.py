#!/usr/bin/env python3
"""Global external-spinor block theorem, after complete hatted contraction."""
from __future__ import annotations
import argparse
from collections import Counter,defaultdict
import hashlib
import itertools
import json
from pathlib import Path
import two_loop_mixed_run as RUN
import two_loop_mixed_canonical as LOCAL
import two_loop_mixed_hat_certificate as HAT
HERE = Path(__file__).resolve().parent


def paths(terms,lines,assignment,hatted):
    edges=[]; graph=defaultdict(list); endpoints={}
    def add(a,b,kind,length):
        i=len(edges); edges.append((a,b,kind,length))
        graph[a].append(i); graph[b].append(i)
    for vertex,term in enumerate(terms):
        for bi,(a,b,word) in enumerate(term.bilinears):
            left=('c',vertex,bi,0) if a=='c' else ('s',vertex,a)
            right=('c',vertex,bi,1) if b=='c' else ('s',vertex,b)
            if a=='c': endpoints[left]='constant'
            if b=='c': endpoints[right]='constant'
            add(left,right,'constant' if a=='c' or b=='c' else 'vertex',len(word))
    for line,(a,b) in enumerate(lines):
        if terms[a[0]].slots[a[1]].f=='L':
            add(('s',*a),('s',*b),'propagator',int(line in hatted))
    for (vertex,slot),external in assignment:
        if terms[vertex].slots[slot].f=='L': endpoints['s',vertex,slot]='external'
    used=set(); result=[]
    def traverse(start,closed):
        current=start; counts=Counter(); length=0; initial=[]
        while True:
            options=[i for i in graph[current] if i not in used]
            if not options: break
            edge=options[0]; used.add(edge)
            a,b,kind,size=edges[edge]; current=b if a==current else a
            counts[kind]+=1; length+=size
            if kind=='constant': initial.append(size)
            if (closed and current==start) or (not closed and current in endpoints): break
        return {'endpoint_types':() if closed else (endpoints[start],endpoints[current]),
                'closed':closed,'counts':dict(counts),'word_length':length,
                'constant_word_lengths':initial}
    for endpoint in sorted(endpoints,key=str):
        if any(i not in used for i in graph[endpoint]): result.append(traverse(endpoint,False))
    for node in sorted(graph,key=str):
        if any(i not in used for i in graph[node]): result.append(traverse(node,True))
    assert len(used)==len(edges)
    return result


def certificate():
    local=LOCAL.review(); hatted=HAT.certificate()
    assert local['all_checks'] and hatted['all_checks']
    for name,result in [('two_loop_mixed_canonical',local),('two_loop_mixed_hat_certificate',hatted)]:
        assert (HERE/(name+'.json')).read_text()==json.dumps(result,indent=2,sort_keys=True)+'\n'
    checks={}; reports={}
    def check(name,value):
        checks[name]=bool(value); assert value,name
    check('full_original_local_matrix_identities_recomputed',local['number_checks']==6721)
    check('full_non_scalar_terminal_hat_sector_recomputed',hatted['number_checks']==15027)
    for dotted in (0,1):
        data=RUN.original_data(dotted); tasks,_,_=RUN.canonical_graphs(data); counts=Counter()
        for graph,(key,multiplicity) in enumerate(tasks):
            if RUN.zero_reason(data,key): continue
            terms=RUN.terms_for_key(data,key); lines,assignment=key[-2:]
            momenta,loops=RUN.ENGINE.OLD.route(terms,list(lines),dict(assignment),2)
            momenta,classes,kind=RUN.ENGINE.OLD.theta_basis(list(lines),momenta,2,loops)
            possible=[i for i,(a,b) in enumerate(lines)
                      if terms[a[0]].slots[a[1]].f=='L' and any(momenta[a][:2])]
            for bits in itertools.product((0,1),repeat=len(possible)):
                branches=paths(terms,lines,assignment,{i for i,bit in zip(possible,bits) if bit})
                counts['all_original_propagator_branches']+=1
                # The full-rank certificate, not a general trace rule,
                # has already eliminated every additional invariant.
                if any(path['word_length']%2 for path in branches):
                    counts['terminal_metric_part_zero_by_word_parity']+=1
                    continue
                label=f'dot{dotted}_graph{graph}_branch'+''.join(map(str,bits))
                opened=[path for path in branches if not path['closed']]
                check(label+'_two_open_paths',len(opened)==2)
                paired=False
                for number,path in enumerate(opened):
                    constants=path['endpoint_types'].count('constant')
                    external=path['endpoint_types'].count('external')
                    propagators=path['counts'].get('propagator',0)
                    vertices=path['counts'].get('vertex',0)
                    check(label+f'_path{number}_alternating_edge_count',
                          2*(propagators-vertices)==constants-external)
                    if constants==1:
                        initial=path['constant_word_lengths'][0]
                        additional=path['word_length']-initial
                        chirality=-((-1)**initial)*((-1)**(propagators+vertices+additional))
                        check(label+f'_path{number}_original_external_chirality_minus_one',chirality==-1)
                    elif constants==2:
                        first,second=path['constant_word_lengths']
                        additional=path['word_length']-first-second
                        actual=(-1)**(first+second)
                        required=(-1)**(propagators+vertices+additional)
                        check(label+f'_path{number}_constant_pair_identically_zero',actual!=required)
                        paired=True
                if paired:
                    check(label+'_remaining_external_pair_multiplied_by_zero',
                          sorted(path['endpoint_types'].count('constant') for path in opened)==[0,2])
                    counts['metric_branch_zero_by_constant_endpoint_chirality']+=1
                else:
                    check(label+'_both_original_external_fields_barred',
                          all(path['endpoint_types'].count('constant')==1 for path in opened))
                    counts['metric_branch_has_two_barred_outputs']+=1
        reports[str(dotted)]=dict(counts)
    return {
        'scope':'all physical momenta and all original prepared leading-g^3 ffbarlambda -> Lambda Lambda graphs, both source dotted indices',
        'theorem':'every undotted-undotted and mixed-chirality original output coefficient is identically zero before numerical momentum recovery',
        'basis_consequence':'all twelve allowed undotted selected-weight covariants have zero graph coefficient; the eight barred covariants are recovered from the unrestricted fixture',
        'no_R_Ward_identity':True,'no_external_state_equation':True,
        'not_extended_to_uncomputed_finite_bulk_or_source_matching_terms':True,
        'all_checks_pass':True,'check_count':len(checks),'checks':checks,'cases':reports,
        'dependencies':{name:hashlib.sha256((HERE/name).read_bytes()).hexdigest()
                        for name in ('two_loop_mixed_canonical.py','two_loop_mixed_hat_certificate.py',
                                     'two_loop_exact_engine.py')},
        'local_tensor_checks':local['number_checks'],'full_hat_rank_checks':hatted['number_checks']}


if __name__=='__main__':
    parser=argparse.ArgumentParser(); parser.add_argument('--check',action='store_true'); args=parser.parse_args()
    result=certificate(); text=json.dumps(result,indent=2,sort_keys=True)+'\n'
    path=HERE/'two_loop_mixed_chirality.json'
    if args.check: assert path.read_text()==text
    else: path.write_text(text)
    print(json.dumps({'all_checks_pass':True,'check_count':result['check_count'],
                     'cases':result['cases']},sort_keys=True))
