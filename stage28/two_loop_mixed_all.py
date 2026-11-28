#!/usr/bin/env python3
"""Complete exact leading ff barlambda graph preparation, both source dots.

Every original Majorana output entry, external bidegree, literal colour,
Laurent coefficient and scalar logarithm is retained.  Source-factor
transport and terminal hat contraction have separate exact certificates.
Physical source/partner matching is an additional independent obligation.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
import hashlib
import json
from multiprocessing import Pool
from pathlib import Path
import time

import two_loop_mixed_run as RUN
import two_loop_mixed_canonical as ORBITS
import two_loop_mixed_hat_certificate as HAT
import two_loop_exact_orbits as SERIAL
from two_loop_exact_provenance import scientific_source_hashes as original_hashes

HERE = Path(__file__).resolve().parent
ENGINE = RUN.ENGINE


def scientific_source_hashes():
    result = original_hashes()
    for name in ('two_loop_mixed_run.py','two_loop_mixed_canonical.py',
                 'two_loop_mixed_hat_certificate.py','two_loop_mixed_all.py'):
        result['stage28/'+name] = hashlib.sha256((HERE/name).read_bytes()).hexdigest()
    return result


def initialize():
    global _DATA,_ENGINE
    _DATA = {dot:RUN.original_data(dot) for dot in (0,1)}
    _ENGINE = ENGINE.ExactTwoLoop(RUN.POINT,external_degree=3)


def work(item):
    dotted,key,count = item
    before = time.monotonic()
    result = RUN.evaluate_key(_ENGINE,_DATA[dotted],key,count)
    return dotted,key,count,result,{'seconds':time.monotonic()-before}


def load_checkpoint(path):
    records = {}
    if path is None:
        return records
    header = None
    for line in path.read_bytes().splitlines(keepends=True):
        if not line.endswith(b'\n'):
            continue
        value = json.loads(line)
        if value['kind'] == 'header':
            assert header is None
            header = value
            assert SERIAL.tuples(header['external_momenta']) == RUN.POINT
            assert header['scientific_source_hashes'] == scientific_source_hashes()
            assert header['source_dotted_indices'] == [0,1]
        else:
            assert header is not None and value['kind'] == 'completed_graph'
            key = value['source_dotted_index'],SERIAL.tuples(value['key'])
            result = SERIAL.prepared(SERIAL.decode(value['result']))
            if key in records:
                assert records[key][0] == value['multiplicity']
                assert SERIAL.equal_complete(records[key][1],result)
            records[key] = value['multiplicity'],result
    assert header is not None
    return records


def all_graphs(workers,reuse=None,checkpoint=None,benchmark=None):
    # This endpoint has two open fermion chains.  The frozen engine's
    # terminal scalar hat evaluator is justified here only by the exact
    # leading-order rank certificate, not by a general trace prescription.
    # Recompute that bounded census before evaluating any graph, so a
    # changed source/action cannot silently inherit the old scope.
    hat_certificate = HAT.certificate()
    assert hat_certificate['all_checks'] and hat_certificate['number_checks'] == 15027
    assert (HERE/'two_loop_mixed_hat_certificate.json').read_text() == (
        json.dumps(hat_certificate,indent=2,sort_keys=True)+'\n')
    assert RUN.EXTERNALS == [('L',0,'C'),('L',1,'D')]
    assert RUN.POINT == ((1,0,0,0),(1,0,2,0))
    print('Validated full cross-chain hat identities for this leading mixed channel',flush=True)
    cases = {}
    requested = []
    for dotted in (0,1):
        data = RUN.original_data(dotted)
        tasks,census,jobs = RUN.canonical_graphs(data)
        groups,zeros = ORBITS.source_orbit_groups(data,tasks)
        assert len(tasks) == 1616 and len(groups) == 436 and len(zeros) == 744
        assert sum(census.values()) == 9768
        cases[dotted] = tasks,census,jobs,groups,zeros
        requested.extend((dotted,key,count) for key,count,members in groups)
    loaded = load_checkpoint(reuse)
    expected = {(dot,key):count for dot,key,count in requested}
    assert all(key in expected and expected[key] == count for key,(count,result) in loaded.items())
    pending = [item for item in requested if (item[0],item[1]) not in loaded]
    if benchmark is not None:
        pending = pending[:benchmark]
    print(json.dumps({'source_dotted_indices':[0,1],'original_Wick_contractions':19536,
          'canonical_representatives':3232,'source_orbits':872,'proved_zero_representatives':1488,
          'reused_orbits':len(loaded),'pending_evaluations':len(pending),
          'benchmark_only':benchmark is not None},sort_keys=True),flush=True)
    stream = checkpoint.open('w') if checkpoint is not None else None
    if stream:
        stream.write(json.dumps({'kind':'header','external_momenta':RUN.POINT,
            'source_dotted_indices':[0,1],'scientific_source_hashes':scientific_source_hashes()},
            sort_keys=True)+'\n')
        for (dotted,key),(count,result) in sorted(loaded.items()):
            stream.write(json.dumps({'kind':'completed_graph','source_dotted_index':dotted,
                'key':key,'multiplicity':count,'result':ENGINE.encode(result)},sort_keys=True)+'\n')
        stream.flush()
    start = time.monotonic()
    timings = []
    with Pool(workers,initializer=initialize) as pool:
        for done,(dotted,key,count,result,statistics) in enumerate(pool.imap_unordered(work,pending,chunksize=1),1):
            loaded[dotted,key] = count,SERIAL.prepared(result)
            timings.append(statistics['seconds'])
            if stream:
                stream.write(json.dumps({'kind':'completed_graph','source_dotted_index':dotted,
                    'key':key,'multiplicity':count,'result':ENGINE.encode(result),
                    'statistics':statistics},sort_keys=True)+'\n')
                stream.flush()
            if done%10 == 0 or done == len(pending):
                print(json.dumps({'completed':done,'pending_total':len(pending),
                    'elapsed_seconds':round(time.monotonic()-start,2),
                    'mean_graph_seconds':round(sum(timings)/len(timings),2)},sort_keys=True),flush=True)
    if stream:
        stream.close()
    if benchmark is not None:
        return {'benchmark_only':True,'evaluated':len(pending),
                'wall_seconds':time.monotonic()-start,'graph_seconds':timings}
    assert len(loaded) == len(requested)
    result_cases = {}
    for dotted,(tasks,census,jobs,groups,zeros) in cases.items():
        sums = {'E':{},'Delta0':{}}
        for representative,count,members in groups:
            assert loaded[dotted,representative][0] == count
            result = loaded[dotted,representative][1]
            for key,member_count,permutation in members:
                value = ORBITS.transport_result(result,permutation,Fraction(member_count,count))
                ENGINE.merge(sums[key[0]],value)
        zeros_by_key = {key:reason for key,count,reason in zeros}
        orbit_by_key = {key:(representative,permutation)
                       for representative,count,members in groups
                       for key,member_count,permutation in members}
        audit = []
        for key,count in tasks:
            family,multiset,source_index,indices,lines,assignment = key
            row = {'family':family,'action_multiset':multiset,'source_term':source_index,
                   'action_terms':indices,'lines':lines,'external_assignment':assignment,
                   'original_contraction_multiplicity':count}
            if key in zeros_by_key:
                row['exact_zero_reason'] = zeros_by_key[key]
            else:
                representative,permutation = orbit_by_key[key]
                row['source_orbit_representative'] = representative
                row['free_f_colour_permutation'] = permutation
            audit.append(row)
        cleaned = {}
        for family,result in sums.items():
            cleaned[family] = {}
            for (group,colour,degree,key),tensor in sorted(SERIAL.nonzero_coefficients(result).items(),key=lambda x:str(x[0])):
                cleaned[family].setdefault(group,{}).setdefault(colour,{}).setdefault(degree,{})[key] = tensor
        result_cases[str(dotted)] = {
            'original_Wick_contraction_census':census,'vertex_term_job_census':jobs,
            'canonical_graph_count':len(tasks),'source_orbit_count':len(groups),
            'exact_zero_census':dict(sorted(Counter(zeros_by_key.values()).items())),
            'jobs':audit,'families':{family:ENGINE.encode(result) for family,result in cleaned.items()}}
    return {
        'scope':'complete exact leading E_ffbarlambda and source-first minus Delta0*ffbarlambda graph preparation; source/partner matching is separate',
        'complete':True,'source':'f^A f^B barlambda_dot_a^E',
        'original_external_fields':['Lambda^C(p)','Lambda^D(v)'],
        'external_momenta':RUN.POINT,'original_tensor_shape_per_bidegree':[2,4,4],
        'all_original_external_entries':32,'physical_momentum_degree':3,
        'all_unlisted_coefficients':'zero','loop_factor':'1/(16*pi**2)**2','coupling':'g**3',
        'source_first_Delta0_sign':-1,
        'incoming_engine_sha256':ENGINE.SOURCE_HASH,
        'exact_engine_sha256':hashlib.sha256(Path(ENGINE.__file__).read_bytes()).hexdigest(),
        'source_orbit_certificate':'two_loop_mixed_canonical.json',
        'terminal_hat_certificate':'two_loop_mixed_hat_certificate.json',
        'terminal_hat_justification':'full cross-chain rank-three sector vanishes as an original rational integrand before Taylor and forest operations; rank-one/two constant-state bilinears vanish by transpose',
        'cases':result_cases}


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--reuse',type=Path)
    parser.add_argument('--checkpoint',type=Path)
    parser.add_argument('--benchmark',type=int)
    parser.add_argument('--output',type=Path,default=HERE/'two_loop_mixed_all.json.gz')
    parser.add_argument('--check',action='store_true')
    args = parser.parse_args()
    result = all_graphs(args.workers,args.reuse,args.checkpoint,args.benchmark)
    if args.benchmark is not None:
        print(json.dumps(result,sort_keys=True))
    else:
        encoded = (json.dumps(result,indent=2,sort_keys=True)+'\n').encode()
        if args.check:
            assert SERIAL.audit_bytes(args.output) == encoded
            print('Complete exact mixed source graph preparation reproduced byte for byte',flush=True)
        else:
            SERIAL.write_audit(args.output,encoded)
            print(f'Wrote complete exact mixed source graph preparation to {args.output}',flush=True)
