#!/usr/bin/env python3
"""Complete exact source enumeration with certified zero and colour transport.

Fresh runs evaluate one member of every proved source orbit.  Optional
checkpoints reuse completed exact tensors only after comparing all
available orbit members and all proved-zero entries.  The final artifact
is independent of execution timing and checkpoint availability.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from collections import Counter
from fractions import Fraction
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import sympy as sp

import two_loop_exact_run as RUN
import two_loop_exact_canonical_review as ORBITS
from two_loop_exact_provenance import scientific_source_hashes

HERE = Path(__file__).resolve().parent
E = RUN.E


def audit_bytes(path):
    if not path.exists():
        alternate = path.with_suffix('') if path.suffix == '.gz' else Path(str(path)+'.gz')
        if alternate.exists():
            path = alternate
    content = path.read_bytes()
    return gzip.decompress(content) if path.suffix == '.gz' else content


def write_audit(path,content):
    path.write_bytes(gzip.compress(content,mtime=0) if path.suffix == '.gz' else content)


def tuples(value):
    return tuple(tuples(x) for x in value) if isinstance(value,list) else value


def decode(rows):
    result = {}
    for row in rows:
        group,colour,degree = row['part'],tuples(row['colour']),tuple(row['external_degrees'])
        slot = result.setdefault(group,{}).setdefault(colour,{}).setdefault(degree,{})
        for coefficient in row['coefficients']:
            key = (coefficient['epsilon_order'],tuple(coefficient['scalar_monomial']))
            values = np.empty((4,4),dtype=object)
            for i in range(4):
                for j in range(4):
                    expression = sp.sympify(coefficient['tensor'][i][j],locals={'I':sp.I})
                    assert not expression.atoms(sp.Float)
                    values[i,j] = E.QQ_I.from_sympy(expression)
            slot[key] = values
    return result


def prepared(result):
    output = {}
    for colours in result.values():
        E.merge(output,{'prepared':colours})
    return output


def nonzero_coefficients(result):
    output = {}
    for group,colours in result.items():
        for colour,degrees in colours.items():
            for degree,series in degrees.items():
                for key,value in series.items():
                    if any(bool(entry) for entry in value.flat):
                        output[(group,colour,degree,key)] = value
    return output


def equal_complete(left,right):
    a,b = nonzero_coefficients(left),nonzero_coefficients(right)
    if set(a) != set(b):
        return False
    return all(all(x == y for x,y in zip(a[key].flat,b[key].flat)) for key in a)


def inverse(permutation):
    return tuple(permutation.index(i) for i in range(3))


def read_checkpoints(paths):
    result = {}
    for path in paths:
        raw = path.read_bytes()
        lines = raw.splitlines(keepends=True)
        for line in lines:
            # The original run may still be appending its next record.
            if not line.endswith(b'\n'):
                continue
            record = json.loads(line)
            if record.get('kind') == 'header':
                assert record['incoming_engine_sha256'] == E.SOURCE_HASH
                assert tuples(record['external_momenta']) == RUN.POINT
                assert record.get('scientific_source_hashes') == scientific_source_hashes(), (
                    'checkpoint scientific sources are absent or changed; use a fresh run')
                continue
            assert record['kind'] == 'completed_graph'
            key = tuples(record['key'])
            current = (record['multiplicity'],decode(record['result']))
            if key in result:
                assert result[key][0] == current[0]
                assert equal_complete(prepared(result[key][1]),prepared(current[1]))
            result[key] = current
    return result


def recovered_representatives(groups,zeros,delta,checkpoint):
    recovered = {}
    checks = Counter()
    for key,count,reason in zeros:
        if key in checkpoint:
            assert checkpoint[key][0] == count
            assert not nonzero_coefficients(prepared(checkpoint[key][1])),('proved-zero graph did not vanish',key)
            checks['proved_zero_completed_graphs'] += 1
    for representative,count,members in groups:
        known = [(key,multiplicity,permutation) for key,multiplicity,permutation in members if key in checkpoint]
        if not known:
            continue
        key,multiplicity,permutation = known[0]
        assert checkpoint[key][0] == multiplicity
        value = ORBITS.transport_result(prepared(checkpoint[key][1]),inverse(permutation),
                                        Fraction(count,multiplicity))
        for member,member_count,member_permutation in known:
            assert checkpoint[member][0] == member_count
            target = ORBITS.transport_result(value,member_permutation,Fraction(member_count,count))
            if not equal_complete(target,prepared(checkpoint[member][1])):
                raise AssertionError(('source colour transport failed on a complete prepared tensor',
                                      representative,member,member_permutation))
            checks['completed_source_orbit_member_comparisons'] += 1
        recovered[representative] = value
    for key,count in delta:
        if key in checkpoint:
            assert checkpoint[key][0] == count
            recovered[key] = prepared(checkpoint[key][1])
            checks['completed_Delta0_representatives'] += 1
    return recovered,dict(checks)


def all_graphs(workers,checkpoint_paths,output_checkpoint,validate_only=False):
    data = E.original_data()
    tasks,census = RUN.canonical_graphs(data)
    groups,zeros,delta = ORBITS.source_orbit_groups(data,tasks)
    assert len(tasks) == 7362 and len(groups) == 269 and len(delta) == 72
    assert sum(count for key,count in tasks) == 26544
    loaded = read_checkpoints(checkpoint_paths)
    recovered,checks = recovered_representatives(groups,zeros,delta,loaded)
    representatives = [(key,count) for key,count,members in groups]+delta
    pending = [(key,count) for key,count in representatives if key not in recovered]
    print(json.dumps({'complete_canonical_graphs':len(tasks),'proved_zero_graphs':len(zeros),
                      'source_orbits':len(groups),'Delta0_representatives':len(delta),
                      'reused_representatives':len(recovered),'remaining_representatives':len(pending),
                      'checkpoint_checks':checks},sort_keys=True),flush=True)
    if validate_only:
        return None
    stream = output_checkpoint.open('w') if output_checkpoint else None
    if stream:
        stream.write(json.dumps({'kind':'header','external_momenta':RUN.POINT,
             'incoming_engine_sha256':E.SOURCE_HASH,'total_canonical_graphs':len(tasks),
             'scientific_source_hashes':scientific_source_hashes()})+'\n')
        # Preserve every recovered representative before doing new work.
        for key,count in representatives:
            if key in recovered:
                stream.write(json.dumps({'kind':'completed_graph','key':key,'multiplicity':count,
                                          'statistics':{},'result':E.encode(recovered[key])},sort_keys=True)+'\n')
        stream.flush()
    with Pool(workers,initializer=RUN.initialize) as pool:
        for done,(key,count,result,statistics) in enumerate(pool.imap_unordered(RUN.work_graph,pending,chunksize=1),1):
            recovered[key] = prepared(result)
            if stream:
                stream.write(json.dumps({'kind':'completed_graph','key':key,'multiplicity':count,
                                          'statistics':statistics,'result':E.encode(result)},sort_keys=True)+'\n')
                stream.flush()
            if done%5 == 0 or done == len(pending):
                print(f'Completed {done}/{len(pending)} remaining exact representatives',flush=True)
    if stream:
        stream.close()
    results = {'E':{},'Delta0':{}}
    for representative,count,members in groups:
        for key,member_count,permutation in members:
            value = ORBITS.transport_result(recovered[representative],permutation,
                                            Fraction(member_count,count))
            E.merge(results['E'],value)
    for key,count in delta:
        E.merge(results['Delta0'],recovered[key])
    zero_lookup = {key:reason for key,count,reason in zeros}
    group_lookup = {key:(representative,permutation) for representative,count,members in groups
                    for key,member_count,permutation in members}
    audit = []
    for key,count in tasks:
        part,multiset,source_index,term_indices,lines,assignment = key
        row = {'family':part,'action_multiset':multiset,'source_term':source_index,
               'action_terms':term_indices,'lines':lines,'external_assignment':assignment,
               'original_contraction_multiplicity':count}
        if key in zero_lookup:
            row['exact_zero_reason'] = zero_lookup[key]
        elif key in group_lookup:
            representative,permutation = group_lookup[key]
            row['source_orbit_representative'] = representative
            row['free_source_colour_permutation'] = permutation
        else:
            row['direct_Delta0_representative'] = True
        audit.append(row)
    # Drop identically zero scalar coefficients only after keeping the
    # original tensor shape and declaring all absent coefficients zero.
    cleaned = {}
    for family,result in results.items():
        cleaned[family] = {}
        for (group,colour,degree,key),value in sorted(nonzero_coefficients(result).items(),key=lambda x:str(x[0])):
            cleaned[family].setdefault(group,{}).setdefault(colour,{}).setdefault(degree,{})[key] = value
    return {'scope':'complete original E_fff and Delta_0*fff graph preparation with prescribed proper forests',
            'complete':True,'external_momenta':[list(p) for p in RUN.POINT],
            'all_original_external_tensor_entries':16,'all_unlisted_coefficients':'zero',
            'loop_factor':'1/(16*pi**2)**2','coupling':'g**3',
            'original_engine_sha256':E.SOURCE_HASH,
            'exact_engine_sha256':hashlib.sha256(Path(E.__file__).read_bytes()).hexdigest(),
            'source_orbit_certificate':'two_loop_exact_canonical_review.json',
            'original_wick_contraction_census':census,'complete_canonical_graph_count':len(tasks),
            'source_orbit_count':len(groups),'exact_zero_census':dict(sorted(Counter(zero_lookup.values()).items())),
            'canonicalization':'identical even action vertices, full-Majorana gg slots, and explicit free-source-colour transport',
            'jobs':audit,'families':{family:E.encode(result) for family,result in cleaned.items()},
            'finite_action_and_source_normalization':'separate from this diagrammatic preparation'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--reuse',type=Path,action='append',default=[])
    parser.add_argument('--checkpoint',type=Path)
    parser.add_argument('--validate-only',action='store_true')
    parser.add_argument('--output',type=Path,default=HERE/'two_loop_exact_all.json.gz')
    parser.add_argument('--check',action='store_true')
    args = parser.parse_args()
    result = all_graphs(args.workers,args.reuse,args.checkpoint,args.validate_only)
    if result is not None:
        encoded = json.dumps(result,indent=2,sort_keys=True)+'\n'
        if args.check:
            assert audit_bytes(args.output).decode() == encoded,'complete exact graph output changed'
        else:
            write_audit(args.output,encoded.encode())
        print('Complete original tensor graph preparation saved',flush=True)
