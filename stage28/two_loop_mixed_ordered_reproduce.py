#!/usr/bin/env python3
"""Fresh exact mixed replay with a memory-conscious tensor attachment order.

No checkpoint from the reference evaluation is imported. The complete
raw result is byte-compared with the reference result. Optional new
checkpoints record this wrapper and attachment-order source explicitly.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import two_loop_mixed_all as ALL
import two_loop_mixed_contraction_order as ORDER
import two_loop_mixed_one_loop as ONE

HERE=Path(__file__).resolve().parent
REFERENCE_HASHES=ALL.scientific_source_hashes


def scientific_source_hashes():
    result=REFERENCE_HASHES()
    for name in ('two_loop_mixed_contraction_order.py','two_loop_mixed_ordered_reproduce.py'):
        result['stage28/'+name]=hashlib.sha256((HERE/name).read_bytes()).hexdigest()
    return result


def initialize():
    ALL._DATA={dot:ALL.RUN.original_data(dot) for dot in (0,1)}
    ALL._ENGINE=ORDER.OrderedExactTwoLoop(ALL.RUN.POINT,external_degree=3)


def one_loop_gate():
    ONE.AuditedOneLoop.numerator=ORDER.OrderedExactTwoLoop.numerator
    ONE.AuditedOneLoop.attachment_order=staticmethod(ORDER.OrderedExactTwoLoop.attachment_order)
    result=ONE.certificate()
    encoded=json.dumps(result,indent=2)+'\n'
    reference=(HERE/'two_loop_mixed_one_loop.json').read_text()
    assert encoded==reference,'changed complete one-loop tensor certificate'
    return {'all_checks_pass':True,'check_count':result['check_count'],
            'complete_one_loop_certificate_sha256':hashlib.sha256(encoded.encode()).hexdigest(),
            'reference_engine_sha256':result['engine_sha256'],
            'attachment_order_source_sha256':hashlib.sha256(Path(ORDER.__file__).read_bytes()).hexdigest()}


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--checkpoint',type=Path)
    parser.add_argument('--output',type=Path,default=HERE/'two_loop_mixed_all.json.gz')
    parser.add_argument('--check',action='store_true')
    parser.add_argument('--one-loop-only',action='store_true')
    args=parser.parse_args()
    gate=one_loop_gate()
    path=HERE/'two_loop_mixed_contraction_order.json'
    gate_text=json.dumps(gate,indent=2,sort_keys=True)+'\n'
    if args.check:
        assert path.read_text()==gate_text
    else:
        path.write_text(gate_text)
    print(json.dumps(gate,sort_keys=True),flush=True)
    if not args.one_loop_only:
        ALL.initialize=initialize
        ALL.scientific_source_hashes=scientific_source_hashes
        result=ALL.all_graphs(args.workers,checkpoint=args.checkpoint)
        encoded=(json.dumps(result,indent=2,sort_keys=True)+'\n').encode()
        if args.check:
            assert ALL.SERIAL.audit_bytes(args.output)==encoded
            print('Complete fresh ordered contraction replay is byte-identical',flush=True)
        else:
            ALL.SERIAL.write_audit(args.output,encoded)
            print(f'Wrote complete fresh ordered contraction result to {args.output}',flush=True)
