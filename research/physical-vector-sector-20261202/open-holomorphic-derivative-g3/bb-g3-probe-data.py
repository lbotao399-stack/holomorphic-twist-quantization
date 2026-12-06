#!/usr/bin/env python3
"""Shared off-shell inputs for the ordinary and marked contracted bb probes."""
import numpy as np
MOMENTUM=(((1,0,2,0),(0,1,0,1),(1,-1,1,0)),
          ((1,2,0,1),(-1,1,2,0),(0,1,-1,2)))
VECTORS=((1,0,0,1),(0,1,1,-1))

def probe(sample,spin):
    return np.array(MOMENTUM[sample]),tuple(map(np.array,VECTORS)),np.eye(4,dtype=int)[2+spin]

def suffix(sample,spin):
    return "s0" if sample==0 and spin==0 else f"s{sample}-spin{spin}"
