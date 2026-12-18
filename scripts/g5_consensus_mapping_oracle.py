"""Independent tiny exhaustive fitting oracle; never used by production.

Enumerate reference intervals and all edit paths directly, without a DP score
matrix or production traceback. Intended for <=6-base reference fixtures only.
"""
from __future__ import annotations


def exhaustive_fitting(reference, query, topology, parameters):
    if len(reference) > 6 or len(query) > 5:
        raise ValueError('Exhaustive oracle is deliberately limited to tiny inputs')
    complement = dict(zip('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN'))
    reverse = ''.join(complement[c] for c in query[::-1])
    found = {}
    L = len(reference)
    for strand, oriented in ((1, query), (-1, reverse)):
        for start in range(L):
            max_span = L if topology == 'circular' else L-start
            for span in range(1, max_span+1):
                target = ''.join(reference[(start+i)%L] for i in range(span))

                def walk(i, j, ops, score, matched, mismatched, unknown):
                    if i == len(oriented) and j == len(target):
                        if not ops or ops[-1] == 'D':
                            return
                        pairs = matched+mismatched+unknown
                        if matched+mismatched < parameters['min_aligned_bases'] or matched/max(1,pairs)+1e-9 < parameters['min_identity']:
                            return
                        found[(start, span, strand, ops)] = score
                        return
                    if i < len(oriented) and j < len(target):
                        a,b = target[j],oriented[i]
                        op = 'U' if a not in 'ACGT' or b not in 'ACGT' else '=' if a == b else 'X'
                        cost = parameters['ambiguous'] if op == 'U' else parameters['match'] if op == '=' else parameters['mismatch']
                        walk(i+1,j+1,ops+op,score+cost,matched+(op=='='),mismatched+(op=='X'),unknown+(op=='U'))
                    if i < len(oriented):
                        cost = parameters['gap_extend'] if ops.endswith('I') else parameters['gap_open']
                        walk(i+1,j,ops+'I',score+cost,matched,mismatched,unknown)
                    # Free reference flanks are omitted, rather than represented
                    # as artificial leading or trailing deletion events.
                    if i > 0 and i < len(oriented) and j < len(target):
                        cost = parameters['gap_extend'] if ops.endswith('D') else parameters['gap_open']
                        walk(i,j+1,ops+'D',score+cost,matched,mismatched,unknown)
                walk(0,0,'',0.0,0,0,0)
    if not found:
        return {}
    threshold = max(found.values())-parameters['near_score_delta']
    return {k:v for k,v in found.items() if v+1e-9 >= threshold}
