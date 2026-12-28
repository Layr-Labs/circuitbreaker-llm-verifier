"""Two phases."""
import json, runpy, sys
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

ROOT = Path('/snapshot/files')
if not ROOT.is_dir():
    ROOT = Path(__file__).resolve().parent
LOCK = 'e741eda0806ebf2202cecbeda1d9e302b6833ed02671d5f394dda9b3fae004b3'
ROWS = ((-84, 37), (37, 264))
PARTS = [[45402019101268976734878663776655, 45335299480393186880304018465166, 189636964686986419724419216, 7137671302574690276377104414, 1365012239382442607932811776, 119155415053548896144133120, 4218751768693183971866426828, 953310391373598901232973948, 19164921165157124949656920], [501557718293066855147196068198026, 1334421457701862720190755156934156, 877548408776275431526906354, 21045367875024599387385885768, 51133302051668096010795584, 356153265894426796352306880, 5966285306017600796460935960, 2416910133470962445981440, 6172384571520412364764462], [224267001572985778910538674659904, 1842801696530655312279491247457024, 1191539231934536715996116544, 8934931725256192095646474240, 272958449669491611514714624, 328081646584719180141511680, 486206890062113007533690432, 373399211325622686713944576, 1117156660024265031617088]]
UNIT = 10**72


def require(test, reason):
    if not test:
        raise ValueError(reason)


def unique(items):
    obj = dict(items)
    require(len(items) == len(obj), 'duplicate key')
    return obj


def replay(phase):
    files = ['bound.json', 'cut_cert.py', 'gain.py', 'graph.md', 'proof.md', 'witness.b85', 'submission.json']
    digests = [sha256((ROOT / name).read_bytes()).digest() for name in files]
    require(sha256(b''.join(digests)).hexdigest() == LOCK, 'file binding')
    s = runpy.run_path(str(ROOT / 'cut_cert.py'))
    law = s['state'](s['TRITS']+b'\n')
    card = json.loads(s['b85decode'](s['CARD']), object_pairs_hook=unique)
    totals, credits = card['sums'], card['pay']
    require(len(credits)==5 and len(totals)==5 and all(type(x) is int and x>0 for x in totals+credits), 'ticket')
    index = ('first', 'second').index(phase)
    result = dict(phase=phase, rows=ROWS[index], witness_sha256=sha256((ROOT/'witness.b85').read_bytes()).hexdigest())
    if index == 0:
        flip = runpy.run_path(str(ROOT / 'gain.py'))['flip']
        sums, bounds = flip(law, s)
        require(sums == totals, 'five sums')
        def loss(row):
            return F((row[3]+row[5])*s['E'],4096*s['kB']*8*144*(s['PI']-2))
        bounds[1]+=bounds.pop()-F(14648437500000000000000000000000000000000000000,27397962504937075574767380777794923179850572629)*loss(PARTS[0])-F(480000000000000000000000000000000000000000000,16754740409124500478928270587684603190653168191)*sum(map(loss,PARTS[1:]))
        for value, paid in zip(bounds, credits, strict=True):
            require(paid < value*UNIT, 'strict credit')
        result.update(sums=list(map(str, sums)), certificates=list(map(str, bounds)))
    else:
        result.update(requires='first', requires_subtotal=[list(map(str,p)) for p in PARTS[:2]])
    mid=ROWS[0][1]
    part=list(s['groups']([ROWS[1]] if index else [(-84,0),(0,mid)],law))
    require(part == (PARTS[2:] if index else PARTS[:2]), 'integral subtotal')
    result['subtotal'] = [list(map(str,p)) for p in part]
    combined = list(map(sum, zip(*PARTS, strict=True)))
    cut = s['finish'](combined)
    y, x, c = (F(cut[key]) for key in ('mu_lo', 'mu_hi', 'C_up'))
    require((y, x, c) == (F(999001272353672432697055971498761,2000000000000000000000000000000000), F(1248754531130921014753114634482839,2500000000000000000000000000000000), F(298872726646295322568090681090521,2500000000000000000000000000000000)), 'integration')
    a, b, f, g, p = [F(k, UNIT) for k in credits]
    result['pay'] = credits
    require(0 < a+3*b+5*(f+g) < F(1,2)-x <= F(1,2)-y < p, 'fair interpolation')
    cap = F(int((c-a-b-f-g)*UNIT)+1, UNIT)
    require(0 < c-a-b-f-g < cap == F(119339342036843986139544224188589641793530597805029702944448601890172145, UNIT), 'cut')
    score = 1 + F(1,2)/cap + F(149774593109729673,3000000000000000000)
    bound = json.loads((ROOT/'bound.json').read_bytes(), object_pairs_hook=unique)
    zero, one = [dict(numerator=str(i),denominator='1') for i in range(2)]
    coeff = dict(numerator=str(score.numerator),denominator=str(score.denominator))
    coords = dict(coefficient=coeff, exponent=one)
    leading = dict(kind='polynomial_log', log_exponent=zero, loglog_exponent=zero, **coords)
    require(bound == dict(version='circuitbreaker-expression-v2',
        convention='uniform-np-full-b2-actual-length-all-lengths-v1',
        family='The fixed total norm-one predicate in proof.md §A.',
        theorem='The fixed family satisfies the eventual full-B2 bound.',
        projection=dict(kind='finite', **coords), guarantee=dict(kind='eventual_lower_bound',
        leading=leading, remainder=dict(kind='explicit', terms=[]))), 'declaration')
    logs = [s['semantic'](i, cap*10**20) for i in range(2)]
    for i, data in enumerate(logs):
        require(data == dict(checks=(8825,274)[i], local_reserve='1/1000000000000000000',
            saving='149774593109729673/1000000000000000000', semantic_increment='49924864369909891/1000000000000000000',
            coefficient=str(score)), 'ledger')
    return dict(**result, cut=cut, cap=str(cap), coefficient=str(score), ledgers=logs, all_passed=True)


if __name__ == '__main__':
    if len(sys.argv) == 1:
        request = json.load(sys.stdin, object_pairs_hook=unique)
        require(type(request) is dict and request.keys() == {'phase'}, 'request')
        phase = request['phase']
    else:
        require(len(sys.argv)==3 and sys.argv[1]=='--phase', 'usage')
        phase = sys.argv[2]
    print(json.dumps(replay(phase), sort_keys=True, separators=(',',':')))
