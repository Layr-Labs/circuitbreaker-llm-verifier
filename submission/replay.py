"""Two deterministic experiments. Both phases are necessary."""
import json, runpy, sys
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

ROOT = Path('/snapshot/files')
if not ROOT.is_dir():
    ROOT = Path(__file__).resolve().parent
LOCK = '2a2b05848dd04a353e7e4098b998b9e6a7d5e45fa203077fa94c0b02aca07f39'
ROWS = ((-84, 37), (37, 264))
PARTS = [[45402199969707376833372831065999, 45335299574427058064577157167294, 246697234629147408441458944, 7145815266669761597365516574, 1376119279018597338740066672, 122449039069048538616869760, 4223306607928434172094325820, 964123006078245554945702076, 19783998636475926322363976], [501558997506077278188111818143826, 1334421456384333922234760204309532, 2254784901141354167290790050, 23008258803920919542761389896, 516359922522247825479210496, 469795966997944908963169440, 6497922426493438625962184380, 5160313041121445597101056, 6466902481485299903035914], [224268101701237927272736526280704, 1842801696541778460812116894000000, 2144761813268938813307518976, 9779095392524850634184066560, 298987000290544212519532288, 338646901451208750248970240, 716396906493388088741619968, 412202639951397016542311936, 1128814632297534102901888]]
UNIT = 10**18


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
        bounds[1]+=bounds.pop()-F(15,28)*loss(PARTS[0])-F(12,419)*sum(map(loss,PARTS[1:]))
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
    require((y, x, c) == (F(499500265920139571,1000000000000000000), F(49950218233322647,100000000000000000), F(95639989776351687,800000000000000000)), 'integration')
    a, b, f, g, p = [F(k, UNIT) for k in credits]
    result['pay'] = credits
    require(0 < a+3*b+5*(f+g) < F(1,2)-x <= F(1,2)-y < p, 'fair interpolation')
    cap = F(int((c-a-b-f-g)*UNIT)+1, UNIT)
    require(0 < c-a-b-f-g < cap == F(119340304038227496, UNIT), 'cut')
    score = 1 + F(1,2)/cap + F(149774593091,3000000000000)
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
        require(data == dict(checks=(8825,274)[i], local_reserve='1/1000000000000',
            saving='149774593091/1000000000000', semantic_increment='149774593091/3000000000000',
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
