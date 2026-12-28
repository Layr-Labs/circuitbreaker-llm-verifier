"""Two deterministic experiments. Both phases are necessary."""
import json, runpy, sys
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

ROOT = Path('/snapshot/files')
if not ROOT.is_dir():
    ROOT = Path(__file__).resolve().parent
LOCK = '6df53257bf1b0d713d55c4561164196b36ee895c6d2c43755876f3890f6bc768'
ROWS = ((-84, 24), (24, 264))
PARTS = [[45397866643750237967221513855557, 45330978508719170593645200916570, 222049173213714129418356516, 7118224835026493953078045526, 1392801694043856187098660540, 145002877488402679526320080, 4207238265961765782440636634, 968073235808450900815859106, 19063171042069607683439152], [320708765022147528728882350956678, 717816416422410238149860045561066, 922451537626368469047394020, 20262800229554159360258047216, 117591340859227679299132160, 278614321306043956671199680, 5887251990715505732379026340, 5981999242255598213912576, 6236250905211223541996128], [405122039777758568124174845924480, 2459319965763026362123812403403904, 2233161473998447636044046336, 11357048828176943554197087232, 306660337668504899929797376, 496086612793778495367290880, 946560479821420685079367936, 422586986417292452015829504, 3050814376276526489212032]]
UNIT = 10**15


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
        bounds[1]+=bounds.pop()-3*loss(PARTS[0])/5-3*sum(map(loss,PARTS[1:]))/98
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
    require((y, x, c) == (F('499486343196957/1000000000000000'), F('99897481227521/200000000000000'), F('11954820692783/100000000000000')), 'integration')
    a, b, f, g, p = [F(k, UNIT) for k in credits]
    result['pay'] = credits
    require(0 < a+3*b+5*(f+g) < F(1,2)-x <= F(1,2)-y < p, 'fair interpolation')
    cap = F(int((c-a-b-f-g)*UNIT)+1, UNIT)
    require(0 < c-a-b-f-g < cap == F(119335008495941, UNIT), 'cut')
    score = 1 + F(1,2)/cap + F(1497742839,30000000000)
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
        require(data == dict(checks=(8825,274)[i], local_reserve='1/10000000000',
            saving='1497742839/10000000000', semantic_increment='499247613/10000000000',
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
