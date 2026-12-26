"""Two deterministic experiments. Both phases are necessary."""
import json, runpy, sys
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

ROOT = Path('/snapshot/files')
if not ROOT.is_dir():
    ROOT = Path(__file__).resolve().parent
LOCK = '1178a38b6f36d3a4cdf36af9402e64141536a756a0a4af4016b7dc9b985d609e'
ROWS = ((-84, 0), (0, 264))
PARTS = [[45429416786395475472439986995525, 45362531244034005056187318924550, 230342725789142286919585115, 7144166571042830450498399118, 1396019020322763749763187176, 148089052304936543022805440, 4224091149492980892278978830, 963586800683655585615307258, 17666615967542383682631405], [725800442852529795824600776562754, 3177776429898232939336836859398746, 2594386724010061658574244196, 30983463617184602325179438512, 500297267424487032243883136, 503488673907671471781781440, 6878929015403299952851795120, 392155212546567640467938560, 9304301404553370807592820]]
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
    require(len(credits)==4 and len(totals)==3 and all(type(x) is int and x>0 for x in totals+credits), 'ticket')
    index = ('first', 'second').index(phase)
    result = dict(phase=phase, rows=ROWS[index], witness_sha256=sha256((ROOT/'witness.b85').read_bytes()).hexdigest())
    if index == 0:
        flip = runpy.run_path(str(ROOT / 'gain.py'))['flip']
        sums, bounds = flip(law, s)
        require(sums == totals, 'three packed sums')
        for value, paid in zip(bounds, credits, strict=True):
            require(paid < value*UNIT, 'strict credit')
        result.update(sums=list(map(str, sums)), certificates=list(map(str, bounds)))
    else:
        result.update(requires='first', requires_subtotal=list(map(str, PARTS[0])))
    part, = s['groups']([ROWS[index]], law)
    require(part == PARTS[index], 'integral subtotal')
    result['subtotal'] = list(map(str, part))
    combined = list(map(sum, zip(*PARTS, strict=True)))
    cut = s['finish'](combined)
    y, x, c = (F(cut[key]) for key in ('mu_lo', 'mu_hi', 'C_up'))
    require((y, x, c) == (F(3903050999173,7812500000000), F(249795709632919,500000000000000), F(956385203053693,8*UNIT)), 'integration')
    a, b, f, p = [F(k, UNIT) for k in credits]
    result['pay'] = credits
    require(0 < a+3*b+5*f < F(1,2)-x <= F(1,2)-y < p, 'fair interpolation')
    cap = F(int((c-a-b-f)*UNIT)+1, UNIT)
    require(0 < c-a-b-f < cap == F(119359894138261, UNIT), 'cut')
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
