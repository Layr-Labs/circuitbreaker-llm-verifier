"""Supplementary exact finite checks; no finite run proves the asymptotic theorem."""
import importlib.util
import itertools
import json
from pathlib import Path
import sys


def load_family():
    path = Path('/snapshot/files/family.py')
    if not path.exists():
        path = Path(__file__).with_name('family.py')
    spec = importlib.util.spec_from_file_location('candidate_family', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def table_value(table, x, y):
    return (table >> (2 * x + y)) & 1


def run():
    f = load_family()
    results = {}

    # elimination.md Case 2 uses: every binary Boolean table agrees on at
    # least two of the three points of pr=0, and any two agreeing points lie
    # on one of the lines p=0, r=0, p+r=1 used by the PF restriction.
    zero_set = [(0, 0), (0, 1), (1, 0)]
    lines = [lambda p, r: p == 0, lambda p, r: r == 0, lambda p, r: p ^ r == 1]
    line_cases = 0
    for table in range(16):
        found = False
        for p, q in itertools.combinations(zero_set, 2):
            if table_value(table, *p) != table_value(table, *q):
                continue
            assert any(line(*p) and line(*q) for line in lines)
            found = True
        assert found
        line_cases += 1
    results['case2_line_tables'] = line_cases

    # elimination.md potential bookkeeping: each case satisfies
    # Delta W <= 10 * Delta a. These are exact rational arithmetic identities
    # and inequalities, transcribed from the proof; the universal coverage
    # argument is the case analysis itself, not these evaluations.
    cases = {
        # (delta_W_bound, delta_a, description)
        'case1_deg0': (-4, 0),      # pair removed, nothing else changes
        'case1_deg2': (-4 - 2 + 6, 0),  # pair, two deletions, partner weight
        'case2': (-4 - 1, 0),       # pair removed, one deletion
        'case3': (-4 - 2 + 6, 0),   # pair, two deletions, replacement weight
        'case4': (-2 + 4 - 6 - 6, -1),  # two deletions, new pair, two weights
        'case5_k1': (-2 - 4 - 6, -1),   # two deletions, pair, weight of x
        'case5_k2': (-2 - 8, -1),       # two deletions, two pairs
    }
    for name, (dw, da) in cases.items():
        assert dw <= 10 * da, (name, dw, da)
    assert cases['case4'][0] == -10 and cases['case5_k2'][0] == -10
    # telescoping identity used in elimination.md section 7
    for n in (1, 2, 64, 1000):
        for d in range(0, n):
            for a in range(d + 1, n + 1):
                assert 10 * (n - d) + 10 * (a - n) == 10 * (a - d)
    results['potential_case_arithmetic'] = len(cases)

    # Cross-check prime-degree irreducibility against exhaustive trial
    # polynomial division, for every monic polynomial at these degrees.
    irreducibility_cases = 0
    irreducible_counts = {}
    for k in (2, 3, 5, 7):
        count = 0
        for low in range(1 << k):
            q = (1 << k) | low
            trial = not any(f.poly_mod(q, divisor) == 0
                            for degree in range(1, k // 2 + 1)
                            for divisor in range(1 << degree, 1 << (degree + 1)))
            assert f.irreducible_prime_degree(q, k) == trial
            count += trial
            irreducibility_cases += 1
        assert count == ((1 << k) - 2) // k
        irreducible_counts[str(k)] = count
    results['prefix_polynomials_checked'] = irreducibility_cases
    results['irreducible_counts'] = irreducible_counts

    # Weighted block-isolation check for disperser.md section 7. For nested
    # allowed destinations i<=j with weights w_i=r+2-i strictly decreasing,
    # the suffix-capacity inequalities are satisfiable only when target=source.
    block_cases = 0
    for r in range(2, 9):
        for t in range(1, r):
            sets = list(itertools.combinations(range(1, r + 1), t))
            for target in sets:
                for source in sets:
                    possible = all(
                        sum(r + 2 - i for i in target if i >= threshold)
                        <= sum(r + 2 - j for j in source if j >= threshold)
                        for threshold in range(1, r + 1)
                    )
                    assert possible == (target == source)
                    block_cases += 1
    results['block_capacity_pairs'] = block_cases

    # Exercise the exact family code at actual lengths, and compare the
    # symmetric recurrence against direct enumeration on small valid cases.
    evaluation_cases = 0
    tested_parameters = []
    for n in (0, 1, 2, 8, 16, 32, 64, 128, 192, 256):
        params = f.parameters(n)
        if params is None:
            assert f.evaluate([0] * n) == 0
            evaluation_cases += 1
            continue
        k, m, r, t = params
        assert (k >= 2 and f.is_prime(k) and k**5 > 32 * n**3
                and k + m == n and r * k >= m and t * t >= r and t < r
                and k * t >= r * (r + 1))
        assert f.evaluate([0] * n) == 0  # Z^k is an invalid prefix.
        # Bounded test fixture selection only. The language itself never
        # performs this search, and the theorem does not depend on it.
        modulus = next((1 << k) | low for low in range(1, 8192, 2)
                       if low < (1 << k)
                       and f.irreducible_prime_degree((1 << k) | low, k))
        prefix = [(modulus >> j) & 1 for j in range(k)]
        for seed in (0, 1, 2, 3):
            payload = [((j * j + 3 * j + seed) >> (j % 5)) & 1 for j in range(m)]
            padded = payload + [0] * (r * k - m)
            ys = []
            for i in range(r):
                value = sum(padded[i * k + j] << j for j in range(k))
                ys.append(f.field_pow(value, (1 << (r - i + 1)) - 1, modulus))
            total = 0
            for selected in itertools.combinations(range(r), t):
                term = 1
                for i in selected:
                    term = f.field_mul(term, ys[i], modulus)
                total ^= term
            assert f.evaluate(prefix + payload) == (total & 1)
            evaluation_cases += 1
        tested_parameters.append({'N': n, 'k': k, 'm': m, 'r': r, 't': t})
    results['family_evaluation_cases'] = evaluation_cases
    results['family_parameters_tested'] = tested_parameters
    return {'all_passed': True, 'checks': results,
            'scope': 'Exact finite audit only. Universal coverage, uniformity, and asymptotics are proved in the supplied Markdown files.'}


if __name__ == '__main__':
    request = json.load(sys.stdin)
    if request != {}:
        raise ValueError('the declared audit takes an empty input object')
    print(json.dumps(run(), sort_keys=True))
