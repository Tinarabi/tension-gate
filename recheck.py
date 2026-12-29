"""Exploratory, made after the test: the one cell the separate code disagreed with.

The study's own code on 8000 new seeds, independent-record interval, two-stage
plan, condition C3. Simulated data.
"""
import json
import formulas
import phase4 as P

FIRST, RUNS = 7_000_000, 8000

if __name__ == '__main__':
    s = json.loads((P.OUT/'settings.json').read_text(encoding='utf8'))
    area, held = s['area_nm2'], 0
    for seed in range(FIRST, FIRST+RUNS):
        f = P.one(formulas, s['conditions'][2], 2, 'two-stage', seed, area, ('independent',), 0)['fits']['independent']
        held += 'area' in f and f['low'] <= area <= f['high']
    (P.OUT/'recheck.json').write_text(json.dumps(dict(condition='C3', plan='two-stage', analysis='independent',
                                                      first_seed=FIRST, runs=RUNS, covered=held), indent=1)+'\n')
    print(f'{held} of {RUNS}')
