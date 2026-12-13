# Standalone SageMath Verification Script for Release 138
# Run: sage verify_sage.sage
import json, pathlib

ROOT = pathlib.Path('.').resolve()
idx = json.loads((ROOT / 'codes' / 'index.json').read_text())
F3 = GF(3)
F4.<w> = GF(4)
F5 = GF(5)
map4 = [F4(0), F4(1), w, w**2]

for entry in idx['codes']:
    q, n, k, d_exp, Ad_exp = entry['q'], entry['n'], entry['k'], entry['d'], entry['A_d']
    rows = []
    for line in (ROOT / entry['file']).read_text().splitlines():
        s = line.strip()
        if not s or s.startswith('#') or '=' in s:
            continue
        if q == 4:
            rows.append([map4[int(c)] for c in s])
        else:
            F = F3 if q == 3 else F5
            rows.append([F(int(c)) for c in s])
    F = F4 if q == 4 else (F3 if q == 3 else F5)
    C = LinearCode(matrix(F, rows))
    assert C.dimension() == k and C.length() == n
    d_got = C.minimum_distance()
    assert d_got == d_exp, f'{entry["slug"]}: got {d_got} != {d_exp}'
    print(f'[PASS] GF({q}) [{n}, {k}, {d_got}] verified in SageMath')
print('ALL 4 RELEASE 138 CODES VERIFIED IN SAGEMATH.')
