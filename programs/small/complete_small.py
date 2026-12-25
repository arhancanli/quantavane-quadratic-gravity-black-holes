# Reads the files small_*.txt (jobs entry, order, rise, rise0 to rise3) and limit_*.txt, zone_*.txt, test.txt (jobs exit, tube, torder, up, zone) and tests that nothing is missing or open. Standard library only.
# usage: complete_small.py DIR | complete_small.py control        "LEFT ..." = something is missing or open. End points are compared without any tolerance.
import sys, os, re, tempfile, shutil
import complete_zone as Z
WANT = {'limit_exit.txt': 'RESULT early exit PASSED', 'limit_id1.txt': 'RESULT identities PASSED', 'limit_id2.txt': 'RESULT identities PASSED', 'limit_constants.txt': 'RESULT constants PASSED',
        'limit_tube.txt': 'RESULT throat PASSED', 'limit_torder.txt': 'RESULT tube order PASSED', 'limit_up.txt': 'RESULT outer up PASSED', 'limit_zone.txt': 'RESULT complete PASSED',
        'limit_tcontrol.txt': 'RESULT controls rejected',
        'small_entry.txt': 'RESULT entry PASSED', 'small_order.txt': 'RESULT order wide PASSED', 'small_control.txt': 'RESULT rise control PASSED', 'small_q1.txt': 'RESULT rise q1 PASSED', 'small_r16.txt': 'RESULT rise r16 PASSED',
        **{'small_horizon_%d.txt' % p: 'RESULT rise horizon %d of 4 PASSED' % p for p in range(4)}}
def check(d, say=print):
    left = []; cov = {}
    for name, want in WANT.items():
        try: L = open(os.path.join(d, name)).read().splitlines()
        except OSError: left.append('file %s is missing' % name); continue
        r = [x for x in L if x.startswith('RESULT')]
        if len(r) != 1 or not r[0].startswith(want): left.append('%s: %s' % (name, r[0][:80] if r else 'no result'))
        o = sum(x.lstrip().startswith('OPEN') for x in L); w = 3 if name == 'small_control.txt' else 0      # three controls of rise.cpp have to stay open
        if o != w: left.append('%s: %d OPEN lines, %d expected' % (name, o, w))
        for x in L:
            m = re.match(r'\s*covered: (\w) in \[([^,]+),([^\]]+)\], (.*)', x)
            if m: cov[name] = (m.group(1), float(m.group(2)), float(m.group(3)), m.group(4))
            m = re.match(r'cells up\(Z\) (\d+) up\(P\) (\d+) down (\d+) open (\d+)', x)
            if m and name == 'limit_up.txt': cov['up'] = [int(t) for t in m.groups()]
    if not Z.check(d, say): left.append('zone: the 116 cells from q = 0.32 to 1')
    u = cov.get('up')
    if u is None or u[3] != 0 or sum(u[:3]) < 16: left.append('up: cells')
    e = [cov.get('small_horizon_%d.txt' % p) for p in range(4)]
    if None in e or not (e[0][1] == 0 and all(e[p][2] == e[p + 1][1] for p in range(3)) and e[3][2] == 0.04 and all(x[0] == 'e' and x[3].startswith('s in [0.0039,0.6667]') for x in e)): left.append('horizon: the four parts do not join from 0 to 0.04')
    q = cov.get('small_q1.txt'); r = cov.get('small_r16.txt')
    if q is None or q[:2] != ('R', 0.0) or q[2] < 0.16 or q[3] != '|a| <= 0.01, |b| <= 0.005': left.append('q1: range')
    if r is None or r[0] != 'q' or r[1] > 0.69 or r[2] < 1 or r[3] != '|a| <= 0.005, |b| <= 0.0025': left.append('r16: range')
    for x in left: say('LEFT ' + x)
    say('COMPLETE files %d of %d and the 116 cells; left open: %d' % (len(WANT) - sum('missing' in x for x in left), len(WANT), len(left)))
    return not left
def artificial(d):
    Z.artificial(d)
    for name, want in WANT.items():
        t = ''
        if name == 'small_control.txt': t = '  OPEN control\n' * 3
        if name == 'limit_up.txt': t = 'cells up(Z) 20 up(P) 0 down 0 open 0 steps 99\n'
        if 'horizon' in name: p = int(name[14]); t = '  covered: e in [%.17g,%.17g], s in [0.0039,0.6667], kappa = e/2 + s\n' % (4 * p / 400.0, 4 * (p + 1) / 400.0)
        if name == 'small_q1.txt': t = '  covered: R in [0,%.17g], |a| <= 0.01, |b| <= 0.005\n' % 0.1600001
        if name == 'small_r16.txt': t = '  covered: q in [%.17g,%.17g], |a| <= 0.005, |b| <= 0.0025\n' % (0.69, 1.0000001)
        with open(os.path.join(d, name), 'w') as h: h.write(t + want + '\n')
def control():
    def edit(name, a, b):
        def g(d):
            p = os.path.join(d, name)
            with open(p) as h: s = h.read()
            assert a in s
            with open(p, 'w') as h: h.write(s.replace(a, b))
        return g
    faults = [('nothing', None, True), ('a file is missing', lambda d: os.remove(os.path.join(d, 'limit_torder.txt')), False), ('a failed job', edit('limit_tube.txt', 'PASSED', 'FAILED'), False),
              ('an end point is moved', edit('zone_mid_0.txt', '0.64300000000000002', '0.64300000000000013'), False), ('an open cell', edit('zone_low_2.txt', ' OK ', ' NOT '), False), ('a control that has to stay open is closed', edit('small_control.txt', '  OPEN control\n' * 3, '  OPEN control\n' * 2), False), ('an open piece', edit('small_order.txt', 'RESULT', '  OPEN piece\nRESULT'), False),
              ('part of the horizon is missing', edit('small_horizon_2.txt', '[0.02', '[0.021'), False)]
    bad = 0
    for text, f, want in faults:
        d = tempfile.mkdtemp(); artificial(d)
        if f: f(d)
        got = check(d, lambda x: None); shutil.rmtree(d); bad += got != want; print('%-45s %s' % (text, 'as it must be' if got == want else 'WRONG'))
    print('RESULT complete control', 'FAILED' if bad else 'PASSED'); return 1 if bad else 0
if __name__ == '__main__':
    if len(sys.argv) != 2: print('RESULT no command'); sys.exit(2)
    if sys.argv[1] == 'control': sys.exit(control())
    ok = check(sys.argv[1]); print('RESULT complete', 'PASSED' if ok else 'OPEN'); sys.exit(0 if ok else 1)
