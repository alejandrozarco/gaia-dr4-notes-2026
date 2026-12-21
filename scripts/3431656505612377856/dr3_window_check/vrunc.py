# Quick own version of secondary run C (random DR3-like sampling): N = round(208/9) = 23 transits, times uniform in the
# DR3 window, scan angles uniform in [0, 360), parallax factors from the own solar ephemeris (vgeom), fresh sampling per draw.
import sys, os, math, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vdata import DR3_WIN
from vgeom import pf_al
from vcat import orbit_row
from vsim import draws, predict, summarize, show, DR3, DR4

o = orbit_row()
D400, _ = draws(400, 4242, 'corr7')
rnd = random.Random(31)
res = []
for d in D400:
    samp = []
    for _ in range(23):
        t = rnd.uniform(*DR3_WIN); psi = rnd.uniform(0, 360)
        samp.append(dict(t=t, psi=psi, pf=pf_al(t, psi, o['ra'], o['dec'])))
    res += predict(samp, [d])
s = summarize(res, DR3, DR4, label='RUN C (own): random DR3-like sampling, 23 transits per draw')
out = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'out', 'vrunc.txt'), 'w')


class T:
    def write(self, x):
        out.write(x); sys.stdout.write(x)
show(s, T())
