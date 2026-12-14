import json
import sys
from mpmath import mp

mp.dps = 55
scale = mp.pi**2 * mp.mpf('197.3269804')**3
electron = mp.mpf('0.51099895')


def phase(point, exponent, coupling, alpha):
    densities, lepton, baryon = point[:-2], point[-2], point[-1]
    momentum = mp.sqrt(lepton**2 - electron**2)
    energy = (momentum * abs(lepton) * (2*momentum**2 + electron**2)
              - electron**4 * mp.asinh(momentum/electron))/(8*scale)
    charge = -mp.sign(lepton)*momentum**3/(3*scale)
    response = abs(lepton)*momentum/scale
    cross = total = 0
    residual = []
    power = exponent/3
    for index, density in enumerate(densities):
        weight = mp.mpf([2,-1,-1][index])/3
        momentum = mp.cbrt(scale*density)
        medium = coupling * (alpha if index == 2 else 1) * density**(-power)
        mass = medium + (93 if index == 2 else mp.mpf('3.45'))
        fermi = mp.hypot(momentum, mass)
        scalar = 3*mass*(momentum*fermi-mass**2*mp.asinh(momentum/mass))/(2*scale)
        energy += (3*density*fermi + mass*scalar)/4
        slope = -power*medium/density
        residual.append(fermi + slope*scalar + weight*lepton - baryon/3)
        charge += weight*density
        stiff = (momentum**2/(3*fermi*density) + 2*mass*slope/fermi
                 - (power+1)*slope*scalar/density + 3*slope**2*(scalar/mass-density/fermi))
        total += 1/stiff
        cross += weight/stiff
        response += weight**2/stiff
    number = sum(densities)/3
    return residual + [charge, energy-baryon*number], 9*number/(baryon*(total-cross**2/response))


def system(*values):
    params = values[:3]
    strange, sound = phase(values[3:8], *params)
    light, _ = phase(values[8:], *params)
    return strange + light + [values[7]-930, values[11]-930, sound-1]


start = (5.54,42.7,1.136,.647,.628,.666,-9,930,.463,.824,198,930)
corner = mp.findroot(system, start)
if '--corner' in sys.argv:
    print(json.dumps([mp.nstr(value, 35) for value in corner], indent=2))
    sys.exit()
unit = mp.mpf('1e-12')
params = tuple((mp.nint(value/unit)+offset)*unit for value,offset in zip(corner,(-2,19,-1)))
witness = dict(zip(('a','C_ud','alpha'), map(str, params)))
for name, seed in [('uds',corner[3:8]), ('ud',corner[8:])]:
    root = mp.findroot(lambda *point: phase(point, *params)[0], tuple(seed))
    witness[name] = [mp.nstr(value, 35) for value in root]
print(json.dumps(witness, indent=2))
