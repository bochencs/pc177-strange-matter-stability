import json
from decimal import Decimal as Dec, getcontext
from pathlib import Path

ROOT = Path(__file__).resolve().parent
getcontext().prec = 65


def require(condition, message):
    if not condition:
        raise ValueError(message)


class Interval:
    def __init__(self, low, high=None):
        self.low = Dec(low)
        self.high = self.low if high is None else Dec(high)
        require(self.low.is_finite() and self.low <= self.high and self.high.is_finite(), 'bad interval')

    @staticmethod
    def outward(low, high):
        return Interval(low.next_minus(), high.next_plus())

    def __add__(self, other):
        return self.outward(self.low + other.low, self.high + other.high)

    def __neg__(self):
        return Interval(self.high.copy_negate(), self.low.copy_negate())

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        products = [left*right for left in (self.low, self.high) for right in (other.low, other.high)]
        return self.outward(min(products), max(products))

    def reciprocal(self):
        require(self.low > 0 or self.high < 0, 'singular interval')
        return self.outward(1/self.high, 1/self.low)

    def bound(self):
        return max(self.low.copy_abs(), self.high.copy_abs())


ZERO = Interval(0)
ONE = Interval(1)


def atan_inverse(base):
    partial = ZERO
    for index in range(60):
        term = Interval((2*index+1)*base**(2*index+1)).reciprocal()
        partial += term if index % 2 == 0 else -term
    return partial + Interval(0, Interval(121*base**121).reciprocal().high)


PI = Interval(16)*atan_inverse(5) - Interval(4)*atan_inverse(239)


class Jet:
    def __init__(self, value, gradient=None):
        self.value = value if isinstance(value, Interval) else Interval(value)
        self.gradient = gradient or {}

    def __add__(self, other):
        other = jet(other)
        return Jet(self.value + other.value, {
            key: self.gradient.get(key, ZERO) + other.gradient.get(key, ZERO)
            for key in self.gradient.keys() | other.gradient.keys()})

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.value, {key: -part for key, part in self.gradient.items()})

    def __sub__(self, other):
        return self + (-jet(other))

    def __mul__(self, other):
        other = jet(other)
        return Jet(self.value * other.value, {
            key: self.gradient.get(key, ZERO)*other.value + other.gradient.get(key, ZERO)*self.value
            for key in self.gradient.keys() | other.gradient.keys()})

    __rmul__ = __mul__

    def chain(self, value, slope):
        return Jet(value, {key: slope*part for key, part in self.gradient.items()})

    def reciprocal(self):
        inverse = self.value.reciprocal()
        return self.chain(inverse, -inverse*inverse)

    def __truediv__(self, other):
        return self * jet(other).reciprocal()

    def __rtruediv__(self, other):
        return other * self.reciprocal()

    def log(self):
        require(self.value.low > 0, 'log domain')
        return self.chain(Interval.outward(self.value.low.ln(), self.value.high.ln()), self.value.reciprocal())

    def exp(self):
        value = Interval.outward(self.value.low.exp(), self.value.high.exp())
        return self.chain(value, value)

    def sqrt(self):
        require(self.value.low > 0, 'sqrt domain')
        value = Interval.outward(self.value.low.sqrt(), self.value.high.sqrt())
        return self.chain(value, (Interval(2)*value).reciprocal())


def jet(value):
    return value if isinstance(value, Jet) else Jet(value)


HBAR = Jet('197.3269804')
SPACE = Jet(PI)*Jet(PI)*HBAR*HBAR*HBAR
ELECTRON = Jet('0.51099895')


def phase(params, point):
    exponent, coupling, alpha = params
    power = exponent/3
    densities, lepton, baryon = point[:-2], point[-2], point[-1]
    sign = -1 if len(densities) == 3 else 1
    absolute = sign*lepton
    require(absolute.value.low > ELECTRON.value.high, 'lepton branch')
    momentum = (absolute*absolute - ELECTRON*ELECTRON).sqrt()
    net = sign*momentum*momentum*momentum/(3*SPACE)
    scalar = ELECTRON*(momentum*absolute - ELECTRON*ELECTRON*((momentum+absolute)/ELECTRON).log())/(2*SPACE)
    energy = (3*net*lepton + ELECTRON*scalar)/4
    charge = -net
    response = absolute*momentum/SPACE
    cross = total = Jet(0)
    residual = []
    for index, density in enumerate(densities):
        weight = Jet([2,-1,-1][index])/3
        momentum = ((SPACE*density).log()/3).exp()
        medium = coupling * (alpha if index == 2 else 1) * (-power*density.log()).exp()
        mass = medium + Jet(93 if index == 2 else '3.45')
        fermi = (momentum*momentum + mass*mass).sqrt()
        scalar = 3*mass*(momentum*fermi - mass*mass*((momentum+fermi)/mass).log())/(2*SPACE)
        energy += (3*density*fermi + mass*scalar)/4
        slope = -power*medium/density
        residual.append(fermi + slope*scalar + weight*lepton - baryon/3)
        charge += weight*density
        stiff = (momentum*momentum/(3*fermi*density) + 2*mass*slope/fermi
                 - (power+1)*slope*scalar/density + 3*slope*slope*(scalar/mass-density/fermi))
        require(stiff.value.low > 0, 'stiffness')
        total += 1/stiff
        cross += weight/stiff
        response += weight*weight/stiff
    number = sum(densities)/3
    neutral = (total-cross*cross/response)/9
    require(neutral.value.low > 0 and number.value.low > 0 and baryon.value.low > 0, 'mechanical state')
    return residual + [charge, energy-baryon*number], number/(baryon*neutral)


def system(point):
    strange, sound = phase(point[:3], point[3:8])
    light, _ = phase(point[:3], point[8:])
    return strange + light + [point[7]-930, point[7]-point[11], sound-1]


def inverse(matrix):
    size = len(matrix)
    rows = [[(part.low+part.high)/2 for part in row] + [Dec(index == col) for col in range(size)]
            for index, row in enumerate(matrix)]
    for col in range(size):
        pivot = max(range(col, size), key=lambda index: abs(rows[index][col]))
        rows[col], rows[pivot] = rows[pivot], rows[col]
        rows[col] = [entry/rows[col][col] for entry in rows[col]]
        for index in range(size):
            if index != col:
                rows[index] = [entry-rows[index][col]*factor for entry, factor in zip(rows[index], rows[col])]
    return [[Interval(entry) for entry in row[size:]] for row in rows]


def dot(left, right):
    return sum((first*second for first, second in zip(left, right)), ZERO)


def certify(function, center, radii, corner=False):
    size = len(center)
    box = [Jet(Interval(value)+Interval(-radius, radius), {index: ONE})
           for index, (value, radius) in enumerate(zip(center, radii))]
    values = function(box)
    jacobian = [[entry.gradient.get(col, ZERO) for col in range(size)] for entry in values]
    preconditioner = inverse(jacobian)
    residual = [entry.value for entry in function(list(map(Jet, center)))]
    contraction = Dec(0)
    for index, row in enumerate(preconditioner):
        errors = [Interval(int(index == col))-dot(row, column) for col, column in enumerate(zip(*jacobian))]
        spread = dot([Interval(error.bound()) for error in errors], list(map(Interval, radii)))
        require((spread+Interval(dot(row, residual).bound())).high < radii[index], 'box inclusion')
        contraction = max(contraction, (spread*Interval(radii[index]).reciprocal()).high)
    require(contraction < 1, 'contraction')
    print('contraction <', contraction.next_plus())
    if corner:
        factor = Interval(contraction)*(ONE-Interval(contraction)).reciprocal()
        for column in list(zip(*preconditioner))[-3:]:
            norm = max((entry*Interval(radius).reciprocal()).bound() for entry, radius in zip(column, radii))
            error = Interval(radii[2])*factor*Interval(norm)
            lower = (column[2]-error).low
            print('inverse coefficient >', lower.next_minus())
            require(lower > 0, 'inverse sign')
    return box


def main():
    witness = json.loads((ROOT/'submission/witness.json').read_text())
    params = [Jet(witness[key]) for key in ('a','C_ud','alpha')]
    require([part.value.low for part in params] == list(map(Dec, ('5.538202835795','42.702253677574','1.13597246967'))), 'parameters')
    combined = [part.value.low for part in params]
    for name, count in [('uds',3), ('ud',2)]:
        center = list(map(Dec, witness[name]))
        require(len(center) == count+2, 'dimension')
        combined.extend(center)
        box = certify(lambda point: phase(params, point)[0], center, [Dec('1e-27')]*count+[Dec('1e-24')]*2)
        sound = phase(params, box)[1].value
        if name == 'uds':
            require((Interval(930)-box[-1].value).low > Dec('1.33e-11'), 'nuclear margin')
            require(sound.low > 0 and (ONE-sound).low > Dec('2.22e-13'), 'sound margin')
        else:
            require((box[-1].value-Interval(930)).low > Dec('1.47e-11'), 'light margin')
    center = list(map(Dec, json.loads((ROOT/'trace/corner.json').read_text())))
    require(len(center) == 12, 'corner dimension')
    scales = list(map(Dec, ('1','10','.1','.2','.2','.2','50','100','.2','.2','50','100')))
    radii = [scale*Dec('1e-4') for scale in scales]
    for index in (3, 4, 5, 8, 9):
        require(Dec('0.4') < center[index] < Dec('0.9'), 'density range')
    for index in (6, 10):
        require(abs(center[index]) < 300, 'lepton range')
    for index in (7, 11):
        require(929 < center[index] < 931, 'energy range')
    certify(system, center, radii, True)
    for value, middle, radius in zip(combined, center, radii):
        require((Interval(value)-Interval(middle)).bound() < radius/2, 'witness location')
    tiny = certify(system, center, [scale*Dec('1e-27') for scale in scales])
    require(Dec('1.13597246967078125482871493') < tiny[2].value.low and
            tiny[2].value.high < Dec('1.13597246967078125482871494'), 'crossing bound')
    print('PASS: strict witness and local supremum')


if __name__ == '__main__':
    main()
