"""Certify central normal-CDF coefficients with exact rational arithmetic."""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from pathlib import Path
import hashlib, json, math, struct

ROOT = Path(__file__).resolve().parents[1]


def atan_bounds(q, n):
    s = sum((F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(n)), F(0))
    other = s + F((-1)**n, (2*n+1)*q**(2*n+1))
    return min(s, other), max(s, other)


def nearest(x):
    y = float(x)
    lo, hi = math.nextafter(y, -math.inf), math.nextafter(y, math.inf)
    a, b = (F.from_float(lo)+F.from_float(y))/2, (F.from_float(y)+F.from_float(hi))/2
    even = struct.unpack('<Q', struct.pack('<d', y))[0] % 2 == 0
    assert (a < x < b) or (even and x in (a, b))
    return y


def triple(x):
    h = nearest(x)
    l = nearest(x-F.from_float(h))
    remainder = abs(x-F.from_float(h)-F.from_float(l))
    if remainder:
        exponent = remainder.numerator.bit_length()-remainder.denominator.bit_length()
        radius = F(2)**exponent
        if radius < remainder:
            radius *= 2
        r = float(radius)
        assert F.from_float(r) >= remainder
    else:
        r = 0.0
    return h, l, r


def main():
    rows = []
    for k in range(41):
        exact = F((-1)**k, math.factorial(k)*(2*k+1))
        h, l, r = triple(exact)
        assert abs(exact-F.from_float(h)) <= abs(exact)*F(1, 2**53)
        assert abs(h) >= 2**-170
        rows.append({'k': k, 'numerator': exact.numerator, 'denominator': exact.denominator,
                     'hi': h.hex(), 'lo': l.hex(), 'radius': r.hex()})
    for a, b in zip(rows, rows[1:]):
        assert abs(F.from_float(float.fromhex(b['hi']))) <= F(3,8)*abs(F.from_float(float.fromhex(a['hi'])))
    derivative=[nearest((k+1)*F.from_float(float.fromhex(rows[k+1]['hi']))) for k in range(40)]
    for k in range(1,39):
        assert abs(F.from_float(derivative[k+1])) < F(3,8)*abs(F.from_float(derivative[k]))
    unit=F(1,2**53)
    gamma=lambda n:n*unit/(1-n*unit)
    assert 2*(gamma(23)*(1+3*unit)+3*unit)<56*unit<F(2)**-40
    assert 8*(gamma(39)*(1+3*unit)+3*unit)<352*unit<F(2)**-44
    assert F(2)**-40+3*unit<F(2)**-39
    assert F(2)**-44+9*unit<F(2)**-43
    assert F(1, 2**25*math.factorial(25)*51) < F(1, 2**114)
    assert F(2)**41/(math.factorial(41)*83) < F(2)**-128
    # Machin's identity: pi = 16 atan(1/5) - 4 atan(1/239).
    a, b = atan_bounds(5, 90), atan_bounds(239, 30)
    pi_l, pi_u = 16*a[0]-4*b[1], 16*a[1]-4*b[0]
    with localcontext() as ctx:
        ctx.prec = 120
        pi_mid = (pi_l+pi_u)/2
        c = 1/(2*Decimal(pi_mid.numerator)/Decimal(pi_mid.denominator)).sqrt()
        h = float(c)
        l = float(c-Decimal.from_float(h))
    radius = F(1, 2**110)
    c_l = F.from_float(h)+F.from_float(l)-radius
    c_u = F.from_float(h)+F.from_float(l)+radius
    # These exact inequalities, rather than Decimal's accuracy, certify C.
    assert 0 < c_l < c_u
    assert 2*pi_u*c_l*c_l < 1 < 2*pi_l*c_u*c_u
    header = ROOT/'src/normal_central_constants.hpp'
    lines = ['#pragma once', '// Generated and rationally certified; do not edit.',
             'namespace monotone_cdf::central_constants {',
             'struct Coefficient { double hi, lo, radius; };',
             'inline constexpr Coefficient coefficients[41] = {']
    lines += [f'  {{{r["hi"]}, {r["lo"]}, {r["radius"]}}},' for r in rows]
    lines += ['};', f'inline constexpr Coefficient density = {{{h.hex()}, {l.hex()}, {float(radius).hex()}}};', '}', '']
    header.write_text('\n'.join(lines), encoding='utf-8')
    folder = ROOT/'results/2026-11-09'; folder.mkdir(parents=True, exist_ok=True)
    certificate = {'coefficients': rows, 'density': {'hi': h.hex(), 'lo': l.hex(), 'radius': float(radius).hex()},
        'pi_lower': [str(pi_l.numerator), str(pi_l.denominator)],
        'pi_upper': [str(pi_u.numerator), str(pi_u.denominator)],
        'machin_terms': [90, 30], 'density_squared_inequalities_exactly_verified': True,
        'derivative_rounding_and_gamma_bounds_exactly_verified': True,
        'series_remainder_bounds': [
            {'domain':'|x|<=1','degree':24,'bound':'2^-114'},
            {'domain':'1<|x|<=2','degree':40,'bound':'2^-128'}],
        'mpfr_used_for_constants': False,
        'header_sha256': hashlib.sha256(header.read_bytes()).hexdigest(),
        'generator_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (folder/'normal-central-constants.json').write_text(json.dumps(certificate, indent=2)+'\n', encoding='utf-8')
    print('Certified 41 rational coefficient triples, two truncation bounds and 1/sqrt(2*pi) using exact rational inequalities.')


if __name__ == '__main__':
    main()
