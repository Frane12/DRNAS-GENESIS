"""Conditional scalar exit tests; not a PDE certificate validator."""
from fractions import Fraction as Q

PI_LO = Q(333, 106)


def exits(nu, energy_upper, certified_duration, reference_norm_upper=None,
          error_upper=None):
    vals = [nu, energy_upper, certified_duration]
    if any(not isinstance(x, Q) for x in vals):
        raise TypeError('exact rational inputs required')
    if nu <= 0 or energy_upper < 0 or certified_duration < 0:
        raise ValueError('invalid bound')
    if (reference_norm_upper is None) != (error_upper is None):
        raise ValueError('provide both endpoint bounds or neither')
    direct = False
    if reference_norm_upper is not None:
        if any(not isinstance(x, Q) for x in (reference_norm_upper, error_upper)):
            raise TypeError('exact rational inputs required')
        if min(reference_norm_upper, error_upper) < 0:
            raise ValueError('negative endpoint bound')
        direct = reference_norm_upper + error_upper < nu
    time_upper = energy_upper**2 / (4 * PI_LO**2 * nu**5)
    return {'direct_conditional': direct,
            'energy_conditional': certified_duration > time_upper,
            'sufficient_time_upper': time_upper}


def selftest():
    # Machin's identity + alternating series establishes PI_LO < pi.
    lower = 16 * sum(((-1)**k * Q(1, (2*k+1)*5**(2*k+1))
                      for k in range(4)), Q(0)) - Q(4,239)
    assert lower > PI_LO
    nu, energy = Q(2,25), Q(1,100)
    threshold = exits(nu, energy, Q(0))['sufficient_time_upper']
    assert not exits(nu, energy, threshold)['energy_conditional']
    assert exits(nu, energy, threshold+Q(1,10000))['energy_conditional']
    assert not exits(nu, energy, Q(0), nu, Q(0))['direct_conditional']
    assert exits(nu, energy, Q(0), Q(1,25), Q(1,100))['direct_conditional']
    assert not exits(nu, energy, Q(0), Q(1,25), Q(1,20))['direct_conditional']
    for scale in (Q(1,2), Q(2), Q(10)):
        assert exits(nu, energy/scale, Q(0))['sufficient_time_upper'] == threshold/scale**2
    for bad in ((Q(0), energy, Q(0)), (nu, -energy, Q(0)), (nu, energy, Q(-1))):
        try:
            exits(*bad)
        except ValueError:
            pass
        else:
            raise AssertionError('invalid input accepted')
    print('PASS: 12 exact scalar checks; no PDE certificate validated')
    print('Illustrative sufficient time:', float(threshold))


if __name__ == '__main__':
    selftest()
