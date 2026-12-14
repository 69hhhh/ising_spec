"""Independent Ward check of the eight spin-field overlaps.

Run with the Python standard library. This verifier only reads the ordinary
Virasoro words J and the final numbers in the certificate. It does not use
Clifford modes, residue recursion, or the generator's code.
"""
from functools import cache
from fractions import Fraction
from pathlib import Path
import json

b = Fraction(1, 16)


@cache
def amplitude(n, word):
    """Coefficient of z^(n-N) in <sigma| L_1^n J(z) |sigma>."""
    weight = sum(word)
    if not n:
        if not word:
            return Fraction(1)
        k, tail = word[0], word[1:]
        return (-1)**k*(sum(tail)+(k-1)*b)*amplitude(0, tail)
    # [L1, Y(v,z)] = Y(L1 v,z) + 2N z Y(v,z) + z^2 d_z Y(v,z).
    total = (weight+n-1)*amplitude(n-1,word)
    # Move L1 to the right through the negative modes, without normal ordering.
    for i,k in enumerate(word):
        first, tail = word[:i], word[i+1:]
        if k == 1:
            total += 2*sum(tail)*amplitude(n-1,first+tail)
        else:
            total += (k+1)*amplitude(n-1, first+(k-1,)+tail)
    return total


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def main():
    data = json.loads(Path(__file__).with_name(
        'ising_currents_certificate.json').read_text(encoding='utf-8'))
    cert = data['certificates']
    check(sorted(map(int,cert))==[1,7,11,13,17,19,23,29],'spin set')
    for name, row in cert.items():
        s = int(name)
        check(all(sum(word)==s+1 for _,word in row['J']),('weight',s))
        value = sum(coeff*amplitude(s,tuple(word)) for coeff,word in row['J'])
        check(value and value==Fraction(row['overlap']),('overlap',s,value))
        print(f's={s:2}   Ward overlap = {value}')
    # Constants using kappa/(pi*h) and the two Bessel limits.
    k = Fraction(15,16)
    check(b/(2*k)==Fraction(1,30),'first inverse moment')
    check(Fraction(1,4)/(48*k*k)==Fraction(4,675),'third inverse moment')
    print('Eight exact overlaps agree. Both inverse-moment constants checked.')


if __name__ == '__main__':
    main()
