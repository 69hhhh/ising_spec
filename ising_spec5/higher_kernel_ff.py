"""Check four Ising chiral densities by exact Clifford action and translation division.

Only J is supplied. No primitive K, dimension table or claimed modular ranks
enter this test. Bit i represents doubled fermion mode i, in increasing order.
"""
from functools import cache
from fractions import Fraction as Q
from pathlib import Path
from math import factorial
import json


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def add(out, vector, factor=1):
    for mask, a in vector.items():
        y = out.get(mask, 0) + a * factor
        if y:
            out[mask] = y
        else:
            out.pop(mask, None)
    return out


def insert(mask, i):
    bit = 1 << i
    if mask & bit:
        return 0, 0
    return mask | bit, (-1) ** ((mask & (bit-1)).bit_count())


@cache
def step(ramond, k, mask):
    """4 L_{-k}. Each odd R basis vector is scaled by 1/sqrt(2)."""
    terms = {}
    left = mask
    position = 0
    while left:
        bit = left & -left
        a = bit.bit_length()-1
        w, sign = insert(mask ^ bit, a+2*k)
        if sign:
            add(terms, {w: sign * (-1)**position * 2*(a+k)})
        position += 1
        left ^= bit
    for a in range(2 if ramond else 1, k, 2):
        temp, first = insert(mask, a)
        w, second = insert(temp, 2*k-a)
        add(terms, {w: 2*(k-a)*first*second})
    if ramond:
        w, sign = insert(mask, 2*k)
        add(terms, {w: sign * (-k if position % 2 else 2*k)})
    return terms


def move(ramond, k, vector):
    out = {}
    for state, a in vector.items():
        add(out, step(ramond, k, state), a)
    return out


@cache
def modes(ramond, word):
    if not word:
        return {0: 1}
    return move(ramond, word[0], modes(ramond, word[1:]))


@cache
def spin(word, l):
    """16^len(word) 4^l l! B_l(word) in the scaled R basis."""
    if not word:
        return modes(True, (1,)*l)
    k, tail = word[0], word[1:]
    out = add({}, spin(tail, l), 16*(sum(tail)-l)+k-1)
    if l >= k:
        add(out, move(True, k, spin(tail, l-k)),
            4**(k+1)*(factorial(l)//factorial(l-k)))
    return out


def divide_translation(ramond, vector):
    """Divide by 4 L_-1, using its distinct maximal bit-mask terms."""
    rem, quotient, pending = {}, {}, vector.copy()
    while pending:
        i = max(pending)
        top = i.bit_length()-1
        rest = i ^ (1 << top)
        if ramond and top == 2 and not rest:
            source = 0
        elif top >= (4 if ramond else 3) and rest.bit_length() <= top-2:
            source = rest | (1 << (top-2))
        else:
            rem[i] = pending.pop(i)
            continue
        col = step(ramond, 1, source)
        check(max(col) == i, "wrong leading term")
        quotient[source] = Q(pending[i], col[i])
        add(pending, col, -quotient[source])
    check(add(move(ramond, 1, quotient), rem) == vector, "division identity")
    return quotient, rem


def main():
    items = json.loads(Path(__file__).with_suffix(".json").read_text(encoding="utf-8"))
    check(sorted(map(int, items)) == [17, 19, 23, 29], "missing density")
    for key, data in items.items():
        s = int(key)
        J, B = {}, {}
        for a, labels in data:
            word = tuple(labels)
            check(sum(word) == s+1 and min(word)>0 and type(a) is int, "word")
            add(J, modes(False, word), Q(a, 4**len(word)))
            add(B, spin(word, s), Q(a, 16**len(word) * 4**s * factorial(s)))
        _, j_remainder = divide_translation(False, J)
        primitive, obstruction = divide_translation(True, B)
        check(j_remainder and not obstruction, (s, "kernel failed"))
        check(B and primitive, (s, "unexpected zero primitive"))
        print(f"s={s}, terms={len(data)}, NS remainder support={len(j_remainder)}, "
              f"R primitive support={len(primitive)}, R remainder={len(obstruction)}")
    print("Higher Ising kernels at 17, 19, 23 and 29 verified over Q.")


if __name__ == "__main__":
    main()
