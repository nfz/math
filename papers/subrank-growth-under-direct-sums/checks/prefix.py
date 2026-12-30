"""Independent, bounded controls for the approximation theorem.

The word list below is deliberately small. It checks the conditional
weights with a nonempty list, not a prefix evaluation of the enormous
universal catalogue.
"""
from fractions import Fraction
from itertools import product
from math import comb
import json


def need(h, *details):
    if not h:
        raise AssertionError(details)


def energy(prefix, words, horizon):
    w = Fraction(0)
    for word in words:
        if len(word) >= horizon:
            continue
        k = min(len(word), len(prefix))
        if word[:k] == prefix[:k]:
            w += Fraction(1, 2**(len(word)-k))
    return w


def controls():
    # Two genuinely different long-range threats, plus a deliberate
    # duplicate. Ties are resolved in favor of one.
    words = ['1'*10, '1'*11, '1'*11, '0'*12, '1'*12, '0011'*3,
             '11'+'0'*12, '1110'*4, '1111111'+'0'*9]
    for length in range(17):
        need(sum(len(x) == length for x in words)*4*(length+1)*(length+2) <= 2**length)
    p = ''
    seen = 0
    for k in range(17):
        h = 4**k
        old = energy(p, words, h)
        new = energy(p, words, 4*h)
        a, b = (energy(p+s, words, 4*h) for s in '01')
        need(a+b == 2*new)
        need(new-old <= Fraction(2**k, 4*(h+1)))
        p += '1' if b <= a else '0'
        seen += int(new > old)
        need(energy(p, words, 4*h) + Fraction(1, 2**(k+2)) <= Fraction(3, 4))
        need(not any(p.startswith(t) for t in words))
    need(any(('1'*17).startswith(t) for t in words))
    return dict(finite_catalogue_prefix=p, admitted_words=len(words), new_threat_steps=seen)


def masks():
    cases = 0
    for n in range(7):
        words = list(product((0, 1), repeat=n))
        for e in range(n+1):
            need(sum(sum(w) <= e for w in words) == sum(comb(n, i) for i in range(e+1)))
        for prediction in product((-1, 0, 1), repeat=n):
            # Minus one denotes an actual excess outside both permitted values.
            # The prediction bit is set only at the high value.
            for bits in words:
                wrong = sum(x != b for x, b in zip(prediction, bits))
                flips = [(x == 1) != b for x, b in zip(prediction, bits)]
                need(sum(flips) <= wrong)
                need(tuple(int((x == 1) != f) for x, f in zip(prediction, flips)) == bits)
                cases += 1
    return cases


def bounds():
    positive_gaps = wrong_squares = 0
    for n in range(513):
        a = 4*(n+1)**4*(n+2)
        number = (n+1)**3*(2**n//a)
        need(number*4*(n+1)*(n+2) <= 2**n)
        v = 0
        for e in range(n+1):
            v += comb(n, e)
            need(v*2**(n-e) <= 3**n)
            # Use the smallest possible multiplier satisfying strict overcapacity.
            cost = 2**n // v + 1
            bits = (cost-1).bit_length()
            need((cost-1)*v <= 2**n < cost*v)
            h = max(0, n - 2*e)
            need(h*h <= 4*n*bits, n, e, bits)
            wrong_squares += (n - 2*e)**2 > 4*n*bits
            if h:
                k = n//h + 1
                num, den = (k+1)**(n-e) * (k-1)**e, k**n
                need(2*e <= (k-1)*h and k*h <= 2*n)
                need(v*num <= den*2**n and num < den*cost)
                need(2**(h//k)*den**2 <= num**2)
                need(h*h < 4*n*bits)
                positive_gaps += 1
            if 4*e <= n:
                need((2**n)*v**8 <= 2**(8*n))
    need(4**16*1026**80 <= 2**1024)
    need(1025**80 <= 2*1024**80)
    need(3**8 < 2**13)
    need(wrong_squares > 0)
    return dict(lengths=513, mask_radii=513*514//2, overhead_from=1024,
                positive_gaps=positive_gaps, fails_without_positive_part=wrong_squares)


if __name__ == '__main__':
    print(json.dumps(dict(conditional=controls(), masks=masks(), bounds=bounds()), indent=2))
