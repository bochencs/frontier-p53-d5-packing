"""Exact continuous-torus packing witness verifier."""

import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import comb, factorial, isqrt
from pathlib import Path

if not __debug__ or sys.flags.optimize:
    raise SystemExit('Run without -O or -OO')

DIMENSION = 5
UNITS = 10000


def check(condition, detail):
    if not condition:
        raise ValueError(detail)


def correlations(samples, size, highest):
    check(len(samples) == size + 1 and all(type(value) is int for value in samples), 'samples')
    period = 2 * size
    table = samples + samples[-2:0:-1]
    rows = [[1] * (size + 1)]
    for frequency in range(1, highest + 1):
        signal = [table[frequency * index % period] for index in range(period)]
        check(sum(signal) == 0, 'nonzero signal mean')
        shifts = [signal[start:] + signal[:start] for start in range(period)]
        corr = [sum(first * second for first, second in zip(signal, shift)) for shift in shifts]
        check(corr[0] > 0 and sum(corr) == 0, 'correlation normalization')
        for first, left in enumerate(shifts):
            for second, right in enumerate(shifts):
                check(sum(val * other for val, other in zip(left, right)) == corr[(first-second) % period],
                      'cyclic Gram identity')
        rows.append(corr[:size+1])
    return rows


def vertices(rows, coefficients, size, threshold):
    scale = 1
    for row in rows:
        scale *= row[0]
    factors = list(zip(*[[val * (scale // row[0]) for val in row] for row in rows]))
    empty = (0,) * DIMENSION
    terms = {empty: UNITS * factorial(DIMENSION)}
    for name, coeff in coefficients.items():
        word = tuple(sorted(map(int, name.zfill(DIMENSION))))
        check(word not in terms and len(word) == DIMENSION, 'invalid word')
        for count in Counter(word).values():
            coeff *= factorial(count)
        terms[word] = coeff
    band = {}
    count = 0
    unit = factorial(DIMENSION) * scale ** DIMENSION

    def visit(prefix, weights, norm):
        nonlocal count
        start = prefix[-1] if prefix else 0
        if len(prefix) == DIMENSION - 1:
            tail = [(word[0], weight) for word, weight in weights.items()]
            for last in range(start, size+1):
                point = prefix + (last,)
                value = sum(weight * factors[last][letter] for letter, weight in tail)
                delta = threshold - UNITS * (norm + last * last)
                if delta <= 0:
                    check(value <= 0, ('exterior vertex', point))
                if abs(delta) <= UNITS * DIMENSION * (2 * size - 1):
                    band[point] = (delta, value)
                if last == 0:
                    check(value == unit * (UNITS + sum(coefficients.values())), 'origin')
                count += 1
            return
        for index in range(start, size+1):
            reduced = defaultdict(int)
            for word, weight in weights.items():
                for place, letter in enumerate(word):
                    if place == 0 or letter != word[place-1]:
                        reduced[word[:place] + word[place+1:]] += weight * factors[index][letter]
            visit(prefix + (index,), reduced, norm + index * index)

    visit((), terms, 0)
    check(count == comb(size + DIMENSION, DIMENSION), 'vertex coverage')
    return band


def check_boxes(size, threshold, band):
    masks = list(product((0, 1), repeat=DIMENSION))
    interior = boundary = exterior = 0
    for box in combinations_with_replacement(range(size), DIMENSION):
        low = sum(index * index for index in box)
        high = low + 2 * sum(box) + DIMENSION
        if UNITS * low >= threshold:
            exterior += 1
        elif UNITS * high < threshold:
            interior += 1
        else:
            boundary += 1
            corners = [band[tuple(sorted(coord + bit for coord, bit in zip(box, mask)))]
                       for mask in masks]
            num, den = 0, 1
            for delta, value in corners:
                if delta > 0 and value * den > num * delta:
                    num, den = value, delta
            check(all(value * den <= num * delta for delta, value in corners), ('boundary', box))
    check(interior + boundary + exterior == comb(size + DIMENSION - 1, DIMENSION), 'box coverage')
    return interior, boundary, exterior


def fourier_test(data, record, minimum):
    size, level = record['M'], record['s10000']
    check(type(size) is int and size >= 2 and type(level) is int and level > 0, 'mesh')
    coeffs = record['coefficients']
    check(all(name and len(name) <= DIMENSION and set(name) <= set('123') and
              type(value) is int and value >= 0 for name, value in coeffs.items()), 'coefficients')
    origin = UNITS + sum(coeffs.values())
    check(origin < UNITS * minimum, 'Delsarte bound')
    rows = correlations(data['samples'][str(size)], size, int(max(''.join(coeffs))))
    threshold = level * size ** 2
    band = vertices(rows, coeffs, size, threshold)
    counts = check_boxes(size, threshold, band)
    print(f"N={record['N']} M={size} s={level}/{UNITS} F(0)={origin}/{UNITS} boxes={counts}")
    return Fraction(level, UNITS)


def upper(squared):
    return 1 + isqrt(10 ** 12 * squared.numerator // squared.denominator)


def main():
    data = json.loads(Path(__file__).with_name('certificate.json').read_text(encoding='utf-8'))
    records = data['witnesses']
    check([record['N'] for record in records] == list(range(21, 27)), 'coverage')
    for record in records:
        number = record['N']
        level = fourier_test(data, record, number)
        cubic = 4 * number ** 2 * (level / 8) ** 5
        deformed = cubic * Fraction(2501, 2500) ** 10
        check(cubic < Fraction(998, 1000) ** 2 and deformed < Fraction(9997, 10000) ** 2,
              'density bound')
        print(f'  ratio < {upper(cubic)}/1000000 cubic; < {upper(deformed)}/1000000 deformed', flush=True)
    print('PASS: N=21..26; density/D5 < 998/1000 cubic; < 9997/10000 for ||B|| <= 2501/2500')


if __name__ == '__main__':
    main()
