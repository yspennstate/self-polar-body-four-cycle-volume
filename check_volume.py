#!/usr/bin/env python3
"""Exact real-coordinate checks for the self-polar body volume counterexample."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, permutations
from math import comb, prod


def add(*polynomials):
    terms = defaultdict(int)
    for polynomial in polynomials:
        for powers, coefficient in polynomial.items():
            terms[powers] += coefficient
    return {powers: coefficient for powers, coefficient in terms.items() if coefficient}


def scale(coefficient, polynomial):
    return {powers: coefficient * value for powers, value in polynomial.items() if coefficient}


def multiply(left, right):
    terms = defaultdict(int)
    for a, p in left.items():
        for b, q in right.items():
            terms[tuple(i + j for i, j in zip(a, b))] += p * q
    return {powers: coefficient for powers, coefficient in terms.items() if coefficient}


def derivative(polynomial, index):
    terms = {}
    for powers, coefficient in polynomial.items():
        if powers[index]:
            result = list(powers)
            result[index] -= 1
            terms[tuple(result)] = coefficient * powers[index]
    return terms


def sphere_hessian(numerator, dimension, radial_exponent):
    """Hessian of P/r^s at r=1, with s=radial_exponent."""
    indices = range(dimension)
    coordinates = [{tuple(int(i == j) for j in indices): 1} for i in indices]
    gradient = [derivative(numerator, i) for i in indices]
    s = radial_exponent
    return [
        [
            add(
                derivative(gradient[i], j),
                scale(-s, multiply(coordinates[i], gradient[j])),
                scale(-s, multiply(coordinates[j], gradient[i])),
                scale(s * (s + 2), multiply(numerator, multiply(coordinates[i], coordinates[j]))),
                scale(-s * int(i == j), numerator),
            )
            for j in indices
        ]
        for i in indices
    ]


def rotate_rows(matrix):
    rotated = []
    for i in range(0, len(matrix), 2):
        rotated.extend(([scale(-1, polynomial) for polynomial in matrix[i + 1]], matrix[i]))
    return rotated


def second_coefficient(matrix):
    minors = []
    for i, j in combinations(range(len(matrix)), 2):
        minors.extend(
            (
                multiply(matrix[i][i], matrix[j][j]),
                scale(-1, multiply(matrix[i][j], matrix[j][i])),
            )
        )
    return add(*minors)


def sphere_monomial_mean(powers):
    if any(power % 2 for power in powers):
        return Fraction(0)
    numerator = prod(prod(range(1, power, 2)) for power in powers)
    dimension = len(powers)
    denominator = prod(dimension + 2 * j for j in range(sum(powers) // 2))
    return Fraction(numerator, denominator)


def real_power(dimension, degree):
    return {
        (degree - 2 * i, 2 * i) + (0,) * (dimension - 2): (-1) ** i * comb(degree, 2 * i)
        for i in range(degree // 2 + 1)
    } if degree else {}


def coefficient(dimension, degree, radial_exponent):
    hessian = sphere_hessian(real_power(dimension, degree), dimension, radial_exponent)
    deficit = add(second_coefficient(rotate_rows(hessian)), scale(-1, second_coefficient(hessian)))
    mean = sum((value * sphere_monomial_mean(powers) for powers, value in deficit.items()), Fraction(0))
    return mean, len(deficit), max((sum(powers) for powers in deficit), default=0)


def evaluate(polynomial, point):
    return sum(value * prod(x**power for x, power in zip(point, powers))
               for powers, value in polynomial.items())


def determinant(matrix):
    result = 0
    for permutation in permutations(range(len(matrix))):
        inversions = sum(a > b for a, b in combinations(permutation, 2))
        result += (-1)**inversions * prod(row[j] for row, j in zip(matrix, permutation))
    return result


def shifted_identity(matrix, parameter):
    return [[int(i == j) + parameter * entry for j, entry in enumerate(row)]
            for i, row in enumerate(matrix)]


def check_local_identity(epsilon):
    hessian = sphere_hessian(real_power(4, 6), 4, 4)
    rotated = rotate_rows(hessian)
    deficit = add(second_coefficient(rotated), scale(-1, second_coefficient(hessian)))
    for point, expected in (
        ((1, 0, 0, 0), -256),
        ((0, 0, 1, 0), 0),
        ((Fraction(1, 2),) * 4, 9),
    ):
        q1, p1, q2, p2 = point
        quarter_turn = (-p1, q1, -p2, q2)
        a = [[evaluate(entry, point) for entry in row] for row in hessian]
        a_at_j = [[evaluate(entry, quarter_turn) for entry in row] for row in hessian]
        ja = [[evaluate(entry, point) for entry in row] for row in rotated]
        local_deficit = evaluate(deficit, point)
        assert local_deficit == expected
        x_jacobian = (determinant(shifted_identity(a, -epsilon)) +
                      determinant(shifted_identity(a_at_j, -epsilon))) / 2
        l_jacobian_div_four = determinant(shifted_identity(ja, epsilon))
        assert l_jacobian_div_four - x_jacobian == epsilon**2 * local_deficit
        label = ",".join(map(str, point))
        print(f"p=({label}), pointwise difference={local_deficit}, averaged Jacobian identity holds")


def main():
    print("Method: exact integer polynomials and rational sphere moments.")
    print("Seed: none. Dimensions: 2 and 4. Numerator degrees: 0, 2, 6.")
    for dimension, degree, radial, expected in (
        (2, 6, 4, Fraction(0)),
        (4, 0, 0, Fraction(0)),
        (4, 2, 0, Fraction(0)),
        (4, 6, 4, Fraction(-32, 7)),
    ):
        mean, terms, degree_bound = coefficient(dimension, degree, radial)
        print(f"d={dimension}, numerator_degree={degree}, radial_exponent={radial}, "
              f"terms={terms}, total_degree={degree_bound}, mean={mean}")
        assert mean == expected, (dimension, degree, mean)

    epsilon = Fraction(1, 10_000)
    tightening = 100 * epsilon**2
    shell = (1 - tightening) ** (-2) - 1
    relative_error = 12 * 100**2 * shell
    assert 100 * epsilon < 1
    assert 0 < relative_error < Fraction(12, 25) < Fraction(32, 7)
    check_local_identity(epsilon)
    print(f"epsilon={epsilon}, epsilon*Hessian_bound={100 * epsilon}, "
          f"relative_error_bound={relative_error} < 12/25 < 32/7")


if __name__ == "__main__":
    main()
