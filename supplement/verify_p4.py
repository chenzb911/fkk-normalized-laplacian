"""Exact finite verifier for the Faught--Kempton--Knudson normalized gap.
Run with Python >=3.10, e.g. python3 verify_p4.py 5 13.
"""
from itertools import combinations, combinations_with_replacement
from sys import argv


def is_positive_definite(matrix):
    """Sylvester's criterion, using exact integer Bareiss elimination."""
    n = len(matrix)
    previous = 1
    for col, row in enumerate(matrix):
        determinant = row[col]
        if determinant <= 0:
            return False
        for i in range(col + 1, n):
            line = matrix[i]
            cross = row[i]
            for j in range(i, n):
                numerator = determinant * line[j] - cross * row[j]
                quotient, remainder = divmod(numerator, previous)
                if remainder:
                    raise ArithmeticError('nonexact Bareiss division')
                line[j] = quotient
        previous = determinant
    return True


def certify(n, colors, pairs, color):
    # 'undecided' pairs contribute -Q to the lower matrix.
    matrix = [[0] * n for _ in range(n)]
    weight = [0] * n
    for (i, j), state in zip(pairs, colors):
        if state == color:
            entry, diag = 1 - n, n - 3
        elif state == -1:
            entry, diag = -1, -1
        else:
            continue
        matrix[i][j] += entry
        matrix[i][i] += diag
        matrix[j][j] += diag
        weight[i] += 1
        weight[j] += 1
    for i in range(n):
        for j in range(i, n):
            matrix[i][j] += weight[i] * weight[j]
    return is_positive_definite(matrix)


def verify(n):
    pairs = list(combinations(range(n), 2))
    pair_index = {pair: k for k, pair in enumerate(pairs)}
    # The fixed path is 0--1--2--3. An outside vertex sees at least one
    # of 1,2 and at most one of 0,3. The mask has bit j for neighbor j.
    types = [mask for mask in range(16) if mask & 6 and mask & 9 != 9]
    if len(types) != 9:
        raise ArithmeticError("wrong number of types")
    counts = [0, 0, 0]
    for masks in combinations_with_replacement(types, n - 4):
        counts[0] += 1
        colors = [-1] * len(pairs)
        for k, (i, j) in enumerate(pairs):
            if j < 4:
                colors[k] = int(j == i + 1)
            elif i < 4:
                colors[k] = (masks[j - 4] >> i) & 1
        free = list(combinations(range(4, n), 2))
        free.sort(key=lambda ij: min(masks[ij[0]-4].bit_count(), masks[ij[1]-4].bit_count()))
        order = [pair_index[e] for e in free]

        def visit(depth):
            counts[1] += 1
            if certify(n, colors, pairs, 1) or certify(n, colors, pairs, 0):
                counts[2] += 1
                return
            if depth == len(order):
                raise ArithmeticError(f"unresolved graph at n={n}: {colors}")
            k = order[depth]
            for color in (0, 1):
                colors[k] = color
                visit(depth + 1)
            colors[k] = -1

        visit(0)
    print(n, *counts, flush=True)


if __name__ == '__main__':
    lo, hi = map(int, argv[1:])
    for n in range(lo, hi+1):
        verify(n)
