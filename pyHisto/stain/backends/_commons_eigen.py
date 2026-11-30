"""Port of Apache Commons Math 3.6.1 ``EigenDecomposition`` (symmetric path).

QuPath 0.7.0's ``EstimateStainVectors`` uses this solver on the 3x3 OD
covariance.  The *sign* of the returned eigenvectors decides which pixels the
asymmetric percentile pick selects (and whether phi wraps at +-pi), so the
port reproduces the Java code operation by operation:

* ``TriDiagonalTransformer`` (Householder tridiagonalisation, ``transform``
  and ``getQT``), then
* ``EigenDecomposition.findEigenVectors`` (QL with implicit shifts, then a
  selection sort into DECREASING eigenvalue order).

Only plain Python floats (IEEE double, same as Java ``double``) are used so the
arithmetic order matches.  Verified against
``tests/fixtures/stain/commons_math3_eigen.json`` (real commons-math3 output).
"""
from __future__ import annotations

import math

_EPSILON = 2.0 ** -53  # org.apache.commons.math3.util.Precision.EPSILON
_MAX_ITER = 30


def _tridiagonalize(matrix):
    """TriDiagonalTransformer: returns (main, secondary, Q as row lists)."""
    m = len(matrix)
    hh = [[float(v) for v in row] for row in matrix]  # householderVectors
    main = [0.0] * m
    secondary = [0.0] * (m - 1)
    z = [0.0] * m
    for k in range(m - 1):
        hk = hh[k]
        main[k] = hk[k]
        x_norm_sqr = 0.0
        for j in range(k + 1, m):
            c = hk[j]
            x_norm_sqr += c * c
        a = -math.sqrt(x_norm_sqr) if hk[k + 1] > 0 else math.sqrt(x_norm_sqr)
        secondary[k] = a
        if a != 0.0:
            hk[k + 1] -= a
            beta = -1.0 / (a * hk[k + 1])
            for i in range(k + 1, m):
                z[i] = 0.0
            for i in range(k + 1, m):
                hi = hh[i]
                hki = hk[i]
                zi = hi[i] * hki
                for j in range(i + 1, m):
                    hij = hi[j]
                    zi += hij * hk[j]
                    z[j] += hij * hki
                z[i] = beta * (z[i] + zi)
            gamma = 0.0
            for i in range(k + 1, m):
                gamma += z[i] * hk[i]
            gamma *= beta / 2
            for i in range(k + 1, m):
                z[i] -= gamma * hk[i]
            for i in range(k + 1, m):
                hi = hh[i]
                for j in range(i, m):
                    hi[j] -= hk[i] * z[j] + z[i] * hk[j]
    main[m - 1] = hh[m - 1][m - 1]

    # getQT()
    qta = [[0.0] * m for _ in range(m)]
    for k in range(m - 1, 0, -1):
        hk = hh[k - 1]
        qta[k][k] = 1.0
        if hk[k] != 0.0:
            inv = 1.0 / (secondary[k - 1] * hk[k])
            beta = 1.0 / secondary[k - 1]
            qta[k][k] = 1 + beta * hk[k]
            for i in range(k + 1, m):
                qta[k][i] = beta * hk[i]
            for j in range(k + 1, m):
                beta = 0.0
                for i in range(k + 1, m):
                    beta += qta[j][i] * hk[i]
                beta *= inv
                qta[j][k] = beta * hk[k]
                for i in range(k + 1, m):
                    qta[j][i] += beta * hk[i]
    qta[0][0] = 1.0
    q = [[qta[j][i] for j in range(m)] for i in range(m)]  # Q = QT^T
    return main, secondary, q


def commons_math_eigh(matrix):
    """Eigen-decompose a symmetric matrix exactly like commons-math3 3.6.1.

    Returns ``(eigenvalues, eigenvectors)``: eigenvalues as a list in
    decreasing order, eigenvectors as a list of row lists where
    ``eigenvectors[i]`` is ``EigenDecomposition.getEigenvector(i)``.
    """
    main, secondary, z = _tridiagonalize(matrix)
    n = len(main)
    d = [0.0] * n  # realEigenvalues
    e = [0.0] * n
    for i in range(n - 1):
        d[i] = main[i]
        e[i] = secondary[i]
    d[n - 1] = main[n - 1]
    e[n - 1] = 0.0

    max_abs = 0.0
    for i in range(n):
        if abs(d[i]) > max_abs:
            max_abs = abs(d[i])
        if abs(e[i]) > max_abs:
            max_abs = abs(e[i])
    if max_abs != 0:
        for i in range(n):
            if abs(d[i]) <= _EPSILON * max_abs:
                d[i] = 0.0
            if abs(e[i]) <= _EPSILON * max_abs:
                e[i] = 0.0

    for j in range(n):
        its = 0
        while True:
            m = j
            while m < n - 1:
                delta = abs(d[m]) + abs(d[m + 1])
                if abs(e[m]) + delta == delta:
                    break
                m += 1
            if m != j:
                if its == _MAX_ITER:
                    raise ArithmeticError("commons-math eigen: convergence failed")
                its += 1
                q = (d[j + 1] - d[j]) / (2 * e[j])
                t = math.sqrt(1 + q * q)
                if q < 0.0:
                    q = d[m] - d[j] + e[j] / (q - t)
                else:
                    q = d[m] - d[j] + e[j] / (q + t)
                u = 0.0
                s = 1.0
                c = 1.0
                i = m - 1
                while i >= j:
                    p = s * e[i]
                    h = c * e[i]
                    if abs(p) >= abs(q):
                        c = q / p
                        t = math.sqrt(c * c + 1.0)
                        e[i + 1] = p * t
                        s = 1.0 / t
                        c *= s
                    else:
                        s = p / q
                        t = math.sqrt(s * s + 1.0)
                        e[i + 1] = q * t
                        c = 1.0 / t
                        s *= c
                    if e[i + 1] == 0.0:
                        d[i + 1] -= u
                        e[m] = 0.0
                        break
                    q = d[i + 1] - u
                    t = (d[i] - q) * s + 2.0 * c * h
                    u = s * t
                    d[i + 1] = q + u
                    q = c * t - h
                    for ia in range(n):
                        p = z[ia][i + 1]
                        z[ia][i + 1] = s * z[ia][i] + c * p
                        z[ia][i] = c * z[ia][i] - s * p
                    i -= 1
                if t == 0.0 and i >= j:
                    continue
                d[j] -= u
                e[j] = q
                e[m] = 0.0
            if m == j:
                break

    # Sort eigenvalues (and vectors) in decreasing order (selection sort).
    for i in range(n):
        k = i
        p = d[i]
        for jj in range(i + 1, n):
            if d[jj] > p:
                k = jj
                p = d[jj]
        if k != i:
            d[k] = d[i]
            d[i] = p
            for jj in range(n):
                p = z[jj][i]
                z[jj][i] = z[jj][k]
                z[jj][k] = p

    max_abs = 0.0
    for i in range(n):
        if abs(d[i]) > max_abs:
            max_abs = abs(d[i])
    if max_abs != 0.0:
        for i in range(n):
            if abs(d[i]) < _EPSILON * max_abs:
                d[i] = 0.0

    vectors = [[z[jj][i] for jj in range(n)] for i in range(n)]
    return d, vectors
