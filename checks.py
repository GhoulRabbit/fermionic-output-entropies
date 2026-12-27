"""Finite checks for Minimum output Renyi entropies of fermionic product channels.

Run with Python and NumPy. No network access or data files are required.
The full tensor-copy calculation uses ordinary matrix multiplication.
"""
import os
from functools import reduce
from itertools import combinations
from math import sqrt

for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

rng = np.random.default_rng(8520261227)
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.diag([1.0, -1.0]).astype(complex)
orders = (2, 3, 4, 5, 8, np.inf)
residuals = {}


def record(test, value):
    error = np.max(np.abs(value))
    if not np.isfinite(error) or error > 2.e-10:
        raise ArithmeticError(test, error)
    count, worst = residuals.get(test, (0, 0.))
    residuals[test] = count + 1, max(worst, error)


def eye(n):
    return np.eye(n, dtype=complex)


def tensor(factors):
    return reduce(np.kron, factors)


def generators(m):
    return [tensor([Z]*j + [A] + [eye(2)]*(m-j-1))
            for j in range(m) for A in (X, Y)]


def parity(C):
    return 1j**(len(C)//2) * reduce(np.matmul, C)


def density(d, P=None, pure=False):
    shape = (d, 1 if pure else d)
    w = rng.normal(size=shape) + 1j*rng.normal(size=shape)
    if pure and P is not None:
        w = w + P@w
    a = w@w.conj().T
    if not pure and P is not None:
        a += P@a@P
    return a/np.trace(a)


def channel(rho, C, b):
    """Average the sign flips, independently of any moment formula."""
    P = parity(C)
    for c, t in zip(C, b, strict=True):
        f = P@c
        rho = ((1+t)*rho + (1-t)*(f@rho@f.conj().T))/2
    return rho


def entropy(rho, k):
    p = np.linalg.eigvalsh(rho).clip(0, 1)
    if k == np.inf:
        return -np.log2(p[-1])
    return -np.log2(np.sum(p**k))/(k-1)


def binary(x, k):
    return entropy(np.diag([(1+x)/2, (1-x)/2]), k)


def bound(b, k):
    return sum(binary(t*t, k) for t in b)/2


def column(D, t):
    k = len(D)
    L = eye(len(D[0]))
    for q in range(2, k+1, 2):
        for I in combinations(range(k), q):
            L += (-1)**(q//2)*t**q*reduce(np.matmul, [D[j] for j in I])
    R = sqrt(((1+t*t)**k + (1-t*t)**k)/2)
    return L, L/R


def test_rotations():
    # Realize one column independently of the tensor copies. Include odd k.
    for k in range(2, 11):
        D = generators((k+1)//2)[:k]
        J = np.triu(np.ones((k, k)), 1)
        J = J-J.T
        for t in (0., .13, .55, .99, 1.):
            _, U = column(D, t)
            record("unitarity", U.conj().T@U-eye(len(U)))
            T = (eye(k)-t*t*J)@np.linalg.inv(eye(k)+t*t*J)
            for a in range(k):
                new = sum(T[a, j]*D[j] for j in range(k))
                record("Cayley conjugation", U.conj().T@D[a]@U-new)
            u = (1-t*t)/(1+t*t)
            row = np.array([u+u**(k-1)] +
                           [-(1-u*u)*u**j for j in range(k-1)])/(1+u**k)
            record("first row", row-T[0])


def test_replica_moments():
    sizes = [(1, k) for k in range(2, 8)] + [(2, 2), (2, 3), (2, 4),
                                            (3, 2), (4, 2)]
    for m, k in sizes:
        C = generators(m)
        P = parity(C)
        d = len(P)
        b = rng.uniform(size=2*m)
        for trial in range(3):
            rho = density(d, P, pure=(trial == 1))
            if trial == 2:
                b[:2] = [0., 1.]
            state = tensor([rho]*k)
            out = channel(rho, C, b)
            V = eye(d**k)
            for c, t in zip(C, b, strict=True):
                D = [tensor([P]*j + [c] + [eye(d)]*(k-j-1)) for j in range(k)]
                L, _ = column(D, t)
                V = V@L
            direct = np.trace(np.linalg.matrix_power(out, k))
            record("replica moment", np.trace(state@V)/d**(k-1)-direct)


def test_inequalities():
    slacks = []
    for trial in range(160):
        m = int(rng.integers(1, 5))
        C = generators(m)
        P = parity(C)
        b = rng.uniform(size=2*m)
        if trial % 3 == 1:
            b[:2] = [1., 0.]
        if trial % 3 == 2:
            b[1::2] = b[::2]
        for physical in (True, False):
            rho = density(2**m, P if physical else None, pure=(trial % 2 == 0))
            out = channel(rho, C, b)
            sq = channel(rho, C, np.sqrt(b))
            record("square-root channel", np.trace(sq@sq)-np.trace(out@rho))
            for k in orders:
                slack = entropy(out, k)-bound(b, k)+(0. if physical else .5)
                if not np.isfinite(slack) or slack < -2.e-10:
                    raise ArithmeticError("lower bound", trial, k, slack)
                slacks.append(slack)
    print(f"Entropy lower bounds: {len(slacks)} tests, "
          f"minimum slack {min(slacks):.3g} bits")


def word(C, I):
    return reduce(np.matmul, [C[i] for i in I], eye(len(C[0])))


def test_embedding():
    for m in range(1, 4):
        C = generators(m)
        F = generators(m+1)
        A = [1j*F[0]@f for f in F[1:-1]]
        basis = [(word(C, I), word(A, I))
                 for r in range(2*m+1) for I in combinations(range(2*m), r)]

        def lift(rho):
            return sum(np.vdot(u, rho)*v for u, v in basis)/2**(m+1)

        for trial in range(8):
            b = rng.uniform(size=2*m)
            if trial % 2:
                b[:2] = [1., 0.]
            big = [1., *b, 0.]
            r = density(2**m, pure=(trial % 3 == 0))
            out = channel(r, C, b)
            R = channel(lift(r), F, big)
            record("intertwining", R-lift(out))
            record("duplicated spectrum",
                   np.linalg.eigvalsh(R)-np.repeat(np.linalg.eigvalsh(out)/2, 2))
            sigma = density(2**(m+1), parity(F), pure=(trial % 3 == 1))
            pulled = sum(np.vdot(v, sigma)*u for u, v in basis)/2**m
            record("pullback trace", np.trace(pulled)-1)
            record("pullback positivity", min(0., np.linalg.eigvalsh(pulled)[0]))
            record("reverse output", channel(sigma, F, big)
                   - lift(channel(pulled, C, b)))


def test_attainment():
    # Across two uses pair the identical generators rather than adjacent ones.
    for m in range(1, 4):
        C = generators(2*m)
        I = eye(4**m)
        state = I
        for j in range(2*m):
            state = state@(I+1j*C[j]@C[j+2*m])/2
        record("pair projection", state@state-state)
        record("pair trace", np.trace(state)-1)
        for trial in range(6):
            b = rng.uniform(size=2*m)
            if trial % 2:
                b[:2] = [0., 1.]
            out = channel(state, C, list(b)*2)
            for k in orders:
                record("two-use attainment", entropy(out, k)-2*bound(b, k))
    # Non-Gaussian pure ideal class, one noisy pair, mixed zero class.
    v = np.zeros(16)
    v[[0, -1]] = sqrt(.5)
    rho = tensor([np.outer(v, v), np.diag([0., 1.]), np.diag([.37, .63])])
    b = [1.]*8 + [.55]*2 + [0.]*2
    out = channel(rho, generators(6), b)
    for k in orders:
        record("endpoint classes", entropy(out, k)-bound(b, k))
    for b in [[1., 0.], [1., .4, .4, 0.], [1.]*3+[.8]*2+[0.]*3]:
        C = generators(len(b)//2)
        I = eye(len(C[0]))
        rho = (I+C[0])/2
        for j in range(1, len(b)-1, 2):
            rho = rho@(I+1j*C[j]@C[j+1])/2
        out = channel(rho, C, b)
        for k in orders:
            record("unrestricted attainment", entropy(out, k)-bound(b, k)+.5)
    # Distinguish concatenating the list from tensoring two qubit channels.
    C = generators(2)
    r = (eye(4)+1j*C[0]@C[2])/4
    car = channel(r, C, [1., 0., 1., 0.])
    qubit = sum(tensor([a, b])@r@tensor([a, b])/4
                for a in (eye(2), X) for b in (eye(2), X))
    record("CAR entropy", entropy(car, 2)-1)
    record("ordinary tensor entropy", entropy(qubit, 2)-2)


def binary_vectors(m):
    return ((np.arange(2**m)[:, None] >> np.arange(m)) & 1).astype(int)


def shannon(p):
    return -np.sum(p*np.log2(np.maximum(p, 1.e-300)), axis=-1)


def bit_h(t):
    return shannon(np.stack([(1+t)/2, (1-t)/2], axis=-1))


def syndrome_table(m, A, law, masks):
    """Rows are the distributions of independent X and X' in each trial."""
    vectors = binary_vectors(m)
    image = ((vectors @ A.T) % 2) @ (1 << np.arange(m))
    # For an output y and second input z, the first input must be y + A z.
    return np.einsum("ij,ikj->ik", law[:, 1, :],
                     law[:, 0, masks[:, None] ^ image[None, :]])


def equality_pattern(A, bias):
    """Test the three-block form in the original row and column orders."""
    left = bias[:, 0, :]
    right = bias[:, 1, :]
    same = (np.sort(left, axis=1) == np.sort(right, axis=1)).all(axis=1)
    permitted = ((left[:, :, None] == 0.) |
                 (right[:, None, :] == 1.) |
                 (left[:, :, None] == right[:, None, :]))
    valid = (permitted | (A == 0)).all(axis=(1, 2))
    interior = ((right > 0.) & (right < 1.)).astype(int)
    degrees = interior@A.T
    single = ((left == 0.) | (left == 1.) | (degrees == 1)).all(axis=1)
    return same & valid & single


def test_binary_entropy():
    # Compare the derivative formula with a central difference in t.
    t = np.linspace(.0005, .9995, 1000)
    eps = 1.e-6
    alpha = t*np.arctanh(t*t)/np.arctanh(t)
    fd = ((bit_h((t+eps)**2)-bit_h((t-eps)**2))
          / (bit_h(t+eps)-bit_h(t-eps)))
    if np.any(np.diff(alpha) <= 0) or np.max(np.abs(fd-2*alpha)) > 2.e-6:
        raise ArithmeticError("binary slopes")
    print(f"Binary slopes: {len(t)} tests, maximum finite-difference "
          f"error {np.max(np.abs(fd-2*alpha)):.3g}")
    # All invertible 3 by 3 binary matrices and all four-point bias lists.
    m = 3
    masks = np.arange(2**m)
    bits = binary_vectors(m)
    values = np.array([0., .23, .67, 1.])
    bias = values[np.indices((4,)*(2*m)).reshape(2*m, -1).T].reshape(-1, 2, m)
    laws = np.prod((1+bias[:, :, None, :]*(1-2*bits))/2, axis=-1)
    target = bit_h(bias**2).sum(axis=(1, 2))/2
    count, orth_count, worst = 0, 0, 0.
    for A in binary_vectors(m*m).reshape(-1, m, m):
        if len(np.unique(((bits@A.T) % 2) @ (1 << np.arange(m)))) != 2**m:
            continue
        out = syndrome_table(m, A, laws, masks)
        gap = shannon(out)-target
        if not np.isfinite(gap).all() or gap.min() < -2.e-10:
            raise ArithmeticError("binary entropy bound", A, gap.min())
        worst = min(worst, gap.min())
        count += len(gap)
        if np.any(equality_pattern(A, bias) != (np.abs(gap) < 1.e-10)):
            raise ArithmeticError("binary equality", A)
        if np.array_equal(A@A.T % 2, np.eye(m)):
            orth_count += len(gap)
    if count != 168*4**6 or orth_count != 6*4**6:
        raise ArithmeticError("matrix enumeration")
    print(f"Binary entropy bound: {count} tests, minimum slack {worst:.3g} bits")
    print(f"Three-dimensional orthogonal equality: {orth_count} tests")
    # Test the non-orthogonal equality criterion in dimension four.
    from itertools import combinations_with_replacement
    m = 4
    masks = np.arange(2**m)
    bits = binary_vectors(m)
    a = np.array(list(combinations_with_replacement((1., .75, .25, 0.), m)))
    bias = np.stack([a, a], axis=1)
    laws = np.prod((1+bias[:, :, None, :]*(1-2*bits))/2, axis=-1)
    target = bit_h(a**2).sum(axis=1)
    count, equal_count = 0, 0
    for A in binary_vectors(m*m).reshape(-1, m, m):
        if len(np.unique(((bits@A.T) % 2) @ (1 << np.arange(m)))) != 2**m:
            continue
        gap = shannon(syndrome_table(m, A, laws, masks))-target
        if not np.isfinite(gap).all() or gap.min() < -2.e-10:
            raise ArithmeticError("dimension-four entropy bound", A, gap.min())
        match = equality_pattern(A, bias)
        if np.any(match != (np.abs(gap) < 1.e-10)):
            raise ArithmeticError("dimension-four equality", A)
        count += len(gap)
        equal_count += int(np.sum(match))
    if count != 20160*35 or equal_count != 51168:
        raise ArithmeticError("dimension-four count")
    print(f"Four-dimensional equality: {count} tests, {equal_count} equalities")
    # Orthogonal blocks with nonsingleton rows, four or more bits.
    other = 0
    for m in (4, 6, 8):
        masks = np.arange(2**m)
        bits = binary_vectors(m)
        A = (np.ones((m, m), int)-np.eye(m, dtype=int))
        if m >= 6:
            A[4:, :] = 0
            A[:, 4:] = 0
            A[4:, 4:] = np.eye(m-4, dtype=int)
        R = rng.permutation(m)
        C = rng.permutation(m)
        A = A[R, :][:, C]
        if not np.array_equal(A@A.T % 2, np.eye(m)):
            raise ArithmeticError("orthogonality")
        for trial in range(12):
            a = rng.uniform(.15, .85, size=m)
            if trial % 3 == 0:
                a[:4] = 1.
            if trial % 3 == 1:
                a[:4] = 0.
            a = np.stack((a[R], a[C]))
            law = np.prod((1+a[:, None, :]*(1-2*bits))/2, axis=-1)
            out = syndrome_table(m, A, law[None, ...], masks)[0]
            gap = shannon(out)-bit_h(a**2).sum()/2
            equal = trial % 3 != 2
            if not np.isfinite(gap) or gap < -2.e-10 or (gap < 1.e-10) != equal:
                raise ArithmeticError("orthogonal equality", m, trial, gap)
            other += 1
    print(f"Larger orthogonal equality checks: {other} tests")


def test_stabilizer_output():
    # The non-Gaussian four-mode example and exact endpoint cases.
    m = 4
    masks = np.arange(2**m)
    bits = binary_vectors(m)
    C = generators(m)
    A = np.ones((m, m), int)-np.eye(m, dtype=int)
    L = np.concatenate([np.eye(m, dtype=int), A], axis=1)
    rho = eye(2**m)
    for row in L:
        S = np.flatnonzero(row)
        sign = 1j**(len(S)//2)
        rho = rho@(eye(2**m)+sign*word(C, S))/2
    record("stabilizer trace", np.trace(rho)-1)
    record("stabilizer purity", rho@rho-rho)
    for i, j in combinations(range(2*m), 2):
        record("zero covariance", np.trace(rho@C[i]@C[j]))
    for trial in range(24):
        a = rng.uniform(size=(2, m))
        if trial < 2:
            a.fill(trial)
        if trial == 2:
            a.fill(.5)
        law = np.prod((1+a[:, None, :]*(1-2*bits))/2, axis=-1)
        p = syndrome_table(m, A, law[None, ...], masks)[0]
        state = channel(rho, C, a.ravel())
        spectrum = np.linalg.eigvalsh(state)
        record("syndrome spectrum", spectrum-np.sort(p))
        record("syndrome entropy", shannon(spectrum.clip(0, 1))-shannon(p))


if __name__ == "__main__":
    test_rotations()
    test_replica_moments()
    test_inequalities()
    test_embedding()
    test_attainment()
    test_binary_entropy()
    test_stabilizer_output()
    print("Absolute residuals")
    for label, (count, worst) in residuals.items():
        print(f"{label:27} {count:4} tests  max {worst:.3g}")
    print("All checks passed.")
