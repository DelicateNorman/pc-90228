"""Finite controls for PC-90228, not a capacity checker."""

from fractions import Fraction as Q
from itertools import product, combinations_with_replacement
from math import sqrt, log2, exp, comb
import numpy as np

rng = np.random.default_rng(90228)
eye = np.eye
kron = np.kron


def proj(v):
    return np.outer(v, v.conj())


def adj(v):
    return v.conj().T


def random(n):
    x = rng.normal(size=n) + 1j * rng.normal(size=n)
    return x / np.linalg.norm(x)


def near(a, b):
    assert np.max(np.abs(a - b)) < 1e-9


def h(x):
    s = np.linalg.eigvalsh(x)
    assert min(s) > -1e-9
    s = s[s > 1e-12]
    return -s @ np.log2(s)


def reduce(x, dims, keep):
    perm = tuple(keep) + tuple(i for i in range(len(dims)) if i not in keep)
    n = len(dims)
    v = x.reshape(dims + dims).transpose(perm + tuple(n + i for i in perm))
    a = int(np.prod([dims[i] for i in keep]))
    b = x.shape[0] // a
    return np.trace(v.reshape(a, b, a, b), axis1=1, axis2=3)


def inclusion(d, k):
    # Occupation coefficients from removing one particle.
    env = list(combinations_with_replacement(range(d), k - 1))
    src = list(combinations_with_replacement(range(d), k))
    v = np.zeros((d, len(env), len(src)))
    for j, x in enumerate(src):
        for b in set(x):
            rest = list(x)
            rest.remove(b)
            v[b, env.index(tuple(rest)), j] = sqrt(x.count(b) / k)
    v = v.reshape(d * len(env), -1)
    near(adj(v) @ v, eye(len(src)))
    return v @ adj(v) / len(src), env


def formula(d, k):
    z, env = inclusion(d, k)
    e = len(env)
    near(reduce(z, [d, e], [1]), eye(e) / e)
    floor = log2(d + k - 1) - k * log2(k) / (d + k - 1)
    assert floor < log2(d)

    def output(t):
        return e * reduce(kron(eye(d), t.T) @ z, [d, e], [0])

    def direct(t):
        if k == 2:
            one = t
        else:
            # Reconstruct the environment occupation basis in ordinary tensor coordinates.
            a = np.zeros((d ** (k - 1), e))
            for i, x in enumerate(product(range(d), repeat=k - 1)):
                a[i, env.index(tuple(sorted(x)))] = 1
            a /= np.linalg.norm(a, axis=0)
            one = reduce(a @ t @ adj(a), [d] * (k - 1), [0])
        return (eye(d) * np.trace(t) + (k - 1) * one.T) / (d + k - 1)

    for j in range(10):
        t = proj(random(e))
        near(output(t), direct(t))
        assert h(output(t)) >= floor - 1e-9
        if j == 0:
            assert np.linalg.norm(output(t) - direct(t.T)) > 1e-5
    near(h(output(proj(eye(e)[0]))), floor)
    # Joint environment measurement, including a maximally entangled effect.
    state = (
        kron(z, z)
        .reshape(d, e, d, e, d, e, d, e)
        .transpose(0, 2, 1, 3, 4, 6, 5, 7)
        .reshape(d * d, e * e, d * d, e * e)
    )
    for vec in [eye(e).ravel() / sqrt(e), random(e * e), np.kron(eye(e)[0], eye(e)[0])]:
        out = e**2 * np.einsum("p,ipjq,q->ij", vec, state, vec.conj())
        near(np.trace(out), 1)
        assert h(out) >= 2 * floor - 1e-9
    near(h(out), 2 * floor)
    return floor


def predict():
    x = np.array([[0, 1], [1, 0]])
    z = np.diag([1, -1])
    y = 1j * x @ z
    basis = [
        eye(2),
        np.array([[1, 1], [1, -1]]) / sqrt(2),
        np.array([[1, 1], [1j, -1j]]) / sqrt(2),
    ]
    pairs = [np.stack([kron(u, u) for u in b.T], axis=1) for b in basis]
    mismatch = [eye(4) - v @ adj(v) for v in pairs]
    # Phase-coherent signals inside three different repeated-letter spaces.
    states = [proj(kron(v, v) @ np.array([1, 0, 0, 1j]) / sqrt(2)) for v in pairs]
    mean = sum(states) / len(states)
    assert (
        np.linalg.norm(
            mean - kron(reduce(mean, [4, 4], [0]), reduce(mean, [4, 4], [1]))
        )
        > 0.1
    )
    p = 0.25
    sampled = []
    for a, b in product([eye(2), x, y, z], repeat=2):
        g = kron(a, b) / 2
        for val in (-0.5, 0.5):
            povm = (eye(4) + 4 * val * g) / 32
            scores = np.array([16 * val * np.trace(g @ f).real for f in mismatch])
            sampled.append((p * povm, scores))
    near(sum(a for a, _ in sampled), p * eye(4))
    for idx, f in enumerate(mismatch):
        near(sum(a * s[idx] for a, s in sampled), p * f)
        near(np.trace(kron(f, eye(4)) @ states[idx]), 0)
    # All two-site transcripts, plus virtual unsampled tests. Recompute
    # the distribution of the postselection statistic from full matrix effects.
    options = [((1 - p) * eye(4), None)] + sampled
    rate = 0.03
    mass = 0.0
    moment = np.zeros(3)
    gaps = np.zeros(3)
    real = estimated = maxgap = 0.0
    for (a, sa), (b, sb) in product(options, repeat=2):
        joint = kron(a, b)
        prob = np.trace(mean @ joint).real
        if prob < 1e-14:
            continue
        mass += prob
        est = (
            (1 - p) / (2 * p) * sum((s for s in (sa, sb) if s is not None), np.zeros(3))
        )
        r = []
        for idx, f in enumerate(mismatch):
            virt = np.zeros_like(joint, dtype=complex)
            if sa is None:
                virt += kron((1 - p) * f, b)
            if sb is None:
                virt += kron(a, (1 - p) * f)
            r.append(np.trace(mean @ virt).real / (2 * prob))
        r = np.array(r)
        assert min(r) > -1e-9 and max(r) < 1 + 1e-9
        j = est.argmin()
        estimated += prob * est[j]
        real += prob * r[j]
        gaps += prob * (r - est)
        maxgap += prob * max(r - est)
        moment += prob * np.exp(2 * rate * (r - est))
    near(mass, 1)
    near(gaps, 0)
    assert estimated <= 1e-9 and real - estimated <= maxgap + 1e-9
    for idx, f in enumerate(mismatch):
        h1 = sum(a * exp(-rate * (1 - p) * s[idx] / p) for a, s in sampled) + (
            1 - p
        ) * (eye(4) + (exp(rate) - 1) * f)
        bound = max(1, max(abs(s[idx]) * (1 - p) / p for a, s in sampled))
        actual = np.trace(mean @ kron(h1, h1)).real
        assert moment[idx] <= actual + 1e-9 <= exp((rate * bound) ** 2) + 2e-9
    print(
        "Sampling transcripts:",
        len(options) ** 2,
        "expected residual and maximal gap:",
        round(real, 7),
        round(maxgap, 7),
    )


def pinch():
    # B,C,R, with R a spectator. Include mismatch endpoints and
    # conditional mutual information loss for a binary classical ensemble.
    pf = kron(np.diag([1, 0, 0, 1]), eye(3))
    z = kron(np.diag([1, -1]), eye(3))

    def trace_dist(a, b):
        return abs(np.linalg.eigvalsh(a - b)).sum() / 2

    def g(a):
        return 0 if a == 0 else a * log2(a)

    count = 0
    for rate in (0.0, 1e-5, 0.03, 0.5, 1.0):
        for _ in range(10):
            raw = []
            pin = []
            for _ in range(2):
                u, v = pf @ random(12), (eye(12) - pf) @ random(12)
                w = sqrt(1 - rate) * u / np.linalg.norm(u) + sqrt(
                    rate
                ) * v / np.linalg.norm(v)
                a = reduce(proj(w), [2, 2, 3], [0, 2])
                b = (a + z @ a @ z) / 2
                near(reduce(a, [2, 3], [1]), reduce(b, [2, 3], [1]))
                assert trace_dist(a, b) <= 2 * sqrt(rate) + 1e-9
                raw.append(a)
                pin.append(b)

            def chi(xs):
                return h(sum(xs) / 2) - sum(map(h, xs)) / 2

            t = min(1, 2 * sqrt(rate))
            assert -1e-9 <= chi(raw) - chi(pin) <= 2 * (2 * t + g(1 + t) - g(t)) + 1e-9
            count += 1
    print("Pinching/Holevo comparisons:", count)
    # Permutation symmetry alone does not imply predictability.
    for d in range(2, 9):
        assert 1 - Q(d, comb(d + 1, 2)) == Q(d - 1, d + 1)
        assert Q(d - 1, d + 1) >= Q(1, 3)


if __name__ == "__main__":
    for d, k in ((2, 2), (2, 3), (3, 2), (3, 3), (2, 4)):
        print(f"d={d}, k={k}, cost={formula(d, k):.10f}")
    print("50 single-site contractions; 15 two-use tests; transpose control rejected.")
    predict()
    pinch()
