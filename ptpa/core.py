"""Exact small-scale model of a programmable temporal-pixel array (PTPA).

A single-photon wavepacket is discretised into ``N`` temporal pixels.
The input envelope has rational amplitudes ``a_j``; the array imprints a
phase profile ``phi_j = 2*pi*e_j/M`` (``e_j`` in ``Z_M``) and the
spectral probability in bin ``k`` is

    p_k = |sum_j a_j exp(i phi_j) exp(-2 pi i j k / N)|^2 / (N sum_j a_j^2)

(the unitary DFT convention).  Phase-only shaping is lossless:
``sum_k p_k = 1`` for every profile, unlike spectral filtering.

All arithmetic is exact.  With ``N`` in {4, 8} and ``M`` in {1, 2, 4, 8}
every phasor is a power of ``z = exp(i pi/4)``, so amplitudes live in
``Z[z]`` with ``z^4 = -1`` (basis ``1, z, z^2, z^3``) and every
probability / visibility / crosstalk is an element ``a + b*sqrt(2)`` of
``Q(sqrt(2))`` with rational ``a, b`` -- the :class:`Quad` type below.
Floats appear only when printing.
"""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import factorial

__all__ = [
    "Quad", "spectrum", "overlap2", "census_spectra", "best_l1",
    "visibility_values", "filter_throughput", "welch_bound",
    "greedy_codebook", "phase_noise_visibility", "phase_noise_purity",
    "switching_visibility", "beat_visibility", "max_concentration",
    "ramp", "walsh_codes",
]


class Quad:
    """Exact element ``a + b*sqrt(2)`` of Q(sqrt(2)), a, b Fractions."""

    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a = F(a)
        self.b = F(b)

    def __add__(self, other):
        other = other if isinstance(other, Quad) else Quad(other)
        return Quad(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return Quad(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-other if isinstance(other, Quad) else Quad(-other))

    def __rsub__(self, other):
        return Quad(other) - self

    def __mul__(self, other):
        if isinstance(other, Quad):
            return Quad(self.a * other.a + 2 * self.b * other.b,
                        self.a * other.b + self.b * other.a)
        return Quad(self.a * other, self.b * other)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, Quad):
            den = other.a * other.a - 2 * other.b * other.b
            num = self * Quad(other.a, -other.b)
            return Quad(num.a / den, num.b / den)
        return Quad(self.a / other, self.b / other)

    def sign(self):
        """Exact sign: compare a^2 with 2 b^2 when a, b have opposite signs."""
        if self.b == 0:
            return (self.a > 0) - (self.a < 0)
        if self.a == 0:
            return (self.b > 0) - (self.b < 0)
        if (self.a > 0) == (self.b > 0):
            return 1 if self.a > 0 else -1
        cmp_sq = (self.a * self.a > 2 * self.b * self.b) - \
                 (self.a * self.a < 2 * self.b * self.b)
        return cmp_sq if self.a > 0 else -cmp_sq

    def __eq__(self, other):
        other = other if isinstance(other, Quad) else Quad(other)
        return self.a == other.a and self.b == other.b

    def __lt__(self, other):
        return (self - other).sign() < 0

    def __le__(self, other):
        return (self - other).sign() <= 0

    def __gt__(self, other):
        return (self - other).sign() > 0

    def __ge__(self, other):
        return (self - other).sign() >= 0

    def __abs__(self):
        return self if self.sign() >= 0 else -self

    def __hash__(self):
        return hash((self.a, self.b))

    def __float__(self):
        return float(self.a) + float(self.b) * 2 ** 0.5

    def __repr__(self):
        if self.b == 0:
            return f"Quad({self.a})"
        return f"Quad({self.a} {'+' if self.b > 0 else '-'} {abs(self.b)}*sqrt2)"


# --- amplitudes in Z[z], z = exp(i pi/4), basis (1, z, z^2, z^3), z^4 = -1

def _zpow(e):
    """z^e as a basis tuple with integer entries."""
    e %= 8
    if e < 4:
        t = [0, 0, 0, 0]
        t[e] = 1
        return tuple(t)
    t = [0, 0, 0, 0]
    t[e - 4] = -1
    return tuple(t)


def _abs2(u):
    """|u|^2 as a Quad, closed form in the basis coefficients.

    u = c0 + c1 z + c2 z^2 + c3 z^3 has real part c0 + (c1-c3)/sqrt(2)
    and imaginary part c2 + (c1+c3)/sqrt(2), hence
    |u|^2 = (c0^2+c1^2+c2^2+c3^2) + sqrt(2) (c0(c1-c3) + c2(c1+c3)).
    """
    c0, c1, c2, c3 = u
    return Quad(c0 * c0 + c1 * c1 + c2 * c2 + c3 * c3,
                c0 * (c1 - c3) + c2 * (c1 + c3))


_ZPOW = [_zpow(e) for e in range(8)]


def _phasor_exp(e, m):
    """Exponent of z for phase 2*pi*e/m, m in {1, 2, 4, 8}."""
    assert m in (1, 2, 4, 8)
    return (8 * e // m) % 8


def spectrum(profile, m, envelope=None):
    """Exact spectral probabilities (tuple of Quad) for a phase profile.

    ``profile`` holds exponents e_j in Z_m; ``envelope`` holds rational
    input amplitudes a_j (default uniform).  N = len(profile) in {4, 8}.
    """
    n = len(profile)
    assert n in (4, 8)
    a = [F(1)] * n if envelope is None else [F(x) for x in envelope]
    den = n * sum(x * x for x in a)
    # scale envelope to integers for speed; probabilities are unchanged
    from math import gcd
    scale = 1
    for x in a:
        scale = scale * x.denominator // gcd(scale, x.denominator)
    ai = [int(x * scale) for x in a]
    den_i = n * sum(x * x for x in ai)
    assert F(den_i, scale * scale) == den
    base = [_phasor_exp(profile[j], m) for j in range(n)]
    out = []
    for k in range(n):
        s = [0, 0, 0, 0]
        for j in range(n):
            # exp(i phi_j) * exp(-2 pi i j k / n) = z^{8 e_j/m - 8 j k/n}
            t = _ZPOW[(base[j] - 8 * j * k // n) % 8]
            aj = ai[j]
            s[0] += aj * t[0]
            s[1] += aj * t[1]
            s[2] += aj * t[2]
            s[3] += aj * t[3]
        out.append(_abs2(tuple(s)) / den_i)
    return tuple(out)


def overlap2(p, q, m):
    """|<p|q>|^2 for two profiles on a uniform envelope (Quad).

    This is both the Hong-Ou-Mandel visibility of two photons shaped by
    profiles p and q and the spread-spectrum decoding crosstalk.
    """
    n = len(p)
    s = [0, 0, 0, 0]
    for j in range(n):
        t = _zpow((_phasor_exp(q[j], m) - _phasor_exp(p[j], m)) % 8)
        for i in range(4):
            s[i] += t[i]
    return _abs2(tuple(F(x) for x in s)) / (n * n)


def ramp(n, k, m):
    """Linear phase ramp shifting the spectrum by k bins (needs m | ... )."""
    # phi_j = 2 pi j k / n must be a multiple of 2 pi / m
    assert (m * k) % n == 0, "ramp not representable at this phase resolution"
    return tuple((m * j * k // n) % m for j in range(n))


def census_spectra(n, m, envelope=None):
    """All distinct spectra over all profiles (global phase fixed, p_0=0).

    Returns dict mapping spectrum -> number of profiles (with p_0 = 0)
    realising it.
    """
    out = {}
    for tail in product(range(m), repeat=n - 1):
        spec = spectrum((0,) + tail, m, envelope)
        out[spec] = out.get(spec, 0) + 1
    return out


def best_l1(n, m, target, envelope=None):
    """Profile minimising exact L1 distance to a target spectrum.

    ``target`` is a sequence of Fractions summing to 1.  Returns
    (distance Quad, profile, achieved spectrum).
    """
    tgt = [Quad(t) for t in target]
    best = None
    for tail in product(range(m), repeat=n - 1):
        prof = (0,) + tail
        spec = spectrum(prof, m, envelope)
        dist = Quad(0)
        for x, t in zip(spec, tgt):
            dist = dist + abs(x - t)
        if best is None or dist < best[0]:
            best = (dist, prof, spec)
    return best


def visibility_values(n, m):
    """All achievable HOM visibilities |(1/n) sum_j exp(i phi_j)|^2.

    Enumerated by phase-count vectors (multinomial weights), so m = 8 is
    cheap.  Returns dict Quad -> number of difference profiles.
    """
    out = {}
    for counts in combinations_with_replacement(range(m), n):
        c = [counts.count(e) for e in range(m)]
        s = [F(0)] * 4
        for e in range(m):
            if c[e]:
                t = _zpow(_phasor_exp(e, m))
                for i in range(4):
                    s[i] += c[e] * t[i]
        v = _abs2(tuple(s)) / (n * n)
        weight = factorial(n)
        for x in c:
            weight //= factorial(x)
        out[v] = out.get(v, 0) + weight
    return out


def filter_throughput(target, n):
    """Best throughput of lossy spectral filtering from a flat input.

    Input spectrum is 1/n per bin; a filter can only attenuate, so
    reaching target t exactly keeps a fraction 1/(n * max_k t_k) of
    photons.  Phase-only shaping keeps 1 (when the target is reachable).
    """
    return F(1, 1) / (n * max(F(t) for t in target))


def welch_bound(n, k):
    """Lower bound on average pairwise crosstalk of k codes in dim n.

    avg_{i<j} |<c_i|c_j>|^2 >= (k - n) / (n (k - 1)) for k > n.
    """
    if k <= n:
        return F(0)
    return F(k - n, n * (k - 1))


def _xtalk_int(p, q):
    """|sum_j i^{q_j-p_j}|^2 as an integer (m = 4 fast path)."""
    re = im = 0
    for a, b in zip(p, q):
        d = (b - a) % 4
        if d == 0:
            re += 1
        elif d == 1:
            im += 1
        elif d == 2:
            re -= 1
        else:
            im -= 1
    return re * re + im * im


def greedy_codebook(n=8, m=4, avg_limit=F(1, 10), max_limit=None,
                    seed=3, trials=8):
    """Greedy spread-spectrum codebook with average crosstalk < avg_limit.

    Deterministic seeded shuffles over all profiles with p_0 = 0 (global
    phase copies have crosstalk 1 with the original, so representatives
    suffice).  ``max_limit`` optionally caps every pairwise crosstalk.
    Returns (codes, exact average crosstalk Fraction).  m = 4 uses
    integer crosstalk numerators over n^2.
    """
    import random
    assert m == 4
    profs = [(0,) + tail for tail in product(range(m), repeat=n - 1)]
    limit_num = avg_limit * n * n  # compare integer sums against this
    max_num = None if max_limit is None else max_limit * n * n
    best, best_avg = [], None
    rng = random.Random(seed)
    for _ in range(trials):
        order = profs[:]
        rng.shuffle(order)
        code, pair_sum, pairs = [], 0, 0
        for p in order:
            nums = [_xtalk_int(p, q) for q in code]
            if max_num is not None and nums and max(nums) >= max_num:
                continue
            xs = sum(nums)
            if not code or F(pair_sum + xs, pairs + len(code)) < limit_num:
                pair_sum += xs
                pairs += len(code)
                code.append(p)
        if len(code) > len(best):
            best = code
            best_avg = F(pair_sum, pairs * n * n) if pairs else F(0)
    return best, best_avg


def walsh_codes(n):
    """The n Walsh (Hadamard) binary codes: pairwise crosstalk exactly 0."""
    assert n in (4, 8)
    codes = []
    for row in range(n):
        codes.append(tuple(bin(row & j).count("1") % 2 for j in range(n)))
    return codes


def phase_noise_visibility(n, mu2):
    """E[V] under iid per-pixel phase errors with |E exp(i err)|^2 = mu2.

    E|sum_j exp(i err_j)|^2 / n^2 = 1/n + (1 - 1/n) mu2 exactly.
    """
    return F(1, n) + F(n - 1, n) * mu2


def phase_noise_purity(n, mu2):
    """Purity Tr(rho^2) of the phase-noise-averaged single-photon state.

    Two independent error draws give 1/n + (1 - 1/n) mu2^2: phase noise
    degrades purity strictly faster than it degrades the visibility
    against the noiseless target.
    """
    return F(1, n) + F(n - 1, n) * mu2 * mu2


def switching_visibility(n, settled):
    """Visibility vs the new target while the array reconfigures.

    Old profile is the k=1 ramp, new profile is flat; ``settled`` pixels
    have reached the new phase, the rest still hold the old one.
    Returns (min, max) Quad visibility over all choices of which pixels
    have settled.
    """
    assert n == 8
    vals = []
    for done in combinations(range(n), settled):
        s = [F(0)] * 4
        for j in range(n):
            e = 0 if j in done else j  # old ramp phase 2 pi j/8 = z^j
            t = _zpow(e)
            for i in range(4):
                s[i] += t[i]
        vals.append(_abs2(tuple(s)) / (n * n))
    return min(vals), max(vals)


def _spectral_sums(profile, m, envelope=None):
    """Unnormalised spectral amplitudes S_k in Z[z] (basis tuples)."""
    n = len(profile)
    a = [1] * n if envelope is None else [int(x) for x in envelope]
    base = [_phasor_exp(profile[j], m) for j in range(n)]
    out = []
    for k in range(n):
        s = [0, 0, 0, 0]
        for j in range(n):
            t = _ZPOW[(base[j] - 8 * j * k // n) % 8]
            for i in range(4):
                s[i] += a[j] * t[i]
        out.append(tuple(s))
    return out


def beat_visibility(p, q, m, tau, envelope=None):
    """HOM visibility at relative delay tau (integer pixel units).

    V(tau) = |sum_k conj(A_k) B_k exp(2 pi i k tau / n)|^2 with A, B the
    spectral amplitudes: the quantum-beat fringe of spectrally
    mismatched photons.  Exact in Z[z] for integer tau.
    """
    n = len(p)
    assert n in (4, 8) and int(tau) == tau
    sa = _spectral_sums(p, m, envelope)
    sb = _spectral_sums(q, m, envelope)
    # conj(S) for S = (c0,c1,c2,c3): (c0,-c3,-c2,-c1)
    total = [F(0)] * 4
    for k in range(n):
        ca = (sa[k][0], -sa[k][3], -sa[k][2], -sa[k][1])
        # ca * sb[k] * z^{k tau} in Z[z], z^4 = -1
        prod = [0] * 8
        for i in range(4):
            for j in range(4):
                prod[i + j] += ca[i] * sb[k][j]
        red = [prod[i] - prod[i + 4] for i in range(4)]
        e = (k * int(tau) * 8 // n) % 8
        if e >= 4:
            red = [-x for x in red]
            e -= 4
        rot = [0] * 4
        for i in range(4):
            if i + e < 4:
                rot[i + e] += red[i]
            else:
                rot[i + e - 4] -= red[i]
        for i in range(4):
            total[i] += rot[i]
    norm = n * sum((1 if envelope is None else int(x)) ** 2
                   for x in (envelope or [1] * n))
    return _abs2(tuple(total)) / (norm * norm)


def max_concentration(envelope):
    """Largest single-bin probability any phase profile can reach.

    Aligning all pixel phasors in one bin gives (sum a_j)^2/(n sum a_j^2),
    = 1 iff the envelope is uniform.  A non-uniform envelope caps the
    spectral concentration no matter the phase resolution.
    """
    a = [F(x) for x in envelope]
    return sum(a) ** 2 / (len(a) * sum(x * x for x in a))
