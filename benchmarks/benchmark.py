"""Print the exact tables quoted in the README (Q(sqrt(2)) arithmetic)."""

from fractions import Fraction as F

from ptpa.core import (
    Quad, beat_visibility, best_l1, census_spectra, filter_throughput,
    greedy_codebook, max_concentration, overlap2, phase_noise_purity,
    phase_noise_visibility, ramp, switching_visibility, visibility_values,
    walsh_codes, welch_bound,
)

ENV = [1, 2, 3, 4, 4, 3, 2, 1]

print("== 1. Distinct reachable spectra (global phase fixed) ==")
for n, m in [(4, 4), (8, 2), (8, 4)]:
    c = census_spectra(n, m)
    print(f"N={n} M={m}: {len(c)} distinct spectra from {m}^{n - 1} profiles")

print("\n== 2. Inverse design: exact L1 distance to target spectra (N=8, M=4) ==")
targets = [
    ("delta bin 0", [F(1)] + [F(0)] * 7),
    ("half-half opposite bins 0,4",
     [F(1, 2)] + [F(0)] * 3 + [F(1, 2)] + [F(0)] * 3),
    ("uniform", [F(1, 8)] * 8),
    ("half-half adjacent bins 0,1", [F(1, 2), F(1, 2)] + [F(0)] * 6),
    ("triangular", [F(1, 16), F(2, 16), F(3, 16), F(4, 16),
                    F(3, 16), F(2, 16), F(1, 16), F(0)]),
]
for name, tgt in targets:
    dist, prof, _ = best_l1(8, 4, tgt)
    print(f"{name}: L1={dist} (~{float(dist):.4f}) profile={prof} "
          f"filter throughput={filter_throughput(tgt, 8)}")

print("\n== 3. Non-uniform envelope [1,2,3,4,4,3,2,1] ==")
print(f"max single-bin concentration = {max_concentration(ENV)}")
for name, tgt in [("delta", [F(1)] + [F(0)] * 7), ("uniform", [F(1, 8)] * 8)]:
    dist, prof, _ = best_l1(8, 4, tgt, envelope=ENV)
    print(f"{name}: L1={dist} (~{float(dist):.4f}) profile={prof}")

print("\n== 4. HOM visibility quantisation (N=8) ==")
for m in (2, 4, 8):
    v = visibility_values(8, m)
    below = max(x for x in v if x < Quad(1))
    print(f"M={m}: {len(v)} distinct values, largest below 1 is {below} "
          f"(~{float(below):.4f})")
v8 = visibility_values(8, 8)
for t in (0.212, 0.912, 0.959):
    c = min(v8, key=lambda x: abs(float(x) - t))
    print(f"closest M=8 value to {t}: {c} (~{float(c):.4f})")

print("\n== 5. Reconfiguration transient (old ramp -> flat, s pixels settled) ==")
for s in range(9):
    lo, hi = switching_visibility(8, s)
    print(f"s={s}: V in [{lo} (~{float(lo):.4f}), {hi} (~{float(hi):.4f})]")

print("\n== 6. Quantum beats V(tau) ==")
hh = (0, 1) * 4
print("half-half vs itself:", [str(beat_visibility(hh, hh, 4, t))
                               for t in range(5)])
print("flat vs ramp (uniform envelope):",
      [str(beat_visibility((0,) * 8, ramp(8, 1, 8), 8, t)) for t in range(5)])
print("flat vs ramp (envelope):",
      [f"{float(beat_visibility((0,) * 8, ramp(8, 1, 8), 8, t, ENV)):.4f}"
       for t in range(5)])

print("\n== 7. Spread-spectrum codes (N=8) ==")
codes = walsh_codes(8)
print(f"Walsh binary codes: {len(codes)}, pairwise crosstalk exactly 0")
book, avg = greedy_codebook()
worst = max(overlap2(a, b, 4) for i, a in enumerate(book) for b in book[i + 1:])
print(f"greedy average-criterion book: K={len(book)}, avg crosstalk "
      f"{avg} (~{float(avg):.4f} < 1/10), worst pair {worst}")
book2, avg2 = greedy_codebook(max_limit=F(1, 10), trials=20)
print(f"greedy max-criterion book: K={len(book2)}, avg crosstalk "
      f"~{float(avg2):.4f}, every pair < 1/10")
for n in (8, 9, 12, 16):
    print(f"Welch bound N={n}, K=50: avg crosstalk >= {welch_bound(n, 50)} "
          f"(~{float(welch_bound(n, 50)):.4f})")

print("\n== 8. Phase noise: visibility vs purity (N=8, +-pi/2 errors) ==")
for e in (F(1, 50), F(1, 20), F(1, 10)):
    mu2 = (1 - e) ** 2
    print(f"e={e}: E[V]={phase_noise_visibility(8, mu2)} "
          f"(~{float(phase_noise_visibility(8, mu2)):.4f}), "
          f"purity~{float(phase_noise_purity(8, mu2)):.4f}")
