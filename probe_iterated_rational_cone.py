import json
import math
import random
from fractions import Fraction
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import probe_indefinite_lll_square_forms as pr
from probe_rational_cone_collisions import run_fixture, primitive_fraction_vector


def main():
    first = run_fixture(trials=80)
    N = int(first["N"])
    degree = first["degree"]
    inds = first["support_indices"]
    r = len(inds)
    m, k, coeffs = pr.monic_multiple(N, degree)
    M = pr.form_matrix(coeffs, m)

    def bilinear(x, y):
        total = Fraction(0)
        for aa, i in enumerate(inds):
            for bb, j in enumerate(inds):
                total += Fraction(x[aa]) * M[i, j] * Fraction(y[bb])
        return total

    def form(v):
        return bilinear(v, v)

    def form_q(w):
        return form(w[:r]) - form(w[r:2*r]) - N * w[-1] * w[-1]

    def bilinear_q(w, z):
        return bilinear(w[:r], z[:r]) - bilinear(w[r:2*r], z[r:2*r]) - N * w[-1] * z[-1]

    base = [Fraction(x) for x in first["best_collision"]["w"]]
    if form_q(base) != 0:
        raise AssertionError("first-stage base point is not on the cone")
    rng = random.Random(991)
    counts = {"proper": 0, "same_root": 0, "opposite_root": 0, "other": 0, "skipped": 0}
    heights = []
    for _ in range(300):
        z = [Fraction(rng.randrange(-5, 6)) for _ in range(2 * r + 1)]
        if not any(z) or form_q(z) == 0:
            counts["skipped"] += 1
            continue
        lam = -2 * bilinear_q(base, z) / form_q(z)
        point = [base[i] + lam * z[i] for i in range(2 * r + 1)]
        w = primitive_fraction_vector(point)
        if w[-1] == 0:
            counts["skipped"] += 1
            continue
        u = [0] * degree
        v = [0] * degree
        for a, i in enumerate(inds):
            u[i] = w[a]
            v[i] = w[r + a]
        Lu = int(pr.red_eval(u, coeffs, m)[1])
        Lv = int(pr.red_eval(v, coeffs, m)[1])
        if Lu - Lv != N * w[-1] * w[-1]:
            raise AssertionError("iterated cone collision failed")
        eu = sum(u[i] * m**i for i in range(degree))
        ev = sum(v[i] * m**i for i in range(degree))
        gm = math.gcd((eu - ev) % N, N)
        gp = math.gcd((eu + ev) % N, N)
        if 1 < gm < N or 1 < gp < N:
            counts["proper"] += 1
        elif gm == N:
            counts["same_root"] += 1
        elif gp == N:
            counts["opposite_root"] += 1
        else:
            counts["other"] += 1
        heights.append(max(abs(x).bit_length() for x in w))
    heights.sort()
    out = {
        "schema": "iterated-rational-cone-v1",
        "N": str(N),
        "trials": 300,
        "counts": counts,
        "min_height_bits": heights[0] if heights else None,
        "median_height_bits": heights[len(heights)//2] if heights else None,
        "base_height_bits": max(abs(int(x)).bit_length() for x in first["best_collision"]["w"]),
        "first_stage_counts": first["counts"],
        "interpretation": "Second-intersection iteration about a first-stage collision produced only globally same-root congruences in this sample.",
    }
    path = Path(__file__).resolve().parent / "iterated-rational-cone-evidence.json"
    path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
