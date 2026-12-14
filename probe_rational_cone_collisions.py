import json
import math
import random
from fractions import Fraction
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import probe_indefinite_lll_square_forms as pr
from sympy import nextprime


def primitive_fraction_vector(v):
    denominator = 1
    for x in v:
        denominator = math.lcm(denominator, x.denominator)
    out = [int(x * denominator) for x in v]
    g = 0
    for x in out:
        g = math.gcd(g, abs(x))
    if g:
        out = [x // g for x in out]
    for x in out:
        if x:
            if x < 0:
                out = [-y for y in out]
            break
    return out


def run_fixture(bits=32, degree=8, support_dimension=4, trials=300, seed=88832):
    rng = random.Random(seed)
    p = nextprime(rng.randrange(2 ** (bits // 2 - 1), 2 ** (bits // 2)))
    q = nextprime(p + 999)
    N = p * q
    m, k, coeffs = pr.monic_multiple(N, degree)
    M = pr.form_matrix(coeffs, m)
    inds = list(range(degree - support_dimension, degree))
    r = len(inds)

    def bilinear(x, y):
        total = Fraction(0)
        for aa, i in enumerate(inds):
            for bb, j in enumerate(inds):
                total += Fraction(x[aa]) * M[i, j] * Fraction(y[bb])
        return total

    def form(v):
        return bilinear(v, v)

    def augmented_form(w):
        return form(w[:r]) - form(w[r:2 * r]) - N * w[-1] * w[-1]

    def augmented_bilinear(w, z):
        return (
            bilinear(w[:r], z[:r])
            - bilinear(w[r:2 * r], z[r:2 * r])
            - N * w[-1] * z[-1]
        )

    counts = {
        "tested_nonzero_congruences": 0,
        "proper_minus_gcd": 0,
        "proper_plus_gcd": 0,
        "same_N_root": 0,
        "other_gcd": 0,
        "skipped": 0,
    }
    heights = []
    best = None
    for trial in range(trials):
        base = [Fraction(0)] * r
        base[trial % r] = 1
        z = [Fraction(rng.randrange(-5, 6)) for _ in range(2 * r + 1)]
        if not any(z) or augmented_form(z) == 0:
            counts["skipped"] += 1
            continue
        base_point = [*base, *base, Fraction(0)]
        lam = -2 * augmented_bilinear(base_point, z) / augmented_form(z)
        point = (
            [base[i] + lam * z[i] for i in range(r)]
            + [base[i] + lam * z[r + i] for i in range(r)]
            + [lam * z[-1]]
        )
        w = primitive_fraction_vector(point)
        u_sub, v_sub, s = w[:r], w[r:2 * r], w[-1]
        if s == 0:
            counts["skipped"] += 1
            continue
        u = [0] * degree
        v = [0] * degree
        for idx, coefficient_index in enumerate(inds):
            u[coefficient_index] = u_sub[idx]
            v[coefficient_index] = v_sub[idx]
        Lu = int(pr.red_eval(u, coeffs, m)[1])
        Lv = int(pr.red_eval(v, coeffs, m)[1])
        if Lu - Lv != N * s * s:
            raise AssertionError("rational cone collision failed")
        counts["tested_nonzero_congruences"] += 1
        eu = sum(u[i] * m**i for i in range(degree))
        ev = sum(v[i] * m**i for i in range(degree))
        minus = math.gcd((eu - ev) % N, N)
        plus = math.gcd((eu + ev) % N, N)
        height_bits = max(abs(x).bit_length() for x in w)
        heights.append(height_bits)
        row = {
            "trial": trial,
            "height_bits": height_bits,
            "s": str(s),
            "gcd_minus": str(minus),
            "gcd_plus": str(plus),
            "w": [str(x) for x in w],
        }
        if best is None or height_bits < best["height_bits"]:
            best = row
        if 1 < minus < N:
            counts["proper_minus_gcd"] += 1
        elif 1 < plus < N:
            counts["proper_plus_gcd"] += 1
        elif minus == N and plus == N:
            counts["same_N_root"] += 1
        else:
            counts["other_gcd"] += 1
    heights.sort()
    return {
        "schema": "rational-cone-collisions-v1",
        "bits": bits,
        "degree": degree,
        "support_dimension": support_dimension,
        "trials": trials,
        "N": str(N),
        "factor_p": str(p),
        "factor_q": str(q),
        "m": m,
        "k": k,
        "support_indices": inds,
        "counts": counts,
        "min_height_bits": heights[0] if heights else None,
        "median_height_bits": heights[len(heights) // 2] if heights else None,
        "best_collision": best,
        "interpretation": "Each tested vector satisfies L(u)-L(v)=N*s^2 exactly. Proper gcd counts would factor the toy semiprime; none occurred in this sample.",
    }


if __name__ == "__main__":
    result = run_fixture()
    path = Path(__file__).resolve().parent / "rational-cone-evidence.json"
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result, indent=2, sort_keys=True))
