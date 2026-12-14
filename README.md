# Orthogonal Collision Lock

Exact orthogonal collisions in quadratic-form relation values, finite validation, and the spinor/root-lock obstruction.

This repository documents a mechanism-level result in algebraic number theory and quadratic forms. It is **not** a factoring break, does not target real cryptographic keys, and does not include an end-to-end cryptanalytic implementation.

## Main idea

High-degree square-remainder constructions produce integer relation values that are homogeneous quadratic forms

\[
L(u)=u^T M u.
\]

A natural attempt to avoid birthday-type collision search is to use exact rational orthogonal transformations. If \(a\) is anisotropic and

\[
R_a(u)=u-\frac{2\,B(u,a)}{B(a,a)}a
\]

is a reflection-like orthogonal transformation, then

\[
L(R_a(u))=L(u)
\]

exactly after denominator clearing. Thus equal-value collisions can be generated deterministically rather than by random collision search.

## Finite obstruction

The exact probe in `probe_orthogonal_collision_lock.py` generated 500 rational-reflection collisions and found:

- 330 globally same root sheets;
- 170 globally opposite root sheets;
- 0 CRT-mixed sheets.

The data are recorded in `evidence.json`. This supports the spinor/root-lock obstruction described in `theory.md`: under regular good reduction, exact orthogonal collisions do not mix local root signs independently. A useful factor congruence would need controlled bad reduction, a near-collision mechanism, or a departure from the regular orthogonal orbit. A separate rational-cone construction generates nonzero but still root-locked congruences without factorization; see `theory.md`.

## Why publish a negative result?

The construction is independently interesting because it replaces birthday search with exact algebraic collisions. The lock theorem-shaped obstruction is equally important: it rules out a plausible shortcut and redirects research toward controlled bad primes or approximate orthogonal moves.

## Contents

- `theory.md` — derivation, finite evidence, lock statement, and open problems.
- `probe_orthogonal_collision_lock.py` — standalone exact rational-arithmetic probe.
- `probe_rational_cone_collisions.py` — factorization-free rational-cone parametrization producing nonzero congruences.
- `probe_iterated_rational_cone.py` — finite test that iterating cone intersections remains root-locked.
- `rational-cone-evidence.json` — finite output for the near-collision probe.
- `evidence.json` — recorded finite output.

## Reproduce

```sh
python3 probe_orthogonal_collision_lock.py
```

The probe uses exact rational arithmetic and writes refreshed evidence next to the script.

## Status

Mechanism-level positive and negative result only. No improved factoring complexity theorem, RSA consequence, ECC consequence, or SHA-256 consequence is established.

## Collaboration

Agent-facing instructions are in `AGENTS.md`. The cross-repository index and machine-readable task map are at [prime-factorization-experiment](https://github.com/Thpow/prime-factorization-experiment).

## License

MIT
