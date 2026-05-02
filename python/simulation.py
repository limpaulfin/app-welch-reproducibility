"""Monte Carlo coverage check for the APP-Welch sample-size rule."""
import argparse
import numpy as np
from welch_app import n_min, nu_star


def coverage(f: float, c: float, s1: float, s2: float, reps: int = 10_000, seed: int = 42) -> dict:
    rng = np.random.default_rng(seed)
    n = n_min(f, c)
    target = f * np.sqrt(s1 ** 2 + s2 ** 2)
    x1 = rng.normal(0.0, s1, size=(reps, n))
    x2 = rng.normal(0.0, s2, size=(reps, n))
    diff = x1.mean(axis=1) - x2.mean(axis=1)
    hit = np.mean(np.abs(diff) < target)
    return {"n": n, "nu": nu_star(s1, s2, n), "target": float(target), "coverage": float(hit), "nominal": c, "reps": reps}


def grid(f: float = 0.20, c: float = 0.95, reps: int = 10_000) -> list:
    rows = []
    for s1, s2 in [(1.0, 1.0), (1.0, 1.5), (1.0, 2.0), (1.0, 3.0), (2.0, 1.0)]:
        rows.append({"s1": s1, "s2": s2, **coverage(f, c, s1, s2, reps)})
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--f", type=float, default=0.20)
    ap.add_argument("--c", type=float, default=0.95)
    ap.add_argument("--reps", type=int, default=10_000)
    args = ap.parse_args()
    out = grid(f=args.f, c=args.c, reps=args.reps)
    print(f"{'s1':>4} {'s2':>4} {'n':>4} {'ν*':>8} {'cover':>7} {'nominal':>8}")
    for r in out:
        print(f"{r['s1']:>4} {r['s2']:>4} {r['n']:>4} {r['nu']:>8.2f} {r['coverage']:>7.4f} {r['nominal']:>8.2f}")
