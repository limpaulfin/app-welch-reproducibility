"""APP-Welch sample-size formula. Plain reference implementation."""
from math import ceil, sqrt
from scipy.stats import norm, t as tdist


def n_min(f: float, c: float) -> int:
    """Per-group sample size: ceil((z_(1+c)/2 / f)^2)."""
    z = norm.ppf((1 + c) / 2)
    return ceil((z / f) ** 2)


def nu_star(s1: float, s2: float, n: int) -> float:
    """Welch-Satterthwaite effective degrees of freedom for balanced n."""
    return (n - 1) * (s1 ** 2 + s2 ** 2) ** 2 / (s1 ** 4 + s2 ** 4)


def standard_error(s1: float, s2: float, n: int) -> float:
    return sqrt(s1 ** 2 / n + s2 ** 2 / n)


def ci_half_width(f: float, c: float, s1: float, s2: float) -> dict:
    """Return n_min, ν*, t-critical, SE, CI half-width."""
    n = n_min(f, c)
    nu = nu_star(s1, s2, n)
    tc = tdist.ppf((1 + c) / 2, nu)
    se = standard_error(s1, s2, n)
    return {
        "z": float(norm.ppf((1 + c) / 2)),
        "n_min": n,
        "n_total": 2 * n,
        "nu_star": nu,
        "t_crit": tc,
        "se": se,
        "ci_half": tc * se,
        "ratio": max(s1, s2) / min(s1, s2),
    }


if __name__ == "__main__":
    out = ci_half_width(f=0.20, c=0.95, s1=1.00, s2=1.50)
    for k, v in out.items():
        print(f"{k:>9} = {v:.4f}" if isinstance(v, float) else f"{k:>9} = {v}")
