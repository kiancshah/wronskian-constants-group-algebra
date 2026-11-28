"""Single-thread Python timings of the three evaluations of const(p)*W (see bench.cpp for the list).

  ver1 : all N! permutations, discard sigma(1) != 1, test T_k >= 0, closed form for the survivors
  ver2 : backtracking generator with pruning, closed form evaluated for every leaf
  dev  : backtracking with the deviation delta_k carried along, test delta_k <= vm_k - p,
         leaf value F(vm - delta) from a table of falling factorials
Usage: python3 bench.py variant p
"""
import sys, time
from itertools import permutations
from math import factorial, prod


def W(p):
    return prod(factorial(k) for k in range(2 * p))


def sign(s):
    inv = 0
    n = len(s)
    for i in range(n):
        si = s[i]
        for j in range(i + 1, n):
            if si > s[j]:
                inv += 1
    return -1 if inv & 1 else 1


def closed_form(s, p):
    N = 2 * p
    E = 0
    c = 1
    for k in range(1, N):
        E += s[N - k] - 1
        if k > 1:
            E -= p
        c *= factorial(E) // factorial(E - p)
    return sign(s) * c


def ver1(p):
    N = 2 * p
    total = 0
    count = 0
    for s in permutations(range(1, N + 1)):
        if s[0] != 1:
            continue
        T = 0
        ok = True
        for k in range(1, N):
            T += s[N - k] - 1 - p
            if T < 0:
                ok = False
                break
        if ok:
            total += closed_form(s, p)
            count += 1
    return total, count


def ver2(p):
    N = 2 * p
    total = 0
    count = 0
    s = [1] + [0] * (N - 1)

    def rec(k, used, T):
        nonlocal total, count
        if k == N - 1:
            total += closed_form(s, p)
            count += 1
            return
        for R in range(2, N + 1):
            if used >> R & 1:
                continue
            T2 = T + R - 1 - p
            if T2 < 0:
                continue
            s[N - 1 - k] = R
            rec(k + 1, used | 1 << R, T2)

    rec(0, 0, 0)
    return total, count


def dev(p):
    N = 2 * p
    vm = [0] + [(k + 1) * (2 * p - k) // 2 for k in range(1, N)]
    ff = {E: factorial(E) // factorial(E - p) for E in range(p, p * (p + 1) // 2 + 1)}
    total = 0
    count = 0
    d = [0] * N

    def rec(k, used, delta, par):
        nonlocal total, count
        if k == N - 1:
            c = 1
            for j in range(1, N):
                c *= ff[vm[j] - d[j]]
            total += -c if par else c
            count += 1
            return
        for R in range(2, N + 1):
            if used >> R & 1:
                continue
            d2 = delta + (N - k) - R
            if d2 > vm[k + 1] - p:
                continue
            d[k + 1] = d2
            rec(k + 1, used | 1 << R, d2, par ^ (bin(used & ((1 << R) - 1)).count("1") & 1))

    rec(0, 0, 0, 0)
    return total, count


if __name__ == "__main__":
    variant, p = sys.argv[1], int(sys.argv[2])
    f = {"ver1": ver1, "ver2": ver2, "dev": dev}[variant]
    t0 = time.perf_counter()
    total, count = f(p)
    sec = time.perf_counter() - t0
    q, r = divmod(total, W(p))
    assert r == 0
    print(variant, p, f"{sec:.6f}", count, q, flush=True)
