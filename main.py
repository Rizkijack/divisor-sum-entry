"""Divisor sum sprint: sigma(X) for up to 128 integers X below 2^62.

The program reads the case from the file make.fun hands it (/input/<id>.in,
or $MAKEFUN_INPUT_DIR/<id>.in outside a container) and writes one answer
line per X to /output/<id>.out ($MAKEFUN_OUTPUT_DIR outside a container).

Standard library only, deterministic, exact big-integer arithmetic.
"""
import os
import sys
from math import gcd, isqrt

# Primes below 1000: trial division peels smooth numbers cheaply.
_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67,
    71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149,
    151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229,
    233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313,
    317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409,
    419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499,
    503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601,
    607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691,
    701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809,
    811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907,
    911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997,
)

# Deterministic Miller-Rabin bases for every n < 2^64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    if n < 4:
        return n > 1
    if not n & 1:
        return False
    d = n - 1
    s = 0
    while not d & 1:
        d >>= 1
        s += 1
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _rho(n):
    """Return a non-trivial factor of the odd composite n (Brent's variant)."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                cnt = r - k
                if cnt > 128:
                    cnt = 128
                for _ in range(cnt):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def _fermat(n, limit=64):
    """Cheap Fermat attempt: cracks products of two close factors."""
    a = isqrt(n)
    if a * a < n:
        a += 1
    for _ in range(limit):
        b2 = a * a - n
        b = isqrt(b2)
        if b * b == b2:
            return a - b
        a += 1
    return None


def _sigma(n):
    """Sum of the positive divisors of n, by exact factorization."""
    total = 1
    for p in _PRIMES:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            total *= (p ** (e + 1) - 1) // (p - 1)
    if n == 1:
        return total
    fac = {}
    stack = [n]
    push = stack.append
    pop = stack.pop
    while stack:
        m = pop()
        r = isqrt(m)
        if r * r == m:
            push(r)
            push(r)
            continue
        if _is_prime(m):
            fac[m] = fac.get(m, 0) + 1
            continue
        d = _fermat(m)
        if d is None:
            d = _rho(m)
        push(d)
        push(m // d)
    for p, e in fac.items():
        total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    ind = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    outd = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(ind)[0]
    with open(os.path.join(ind, name), "rb") as f:
        data = f.read().split()
    n = int(data[0])
    nums = [int(x) for x in data[1:1 + n]]
    cache = {}
    out = []
    for x in nums:
        s = cache.get(x)
        if s is None:
            s = _sigma(x)
            cache[x] = s
        out.append(str(s))
    os.makedirs(outd, exist_ok=True)
    stem = name[:-3] if name.endswith(".in") else name
    with open(os.path.join(outd, stem + ".out"), "w", newline="\n") as f:
        f.write("\n".join(out))
        f.write("\n")


if __name__ == "__main__":
    main()
