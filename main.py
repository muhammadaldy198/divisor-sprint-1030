# Divisor sum sprint mechanism: trial division by small primes,
# deterministic Miller-Rabin for below 2^64 with the seven-base
# set, Pollard-Brent rho with batched gcd and changing constant
# when a cycle closes without a factor, sigma from prime
# powers. Exact integers throughout, sums past 2^64 hold.
# Blind final at the deadline, so exactness on pseudoprimes,
# Carmichael numbers, squares and prime powers gates first.
import os
from math import gcd, isqrt

SMALL = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL:
        if n % p == 0:
            return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho(n):
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        m = 128
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += m
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    s = isqrt(n)
    if s * s == n:
        factor(s, out)
        factor(s, out)
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    fac = []
    n = x
    for p in SMALL:
        while n % p == 0:
            fac.append(p)
            n //= p
    if n > 1:
        factor(n, fac)
    fac.sort()
    result = 1
    i = 0
    while i < len(fac):
        p = fac[i]
        term = 1
        power = 1
        while i < len(fac) and fac[i] == p:
            power *= p
            term += power
            i += 1
        result *= term
    return result


def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    for name in os.listdir(indir):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(indir, name), "rb") as fh:
            nums = list(map(int, fh.read().split()))
        answers = [str(sigma(x)) for x in nums[1:1 + nums[0]]]
        with open(os.path.join(outdir, name[:-3] + ".out"), "w") as fh:
            fh.write("\n".join(answers) + "\n")
    os._exit(0)


main()
