import os
import sys
from math import gcd, isqrt

# Primes up to 100: stripping these first disposes of smooth inputs and
# leaves only a hard core (1, a prime, or a product of large primes).
SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
         59, 61, 67, 71, 73, 79, 83, 89, 97)

# Deterministic Miller-Rabin bases for every integer below 2**64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard(n):
    """Return a nontrivial factor of composite n (Brent's rho variant)."""
    attempt = 0
    while True:
        attempt += 1
        # Vary both start and constant: some inputs defeat x^2+1 from 2.
        y = 2 + (n + attempt * 97) % 1009
        c = attempt
        m = 64
        g = 1
        r = 1
        q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    diff = x - y
                    q = (q * (diff if diff >= 0 else -diff)) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            # Backtrack one step at a time from the last block start.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                diff = x - ys
                g = gcd(diff if diff >= 0 else -diff, n)
        if g != n:
            return g
        # Degenerate polynomial for this n; retry with the next attempt.


def fermat(n, steps=1024):
    """Factor n if its factors are close; otherwise return None quickly.

    A bounded Fermat search costs well under a millisecond and instantly
    splits semiprimes whose primes differ by up to a few million, a case
    Pollard's rho would otherwise grind through.
    """
    a = isqrt(n)
    if a * a == n:
        return a
    a += 1
    b2 = a * a - n
    for _ in range(steps):
        b = isqrt(b2)
        if b * b == b2:
            return a - b if a - b > 1 else None
        a += 1
        b2 += 2 * a - 1
    return None


def factor_into(n, counts):
    """Add the prime factorisation of n (>1, no factor <= 97) to counts."""
    stack = [n]
    while stack:
        v = stack.pop()
        if v == 1:
            continue
        if is_prime(v):
            counts[v] = counts.get(v, 0) + 1
            continue
        r = isqrt(v)
        if r * r == v:
            stack.append(r)
            stack.append(r)
            continue
        d = fermat(v) if v > (1 << 40) else None
        if d is None:
            d = pollard(v)
        stack.append(d)
        stack.append(v // d)


def sigma(x):
    counts = {}
    n = x
    for p in SMALL:
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            counts[p] = e
            if n == 1:
                break
    if n > 1:
        factor_into(n, counts)
    total = 1
    for p, e in counts.items():
        # 1 + p + ... + p**e, computed exactly with big integers.
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join("/input", name), "rb") as fh:
            data = fh.read()
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    values = nums[1:1 + nums[0]]
    cache = {}
    out = []
    for x in values:
        ans = cache.get(x)
        if ans is None:
            ans = sigma(x)
            cache[x] = ans
        out.append(str(ans))
    text = "\n".join(out) + "\n"
    if names:
        stem = name[:-3] if name.endswith(".in") else name
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", stem + ".out"), "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
