"""Factor up to 128 integers below 2**62 into primes, fast.

Strategy, tuned against a plain trial-division + Pollard-Brent baseline:
  * strip factors of two by trailing-zero count;
  * one gcd against the primorial of the odd primes up to 1000 finds every
    distinct small factor at once (chunked gcds then locate them), instead
    of 167 separate trial divisions;
  * deterministic Miller-Rabin, tiered by size, decides primality of the
    remaining cofactor (the seven-base set is proven below 2**64, so strong
    pseudoprimes and Carmichael numbers are judged correctly);
  * exact integer square root splits prime squares instantly;
  * Pollard's rho with Brent cycle search and batched gcd splits hard
    semiprimes, with a Pollard p-1 stage (exponent lcm(1..1000), evaluated
    by the C built-in pow) interleaved once rho has spent a few thousand
    steps, which catches factors whose p-1 is 1000-smooth far sooner.
Duplicate inputs are answered from a cache.  Standard library only.
"""

from math import gcd, isqrt, prod
from os import environ, listdir


def _odd_primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    return [i for i in range(3, limit + 1, 2) if sieve[i]]


_SMALL_PRIMES = _odd_primes_upto(1000)
_PRIMORIAL = prod(_SMALL_PRIMES)
# Chunks of 24 primes: after the primorial gcd hits, chunk gcds locate the
# distinct small factors without scanning every prime.
_CHUNKS = []
for _i in range(0, len(_SMALL_PRIMES), 24):
    _chunk = _SMALL_PRIMES[_i:_i + 24]
    _CHUNKS.append((prod(_chunk), _chunk))

# lcm(1..1000), the Pollard p-1 stage exponent.
_P1_EXPONENT = 1
for _p in [2] + _SMALL_PRIMES:
    _power = _p
    while _power * _p <= 1000:
        _power *= _p
    _P1_EXPONENT *= _power


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2**62 (n odd, no factor <= 1000)."""
    if n < 4294967296:  # 2**32
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        # Seven bases proven to decide every n below 2**64.
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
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


def _rho(n, c=1):
    """Return a nontrivial factor of composite n via Brent's rho.

    The polynomial is x*x + c starting from 2 + c - 1; differences to the
    block anchor are accumulated into one product and a single gcd is taken
    every 128 steps.  Once about 3000 evaluations have passed without a
    split (so the smallest factor is probably large), a Pollard p-1 stage
    runs once: if some factor p has p-1 dividing lcm(1..1000), then
    gcd(2**lcm - 1, n) reveals it at C speed.  Rho then resumes where it
    left off, so the stage costs nothing when rho finishes early.
    """
    y = c + 1
    r = 1
    q = 1
    g = 1
    evals = 0
    p1_pending = c == 1
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        evals += r
        k = 0
        while k < r and g == 1:
            ys = y
            step = 128 if r - k > 128 else r - k
            for _ in range(step):
                y = (y * y + c) % n
                q = q * (x - y) % n
            evals += step
            g = gcd(q, n)
            k += 128
            if p1_pending and evals >= 3000:
                p1_pending = False
                d = gcd(pow(2, _P1_EXPONENT, n) - 1, n)
                if d == n:
                    d = gcd(pow(3, _P1_EXPONENT, n) - 1, n)
                if 1 < d < n:
                    return d
        r <<= 1
    if g == n:
        # The batch caught both factors at once; replay it step by step.
        while True:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                break
        if g == n:
            return _rho(n, c + 1)
    return g


def _split(m, out):
    """Append the prime factors of m (odd, no prime factor <= 1000) to out."""
    if m < 1018081:  # 1009**2: a composite here would need a factor <= 1000
        out.append(m)
        return
    root = isqrt(m)
    if root * root == m:
        half = []
        _split(root, half)
        out.extend(half)
        out.extend(half)
        return
    if is_prime(m):
        out.append(m)
        return
    d = _rho(m)
    _split(d, out)
    _split(m // d, out)


def factor(n):
    """Prime factors of n in non-decreasing order, with multiplicity."""
    out = []
    twos = (n & -n).bit_length() - 1
    if twos:
        out.extend([2] * twos)
        n >>= twos
        if n == 1:
            return out
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        for chunk_product, chunk in _CHUNKS:
            if g == 1:
                break
            hit = gcd(g, chunk_product)
            if hit > 1:
                for p in chunk:
                    if hit % p == 0:
                        while n % p == 0:
                            out.append(p)
                            n //= p
                        hit //= p
                        g //= p
                        if hit == 1:
                            break
        if n == 1:
            out.sort()
            return out
    _split(n, out)
    out.sort()
    return out


def main():
    input_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = next(f for f in listdir(input_dir) if f.endswith(".in"))
    with open(input_dir + "/" + name, "rb") as fh:
        data = list(map(int, fh.read().split()))
    cache = {}
    lines = []
    for n in data[1:1 + data[0]]:
        line = cache.get(n)
        if line is None:
            line = " ".join(map(str, factor(n)))
            cache[n] = line
        lines.append(line)
    with open(output_dir + "/" + name[:-3] + ".out", "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
