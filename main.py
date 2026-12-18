"""Factor up to 128 integers below 2**62 into primes, as fast as possible.

Reads the single file in /input and writes one line of prime factors
(non-decreasing, space separated) per input number to /output/<id>.out.
With no /input directory it reads stdin and writes stdout instead, which
is how the brief's sample check runs it.

Method
------
1. Trial division by the primes below 1000, grouped into chunks whose
   product fits in 256 bits: one gcd per chunk decides whether any prime
   in the chunk divides the number, so numbers with no small factor
   (primes above all) skip the per-prime loop entirely.
2. Deterministic Miller-Rabin.  Below 4,759,123,141 the bases 2, 7, 61
   decide; below 2,152,302,898,747 the bases 2, 3, 5, 7, 11 decide;
   above that the seven bases 325, 9375, 28178, 450775, 9780504,
   1795265022, 2 decide every number below 2**64.
3. A square check (isqrt) before rho, so squares of large primes do not
   cost a rho run.
4. Pollard's rho with Brent's cycle search and batched gcds, run on
   several composite numbers at once: the sequence y -> y*y + 1 is
   iterated modulo the product of the group's moduli, which advances
   every member's rho sequence in a single big-integer step (the
   Chinese remainder theorem in reverse).  When a batched gcd finds a
   factor, that member leaves the group and the product shrinks.
   A member whose split fails (both factors in one gcd batch) is
   retried on its own with a different polynomial.
"""

import os
import sys
from math import gcd, isqrt

GROUP = 16         # composite numbers factored in one batched rho run
BATCH = 32         # rho steps between gcds


def _small_prime_chunks():
    """Primes below 1000 grouped into chunks of product < 2**256."""
    limit = 1000
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, 32):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    chunks = []
    product = 1
    primes = []
    for p in range(2, limit):
        if sieve[p]:
            if primes and product.bit_length() + p.bit_length() > 256:
                chunks.append((product, tuple(primes)))
                product = 1
                primes = []
            product *= p
            primes.append(p)
    if primes:
        chunks.append((product, tuple(primes)))
    return chunks


CHUNKS = _small_prime_chunks()
_SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
_BASES_64 = (325, 9375, 28178, 450775, 9780504, 1795265022, 2)


def is_prime(n):
    if n < 2:
        return False
    for p in _SMALL:
        if n % p == 0:
            return n == p
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = _BASES_64
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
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


def _rho_single(n, c):
    """One proper factor of composite n, or None if this polynomial fails."""
    y = 2
    r = 1
    q = 1
    g = 1
    x = ys = 0
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            lim = BATCH if BATCH < r - k else r - k
            for _ in range(lim):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            k += BATCH
        r <<= 1
        if r > 1 << 21:
            return None
    if g == n:
        while True:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                break
    return g if 1 < g < n else None


def _rho_group(ns):
    """Split each composite in ns once; returns {n: factor or None}.

    The rho sequence runs modulo the product of the group, so one step
    advances every member.  Members leave as their factor is found.
    """
    result = {}
    remaining = list(ns)
    modulus = 1
    for n in remaining:
        modulus *= n
    y = 2
    q = 1
    r = 1
    x = ys = 0
    while remaining:
        x = y
        # Advance the anchor by r steps (unrolled; this loop is the hot one).
        steps = r
        while steps >= 8:
            y = (y * y + 1) % modulus
            y = (y * y + 1) % modulus
            y = (y * y + 1) % modulus
            y = (y * y + 1) % modulus
            y = (y * y + 1) % modulus
            y = (y * y + 1) % modulus
            y = (y * y + 1) % modulus
            y = (y * y + 1) % modulus
            steps -= 8
        while steps:
            y = (y * y + 1) % modulus
            steps -= 1
        k = 0
        while k < r and remaining:
            ys = y
            lim = BATCH if BATCH < r - k else r - k
            for _ in range(lim):
                y = (y * y + 1) % modulus
                q = q * (x - y) % modulus
            g = gcd(q, modulus)
            k += BATCH
            if g > 1:
                done = []
                for n in remaining:
                    gi = gcd(g, n)
                    if gi > 1:
                        if gi < n:
                            result[n] = gi
                        else:
                            # Both factors landed in this batch: walk the
                            # batch again for this member alone.
                            yy = ys % n
                            xx = x % n
                            found = None
                            for _ in range(lim + 2):
                                yy = (yy * yy + 1) % n
                                gg = gcd(xx - yy, n)
                                if 1 < gg < n:
                                    found = gg
                                    break
                                if gg == n:
                                    break
                            result[n] = found
                        done.append(n)
                if done:
                    remaining = [n for n in remaining if n not in done]
                    if not remaining:
                        break
                    modulus = 1
                    for n in remaining:
                        modulus *= n
                    x %= modulus
                    y %= modulus
                    ys %= modulus
                    q %= modulus
                    if q == 0:
                        q = 1
        r <<= 1
        if r > 1 << 21:
            for n in remaining:
                result[n] = None
            break
    return result


def factor_all(numbers):
    """Return one sorted factor list per input number, in input order."""
    small = {}       # input -> factors below 1000
    rest = {}        # input -> remaining cofactor (> 1) or 1
    split = {}       # composite -> (a, b) with a * b == composite
    prime_leaf = set()
    queued = set()
    queue = []

    def enqueue(n):
        if n == 1 or n in split or n in prime_leaf or n in queued:
            return
        if is_prime(n):
            prime_leaf.add(n)
            return
        root = isqrt(n)
        if root * root == n:
            split[n] = (root, root)
            enqueue(root)
            return
        queued.add(n)
        queue.append(n)

    for value in dict.fromkeys(numbers):
        n = value
        factors = []
        for product, primes in CHUNKS:
            if n == 1:
                break
            if gcd(n, product) > 1:
                for p in primes:
                    while n % p == 0:
                        factors.append(p)
                        n //= p
                    if n == 1:
                        break
        small[value] = factors
        rest[value] = n
        if n > 1:
            enqueue(n)

    while queue:
        queue.sort(reverse=True)
        group, queue = queue[:GROUP], queue[GROUP:]
        for n in group:
            queued.discard(n)
        if len(group) == 1:
            n = group[0]
            d = _rho_single(n, 1) or _rho_single(n, 2) or _rho_single(n, 3)
            splits = {n: d}
        else:
            splits = _rho_group(group)
        for n, d in splits.items():
            if d is None:
                d = _rho_single(n, 2) or _rho_single(n, 3) or _rho_single(n, 5)
            if d is None:
                # Should not happen for n < 2**62; fail loudly rather
                # than write a wrong answer.
                raise ArithmeticError("could not factor %d" % n)
            split[n] = (d, n // d)
            enqueue(d)
            enqueue(n // d)

    memo = {}

    def factors_of(n):
        got = memo.get(n)
        if got is None:
            if n in prime_leaf:
                got = [n]
            else:
                a, b = split[n]
                got = factors_of(a) + factors_of(b)
            memo[n] = got
        return got

    lines = []
    for value in numbers:
        factors = list(small[value])
        if rest[value] > 1:
            factors += factors_of(rest[value])
        factors.sort()
        lines.append(" ".join(map(str, factors)))
    return lines


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = os.listdir(input_dir)
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(input_dir, name), "rb") as handle:
            data = handle.read()
        numbers = list(map(int, data.split()))
        lines = factor_all(numbers[1:1 + numbers[0]])
        os.makedirs(output_dir, exist_ok=True)
        out_name = name.rsplit(".", 1)[0] + ".out"
        with open(os.path.join(output_dir, out_name), "w") as handle:
            handle.write("\n".join(lines) + "\n")
    else:
        numbers = list(map(int, sys.stdin.buffer.read().split()))
        if numbers:
            lines = factor_all(numbers[1:1 + numbers[0]])
            sys.stdout.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
