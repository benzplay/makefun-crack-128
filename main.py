#!/usr/bin/env python3
"""Crack 128 Big Numbers: fastest Python factorer.

Reads N (1..128) then N integers X (2 <= X <= 2**62 - 1) from the single
/input/<id>.in file (or $MAKEFUN_INPUT_DIR) and writes the prime factors of
each X, non-decreasing, space separated, one line per X, to
/output/<id>.out (or $MAKEFUN_OUTPUT_DIR).  With no input directory it
falls back to stdin/stdout, the listing's local sample check.

Speed plan, cheapest test first; every heavy step runs in C where Python
allows it, and the one unavoidable Python loop is shared by many numbers:

  1. One batch gcd against the primorial of the primes up to 1000 strips
     every small factor; only primorial chunks that actually divide are
     opened up and divided out prime by prime.
  2. A perfect-square check (math.isqrt, in C) splits squares of large
     primes instantly instead of sending them to rho.
  3. Deterministic Miller-Rabin for < 2**64 (the seven known bases)
     proves the many prime leftovers; most composites fail base one.
  4. When many composites remain, one more batch gcd against the
     primorial of the primes up to 20000, reduced modulo the product of
     all leftovers at once (Bernstein's batch-gcd trick), splits every
     leftover that has a factor in (1000, 20000] for the price of a
     single big remainder in C.
  5. The rest are attacked together: Pollard-Brent walks modulo the
     product of a group of twelve leftovers at once, so one Python loop
     hunts a collision modulo every prime factor of every number in the
     group simultaneously.  The walk is persistent: when a batched gcd
     splits some numbers, the walk continues modulo the shrunken product
     instead of restarting, so the group costs about one walk to its
     last collision rather than one walk per number.  Every split part
     is re-proved prime, split as a square, or re-queued as composite.

Tuning (group of 12, gcd batch of 64, primorial bound 20000) was chosen
by timing this solver on the kit examples and on synthetic hidden-like
batches: five semiprimes with both factors near 2**31, eleven with a
factor near 2**24, plus primes, smooth numbers and random 62-bit values.
"""

import os
from itertools import compress
from math import gcd, isqrt

# Seven bases that decide primality for every n < 2**64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
GROUP_SIZE = 12
BATCH = 64
PRIMORIAL_BOUND = 20000


def small_primes(limit):
    """Sieve of Eratosthenes; slice assignment and compress do the work."""
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * ((limit - i * i) // i + 1)
    return list(compress(range(limit + 1), sieve))


PRIMES = small_primes(1000)
# Primorial chunks of roughly 60 bits each, plus the whole primorial: one
# gcd against the whole tells whether any small prime divides at all.
CHUNKS = []
_chunk = 1
_chunk_primes = []
for _p in PRIMES:
    if _chunk.bit_length() + _p.bit_length() > 62:
        CHUNKS.append((_chunk, _chunk_primes))
        _chunk = 1
        _chunk_primes = []
    _chunk *= _p
    _chunk_primes.append(_p)
CHUNKS.append((_chunk, _chunk_primes))
PRIMORIAL = 1
for _chunk, _ in CHUNKS:
    PRIMORIAL *= _chunk


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2**64.

    Callers only pass odd n > 1000 with no prime factor up to 1000, so no
    small-case handling is needed here.
    """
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
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def strip_small(n, out):
    """Append every prime factor <= 1000 of n to out; return the leftover."""
    if gcd(n, PRIMORIAL) == 1:
        return n
    for chunk, primes in CHUNKS:
        if gcd(n, chunk) == 1:
            continue
        for p in primes:
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                return 1
    return n


def product_tree(values):
    """Product of many integers by pairwise multiplication (C big-int
    multiplication at every level beats a sequential Python loop)."""
    values = list(values)
    while len(values) > 1:
        nxt = [values[i] * values[i + 1] for i in range(0, len(values) - 1, 2)]
        if len(values) % 2:
            nxt.append(values[-1])
        values = nxt
    return values[0] if values else 1


def queue_part(key, part, results, pool):
    """Sort one split part: prime factors go to results[key], composite
    remainders go back on the pool as [key, value] entries."""
    root = isqrt(part)
    if root * root == part:
        if is_prime(root):
            results[key].append(root)
            results[key].append(root)
        else:
            pool.append([key, root])
            pool.append([key, root])
    elif is_prime(part):
        results[key].append(part)
    else:
        pool.append([key, part])


def primorial_split(pool, results):
    """Split every pooled leftover that has a prime factor <= 20000.

    One remainder of the 20000-primorial modulo the product of all
    leftovers serves every number: gcd(value, primorial mod product)
    equals gcd(value, primorial) because value divides the product.
    """
    primorial = product_tree(small_primes(PRIMORIAL_BOUND))
    reduced = primorial % product_tree(value for _, value in pool)
    new_pool = []
    for key, value in pool:
        g = gcd(value, reduced)
        if 1 < g < value:
            queue_part(key, g, results, new_pool)
            queue_part(key, value // g, results, new_pool)
        else:
            # No factor in range, or every factor is in range (rho then
            # finds them quickly because they are all <= 20000).
            new_pool.append([key, value])
    return new_pool


def brent_group(group, results, seed):
    """Factor one group of composites with a single persistent
    Pollard-Brent walk modulo their product.  Returns the next seed."""
    modulus = product_tree(value for _, value in group)
    y = seed % modulus
    c = seed + 1
    seed += 1
    r = 1
    q = 1
    x = y
    jumping = True
    remaining = 1
    no_split = 0
    while group:
        if jumping:
            # Brent's snapshot: remember x, jump r steps ahead, then hunt
            # for a collision with x over the next r steps.
            x = y
            for _ in range(remaining):
                y = (y * y + c) % modulus
            jumping = False
            remaining = r
            continue
        chunk = BATCH if BATCH < remaining else remaining
        ys = y
        for _ in range(chunk):
            y = (y * y + c) % modulus
            q = q * (x - y) % modulus
        remaining -= chunk
        g = gcd(q, modulus)
        if g != 1:
            if g == modulus:
                # The batch swallowed every factor at once: replay it one
                # step at a time to isolate the first collision.
                g = 1
                while g == 1:
                    ys = (ys * ys + c) % modulus
                    g = gcd(x - ys, modulus)
            if g == modulus:
                # Collision modulo everything at the same step; this seed
                # is spent, walk again with the next one.
                y = seed % modulus
                c = seed + 1
                seed += 1
                r = 1
                q = 1
                jumping = True
                remaining = 1
                no_split = 0
                continue
            new_group = []
            any_split = False
            for key, value in group:
                gg = gcd(value, g)
                if gg == 1 or gg == value:
                    new_group.append([key, value])
                else:
                    any_split = True
                    queue_part(key, gg, results, new_group)
                    queue_part(key, value // gg, results, new_group)
            q = 1
            if any_split:
                # Keep walking: same polynomial, same phase, modulo the
                # shrunken product of what is left.  The sequence modulo
                # each surviving prime factor is unchanged, so no
                # progress toward its collision is lost.
                group = new_group
                no_split = 0
                if not group:
                    break
                modulus = product_tree(value for _, value in group)
                x %= modulus
                y %= modulus
            else:
                # The gcd only reproduced whole numbers (both factors of
                # one number collided in one batch).  Keep walking; a
                # later lap separates them.  Restart only if it repeats.
                no_split += 1
                if no_split > 4:
                    y = seed % modulus
                    c = seed + 1
                    seed += 1
                    r = 1
                    jumping = True
                    remaining = 1
                    no_split = 0
                    continue
        if remaining == 0:
            r <<= 1
            jumping = True
            remaining = r
    return seed


def factor_all(numbers):
    """Return one sorted factor list per distinct input number."""
    results = {}
    pool = []
    for n in numbers:
        if n in results:
            continue
        factors = []
        results[n] = factors
        rest = strip_small(n, factors)
        if rest != 1:
            queue_part(n, rest, results, pool)
    if len(pool) > 8:
        pool = primorial_split(pool, results)
    # Smallest leftovers first: their factors tend to collide earliest,
    # and the hardest numbers end up sharing a walk with a small modulus.
    pool.sort(key=lambda entry: entry[1])
    seed = 2
    while pool:
        group = pool[:GROUP_SIZE]
        pool = pool[GROUP_SIZE:]
        seed = brent_group(group, results, seed)
    for factors in results.values():
        factors.sort()
    return results


def solve(data):
    values = list(map(int, data.split()))
    if not values:
        return b""
    numbers = values[1 : 1 + values[0]]
    results = factor_all(numbers)
    lines = [" ".join(map(str, results[n])) for n in numbers]
    return ("\n".join(lines) + "\n").encode()


def run():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    if os.path.isdir(in_dir):
        names = sorted(name for name in os.listdir(in_dir) if name.endswith(".in"))
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as handle:
            data = handle.read()
        out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as handle:
            handle.write(solve(data))
    else:
        # Local sample check from the listing: stdin in, stdout out.
        import sys

        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    run()
