"""Fast prime factorisation of up to 128 integers below 2^62.

Method, in order for each number:
  1. Strip prime factors up to 1000 with primorial-chunk gcds (one C gcd
     per chunk of primes instead of a Python trial-division loop), and
     up to 10000 the same way when enough numbers are waiting to pay
     for building the larger table.
  2. Deterministic Miller-Rabin: bases 2, 7, 61 below 4,759,123,141,
     the first five prime bases below 2,152,302,898,747, and the known
     seven-base set that decides every integer below 2^64 above that.
  3. Perfect square / cube and a few Fermat steps, which are nearly
     free and occasionally finish a number outright.
  4. Pollard-Brent rho run on several numbers at once modulo their
     product (CRT batching): one Python loop advances every number in
     the group, batch gcds peel off whichever number splits first, and
     the modulus shrinks as numbers leave the group.
  5. If a group is still unsplit after thousands of rho steps, its
     remaining factors must be large, so a Pollard p-1 stage
     (one C pow() modulo the group product, exponent lcm(1..4000))
     is tried before rho resumes.

Everything is deterministic: fixed polynomial x^2 + 1, fixed start,
fixed bases, so two runs write identical bytes.
"""

import os
from itertools import compress
from math import gcd, isqrt, prod

# Leftovers are stripped of prime factors up to this bound before the
# primality test, but only when at least EXTENDED_MIN of them are
# waiting (building the prime table costs a fraction of a millisecond).
EXTENDED_BOUND = 10000
EXTENDED_MIN = 8
GROUP_SIZE = 5          # numbers per CRT rho group
RHO_BATCH = 128         # rho steps between batch gcds
RHO_START_R = 32        # first Brent phase length
P_MINUS_1_AFTER = 2500  # rho steps before trying Pollard p-1
P_MINUS_1_BOUND = 4000  # p-1 smoothness bound
P_MINUS_1_MIN_BITS = 57  # only for groups holding a number this large


def primes_upto(limit):
    """All primes <= limit, odd-only sieve with C-level extraction."""
    half = (limit + 1) // 2
    sieve = bytearray(b"\x01") * half
    for i in range(3, isqrt(limit) + 1, 2):
        if sieve[i // 2]:
            start = i * i // 2
            sieve[start:half:i] = b"\x00" * (((half - 1 - start) // i) + 1)
    return [2] + list(compress(range(3, limit + 1, 2), sieve[1:]))


def make_chunks(primes, per_chunk):
    """Group primes into (prime list, product) chunks for gcd stripping."""
    chunks = []
    for i in range(0, len(primes), per_chunk):
        part = primes[i:i + per_chunk]
        chunks.append((part, prod(part)))
    return chunks


def strip_small(n, chunks, factors):
    """Divide out every prime factor of n that appears in chunks.

    Appends the factors found (with multiplicity) to `factors` and
    returns what is left of n.
    """
    for part, chunk_product in chunks:
        if n == 1 or part[0] * part[0] > n:
            # Every prime that could still divide n has been checked:
            # what is left is 1 or prime.
            break
        common = gcd(n, chunk_product)
        if common > 1:
            for p in part:
                if common % p == 0:
                    while n % p == 0:
                        factors.append(p)
                        n //= p
                    common //= p
                    if common == 1:
                        break
    return n


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^62 (n odd, no factor <= 1000)."""
    d = n - 1
    s = ((d & -d).bit_length()) - 1
    d >>= s
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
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


def easy_split(n):
    """A nontrivial factor of composite n from square/cube/Fermat, or None."""
    r = isqrt(n)
    if r * r == n:
        return r
    r = round(n ** (1.0 / 3.0))
    for cand in (r - 2, r - 1, r, r + 1, r + 2):
        if cand > 1 and cand * cand * cand == n:
            return cand
    a = isqrt(n) + 1
    for _ in range(4):
        b2 = a * a - n
        b = isqrt(b2)
        if b * b == b2:
            return a - b
        a += 1
    return None


def batch_rho(items, p_minus_1_exponent, c=1):
    """Split every composite in `items` (list of (key, n)).

    Returns {key: factor} with 1 < factor < n for each item.  All
    numbers advance together modulo their product; batch gcds peel
    off split numbers and the modulus shrinks accordingly.
    """
    out = {}
    items = list(items)
    modulus = prod(n for _, n in items)
    y = 2
    phase = RHO_START_R
    steps = 0
    tried_p_minus_1 = p_minus_1_exponent is None
    while items:
        x = y
        left = phase
        while left >= 4:
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            left -= 4
        while left:
            y = (y * y + c) % modulus
            left -= 1
        steps += phase
        done = 0
        while done < phase and items:
            y_start = y
            step = RHO_BATCH if phase - done > RHO_BATCH else phase - done
            q = 1
            left = step
            while left >= 4:
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
                left -= 4
            while left:
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
                left -= 1
            done += step
            steps += step
            g = gcd(q, modulus)
            if g != 1:
                remaining = []
                for key, n in items:
                    gi = gcd(g, n)
                    if gi == 1:
                        remaining.append((key, n))
                    elif gi == n:
                        # Both factors landed in this batch: replay it
                        # for this number alone to isolate one factor.
                        yy = y_start % n
                        xx = x % n
                        found = None
                        for _ in range(step):
                            yy = (yy * yy + c) % n
                            gg = gcd(xx - yy, n)
                            if gg != 1:
                                if gg != n:
                                    found = gg
                                break
                        if found is None:
                            found = batch_rho([(key, n)], None, c + 1)[key]
                        out[key] = found
                    else:
                        out[key] = gi
                if len(remaining) < len(items):
                    items = remaining
                    if not items:
                        break
                    modulus = prod(n for _, n in items)
                    y %= modulus
                    x %= modulus
            if not tried_p_minus_1 and steps >= P_MINUS_1_AFTER and items:
                tried_p_minus_1 = True
                if max(n.bit_length() for _, n in items) < P_MINUS_1_MIN_BITS:
                    # Remaining factors are mid-sized: rho will finish
                    # them for less than a p-1 stage costs.
                    continue
                # Remaining factors are large; one pow() modulo the
                # group product tests p-1 smoothness for all of them.
                residue = pow(2, p_minus_1_exponent, modulus)
                remaining = []
                for key, n in items:
                    gi = gcd(residue - 1, n)
                    if 1 < gi < n:
                        out[key] = gi
                    else:
                        remaining.append((key, n))
                if len(remaining) < len(items):
                    items = remaining
                    if not items:
                        break
                    modulus = prod(n for _, n in items)
                    y %= modulus
                    x %= modulus
        phase *= 2
    return out


def factor_all(numbers):
    """Prime factor list (sorted, with multiplicity) for each number."""
    small_chunks = make_chunks(primes_upto(1000), 56)
    results = {}
    # Work items are (original value, leftover to factor).  Factors
    # found so far accumulate in results[value].
    pending = []
    for value in numbers:
        if value in results:
            continue
        factors = []
        results[value] = factors
        leftover = strip_small(value, small_chunks, factors)
        if leftover == 1:
            continue
        if leftover < 1000000:
            factors.append(leftover)
            continue
        pending.append((value, leftover))

    if len(pending) >= EXTENDED_MIN:
        # Strip further before Miller-Rabin, so a composite with a
        # factor in (1000, EXTENDED_BOUND] never wastes a pow() on a
        # primality test it was bound to fail.
        extended = [p for p in primes_upto(EXTENDED_BOUND) if p > 1000]
        extended_chunks = make_chunks(extended, 140)
        still = []
        for value, leftover in pending:
            leftover = strip_small(leftover, extended_chunks,
                                   results[value])
            if leftover == 1:
                continue
            if leftover < EXTENDED_BOUND * EXTENDED_BOUND:
                # No prime factor <= EXTENDED_BOUND, and too small to
                # be a product of two larger ones: it is prime.
                results[value].append(leftover)
            else:
                still.append((value, leftover))
        pending = still

    composites = []
    for value, leftover in pending:
        if is_prime(leftover):
            results[value].append(leftover)
        else:
            composites.append((value, leftover))

    # Pollard p-1 exponent lcm(1..P_MINUS_1_BOUND), built once.
    p_minus_1_exponent = None
    if composites:
        exponent = 1
        for p in primes_upto(P_MINUS_1_BOUND):
            power = p
            while power * p <= P_MINUS_1_BOUND:
                power *= p
            exponent *= power
        p_minus_1_exponent = exponent

    # Rho rounds: splits feed back through primality / easy checks,
    # and any composite parts go into the next round's groups.  The
    # worklist grows while it is iterated, so easy splits are resolved
    # in the same pass that produces them.
    # Items are (value, leftover, known_composite): the first batch is
    # already known composite from the Miller-Rabin pass above, split
    # parts are not.
    worklist = [(value, leftover, True) for value, leftover in composites]
    while worklist:
        ready = []
        for value, leftover, known_composite in worklist:
            if not known_composite and is_prime(leftover):
                results[value].append(leftover)
                continue
            split = easy_split(leftover)
            if split is None:
                ready.append((value, leftover))
            else:
                worklist.append((value, split, False))
                worklist.append((value, leftover // split, False))
        worklist = []
        if not ready:
            break
        ready.sort(key=lambda item: -item[1].bit_length())
        for i in range(0, len(ready), GROUP_SIZE):
            group = ready[i:i + GROUP_SIZE]
            # Keys must be unique inside a group; use positions.
            indexed = [(j, n) for j, (_, n) in enumerate(group)]
            splits = batch_rho(indexed, p_minus_1_exponent)
            for j, (value, leftover) in enumerate(group):
                split = splits[j]
                worklist.append((value, split, False))
                worklist.append((value, leftover // split, False))

    for factors in results.values():
        factors.sort()
    return results


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(input_dir)[0]
    with open(os.path.join(input_dir, name), "rb") as handle:
        data = handle.read().split()
    count = int(data[0])
    numbers = [int(token) for token in data[1:1 + count]]
    results = factor_all(numbers)
    lines = [" ".join(map(str, results[value])) for value in numbers]
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(output_dir, out_name), "w") as handle:
        handle.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
