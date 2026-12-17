"""Sum of divisors sigma(X) for up to 128 integers X < 2^62.

Method: strip prime factors up to 100 with batched gcds against primorial
chunks, test the remainder with deterministic Miller-Rabin (the seven-base
set proven for all n < 2^64, and {2, 7, 61} below 2^32), split composites
with Brent's variant of Pollard's rho (batched gcds, deterministic
pseudo-random polynomial/start derived from n, retrying with fresh
parameters if a polynomial collapses), shortcut perfect squares and cubes
with exact root checks, and try a bounded Fermat search first for products
of close primes.  sigma is then the usual multiplicative
product over prime powers.  Pure standard library.
"""

import os
import sys
from math import gcd, isqrt, prod

# Primes up to 100, grouped so each group's product fits in 62 bits; one
# C-implemented gcd per group tells whether any prime in it divides n.
_SMALL_GROUPS = tuple(
    (prod(group), group)
    for group in (
        (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47),
        (53, 59, 61, 67, 71, 73),
        (79, 83, 89, 97),
    )
)

# Deterministic Miller-Rabin bases for n < 2^64.
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
# Deterministic for n < 2^32.
_BASES_32 = (2, 7, 61)
_SMALL_TEST = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def is_prime(n):
    """Deterministic primality test for n < 2^64."""
    if n < 2:
        return False
    for p in _SMALL_TEST:
        if n % p == 0:
            return n == p
    d = n - 1
    s = ((d & -d).bit_length()) - 1
    d >>= s
    nm1 = n - 1
    for a in _BASES_32 if n < 4294967296 else _BASES_64:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == nm1:
                break
        else:
            return False
    return True


def _splitmix64(state):
    """One step of splitmix64; deterministic across runs and platforms."""
    state = (state + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
    z = state
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    return state, z ^ (z >> 31)


def pollard_rho(n):
    """Return a nontrivial factor of composite n (Brent's cycle search)."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    state = n ^ 0xA0761D6478BD642F
    while True:
        state, r1 = _splitmix64(state)
        state, r2 = _splitmix64(state)
        y = 1 + r1 % (n - 1)
        c = 1 + r2 % (n - 3)
        if c == n - 2:  # x^2 - 2 has degenerate dynamics; nudge it
            c = 3
        g = 1
        r = 1
        x = y
        ys = y
        batch = 128
        while g == 1:
            x = y
            for _ in range(r // 8):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
            for _ in range(r % 8):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = batch if batch < r - k else r - k
                q = 1
                # Accumulate the product of differences, reducing it
                # modulo n only every eight steps: the intermediate
                # stays under ~500 bits and the C big-int multiply is
                # cheaper than a Python-level % on every step.
                for _ in range(lim // 8):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                for _ in range(lim % 8):
                    y = (y * y + c) % n
                    q *= x - y
                g = gcd(q % n, n)
                k += lim
            r <<= 1
            if r > 1 << 24:  # pathological polynomial; abandon it
                g = n
                break
        if g == n:
            # Backtrack through the last batch one step at a time.
            g = 1
            steps = 0
            while g == 1 and steps <= batch:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                steps += 1
        if 1 < g < n:
            return g
        # Otherwise this polynomial collapsed; loop with fresh parameters.


def _fermat_factor(n, limit=32):
    """A factor of n if its two factors are close, else None.

    Bounded Fermat search: cheap insurance for products of close primes,
    which Pollard's rho would otherwise spend its full budget on.
    """
    a = isqrt(n) + 1
    b2 = a * a - n
    for _ in range(limit):
        b = isqrt(b2)
        if b * b == b2 and a - b > 1:
            return a - b
        b2 += 2 * a + 1
        a += 1
    return None


def _factor_into(n, mult, counts):
    """Add the prime factorisation of n, scaled by mult, into counts."""
    stack = [(n, mult)]
    while stack:
        m, mult = stack.pop()
        if m == 1:
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append((root, mult * 2))
            continue
        # Perfect cube check via a float cube root, verified exactly.
        root = int(round(m ** (1 / 3)))
        while (root + 1) ** 3 <= m:
            root += 1
        while root ** 3 > m:
            root -= 1
        if root > 1 and root ** 3 == m:
            stack.append((root, mult * 3))
            continue
        if is_prime(m):
            counts[m] = counts.get(m, 0) + mult
            continue
        d = _fermat_factor(m)
        if d is None:
            d = pollard_rho(m)
        stack.append((d, mult))
        stack.append((m // d, mult))


def sigma(n):
    """Sum of all positive divisors of n (n >= 2)."""
    result = 1
    m = n
    for chunk, primes in _SMALL_GROUPS:
        if m == 1:
            break
        if gcd(m, chunk) == 1:
            continue
        for p in primes:
            if m % p == 0:
                e = 0
                while m % p == 0:
                    m //= p
                    e += 1
                result *= (p ** (e + 1) - 1) // (p - 1)
                if m == 1:
                    break
    if m == 1:
        return result
    if m <= 10000:
        # No prime factor <= 100 and m <= 100^2, so m is prime.
        return result * (m + 1)
    counts = {}
    _factor_into(m, 1, counts)
    for p, e in counts.items():
        result *= (p ** (e + 1) - 1) // (p - 1)
    return result


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    values = nums[1:1 + nums[0]]
    cache = {}
    out = []
    for x in values:
        ans = cache.get(x)
        if ans is None:
            ans = sigma(x)
            cache[x] = ans
        out.append(str(ans))
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    if os.path.isdir(in_dir):
        for entry in sorted(os.listdir(in_dir)):
            if entry.endswith(".in"):
                name = entry
                break
    if name is None:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    answer = solve(data)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as fh:
        fh.write(answer)


if __name__ == "__main__":
    main()
