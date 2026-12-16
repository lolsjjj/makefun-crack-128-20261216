"""Factor up to 128 integers below 2^62, fast.

Pipeline per number, cheapest stage first: one batched gcd against
the product of all primes below 1000 strips every small factor at
once, an isqrt check collapses perfect squares, a deterministic
Miller-Rabin test (the known 7-base set for < 2^64) settles primes,
a Pollard p-1 stage (one built-in pow, B = 3000) catches the roughly
one-in-five hard semiprimes whose factor-minus-one is smooth, and
Pollard-Brent with batched gcd splits whatever remains. The Brent
inner loops are unrolled by eight and the batch product is reduced
mod n only every four differences, which benchmarking showed beats
the textbook loop by about a fifth. Brent constants come from a
splitmix64 stream seeded by the number itself, so inputs crafted to
stall the classic x^2+1-from-2 walk get an unrelated polynomial, a
degenerate run restarts with fresh constants, and output is
byte-identical across runs.
"""

from math import gcd, isqrt, prod
from os import environ, listdir, makedirs
from os.path import isfile

# Primes below 1000, sieved once at import; their product is the
# batching modulus for trial division.
_sieve = bytearray(b"\x01") * 1000
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\x00" * ((999 - _i * _i) // _i + 1)
PRIMES = [i for i in range(1000) if _sieve[i]]
PRIMORIAL = prod(PRIMES)
del _sieve, _i

# Deterministic Miller-Rabin bases for n < 2^64 (Jim Sinclair's set).
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_MASK64 = (1 << 64) - 1
_P_MINUS_1_L = None  # lcm(1..3000), built lazily on first hard composite


def is_prime(n):
    """Exact primality for n < 2^64; n has no factor below 1000."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _BASES:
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


def _p_minus_1(n):
    """Pollard p-1, B = 3000: a nontrivial factor of n, or None.

    One C-level pow(2, lcm(1..3000), n) replaces tens of thousands of
    Python-level rho steps whenever a factor p has p-1 3000-smooth.
    Only worth it on large composites, and the exponent is built
    lazily so easy inputs never pay for it.
    """
    global _P_MINUS_1_L
    if _P_MINUS_1_L is None:
        sieve = bytearray(b"\x01") * 3001
        sieve[0:2] = b"\x00\x00"
        for i in range(2, 55):
            if sieve[i]:
                sieve[i * i :: i] = b"\x00" * ((3000 - i * i) // i + 1)
        powers = []
        for p in range(2, 3001):
            if sieve[p]:
                q = p
                while q * p <= 3000:
                    q *= p
                powers.append(q)
        _P_MINUS_1_L = prod(powers)
    g = gcd(pow(2, _P_MINUS_1_L, n) - 1, n)
    if g == n:  # both factors caught at once; a new base may split them
        g = gcd(pow(3, _P_MINUS_1_L, n) - 1, n)
    return g if 1 < g < n else None


def _splitmix64(state):
    """One step of splitmix64: deterministic pseudo-random 64 bits."""
    state = (state + 0x9E3779B97F4A7C15) & _MASK64
    z = state
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & _MASK64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & _MASK64
    return state, z ^ (z >> 31)


def pollard_brent(n):
    """Return a nontrivial factor of composite n (no factor < 1000)."""
    state = n ^ 0xA0761D6478BD642F
    while True:
        state, r1 = _splitmix64(state)
        state, r2 = _splitmix64(state)
        y = 2 + r1 % (n - 3)
        c = 1 + r2 % (n - 3)
        if c == n - 2:  # x^2-2 cycles degenerately; nudge it
            c = 1
        g = 1
        r = 1
        q = 1
        ys = y
        x = y
        while g == 1 and r <= 1 << 22:
            x = y
            if r < 8:
                for _ in range(r):
                    y = (y * y + c) % n
            else:
                for _ in range(r // 8):
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 256:
                    lim = 256
                if lim < 8:
                    for _ in range(lim):
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                else:
                    for _ in range(lim // 8):
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        q %= n
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        q %= n
                g = gcd(q, n)
                k += 256
            r <<= 1
        if g == n:
            # The batch swallowed both factors; replay it step by step.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        # Degenerate polynomial for this n: restart with fresh constants.


def factor_into(n, out):
    """Append the prime factors of n (with multiplicity) to out."""
    if n == 1:
        return
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in PRIMES:
            if g % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                g //= p
                if g == 1 or n == 1:
                    break
        if n == 1:
            return
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append(root)
            stack.append(root)
            continue
        if is_prime(m):
            out.append(m)
            continue
        d = _p_minus_1(m) if m >= 1 << 56 else None
        if d is None:
            d = pollard_brent(m)
        stack.append(d)
        stack.append(m // d)


def factor_line(x, cache):
    line = cache.get(x)
    if line is None:
        factors = []
        factor_into(x, factors)
        factors.sort()
        line = " ".join(map(str, factors))
        cache[x] = line
    return line


def solve(data):
    nums = data.split()
    if not nums:
        return ""
    count = int(nums[0])
    values = [int(tok) for tok in nums[1 : 1 + count]]
    cache = {}
    return "".join(factor_line(x, cache) + "\n" for x in values)


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    makedirs(out_dir, exist_ok=True)
    try:
        names = sorted(listdir(in_dir))
    except OSError:
        names = []
    files = [name for name in names if isfile(in_dir + "/" + name)]
    if not files:
        with open(out_dir + "/output.out", "w") as fh:
            fh.write("")
        return
    for name in files:
        with open(in_dir + "/" + name, "rb") as fh:
            data = fh.read()
        stem = name.rsplit(".", 1)[0] if "." in name[1:] else name
        with open(out_dir + "/" + stem + ".out", "w") as fh:
            fh.write(solve(data))


if __name__ == "__main__":
    main()
