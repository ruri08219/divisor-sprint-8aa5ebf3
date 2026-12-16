import os
import sys
from math import gcd, isqrt, prod

# Odd primes below 10000 by a bytearray sieve, grouped so that one gcd
# against the full primorial names every small prime factor at once and
# one gcd per group then narrows the extraction to that group's primes.
_s = bytearray(b"\x01") * 5000
for _i in range(3, 100, 2):
    if _s[_i // 2]:
        _st = _i * _i // 2
        _s[_st::_i] = b"\x00" * (((len(_s) - 1 - _st) // _i) + 1)
PRIMES = [2 * i + 1 for i in range(1, 5000) if _s[i]]
del _s, _i, _st

PALL = prod(PRIMES)
GROUPS = []
_cur = []
_bits = 0
for _p in PRIMES:
    _cur.append(_p)
    _bits += _p.bit_length()
    if _bits > 600:
        GROUPS.append((_cur, prod(_cur)))
        _cur = []
        _bits = 0
if _cur:
    GROUPS.append((_cur, prod(_cur)))
del _cur, _bits, _p

# Pollard p-1 stage data, built lazily the first time a hard composite
# needs it: chunks of prime powers p^e <= 30000, each chunk carrying
# the product of its prime powers as one exponent for a single pow().
PP = None


def _prime_powers():
    global PP
    lim = 30000
    h = lim // 2
    s = bytearray(b"\x01") * h
    i = 3
    while i * i < lim:
        if s[i // 2]:
            st = i * i // 2
            s[st::i] = b"\x00" * (((h - 1 - st) // i) + 1)
        i += 2
    pp = []
    for p in [2] + [2 * j + 1 for j in range(1, h) if s[j]]:
        q = p
        while q * p <= lim:
            q *= p
        pp.append(q)
    chunks = []
    for start in range(0, len(pp), 64):
        chunk = pp[start:start + 64]
        chunks.append((chunk, prod(chunk)))
    PP = chunks
    return chunks


def is_prime(n):
    # Deterministic Miller-Rabin for n < 2^64; the tier sets are the
    # published smallest-strong-pseudoprime bounds for each set.
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 2047:
        bases = (2,)
    elif n < 1373653:
        bases = (2, 3)
    elif n < 9080191:
        bases = (31, 73)
    elif n < 25326001:
        bases = (2, 3, 5)
    elif n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 4759123141:
        bases = (2, 7, 61)
    elif n < 1122004669633:
        bases = (2, 13, 23, 1662803)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    nm1 = n - 1
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def fermat(n, iters):
    # A few Fermat steps catch products of two close primes, which rho
    # would otherwise spend a full birthday search on.
    a = isqrt(n) + 1
    for _ in range(iters):
        b2 = a * a - n
        b = isqrt(b2)
        if b * b == b2:
            f = a - b
            if f > 1:
                return f
            return None
        a += 1
    return None


def pminus1(n):
    # Pollard p-1, stage 1 to 30000. Each chunk of prime powers goes
    # in as one pow() exponent, so the exponentiations run in C and a
    # factor whose p-1 is 30000-smooth falls out for a few
    # milliseconds instead of a full rho search.
    chunks = PP if PP is not None else _prime_powers()
    a = 2
    for chunk, expo in chunks:
        before = a
        a = pow(a, expo, n)
        g = gcd(a - 1, n)
        if g == 1:
            continue
        if g < n:
            return g
        a = before
        for q in chunk:
            a = pow(a, q, n)
            g = gcd(a - 1, n)
            if g == 1:
                continue
            if g < n:
                return g
            return None
    return None


def rho(n):
    # Pollard-Brent with a gcd every 256 steps. When the search passes
    # r = 4096 without a factor the smallest factor is likely large,
    # so Fermat and p-1 get one cheap attempt before the search goes
    # on with its progress intact.
    c = 1
    helped = False
    while True:
        y = c + 1
        r = 1
        q = 1
        g = 1
        x = y
        ys = y
        while g == 1 and r <= 1 << 20:
            x = y
            rem = r
            while rem >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                rem -= 8
            while rem:
                y = (y * y + c) % n
                rem -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                m = r - k
                if m > 256:
                    m = 256
                rem = m
                while rem >= 8:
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
                    rem -= 8
                while rem:
                    y = (y * y + c) % n
                    q *= x - y
                    rem -= 1
                g = gcd(q, n)
                k += 256
            r <<= 1
            if r == 4096 and not helped:
                helped = True
                f = fermat(n, 200)
                if f is not None:
                    return f
                f = pminus1(n)
                if f is not None:
                    return f
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g == 1 or g == n:
            c += 1
            continue
        return g


def factor_rest(m, fac):
    # m is odd with no prime factor below 10000. Record its prime
    # factors with exponents in fac.
    stack = [m]
    while stack:
        n = stack.pop()
        if n == 1:
            continue
        if n < 100000000:
            fac[n] = fac.get(n, 0) + 1
            continue
        r = isqrt(n)
        if r * r == n:
            stack.append(r)
            stack.append(r)
            continue
        r = int(round(n ** (1.0 / 3.0)))
        while (r + 1) ** 3 <= n:
            r += 1
        while r ** 3 > n:
            r -= 1
        if r ** 3 == n:
            stack.append(r)
            stack.append(r)
            stack.append(r)
            continue
        if is_prime(n):
            fac[n] = fac.get(n, 0) + 1
            continue
        d = rho(n)
        stack.append(d)
        stack.append(n // d)


def sigma(x):
    if x == 1:
        return 1
    tz = (x & -x).bit_length() - 1
    res = (1 << (tz + 1)) - 1 if tz else 1
    m = x >> tz
    if m > 1:
        g = gcd(m, PALL)
        if g > 1:
            for gp, gprod in GROUPS:
                if g == 1 or m == 1:
                    break
                gc = gcd(g, gprod)
                if gc == 1:
                    continue
                for p in gp:
                    if gc % p == 0:
                        gc //= p
                        t = 1
                        s = 1
                        while m % p == 0:
                            m //= p
                            t *= p
                            s += t
                        res *= s
                        if gc == 1:
                            break
    if m > 1:
        fac = {}
        factor_rest(m, fac)
        for p, e in fac.items():
            res *= (pow(p, e + 1) - 1) // (p - 1)
    return res


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    data = None
    out_name = None
    try:
        names = [x for x in os.listdir(in_dir) if x.endswith(".in")]
    except OSError:
        names = []
    if names:
        names.sort()
        fname = names[0]
        with open(os.path.join(in_dir, fname), "rb") as f:
            data = f.read()
        out_name = fname[:-3] + ".out"
    else:
        data = sys.stdin.buffer.read()
    nums = data.split()
    if not nums:
        return
    n = int(nums[0])
    cache = {}
    out = []
    for tok in nums[1:1 + n]:
        x = int(tok)
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        out.append(str(v))
    text = "\n".join(out) + ("\n" if out else "")
    if out_name is not None:
        try:
            os.makedirs(out_dir, exist_ok=True)
            with open(os.path.join(out_dir, out_name), "w") as f:
                f.write(text)
            return
        except OSError:
            pass
    sys.stdout.write(text)


if __name__ == "__main__":
    main()
