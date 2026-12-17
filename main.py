"""Divisor-sum sprint entry.

Input contract (per test): /input/<id>.in holds N on the first line and
then N integers, each between 2 and 2**62 - 1.  For every integer we owe
the exact sum of its positive divisors, one answer per line, in
/output/<id>.out.  The clock includes interpreter start-up, so the code
below keeps imports minimal and spends its effort where it pays: cheap
trial division first, a deterministic primality proof second, and a
Brent-style Pollard search only for the stubborn composite remainder.
"""

import os
from math import gcd, isqrt


def _primes_below(limit):
    """Odd-only sieve; returns every prime strictly below ``limit``."""
    flags = bytearray(b"\x01") * ((limit + 1) // 2)
    flags[0] = 0
    for cand in range(3, isqrt(limit) + 1, 2):
        if flags[cand // 2]:
            step = cand
            start = cand * cand // 2
            flags[start::step] = b"\x00" * len(flags[start::step])
    return [2] + [2 * i + 1 for i in range(1, len(flags)) if flags[i]]


TRIAL_PRIMES = _primes_below(1000)

# Seven witnesses that decide primality for every integer under 2**64
# (Jim Sinclair's set).  No randomness anywhere in the verdict.
WITNESSES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def definitely_prime(value):
    """True iff ``value`` is prime; exact for all values we can meet."""
    if value < 2:
        return False
    # Quick screen against the first few primes catches most composites
    # for the price of a handful of remainders.
    for small in TRIAL_PRIMES[:12]:
        if value % small == 0:
            return value == small
    odd_part = value - 1
    twos = (odd_part & -odd_part).bit_length() - 1
    odd_part >>= twos
    for witness in WITNESSES:
        base = witness % value
        if base == 0:
            continue
        probe = pow(base, odd_part, value)
        if probe in (1, value - 1):
            continue
        for _ in range(twos - 1):
            probe = probe * probe % value
            if probe == value - 1:
                break
        else:
            return False
    return True



def _split_composite(number):
    """Return a nontrivial factor of an odd composite ``number``.

    Brent's variant of Pollard's rho: walk x -> x*x + c (mod n), batch
    the differences into one product, and take a gcd only every 256
    steps.  If a batch swallows both factors at once (gcd == n) we
    re-walk that batch one step at a time; if even that fails, the next
    constant c gets its turn.  Deterministic: same input, same walk.
    """
    if number % 2 == 0:
        return 2
    constant = 1
    while True:
        tortoise = hare = 2
        span = 1
        batch_product = 1
        divisor = 1
        while divisor == 1:
            tortoise = hare
            for _ in range(span):
                hare = (hare * hare + constant) % number
            walked = 0
            while walked < span and divisor == 1:
                checkpoint = hare
                for _ in range(min(256, span - walked)):
                    hare = (hare * hare + constant) % number
                    batch_product = batch_product * abs(tortoise - hare) % number
                divisor = gcd(batch_product, number)
                walked += 256
            span *= 2
        if divisor == number:
            divisor = 1
            while divisor == 1:
                checkpoint = (checkpoint * checkpoint + constant) % number
                divisor = gcd(abs(tortoise - checkpoint), number)
        if divisor != number:
            return divisor
        constant += 1


def _collect_factors(remainder, tally):
    """Fold the prime factorisation of ``remainder`` into ``tally``.

    Iterative with an explicit stack: squares split by integer square
    root (prime powers never reach the rho search), primes are tallied
    on sight, and anything else is split once and both halves revisited.
    """
    stack = [remainder]
    while stack:
        value = stack.pop()
        if value == 1:
            continue
        if definitely_prime(value):
            tally[value] = tally.get(value, 0) + 1
            continue
        root = isqrt(value)
        if root * root == value:
            stack.append(root)
            stack.append(root)
            continue
        factor = _split_composite(value)
        stack.append(factor)
        stack.append(value // factor)


def divisor_sum(number):
    """Exact sum of every positive divisor of ``number``.

    sigma is multiplicative: for prime powers p**e the contribution is
    1 + p + ... + p**e, and the answer is the product over distinct
    primes.  Small primes are peeled off by trial division first, which
    disposes of smooth inputs without any heavier machinery.
    """
    tally = {}
    rest = number
    for prime in TRIAL_PRIMES:
        if prime * prime > rest:
            break
        if rest % prime:
            continue
        exponent = 0
        while rest % prime == 0:
            rest //= prime
            exponent += 1
        tally[prime] = exponent
    if rest > 1:
        _collect_factors(rest, tally)
    answer = 1
    for prime, exponent in tally.items():
        if exponent == 1:
            answer *= prime + 1
        else:
            answer *= (pow(prime, exponent + 1) - 1) // (prime - 1)
    return answer


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    case_name = next(name for name in os.listdir(input_dir) if name.endswith(".in"))
    with open(os.path.join(input_dir, case_name), "rb") as handle:
        numbers = list(map(int, handle.read().split()))
    wanted = numbers[1 : 1 + numbers[0]]
    memo = {}
    rendered = []
    for value in wanted:  # repeats in a case are answered from the memo
        if value not in memo:
            memo[value] = divisor_sum(value)
        rendered.append(str(memo[value]))
    os.makedirs(output_dir, exist_ok=True)
    with open(os.path.join(output_dir, case_name[:-3] + ".out"), "w") as handle:
        handle.write("\n".join(rendered) + "\n")


main()

