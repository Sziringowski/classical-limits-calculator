from fractions import Fraction


def mkey(m):
    if m[0] == "v":
        return (0, m[1])
    if m[0] == "p":
        return (1, tuple(mkey(f) for f in m[1]))
    if m[0] == "b":
        return (2, mkey(m[1]), mkey(m[2]))
    raise ValueError(m)


# cache for repeated mathces
_mkey_cache: dict[str, str] = {}


def mkey_c(m):
    r = _mkey_cache.get(m)
    if r is None:
        r = mkey(m)
        _mkey_cache[m] = r
    return r


def make_prod(a, b):
    factors = []
    for m in (a, b):
        if m[0] == "p":
            factors.extend(m[1])
        else:
            factors.append(m)
    factors = sorted(factors, key=mkey_c)
    return factors[0] if len(factors) == 1 else ("p", tuple(factors))


def make_br(a, b):
    if a == b:
        return []
    if mkey_c(a) > mkey_c(b):
        return [(("b", b, a), -1)]
    return [(("b", a, b), 1)]


def apply_perm_to_monom(sigma: dict, m):
    """sigma: dict {var: var}. Returns (monom', sign) or (None, 0)."""
    if m[0] == "v":
        return ("v", sigma.get(m[1], m[1])), 1

    if m[0] == "p":
        sign = 1
        factors = []
        for f in m[1]:
            f2, s = apply_perm_to_monom(sigma, f)
            if f2 is None:
                return None, 0
            sign *= s
            if f2[0] == "p":
                factors.extend(f2[1])
            else:
                factors.append(f2)
        factors.sort(key=mkey_c)
        if len(factors) == 1:
            return factors[0], sign
        return ("p", tuple(factors)), sign

    if m[0] == "b":
        A, sA = apply_perm_to_monom(sigma, m[1])
        B, sB = apply_perm_to_monom(sigma, m[2])
        if A is None or B is None:
            return None, 0
        sign = sA * sB
        if A == B:
            return None, 0
        if mkey_c(A) > mkey_c(B):
            return ("b", B, A), -sign
        return ("b", A, B), sign

    raise ValueError(m)


def sparse_apply_perm(row, sigma, p):
    """row: dict{monom: coeff mod p}. Returns dict after permutation sigma."""
    new_row = {}
    for m, c in row.items():
        m2, s = apply_perm_to_monom(sigma, m)
        if m2 is None:
            continue
        v = (c * s) % p
        if v:
            new_row[m2] = (new_row.get(m2, 0) + v) % p
    return {m: c for m, c in new_row.items() if c}


def reduce_by_basis(r, basis, p):
    """
    r: dict{monom: coeff mod p}
    basis: dict{pivot_monom: mormed_string}
    reduction r to basis. If r != 0, adds it to basis.
    Returns (r, pivot) or (empty, None).
    """
    r = dict(r)
    while r:
        pivot = min(r.keys(), key=mkey_c)
        b = basis.get(pivot)
        if b is None:
            inv = pow(r[pivot], -1, p)
            r = {m: (c * inv) % p for m, c in r.items()}
            basis[pivot] = r
            return r, pivot
        factor = r[pivot]
        for m, c in b.items():
            nv = (r.get(m, 0) - factor * c) % p
            if nv:
                r[m] = nv
            else:
                r.pop(m, None)
        r.pop(pivot, None)
    return r, None


def tokenize(s):
    tokens, i, n = [], 0, len(s)
    while i < n:
        c = s[i]
        if c in "+-*(),[]^":
            tokens.append(("op", c))
            i += 1
        elif c.isspace():
            i += 1
        elif c.isdigit() or c == ".":
            j = i
            while j < n and (s[j].isdigit() or s[j] == "."):
                j += 1
            tokens.append(("num", Fraction(s[i:j])))
            i = j
        elif c.isalpha() or c == "_":
            j = i
            while j < n and (s[j].isalnum() or s[j] == "_"):
                j += 1
            tokens.append(("var", s[i:j]))
            i = j
        else:
            raise ValueError(f"Unexpected char {c!r} at {i}")
    return tokens


def lc_add(A, B):
    C = dict(A)
    for m, c in B.items():
        C[m] = C.get(m, Fraction(0)) + c
        if C[m] == 0:
            del C[m]
    return C


def lc_neg(A):
    return {m: -c for m, c in A.items()}


def lc_sub(A, B):
    return lc_add(A, lc_neg(B))


def lc_scale(A, k):
    k = Fraction(k)
    return {m: c * k for m, c in A.items() if c * k != 0}


def lc_mul(A, B):
    C = {}
    for m1, c1 in A.items():
        for m2, c2 in B.items():
            m = make_prod(m1, m2)
            C[m] = C.get(m, Fraction(0)) + c1 * c2
            if C[m] == 0:
                del C[m]
    return C


def lc_br(A, B):
    C = {}
    for m1, c1 in A.items():
        for m2, c2 in B.items():
            for m, s in make_br(m1, m2):
                C[m] = C.get(m, Fraction(0)) + c1 * c2 * s
                if C[m] == 0:
                    del C[m]
    return C


class Parser:
    def __init__(self, toks):
        self.toks, self.pos = toks, 0

    def peek(self):
        return self.toks[self.pos] if self.pos < len(self.toks) else None

    def eat(self):
        t = self.toks[self.pos]
        self.pos += 1
        return t

    def parse_expr(self):
        left = self.parse_term()
        while self.peek() and self.peek()[1] in "+-":
            op = self.eat()[1]
            right = self.parse_term()
            left = lc_add(left, right) if op == "+" else lc_sub(left, right)
        return left

    def parse_term(self):
        sign = 1
        while self.peek() == ("op", "-"):
            self.eat()
            sign = -sign
        while self.peek() == ("op", "+"):
            self.eat()

        coeff = Fraction(1)
        expr = None

        while True:
            t = self.peek()
            if t is None:
                break
            if t == ("op", "*"):
                self.eat()
                continue
            if t[0] == "num":
                self.eat()
                coeff *= t[1]
                continue
            if t[0] == "var" or t == ("op", "[") or t == ("op", "("):
                f = self.parse_factor()
                expr = f if expr is None else lc_mul(expr, f)
                continue
            break

        if expr is None:
            return {}
        return lc_scale(expr, sign * coeff)

    def parse_factor(self):
        t = self.peek()
        if t is None:
            raise ValueError("Unexpected end")
        if t[0] == "var":
            self.eat()
            base = {("v", t[1]): Fraction(1)}
        elif t == ("op", "["):
            self.eat()
            A = self.parse_expr()
            assert self.peek() == ("op", ",")
            self.eat()
            B = self.parse_expr()
            assert self.peek() == ("op", "]")
            self.eat()
            base = lc_br(A, B)
        elif t == ("op", "("):
            self.eat()
            base = self.parse_expr()
            assert self.peek() == ("op", ")")
            self.eat()
        else:
            raise ValueError(f"Unexpected token {t}")

        if self.peek() == ("op", "^"):
            self.eat()
            exp_tok = self.eat()
            if exp_tok[0] != "num":
                raise ValueError(f"Exponent must be a number, got {exp_tok}")
            exp = int(exp_tok[1])
            result = base
            for _ in range(exp - 1):
                result = lc_mul(result, base)
            return result
        return base


def parse(s):
    p = Parser(tokenize(s))
    return p.parse_expr()


def independent_equations_sparse(
    eq_strings: list[str],
    G=None,
    verbose=True,
    p: int = 2**31 - 1,
    progress_every=1,
):
    """
    eq_strings - list of str equations.
    G - list of permutations (dict {var: var}); None - without symmetries.
    p - prime for Z/pZ ariphmetics (2^31 - 1 by default).
    """
    # parsing
    eqs = []
    for k, s in enumerate(eq_strings):
        try:
            eqs.append(parse(s))
        except Exception as e:
            print(f"[parse error] equation #{k}: {e}")
            raise

    # string as sparse dict (mod p)
    rows = []
    for lc in eqs:
        row = {}
        for m, c in lc.items():
            num = c.numerator % p
            den = c.denominator % p
            row[m] = (num * pow(den, -1, p)) % p
        rows.append(row)

    if verbose:
        total_nnz = sum(len(r) for r in rows)
        gsize = len(G) if G else 1
        print(
            f"Number of equations: {len(rows)}; non-zero monoms: {total_nnz}; "
            f"|G| = {gsize}; p = {p}"
        )

    basis: dict[str, str] = {}
    independent = []

    for i, row in enumerate(rows):
        if G:
            orbit = [sparse_apply_perm(row, sigma, p) for sigma in G]
        else:
            orbit = [row]

        before = len(basis)
        for r in orbit:
            if not r:
                continue
            reduce_by_basis(r, basis, p)

        if len(basis) > before:
            independent.append(i)
            if verbose:
                print(f"  eq #{i}: ACCEPTED, rank = {len(basis)}")
        elif verbose and (i % progress_every == 0):
            print(f"  eq #{i}: dependent, rank = {len(basis)}")

    if verbose:
        print(f"Result: independent {len(independent)} / {len(rows)}")
        print("Indeces:", independent)
    return independent
