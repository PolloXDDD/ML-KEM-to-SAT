"""Pruebas del motor CNF contra fuerza bruta usando un solver SAT real."""

import itertools
import random

from pysat.solvers import Solver

from cnf_builder import CNFBuilder, Lit, lit_value


def models(b: CNFBuilder, primary: list[int]):
    assert b.clauses is not None
    out = []
    with Solver(name="cadical195", bootstrap_with=b.clauses) as s:
        while s.solve():
            m = s.get_model()
            if m is None:
                break
            asg = {abs(l): l > 0 for l in m}
            out.append(asg)
            s.add_clause([-asg_lit(v, asg[v]) for v in primary])
    return out


def asg_lit(v: int, val: bool) -> int:
    return v if val else -v


def test_adders() -> None:
    # Probar todas las combinaciones de entradas {x, y, ~x, True, False}
    pool: list[Lit] = [1, 2, -1, True, False]
    for a, b_in, c in itertools.product(pool, repeat=3):
        b = CNFBuilder()
        b.new_vars(2)  # reservar variables primarias 1 y 2
        s, carry = b.full_adder(a, b_in, c)
        for xv, yv in itertools.product([False, True], repeat=2):
            asg = {1: xv, 2: yv}
            total = int(lit_value(a, asg)) + int(lit_value(b_in, asg)) + int(lit_value(c, asg))
            sols = []
            assert b.clauses is not None
            with Solver(name="minisat22", bootstrap_with=b.clauses) as sol:
                sol.add_clause([asg_lit(1, xv)])
                sol.add_clause([asg_lit(2, yv)])
                while sol.solve():
                    m = {abs(l): l > 0 for l in sol.get_model() or []}
                    # fijar salidas para contar extensiones
                    outs = []
                    if isinstance(s, int) and not isinstance(s, bool):
                        outs.append(asg_lit(s, m[abs(s)] if s > 0 else not m[abs(s)]))
                    if isinstance(carry, int) and not isinstance(carry, bool):
                        outs.append(asg_lit(carry, m[abs(carry)] if carry > 0 else not m[abs(carry)]))
                    sols.append((lit_value(s, m), lit_value(carry, m)))
                    if outs:
                        sol.add_clause([-o for o in outs])
                    else:
                        break
            assert sols == [(bool(total % 2), bool(total // 2))], (a, b_in, c, xv, yv, sols)
    print("[OK] full_adder: relacion funcional unica en CNF (extension de Tseitin)")


def neg_lit(l: Lit) -> Lit:
    return (not l) if isinstance(l, bool) else -l


def test_sum_and_comparators() -> None:
    rng = random.Random(3329)
    for _ in range(40):
        b = CNFBuilder()
        nprim = 8
        prim = b.new_vars(nprim)
        terms = []
        for _ in range(25):
            p = rng.choice(prim)
            lit: Lit = rng.choice([p, -p, True, False])
            terms.append((lit, rng.randrange(0, 3329)))
        out = b.sum_weighted(terms)
        limit = rng.randrange(0, 5000)
        le = b.at_most_const(out, limit)
        ge = b.at_least_const(out, limit)
        for bits in itertools.product([False, True], repeat=nprim):
            asg = {i + 1: bits[i] for i in range(nprim)}
            expected = sum((1 if lit_value(l, asg) else 0) * w for l, w in terms)
            assert b.clauses is not None
            ok = False
            with Solver(name="minisat22", bootstrap_with=b.clauses) as sol:
                sol.append_formula([[asg_lit(v, asg[v])] for v in prim])
                while sol.solve():
                    m = {abs(l): l > 0 for l in sol.get_model() or []}
                    assert b.eval_bits(out, m) == expected
                    assert lit_value(le, m) == (expected <= limit)
                    assert lit_value(ge, m) == (expected >= limit)
                    block = [asg_lit(o, lit_value(o, m)) for o in out if isinstance(o, int) and not isinstance(o, bool)]
                    if not block:
                        ok = True
                        break
                    sol.add_clause([-x for x in block])
            if not out:
                assert expected == 0
    print("[OK] sum_weighted + comparadores contra evaluacion entera exacta")


def test_mod_intervals() -> None:
    rng = random.Random(203)
    q = 3329
    for trial in range(30):
        b = CNFBuilder()
        prim = b.new_vars(6)
        weights = [rng.randrange(0, 10000) for _ in prim]
        terms = list(zip(prim, weights))
        mode = trial % 3
        if mode == 0:
            target = rng.randrange(q)
            intervals = [(target, target)]
        elif mode == 1:
            lo = rng.randrange(0, q - 50)
            intervals = [(lo, lo + rng.randrange(0, 49))]
        else:
            intervals = [(0, 100), (q - 150, q - 1)]  # wrap-around como Compress_d(x)=0
        b.constrain_mod_interval(terms, q, intervals)

        valid_sums = set()
        for bits in itertools.product([False, True], repeat=len(prim)):
            s_val = sum(w for bit, w in zip(bits, weights) if bit)
            r = s_val % q
            if any(lo <= r <= hi for lo, hi in intervals):
                valid_sums.add(s_val)

        seen_sums = set()
        for asg in models(b, prim):
            s_val = sum(w for w, v in zip(weights, prim) if asg[v])
            assert s_val in valid_sums
            seen_sums.add(s_val)
        # Todo assignment valido de primarios debe ser extendible
        for bits in itertools.product([False, True], repeat=len(prim)):
            s_val = sum(w for bit, w in zip(bits, weights) if bit)
            if s_val in valid_sums:
                assert s_val in seen_sums
    print("[OK] constrain_mod_interval: punto exacto, intervalo y wrap-around mod 3329")


if __name__ == "__main__":
    test_adders()
    test_sum_and_comparators()
    test_mod_intervals()
