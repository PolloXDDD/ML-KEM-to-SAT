"""
Motor de bit-blasting Booleano -> CNF (formato DIMACS).

Representacion de literales:
  - Entero v > 0: variable v verdadera.
  - Entero -v < 0: variable v falsa (negacion).
  - True / False: constantes booleanas (se pliegan sin generar variables).

Piezas principales:
  - Puertas AND, OR, XOR, MUX con transformacion de Tseitin y plegado de constantes.
  - Semisumador (HA) y sumador completo (FA) compartiendo XOR (3 vars, 12 clausulas ternarias).
  - sum_weighted(): suma entera exacta de sum w_i * l_i usando un bit-heap
    carry-save (columnas con FAs) + propagacion final de acarreo (ripple-carry).
  - constrain_mod_interval(): codifica
        sum w_i * l_i  ==  r  (mod q),   con r en la union de intervalos [L_j, U_j]
    introduciendo el cociente entero Q >= 0:  sum w_i * l_i = r + q * Q.
    No requiere circuitos de division ni multiplicadores variable x variable.
"""

from __future__ import annotations

import os
from typing import Iterable, Sequence

Lit = int | bool


def neg(a: Lit) -> Lit:
    if isinstance(a, bool):
        return not a
    return -a


def lit_value(a: Lit, assignment: dict[int, bool]) -> bool:
    if isinstance(a, bool):
        return a
    v = assignment[abs(a)]
    return v if a > 0 else not v


_HEADER_WIDTH = 80


class CNFBuilder:
    def __init__(
        self,
        dimacs_path: str | None = None,
        comments: Sequence[str] = (),
        stats_only: bool = False,
    ):
        self.nvars = 0
        self.nclauses = 0
        self.dimacs_path = dimacs_path
        self.stats_only = stats_only
        self.comments = list(comments)
        # En memoria solo si no hay archivo y no es stats_only
        self.clauses: list[list[int]] | None = (
            [] if (dimacs_path is None and not stats_only) else None
        )
        self._unsat = False
        self._buf: list[str] = []
        self._fh = None
        self._header_pos = 0
        if dimacs_path is not None:
            parent = os.path.dirname(os.path.abspath(dimacs_path))
            os.makedirs(parent, exist_ok=True)
            self._fh = open(dimacs_path, "w+", buffering=1024 * 1024)
            for c in self.comments:
                self._fh.write(f"c {c}\n")
            self._header_pos = self._fh.tell()
            self._fh.write("p cnf 0 0".ljust(_HEADER_WIDTH) + "\n")

    # ------------------------------------------------------------------
    # Infraestructura basica
    # ------------------------------------------------------------------

    def new_var(self) -> int:
        self.nvars += 1
        return self.nvars

    def new_vars(self, k: int) -> list[int]:
        start = self.nvars + 1
        self.nvars += k
        return list(range(start, self.nvars + 1))

    def add_clause(self, *lits: Lit) -> None:
        if self._unsat:
            return
        seen: set[int] = set()
        out: list[int] = []
        for l in lits:
            if isinstance(l, bool):
                if l:
                    return  # clausula tautologica por constante True
                continue
            if l in seen:
                continue
            if -l in seen:
                return  # tautologia x v ~x
            seen.add(l)
            out.append(l)
        self.nclauses += 1
        if not out:
            self._unsat = True
        if self.stats_only:
            return
        if self.clauses is not None:
            self.clauses.append(out)
        elif self._fh is not None:
            k = len(out)
            if k == 3:
                self._buf.append(f"{out[0]} {out[1]} {out[2]} 0\n")
            elif k == 2:
                self._buf.append(f"{out[0]} {out[1]} 0\n")
            elif k == 1:
                self._buf.append(f"{out[0]} 0\n")
            elif k == 0:
                self._buf.append("0\n")
            else:
                self._buf.append(" ".join(map(str, out)) + " 0\n")
            if len(self._buf) >= 65536:
                self._flush()

    def add_unit(self, l: Lit) -> None:
        self.add_clause(l)

    def _flush(self) -> None:
        if self._fh is not None and self._buf:
            self._fh.write("".join(self._buf))
            self._buf.clear()

    def finish(self) -> tuple[int, int]:
        """Cierra el DIMACS reescribiendo la cabecera exacta y devuelve (nvars, nclauses)."""
        if self._fh is not None:
            self._flush()
            header = f"p cnf {self.nvars} {self.nclauses}"
            if len(header) > _HEADER_WIDTH:
                raise RuntimeError("Cabecera DIMACS excede el ancho reservado")
            self._fh.seek(self._header_pos)
            self._fh.write(header.ljust(_HEADER_WIDTH) + "\n")
            self._fh.close()
            self._fh = None
        return self.nvars, self.nclauses

    # ------------------------------------------------------------------
    # Puertas logicas elementales (Tseitin)
    # ------------------------------------------------------------------

    def and2(self, a: Lit, b: Lit) -> Lit:
        if isinstance(a, bool):
            return b if a else False
        if isinstance(b, bool):
            return a if b else False
        if a == b:
            return a
        if a == -b:
            return False
        z = self.new_var()
        self.add_clause(-a, -b, z)
        self.add_clause(a, -z)
        self.add_clause(b, -z)
        return z

    def or2(self, a: Lit, b: Lit) -> Lit:
        if isinstance(a, bool):
            return True if a else b
        if isinstance(b, bool):
            return True if b else a
        if a == b:
            return a
        if a == -b:
            return True
        z = self.new_var()
        self.add_clause(a, b, -z)
        self.add_clause(-a, z)
        self.add_clause(-b, z)
        return z

    def xor2(self, a: Lit, b: Lit) -> Lit:
        if isinstance(a, bool):
            return neg(b) if a else b
        if isinstance(b, bool):
            return neg(a) if b else a
        if a == b:
            return False
        if a == -b:
            return True
        z = self.new_var()
        self.add_clause(a, b, -z)
        self.add_clause(-a, -b, -z)
        self.add_clause(a, -b, z)
        self.add_clause(-a, b, z)
        return z

    def mux(self, sel: Lit, t: Lit, f: Lit) -> Lit:
        """Devuelve t si sel es True, f en otro caso."""
        if isinstance(sel, bool):
            return t if sel else f
        if t == f:
            return t
        if isinstance(t, bool) and isinstance(f, bool):
            return sel if t else neg(sel)
        if isinstance(t, bool):
            return self.or2(neg(sel), f) if t else self.and2(neg(sel), f)
        if isinstance(f, bool):
            return self.or2(sel, t) if f else self.and2(sel, t)
        if isinstance(t, int) and isinstance(f, int) and t == -f:
            return self.xor2(sel, f)
        return self._mux_full(sel, t, f)

    def _mux_full(self, sel: int, t: int, f: int) -> int:
        z = self.new_var()
        self.add_clause(-sel, -t, z)
        self.add_clause(-sel, t, -z)
        self.add_clause(sel, -f, z)
        self.add_clause(sel, f, -z)
        return z

    def half_adder(self, a: Lit, b: Lit) -> tuple[Lit, Lit]:
        return self.xor2(a, b), self.and2(a, b)

    def full_adder(self, a: Lit, b: Lit, c: Lit) -> tuple[Lit, Lit]:
        # Ordenar constantes primero para maximo plegado
        items = [a, b, c]
        consts = [x for x in items if isinstance(x, bool)]
        vars_ = [x for x in items if not isinstance(x, bool)]
        n_true = sum(1 for x in consts if x)
        if len(vars_) == 0:
            return (n_true % 2 == 1), (n_true >= 2)
        if len(vars_) == 1:
            v = vars_[0]
            if n_true == 0:
                return v, False
            if n_true == 1:
                return neg(v), v
            return v, True
        if len(vars_) == 2:
            u, v = vars_
            if u == v:
                if n_true == 0:
                    return False, u
                return True, u
            if u == -v:
                if n_true == 0:
                    return True, False
                return False, True
            if n_true == 0:
                return self.half_adder(u, v)
            return neg(self.xor2(u, v)), self.or2(u, v)

        x, y, z = vars_
        if x == y:
            return z, x
        if x == z:
            return y, x
        if y == z:
            return x, y
        if x == -y:
            return neg(z), z
        if x == -z:
            return neg(y), y
        if y == -z:
            return neg(x), x

        # FA general: t = x ^ y ; sum = t ^ z ; carry = mux(t, z, x)
        t = self.xor2(x, y)
        assert isinstance(t, int)
        s = self.xor2(t, z)
        carry = self._mux_full(t, z, x)
        return s, carry

    # ------------------------------------------------------------------
    # Aritmetica entera en bit-vectores (LSB primero)
    # ------------------------------------------------------------------

    def sum_weighted(self, terms: Iterable[tuple[Lit, int]]) -> list[Lit]:
        """Calcula la suma entera exacta sum(lit * weight) como bit-vector LSB-first."""
        cols: list[list[Lit]] = []

        def put(col: int, l: Lit) -> None:
            if l is False:
                return
            while col >= len(cols):
                cols.append([])
            cols[col].append(l)

        for lit, w in terms:
            if lit is False or w <= 0:
                continue
            col = 0
            while w:
                if w & 1:
                    put(col, lit)
                w >>= 1
                col += 1

        # Compresion carry-save columna por columna
        c = 0
        while c < len(cols):
            bucket = cols[c]
            idx = 0
            while len(bucket) - idx >= 3:
                a = bucket[idx]
                b = bucket[idx + 1]
                d = bucket[idx + 2]
                idx += 3
                s, carry = self.full_adder(a, b, d)
                if s is not False:
                    bucket.append(s)
                if carry is not False:
                    put(c + 1, carry)
            # Compactar los <= 2 bits restantes
            cols[c] = bucket[idx:]
            c += 1

        # Suma final de las (a lo sumo) dos filas con ripple-carry
        out: list[Lit] = []
        carry: Lit = False
        for c in range(len(cols)):
            bits = cols[c]
            if carry is False:
                if len(bits) == 0:
                    out.append(False)
                elif len(bits) == 1:
                    out.append(bits[0])
                else:
                    s, carry = self.half_adder(bits[0], bits[1])
                    out.append(s)
            else:
                if len(bits) == 0:
                    out.append(carry)
                    carry = False
                elif len(bits) == 1:
                    s, carry = self.half_adder(carry, bits[0])
                    out.append(s)
                else:
                    s, carry = self.full_adder(carry, bits[0], bits[1])
                    out.append(s)
        if carry is not False:
            out.append(carry)
        while out and out[-1] is False:
            out.pop()
        return out

    def sum_int(self, a: Sequence[Lit], b: Sequence[Lit]) -> list[Lit]:
        terms = [(bit, 1 << i) for i, bit in enumerate(a)]
        terms += [(bit, 1 << i) for i, bit in enumerate(b)]
        return self.sum_weighted(terms)

    def const_bits(self, value: int, width: int | None = None) -> list[Lit]:
        if value < 0:
            raise ValueError("const_bits espera value >= 0")
        w = max(value.bit_length(), width or 0)
        return [bool((value >> i) & 1) for i in range(w)]

    def constrain_eq(self, a: Sequence[Lit], b: Sequence[Lit]) -> None:
        w = max(len(a), len(b))
        for i in range(w):
            x = a[i] if i < len(a) else False
            y = b[i] if i < len(b) else False
            if isinstance(x, bool):
                self.add_unit(y if x else neg(y))
            elif isinstance(y, bool):
                self.add_unit(x if y else neg(x))
            elif x != y:
                self.add_clause(-x, y)
                self.add_clause(x, -y)

    def at_most_const(self, bits: Sequence[Lit], limit: int) -> Lit:
        """Literal que es True sii valor(bits) <= limit."""
        if limit < 0:
            return False
        w = max(len(bits), limit.bit_length())
        if limit >= (1 << w) - 1:
            return True
        # Recorrido LSB -> MSB: en empate de prefijo manda el sufijo inferior;
        # si el bit i rompe el empate, su comparacion domina (ok = mux(b_i, c_i, ok)).
        ok: Lit = True
        for i in range(w):
            b = bits[i] if i < len(bits) else False
            if (limit >> i) & 1:
                ok = self.or2(neg(b), ok)
            else:
                ok = self.and2(neg(b), ok)
        return ok

    def at_least_const(self, bits: Sequence[Lit], bound: int) -> Lit:
        """Literal que es True sii valor(bits) >= bound."""
        if bound <= 0:
            return True
        return neg(self.at_most_const(bits, bound - 1))

    # ------------------------------------------------------------------
    # Gadget algebraico central para FIPS 203
    # ------------------------------------------------------------------

    def constrain_mod_interval(
        self,
        terms: Sequence[tuple[Lit, int]],
        q: int,
        intervals: Sequence[tuple[int, int]],
        extra_rhs: Sequence[tuple[Lit, int]] = (),
    ) -> list[Lit]:
        """Impone:  sum(terms)  ==  r + sum(extra_rhs)  (mod q),
        con r en alguno de los intervalos cerrados [L, U] contenidos en [0, q-1].

        Los terminos de extra_rhs se pasan a LHS mod q usando
            -l * w  ==  (¬l) * (w mod q) - (w mod q)   (mod q),
        de modo que TODO el lado izquierdo es una suma no negativa de pesos en [0, q-1].
        Asi basta un cociente entero sin signo Q >= 0:
            S_lhs_total = r + q * Q,
        sin riesgo de cocientes negativos ni perdida de soluciones (completitud).
        Devuelve el bit-vector LSB-first del residuo r en [0, q-1].
        """
        red_terms: list[tuple[Lit, int]] = []
        const_shift = 0
        for l, w in terms:
            wm = w % q
            if l is not False and wm:
                red_terms.append((l, wm))
        for l, w in extra_rhs:
            wm = w % q
            if l is True or l is False:
                if l is True:
                    const_shift = (const_shift + wm) % q
            elif wm:
                red_terms.append((neg(l), wm))
                const_shift = (const_shift + wm) % q
        if const_shift:
            red_terms.append((True, (-const_shift) % q))

        max_lhs = sum(w for _, w in red_terms)

        # Caso exacto: r es una constante publica (ej. coeficiente t_i de la llave publica)
        if len(intervals) == 1 and intervals[0][0] == intervals[0][1]:
            r_const = intervals[0][0]
            if not 0 <= r_const < q:
                raise ValueError("r_const fuera de [0, q-1]")
            if max_lhs < r_const:
                self.add_clause()  # UNSAT inmediato
                return self.const_bits(r_const, q.bit_length())
            max_q = max_lhs // q
            q_bits = self.new_vars(max(1, max_q.bit_length()))
            lhs = self.sum_weighted(red_terms)
            rhs_terms: list[tuple[Lit, int]] = [(qb, q << j) for j, qb in enumerate(q_bits)]
            rhs_terms.append((True, r_const))
            rhs = self.sum_weighted(rhs_terms)
            self.constrain_eq(lhs, rhs)
            return self.const_bits(r_const, q.bit_length())

        # Caso intervalo(s): r es un vector de bits de ancho q.bit_length()
        w_q = q.bit_length()
        r_bits: list[Lit] = self.new_vars(w_q)
        # r < q siempre
        self.add_unit(self.at_most_const(r_bits, q - 1))

        conds: list[Lit] = []
        for lo, hi in intervals:
            if not (0 <= lo <= hi < q):
                raise ValueError(f"Intervalo invalido [{lo}, {hi}] para q={q}")
            ge = self.at_least_const(r_bits, lo)
            le = self.at_most_const(r_bits, hi)
            conds.append(self.and2(ge, le))
        disj: Lit = False
        for cnd in conds:
            disj = self.or2(disj, cnd)
        self.add_unit(disj)

        if max_lhs == 0:
            self.constrain_eq(r_bits, [])
            return list(r_bits)
        max_q = max(0, max_lhs // q)
        q_bits = self.new_vars(max(1, max_q.bit_length()))
        lhs = self.sum_weighted(red_terms)
        rhs_terms: list[tuple[Lit, int]] = [(qb, q << j) for j, qb in enumerate(q_bits)]
        rhs_terms += [(rb, 1 << j) for j, rb in enumerate(r_bits)]
        rhs = self.sum_weighted(rhs_terms)
        self.constrain_eq(lhs, rhs)
        return list(r_bits)

    # ------------------------------------------------------------------
    # Verificacion interna (util para tests)
    # ------------------------------------------------------------------

    def eval_bits(self, bits: Sequence[Lit], assignment: dict[int, bool]) -> int:
        val = 0
        for i, b in enumerate(bits):
            if lit_value(b, assignment):
                val |= 1 << i
        return val
