# FIPS 203 (ML-KEM) como SAT (`.cnf` DIMACS) para recuperación de llave o mensaje

Exactamente la analogía de *"SHA-3 → `.cnf` de preimagen: si resuelves el `.cnf`, tienes la preimagen"*,
pero aplicada a **FIPS 203 (ML-KEM / Kyber final, agosto 2024)** usando **únicamente información pública**
(`ek`, y opcionalmente `ct`):

| Modo | Entrada pública | Si el SAT solver devuelve `SAT`, obtienes… |
|---|---|---|
| `keygen` | `ek = (t̂, ρ)` | `(s, e)` con `A·s + e ≡ t (mod 3329, Xⁿ+1)` y coeficientes en `[-η₁, η₁]` → **`dk_PKE` exacto** (desencapsula cualquier ciphertext válido). |
| `decap` | `ek` y `ct = (c₁, c₂)` | `m ∈ {0,1}ⁿ` y randomness `(y, e₁, e₂)` tal que `K-PKE.Encrypt(ek, m, r) = ct` → **mensaje `m` y secreto compartido `K = SHA3-512(m ‖ H(ek))[:32]`**. |

La implementación de FIPS 203 (`fips203.py`) está **validada byte por byte contra los 180 vectores
oficiales ACVP de NIST** (75 de KeyGen + 105 de Encaps/Decaps en ML-KEM-512/768/1024).

---

## 1. Archivos

- `fips203.py` — FIPS 203 completo en Python puro (`hashlib`): SHA-3/SHAKE, `SampleNTT` (`ρ ‖ j ‖ i`),
  `SamplePolyCBD`, NTT/`NTT⁻¹`/`MultiplyNTTs`, `ByteEncode/Decode`, `Compress/Decompress`, K-PKE y ML-KEM.
  Soporta además anillos reducidos `n = 2, 4, …, 128` con el mismo `q = 3329` y `ζₙ = 17^(256/n) mod 3329`
  para construir instancias de juguete con idéntica aritmética.
- `cnf_builder.py` — Motor de *bit-blasting* → CNF (Tseitin con plegado de constantes, sumadores completos
  de 3 vars / 12 cláusulas ternarias, árboles *carry-save* tipo Wallace, comparadores y gadget modular).
  Escribe DIMACS en una sola pasada con RAM `O(1)`.
- `mlkem_sat.py` — Codificador FIPS 203 → `.cnf` + `.map.json`, decodificador de modelos (`decode`),
  verificador público independiente y demo de punta a punta (`demo`).
- `fetch_acvp.py` — Descarga los vectores oficiales ACVP de NIST y extrae solo entradas públicas (`ek`, `ct`).
- `test_fips203.py`, `test_cnf_builder.py`, `test_mlkem_sat.py` — Tests de vectores NIST, pruebas contra
  fuerza bruta de los circuitos y pruebas de **completitud/sonido** del codificador.
- `examples/` — Cuatro instancias de juguete ya generadas y **resueltas con Kissat**, con su `.cnf`,
  `.map.json`, `.public.json` y `.model.txt` (1.4 MiB en total).

> **Dependencias:** generar `.cnf` (`keygen`/`decap`) y decodificar (`decode`) usa **solo la stdlib de Python ≥ 3.10**.
> `pip install -r requirements.txt` (`python-sat`) solo hace falta para `demo` sin solver externo,
> `--check-unique` y los tests.

---

## 2. Uso rápido

### A. Demo resoluble de punta a punta (juguete, `q = 3329`, `du = 10`, `dv = 4`)

```bash
# Recuperar llave privada (n=8, k=1): ~6 s con Kissat
python mlkem_sat.py demo --mode keygen --toy --n 8 --k 1 --out-dir /tmp/demo_kg

# Recuperar mensaje m y secreto compartido K: ~10-30 s con Kissat
python mlkem_sat.py demo --mode decap --toy --n 8 --k 1 --out-dir /tmp/demo_dec
```

Se incluye `bin/kissat` (Kissat 4.0.2 precompilado para Linux x86_64, licencia MIT en `bin/kissat.LICENSE`),
que `demo` detecta automáticamente. Si tienes otro `kissat`/`cadical` en `PATH` puedes indicarlo con
`--solver`; con `--solver none` usa CaDiCaL de `python-sat` leyendo el `.cnf` desde disco. Al final verifica
la solución matemáticamente y prueba con una cláusula de bloqueo si el secreto es único (`--no-check-unique`
para omitir).

En el flujo manual puedes usar `kissat` si está instalado o directamente `./bin/kissat`.

### B. Flujo manual como con SHA-3 (`generar .cnf → solver → decodificar`)

```bash
# 1. Generar el .cnf SOLO a partir de datos públicos (aquí del ejemplo n=8 ya incluido)
python mlkem_sat.py keygen --toy --n 8 --k 1 \
  --ek examples/n8_k1/keygen_Toy-MLKEM_n8_k1.public.json \
  --out /tmp/mi_keygen.cnf --map /tmp/mi_keygen.map.json

# 2. Resolver con cualquier SAT solver DIMACS
kissat -q /tmp/mi_keygen.cnf > /tmp/modelo.txt        # o: cadical -q /tmp/mi_keygen.cnf > /tmp/modelo.txt
                                                      # o: minisat /tmp/mi_keygen.cnf /tmp/modelo_minisat.txt

# 3. Decodificar la asignación y verificar contra la llave pública
python mlkem_sat.py decode --map /tmp/mi_keygen.map.json --model /tmp/modelo.txt
```

Para mensaje + secreto compartido usando el ejemplo `decap`:

```bash
python mlkem_sat.py decap --toy --n 8 --k 1 \
  --ek examples/n8_k1/decap_Toy-MLKEM_n8_k1.public.json \
  --ct examples/n8_k1/decap_Toy-MLKEM_n8_k1.public.json \
  --out /tmp/mi_decap.cnf --map /tmp/mi_decap.map.json
kissat -q /tmp/mi_decap.cnf > /tmp/modelo_dec.txt
python mlkem_sat.py decode --map /tmp/mi_decap.map.json --model /tmp/modelo_dec.txt
```

### C. Parámetros reales NIST (ML-KEM-512 / 768 / 1024)

```bash
python fetch_acvp.py
python test_fips203.py   # valida contra los 180 vectores ACVP descargados

# Conteo exacto de vars/cláusulas SIN escribir gigas a disco:
python mlkem_sat.py keygen --ek acvp_data/ML-KEM-512.ek.hex --stats-only --domain ntt
python mlkem_sat.py decap  --ek acvp_data/ML-KEM-512.ek.hex --ct acvp_data/ML-KEM-512.ct.hex --stats-only

# Escribir el DIMACS real de ML-KEM-512 (705 MiB en --domain ntt; requiere >= 8 GiB RAM para cargarlo):
python mlkem_sat.py keygen --ek acvp_data/ML-KEM-512.ek.hex --domain ntt \
  --out /var/tmp/mlkem512_keygen.cnf --map /var/tmp/mlkem512_keygen.map.json
```

El nivel (`ML-KEM-512/768/1024`) se autodetecta por la longitud de `ek` (800 / 1184 / 1568 bytes).

---

## 3. Cómo se codifica exactamente (y por qué NO hace falta meter SHA-3/SHAKE en el CNF)

En un ataque de preimagen a SHA-3 hay que bit-blastear Keccak porque **toda** la entrada es secreta.
En FIPS 203 ocurre algo distinto y muy conveniente:

1. **`ρ` es público** (son los últimos 32 bytes de `ek`). Por tanto `Â = SampleNTT(XOF(ρ))` es una
   **matriz de constantes conocidas**. No hay multiplicaciones variable × variable en ningún lado.
2. **No hay que invertir `PRF = SHAKE256(σ ‖ nonce)` ni `G(d ‖ k)`.** `SamplePolyCBD_η` produce
   coeficientes `a − b` con `a, b ~ Binomial(η, 1/2)`, cuyo **soporte exacto** es `[-η, η]`.
   Cuantificar directamente sobre todos los vectores `s, e ∈ [-η₁, η₁]^{kn}` da exactamente el mismo
   conjunto de llaves posibles (problema **Module-LWE** de búsqueda), sin codificar SHAKE.
3. En `decap`, recuperado `m`, el secreto ML-KEM se calcula fuera del SAT en una línea:
   `(K, r) = G(m ‖ H(ek))`. Cualquier `m` que satisfaga el CNF reproduce `ct`, y el `(y, e₁, e₂)` único
   coincide con el `SamplePolyCBD(PRF(r))` real (verificado en `decode`: `kpke_encrypt_matches_ct = True`).

### 3.1 Variables primarias (binario desplazado sin simetrías)

Cada coeficiente pequeño `x ∈ [-η, η]` se representa como `u = x + η ∈ [0, 2η]` en `w = ⌈log₂(2η+1)⌉` bits
(3 bits para `η = 2` y `η = 3`):

- `η = 3`: una cláusula `(¬u₂ ∨ ¬u₁ ∨ ¬u₀)` prohíbe `u = 7`.
- `η = 2`: `(¬u₂ ∨ ¬u₁)` y `(¬u₂ ∨ ¬u₀)` prohíben `u ∈ {5,6,7}`.

Es una representación **única** por valor (a diferencia de las `2η` bits de CBD, donde `+1 − 1` genera
muchas asignaciones equivalentes para el mismo coeficiente).

Para una constante pública `c`, `c·x = c·u − c·η ≡ Σᵣ ((c·2ʳ) mod q)·uᵣ − c·η (mod q)`.
El término constante `c·η` se acumula en `off`.

### 3.2 Ecuaciones de `keygen` (Module-LWE)

Pasando `t̂` y `Â` por `NTT⁻¹` en Python (todo público), `t̂ = Â ∘ ŝ + ê` equivale a la convolución
negacíclica en `R_q = Z_3329[X]/(Xⁿ+1)`:

```
t[i][p] ≡ Σ_{j=0..k-1} ( A[i][j] ⋆ s[j] )[p] + e[i][p]   (mod 3329)
```

donde `(f ⋆ g)[p] = Σ_{m≤p} f[m]·g[p−m] − Σ_{m>p} f[m]·g[n+p−m]`.

Con `--domain ntt` también puedes codificarlo en dos etapas (`s → ŝ = NTT(s)` y luego productos en `T_q`
con `γᵢ = ζ^(2·brv(i)+1)`), lo que reduce el número de cláusulas en parámetros grandes (~1.9× menos en
`keygen`), aunque en solvers CDCL introduce más variables auxiliares intermedias y ramifica peor en tallas
pequeñas (`--domain auto` usa `coeff` por eso).

### 3.3 Ecuaciones de `decap` (inversión de K-PKE.Encrypt con `Compress`)

Incógnitas: `m ∈ {0,1}ⁿ`, `y ∈ [-η₁,η₁]^{kn}`, `e₁, e₂ ∈ [-η₂,η₂]`.

```
u_pre[i][p] = (Aᵀ ⋆ y)[i][p] + e1[i][p]              con  Compress_du(u_pre[i][p]) == c1[i][p]
v_pre[p]    = (t  ⋆ y)[p]    + e2[p]    + 1665·m[p]  con  Compress_dv(v_pre[p])    == c2[p]
```

(`Decompress₁(1) = ⌈3329/2⌋ = 1665`.)

Para `d > 1`, la condición `Compress_d(x) = c` **no es una igualdad**, sino un **intervalo de redondeo**
en `[0, 3328]`:

```
L(c) = ⌈(3329·c − 1664) / 2^d⌉  ≤  x  ≤  ⌊(3329·(c+1) − 1665) / 2^d⌋ = U(c)
```

Para `c = 0` el intervalo cruza el `0 mod q`, así que es la unión `[0, U₀] ∪ [L₁, 3328]`.
`fips203.compress_bucket_intervals(c, d)` los tabula de forma exacta sobre los 3329 residuos, y el
comparador binario impone `(r ≤ U₀) ∨ (r ≥ L₁)`.

### 3.4 El gadget modular central (sin circuitos de división)

Todas las ecuaciones anteriores tienen la forma `Σ wᵢ·ℓᵢ ≡ r (mod 3329)` con pesos `wᵢ ∈ [0, 3328]`
conocidos y literales booleanos `ℓᵢ`. Los desplazamientos `off` se pasan al lado izquierdo módulo `q`
(`−off ≡ q − off`), de modo que **toda la suma izquierda `S` es un entero no negativo**. Entonces:

```
Σ wᵢ·ℓᵢ  =  r  +  3329 · Q,     Q ∈ [0, ⌊S_max / 3329⌋]  (bits sin signo)
```

Como `S ≥ 0` y `r < 3329`, **nunca se requieren cocientes negativos** (garantiza completitud).
`q·Q` es simplemente una suma de constantes `3329·2ʲ` por los bits de `Q`.

- Se suman `Σ wᵢ·ℓᵢ` y `r + 3329·Q` con dos *bit-heaps* carry-save (cada constante binaria coloca `ℓᵢ`
  en las columnas donde tiene bits en 1; se comprimen con *full-adders* y se cierra con *ripple-carry*).
- Se igualan bit a bit ambos vectores (2 cláusulas por bit).
- Se impone `r = t[i][p]` (constante, en `keygen`) o `r ∈ [L, U]` (comparadores, en `decap`).

### 3.5 Nota sobre `z` en la llave privada ML-KEM

`dk = dk_PKE ‖ ek ‖ H(ek) ‖ z`. Los 32 bytes `z` solo se usan en el **rechazo implícito** de
Fujisaki-Okamoto (`K̄ = J(z ‖ c')`) cuando llega un ciphertext inválido. `z` es estadísticamente
independiente de `ek` y de cualquier ciphertext honesto: **ningún ataque** (SAT o no) puede recuperarlo
de datos públicos. Recuperar `dk_PKE` basta para desencapsular todos los ciphertexts válidos;
`decode` devuelve `dk_pke_hex` y `dk_with_zero_z_hex` (`z = 0…0`).

---

## 4. Tamaños exactos medidos en parámetros reales NIST

Conteos **exactos** producidos por este código con los vectores ACVP oficiales (`--stats-only`, Python puro;
tamaño en disco estimado a ~24 B/cláusula, salvo la fila medida en disco real):

| Parámetro | Ataque | Dominio | Variables | Cláusulas | Tamaño DIMACS | Generación (Python) |
|---|---|---|---:|---:|---:|---:|
| ML-KEM-512 | `keygen` | `coeff` | 13,437,862 | 53,729,799 | ~1.26 GiB | 55 s |
| ML-KEM-512 | `keygen` | `ntt` | 7,219,553 | 28,779,808 | **704.5 MiB** (medido) | 47 s |
| ML-KEM-512 | `decap` | `coeff` | 20,201,081 | 80,712,088 | ~1.85 GiB | 82 s |
| ML-KEM-512 | `decap` | `ntt` | 84,044,748 | 336,035,469 | ~7.69 GiB | 349 s |
| ML-KEM-768 | `keygen` | `coeff` | 30,340,192 | 121,326,626 | ~2.78 GiB | 124 s |
| ML-KEM-768 | `keygen` | `ntt` | 11,141,537 | 44,418,516 | ~1.02 GiB | 45 s |
| ML-KEM-768 | `decap` | `coeff` | 40,598,596 | 162,268,992 | ~3.71 GiB | 167 s |
| ML-KEM-1024 | `keygen` | `coeff` | 53,634,509 | 214,492,640 | ~4.91 GiB | 223 s |
| ML-KEM-1024 | `keygen` | `ntt` | 15,282,453 | 60,932,325 | ~1.40 GiB | 62 s |
| ML-KEM-1024 | `decap` | `coeff` | 67,205,217 | 268,681,176 | ~6.15 GiB | 275 s |

Con variables primarias secretas se cuentan muy pocas: en `keygen` ML-KEM-512 son solo `2·2·256·3 = 3,072`
bits (`s` y `e`); en `decap` son `256 + 3072 + 2·768·3 = 7,936` bits (`m, y, e₁, e₂`). El resto son variables
auxiliares de Tseitin de los sumadores.

---

## 5. ¿Y si lo resolves? Escalabilidad real medida con Kissat 4.0.2

Tiempos en este entorno (CPU de sandbox), dominio `coeff`, `η₁ = η₂ = 2`, `du = 10`, `dv = 4`:

| Instancia (`k=1`) | Cláusulas | `keygen` (Kissat) | `decap` (Kissat) |
|---|---:|---:|---:|
| `n = 4` (dim. Module-LWE 4) | 3,106 / 8,532 | 0.064 s | 0.065 s |
| `n = 8` (dim. 8) | 12,362 / 30,310 | **6.4 s** (única `s`, UNSAT en 14 s) | **10.3 s** (`m` única, UNSAT en 23 s) |
| `n = 16` (dim. 16) | 52,735 / ~130k | **> 120 s (timeout)** | > 120 s (timeout) |
| **ML-KEM-512** (`n=256, k=2`, dim. 512) | 28.8M–53.7M / 80.7M | inviable | inviable |

**Conclusión criptográfica:** codificar FIPS 203 en SAT es totalmente posible y mecánico (este repo lo hace),
pero **resolver el `.cnf` a tamaño real es computacionalmente inviable**. Un solver CDCL genérico no aprovecha
la estructura geométrica de retículos: enfrenta una búsqueda exponencial sobre `[-η, η]^{kn}` propagada por
miles de acarreos modulares entrelazados. Ya duplicar `n` de 8 a 16 (dimensión 8 → 16) dispara el tiempo de
segundos a >2 minutos.

Incluso los mejores ataques especializados en retículos (*primal attack* con reducción BKZ / tamizado,
estimados con `lattice-estimator`) dejan a ML-KEM-512 en la **Categoría 1 de NIST** (≥ seguridad de AES-128,
del orden de `2^143` operaciones clásicas Core-SVP), ML-KEM-768 en Categoría 3 (≥ AES-192) y ML-KEM-1024 en
Categoría 5 (≥ AES-256). Un SAT solver de propósito general queda muchísimos órdenes de magnitud por detrás
de BKZ/tamizado en estas instancias.

---

## 6. Tests

```bash
python fetch_acvp.py
python test_fips203.py      # 180/180 vectores NIST ACVP + isomorfismo NTT + rechazo implícito FO
python test_cnf_builder.py  # sumadores, carry-save, comparadores y mod-intervalos vs fuerza bruta
python test_mlkem_sat.py    # 24 combos de completitud (secreto real siempre SAT) + end-to-end sin pistas
```

---

## 7. Posibles mejoras para investigación SAT/criptoanálisis

- **Codificaciones Pseudo-Booleanas (PB):** cada ecuación `Σ wᵢ·ℓᵢ − 3329·Q = r` es una restricción PB/lineal
  entera; usar BDDs, *generalized totalizers* o solvers PB/CP-SAT nativos (o exportar a OPB) evita parte de
  las variables de acarreo.
- **Pistas estadísticas de CBD (heurísticas incompletas):** acotar la norma `ℓ₁` de `s` cerca de su media
  `kn·E|CBD_η|` reduce el espacio con alta probabilidad, pero deja de ser una codificación completa del
  soporte (por eso no viene activado por defecto).
- **Restricciones híbridas:** combinar poda por reducción de retículos (LLL/BKZ ligero sobre `A`) para fijar
  o acotar coordenadas antes de pasar a SAT, o solvers con razonamiento lineal modular nativo (SMT `QF_BV` /
  `QF_LIA` como línea base contra el CNF).
