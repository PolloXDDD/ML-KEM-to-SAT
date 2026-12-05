# ML-KEM (FIPS 203) and Boolean Satisfiability

## Research motivation: practical SAT algorithms and P = NP

This repository studies Boolean satisfiability representations of algebraic relations associated with ML-KEM, the module-lattice-based key-encapsulation mechanism standardized by NIST in FIPS 203.

The primary motivation is prospective: to investigate the implications for computational cryptographic security if a practically efficient algorithm for SAT were discovered. Under P = NP, polynomially balanced and polynomial-time verifiable search relations would admit polynomial-time search algorithms. Practical performance, exact representation of the intended relation, and identification of a particular original secret are separate requirements.

Conventional conflict-driven clause-learning (CDCL) solvers, including Kissat and CaDiCaL, are used here to validate experimental models on synthetic reduced instances, not as the main premise of the project.

**Paper:** [English LaTeX article and mathematical correspondence](paper/paper.tex)

## 1. Repository contents

- `fips203.py` — Python reference implementation of ML-KEM, including SHA-3/SHAKE, sampling, polynomial arithmetic, NTT and inverse NTT, serialization, compression, K-PKE and ML-KEM. Reduced polynomial dimensions are supported for experimental models.
- `cnf_builder.py` — Boolean arithmetic and DIMACS CNF construction library, including definitional encodings, adders, weighted sums, comparators and modular constraints.
- `mlkem_sat.py` — Algebraic modeling layer, DIMACS serialization, model decoding and experimental verification.
- `fetch_acvp.py` — Retrieval of NIST ACVP reference data.
- `test_fips203.py`, `test_cnf_builder.py`, `test_mlkem_sat.py` — Reference-vector, arithmetic and synthetic-instance tests.
- `examples/` — Four archived synthetic formula/model pairs, with associated metadata.
- `bin/` — Bundled Kissat 4.0.2 executable for Linux x86-64 and its license.
- `paper/` — English LaTeX technical report.

The implementation uses Python 3.10 or newer. The experimental test suite also uses the dependencies listed in `requirements.txt`.

## 2. Experimental validation

The project reports byte-for-byte agreement with 180 selected NIST ACVP vectors:

| Parameter set | Key generation | Encapsulation | Decapsulation | Total |
|---|---:|---:|---:|---:|
| ML-KEM-512 | 25 | 25 | 10 | 60 |
| ML-KEM-768 | 25 | 25 | 10 | 60 |
| ML-KEM-1024 | 25 | 25 | 10 | 60 |
| **Total** | **75** | **75** | **30** | **180** |

The archived reduced-instance artifacts were separately checked for satisfaction of every CNF clause.

| Synthetic instance | Relation | Variables | Clauses satisfied |
|---|---|---:|---:|
| n=4, k=2 | Key relation | 3,414 | 13,483 |
| n=4, k=2 | Encapsulation relation | 6,106 | 23,199 |
| n=8, k=1 | Key relation | 3,132 | 12,362 |
| n=8, k=1 | Encapsulation relation | 7,985 | 30,310 |
| **Total** | | **20,637** | **79,354** |

## 3. Mathematical correspondence

The paper distinguishes exact Boolean representation of an algebraic relation from equivalence to the complete deterministic generation process in FIPS 203. It establishes a projection theorem under the stated arithmetic assumptions, using exact gate definitions, integer arithmetic, ring isomorphism and compression membership.

The bounded-coefficient model is a relaxation of the full seed-dependent relation. A satisfying assignment certifies the encoded constraints. Agreement with a particular original target requires additional evidence or a proof of identifiability.

The projection argument is independent of whether a CDCL solver can efficiently find an assignment.

### Why a SAT witness need not be unique

A correct SAT encoding does not require the underlying function to be injective. Different satisfying assignments can describe the same target message while differing in randomness or auxiliary values.

Let W(p) be the set of compatible witnesses for an observation p, and let M(p) be the set of their target values. If M(p) contains exactly one value, every satisfying assignment identifies that value, even when W(p) contains many witnesses. If M(p) contains several values, a satisfying assignment gives a compatible candidate but does not by itself establish that the candidate is the original.

This is also the distinction between finding a preimage of a many-to-one function and identifying its original input.

**Alice, Bob and Eve (illustrative synthetic example).** Alice and Bob share a hidden symbolic message. Eve observes a public label p. In an artificial finite model, three different witnesses may be compatible with p:

| Compatible witness | Target message |
|---|---|
| (m0, r1) | m0 |
| (m0, r2) | m0 |
| (m0, r3) | m0 |

Every witness identifies the same message m0, despite the lack of a unique complete assignment. If another compatible witness has a distinct message m1, the observation alone cannot distinguish m0 from m1.

The reduced synthetic experiments report examples of target agreement despite multiple randomness assignments. Universal uniqueness is therefore not a prerequisite for encoding correctness. The example is conceptual, not a procedure for attacking a deployed system. In ML-KEM the encapsulated value concerns key establishment, rather than an application-layer plaintext.

The primary research motivation remains the hypothetical availability of a practical SAT algorithm; existing CDCL solvers are experimental validation tools.

### Instance-specific recovery despite global non-injectivity

Global non-injectivity does not imply that every observation has multiple possible original messages. A single observation can have a unique compatible target even if other observations admit collisions.

**Explicit Alice–Bob–Eve example (artificial finite relation):**

| Message | Public observation |
|---|---|
| YES | A |
| NO | A |
| HELLO | B |

Alice sends Bob **HELLO** in this illustrative model. Eve observes B and knows the relation. The only compatible message at B is HELLO, even though YES and NO collide at A. Thus the absence of universal uniqueness does not prevent recovery in this particular instance.

The supplied development log also reports a reduced ML-KEM experiment (n=8, k=1) in which the original internal message byte was **0xB9** and the recovered byte was **0xB9**. The shared key matched the reference value, and the reported second-message test returned UNSAT, despite multiple compatible randomness tuples. These are reported synthetic experimental results, not a full-parameter or application-layer decryption claim.

## 4. Representation sizes at standardized dimensions

The original experimental report records the following counts for NIST ACVP test data. These are reported encoding counts, not successful full-parameter searches.

| Parameter set | Relation | Domain | Variables | Clauses | Reported generation |
|---|---|---|---:|---:|---:|
| ML-KEM-512 | Key | Coefficient | 13,437,862 | 53,729,799 | 55 s |
| ML-KEM-512 | Key | NTT | 7,219,553 | 28,779,808 | 47 s |
| ML-KEM-512 | Encapsulation | Coefficient | 20,201,081 | 80,712,088 | 82 s |
| ML-KEM-512 | Encapsulation | NTT | 84,044,748 | 336,035,469 | 349 s |
| ML-KEM-768 | Key | Coefficient | 30,340,192 | 121,326,626 | 124 s |
| ML-KEM-768 | Key | NTT | 11,141,537 | 44,418,516 | 45 s |
| ML-KEM-768 | Encapsulation | Coefficient | 40,598,596 | 162,268,992 | 167 s |
| ML-KEM-1024 | Key | Coefficient | 53,634,509 | 214,492,640 | 223 s |
| ML-KEM-1024 | Key | NTT | 15,282,453 | 60,932,325 | 62 s |
| ML-KEM-1024 | Encapsulation | Coefficient | 67,205,217 | 268,681,176 | 275 s |

Most disk-size figures in the original report were estimates. One ML-KEM-512 NTT key-relation artifact was reported as 704.5 MiB.

## 5. CDCL benchmarks: validation, not the primary objective

The following single-run timings were reported for synthetic coefficient-domain instances with k=1.

| Reduced degree | Key relation (Kissat 4.0.2) | Encapsulation relation (Kissat 4.0.2) |
|---|---:|---:|
| n=4 | 0.064 s | 0.065 s |
| n=8 | 6.4 s | 10.3 s |
| n=16 | >120 s (timeout) | >120 s (timeout) |

For selected n=8 instances, the project additionally reports unique target values established by second-solution tests. These observations do not establish general uniqueness, an asymptotic lower bound or a security-level estimate. The final archived formulas and the intermediate timing logs have slightly different counts in some cases.

## 6. Test coverage

The reference tests cover known-answer vectors, ring arithmetic, encapsulation/decapsulation round trips and implicit rejection. The CNF tests compare arithmetic primitives against integer evaluation and include synthetic end-to-end experiments.

## 7. Interpretation and future research

The project is a conditional study of the relationship between efficient satisfiability algorithms and computational cryptography. The practical availability of a polynomial-time algorithm for NP-complete problems would have profound consequences for cryptographic assumptions. The paper separates that conditional question from current CDCL results, the exactness of the modeled relation, and information-theoretic identifiability.

Further research should emphasize formal verification of the encoding, precise definitions of the modeled relations, independent reference checks and reproducible synthetic benchmarks.

## References

- NIST, [FIPS 203: Module-Lattice-Based Key-Encapsulation Mechanism Standard](https://doi.org/10.6028/NIST.FIPS.203), August 2024.
- NIST, [ACVP ML-KEM specification](https://pages.nist.gov/ACVP/draft-celi-acvp-ml-kem.html).
- [Repository technical report](paper/paper.tex).
