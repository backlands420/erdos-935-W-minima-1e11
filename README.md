# Erdős #935: exact minima of W_l(n) (product of the primes with exponent exactly 1 in n(n+1)…(n+l)) for n < 10^11

**Partial result only (finite data).** It does not settle the three questions of #935 (uniform bounds on the powerful part of products of consecutive integers).

Notation. For l = 2, 3 and P = n(n+1)…(n+l), W_l(n) = product of the primes p with v_p(P) = 1 (so Q_2(P)/P = 1/W_l(n), where Q_2(P) is the powerful part of P; for p ≤ l the valuations of the l+1 terms add up). The site's own working report on #935 (July 2026) tabulates the exact minimum of W_2 and W_3 for every decade of n up to 10^9. This extends the table to n < 10^11 (two more decades, a factor 100) and reproduces every row of the report's table up to 10^9. Steven Kearney's submission 8ryykf (December 2026) gives Lean proofs of the three parts of #935 that rest on OpenAI's (unrefereed) abc formalization; this repository is independent finite data and does not depend on or test that work.

## Result (exact minimum of W_l(n) over each decade, with the unique minimizer)
| decade of n | min W_2 | n | min W_3 | n |
|---|---:|---:|---:|---:|
| 10^4 – 10^5 | 515 | 59,534 | 1,306,855 | 23,760 |
| 10^5 – 10^6 | 985 | 332,928 | 58,997,939 | 530,450 |
| 10^6 – 10^7 | 8,113 | 1,294,298 | 128,066,455 | 2,328,480 |
| 10^7 – 10^8 | 36,395 | 96,549,408 | 15,586,040,119 | 63,101,375 |
| 10^8 – 10^9 | 460,357 | 128,961,799 | 9,377,106,367,033 | 129,800,448 |
| **10^9 – 10^10** | **92,015** | **2,239,277,040** | **21,962,124,974,405** | **3,538,941,119** |
| **10^10 – 10^11** | **4,948,535** | **14,300,029,979** | **209,361,535,050,835** | **14,300,029,978** |

(The first five rows equal the report's table.) Second-smallest values, to show uniqueness: 10^9–10^10: W_2 9,789,385 (n = 2,755,095,120), W_3 68,682,359,037,215 (n = 2,239,277,040); 10^10–10^11: W_2 7,033,053 (n = 76,069,501,248), W_3 3,545,071,544,357,147 (n = 13,051,463,047).

Factorisations of the new winners (checked by plain trial division). n = 2,239,277,040 = 2^4·3^2·5·7·11·13^2·239, n+1 = 79^2·599^2, n+2 = 2·33,461^2, so W_2 = 5·7·11·239 = 92,015. n = 14,300,029,979 = 41^2·47^2·3851, n+1 = 2^2·3^5·5·107^2·257, n+2 = 61^3·251^2, so W_2 = 5·257·3851 = 4,948,535; the preceding integer n = 14,300,029,978 = 2·13^2·17·29·85,817 gives W_3 = 5·17·29·257·3851·85,817 = 209,361,535,050,835. n = 3,538,941,119 = 7·17^2·113^2·137, n+1 = 2^6·3^2·5·11·13^2·661, n+2 = 19^2·31^2·101^2, n+3 = 2·53^2·629,929, so W_3 = 5·7·11·137·661·629,929 = 21,962,124,974,405.

Consequence (exact, from Q_2(P)/P = 1/W): for 10^10 ≤ n < 10^11, Q_2(n(n+1)(n+2)) ≤ n(n+1)(n+2)/4,948,535 and Q_2(n(n+1)(n+2)(n+3)) ≤ n(n+1)(n+2)(n+3)/209,361,535,050,835. Finite data only.

## Method
`src/w935x.c` (exact): segments of 2^19 integers; for each m the exponents of 2 and 3 are stored separately; for every prime 5 ≤ p ≤ 320,000 the multiples of p are visited, p is removed exactly (division by the 2-adic inverse of p) and counted in the exponent-one part only if v_p(m) = 1; the remaining cofactor of m < 1.02·10^11 is 1 or a prime and counts as exponent one. For each n the l+1 parts are multiplied (128-bit, with an overflow guard far above any minimum) and 2 and 3 are added only when their summed valuation over the l+1 terms is exactly 1. The 20 smallest (W, n) per l are kept. Runtime: 66 s for 10^9..10^10 and about 10 min for 10^10..10^11 on 4 cores.

## Checks
* Reproduces all rows of the working report's table up to 10^9.
* Independent second implementation `src/w935.c` (float sieve in log scale, different code path): reproduces decades 4..9 (`data/float_sieve_decades_4_to_9.txt`) and, on two 10^9-wide sub-ranges of the new decade (n in [1.4·10^10, 1.5·10^10) and [7.6·10^10, 7.7·10^10)), the same minimizers (`data/float_sieve_check_*.txt`); the winners were also factored by plain trial division in Python.
* Blind review (`review/`): a separate Claude instance, given only the definition, wrote its own exact program (`review/w_blind.c`, 128-bit products, 32-bit remainders so only up to 4.29·10^9) and found, for [2.2·10^9, 2.3·10^9) and [3.5·10^9, 3.6·10^9): W_2 = 92,015 (n = 2,239,277,040), W_3 = 68,682,359,037,215 (same n) and W_2 = 34,864,445, W_3 = 21,962,124,974,405 (n = 3,538,941,119), identical to my exact scan and to the float sieve (`review/blind_results.txt`). The blind reviewer did not run on the 10^10–10^11 decade, which is covered by my exact scan plus the float-sieve check on two sub-ranges (see above).

## Reproduce
```
gcc -O3 -march=native -fopenmp -o w935x src/w935x.c
./w935x 1000000000 10000000000 4
./w935x 10000000000 20000000000 4     # ... and so on up to 100000000010 (chunks in data/chunk_*.txt)
```

## Disclosure
Computed with AI assistance: Claude (Anthropic) wrote and ran the code; a second Claude instance did the blind review. No Lean, no human referee; the submitter did not check the mathematics personally.

Second session (before publishing): recomputed W_l for all eight listed values (four winners and four second-best) by plain factorisation, all equal; recomputed the decades 10^4–10^5 and 10^5–10^6 by brute force, same minima and minimizers; checked that the minima over the nine chunk files equal the 10^10–10^11 row and its second-best values. It did not rescan 10^9–10^11.
