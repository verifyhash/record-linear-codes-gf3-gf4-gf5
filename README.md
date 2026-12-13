# Four New Record Linear Codes over $\mathbb{F}_3$, $\mathbb{F}_4$, and $\mathbb{F}_5$

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25143987.svg)](https://doi.org/10.5281/zenodo.25143987)

This repository provides explicit systematic generator matrices and standalone exhaustive verifiers for **four new linear codes** over $\mathbb{F}_3$, $\mathbb{F}_4$, and $\mathbb{F}_5$ that strictly improve four long-standing (`2001`–`2008`) lower bounds in Markus Grassl's online database [`codetables.de`](https://www.codetables.de/) (checked live on `2026-12-13`):

- **$[230, 10, 142]_3$** over $\mathbb{F}_3$ (`+1` over the `2001-12-17` lower bound `141`, upper bound `146`)
- **$[222, 12, 144]_4$** over $\mathbb{F}_4$ (`+1` over the `2008-05-17` lower bound `143`, upper bound `155`)
- **$[217, 12, 140]_4$** over $\mathbb{F}_4$ (`+1` over the `2008-05-17` lower bound `139`, upper bound `151`)
- **$[91, 8, 63]_5$** over $\mathbb{F}_5$ (`+1` over the `2003-07-07` lower bound `62`, upper bound `67`)

All four codes are mutually independent (none follows from another by puncturing, shortening, or extension), projective ($d^\perp \ge 3$), and **100% exhaustively verified** across every nonzero codeword in $\mathbb{F}_q^k \setminus \{0\}$.

## Record Comparison Table (`codetables.de`, Checked Live `2026-12-13`)

| Field | New Code $[n, k, d]_q$ | Prior `codetables.de` LB (Date) | Gain | Published UB | Exact $A_d$ | Algebraic Parent ($|P|$ deleted) |
| :--- | :--- | :--- | :---: | :---: | ---: | :--- |
| $\mathbb{F}_3$ | `$[230, 10, 142]_3$` | `141` (`2001-12-17`) | **`+1`** | `146` | `744` | `[242, 10, 153]_3` (`|P|=12`) |
| $\mathbb{F}_4$ | `$[222, 12, 144]_4$` | `143` (`2008-05-17`) | **`+1`** | `155` | `582` | `[253, 12, 172]_4` (`|P|=31`) |
| $\mathbb{F}_4$ | `$[217, 12, 140]_4$` | `139` (`2008-05-17`) | **`+1`** | `151` | `516` | `[253, 12, 172]_4` (`|P|=36`) |
| $\mathbb{F}_5$ | `$[91, 8, 63]_5$` | `62` (`2003-07-07`) | **`+1`** | `67` | `728` | `[126, 8, 95]_5` (`|P|=35`) |

## Exact Exhaustive Weight Spectra and Tightness Audit

Every entry below is computed by exhaustive enumeration of all $q^k - 1$ nonzero codewords:

| Code | Nonzero Codewords ($q^k - 1$) | Projective ($d^\perp \ge 3$) | Best 1-Punc / Parity-Ext / 1-Short $d$ | Low-Weight Spectrum ($A_d \dots A_{d+5}$) |
| :--- | ---: | :---: | :---: | :--- |
| `$[230, 10, 142]_3$` | `59,048` | `True` | `141` / `142` / `142` | $A_{142}=744$, $A_{143}=2,108$, $A_{144}=3,412$, $A_{145}=4,972$, $A_{146}=5,022$, $A_{147}=3,382$ |
| `$[222, 12, 144]_4$` | `16,777,215` | `True` | `143` / `144` / `144` | $A_{144}=582$, $A_{145}=2,364$, $A_{146}=6,750$, $A_{147}=15,114$, $A_{148}=27,708$, $A_{149}=43,062$ |
| `$[217, 12, 140]_4$` | `16,777,215` | `True` | `139` / `140` / `140` | $A_{140}=516$, $A_{141}=1,842$, $A_{142}=4,971$, $A_{143}=11,325$, $A_{144}=21,513$, $A_{145}=34,341$ |
| `$[91, 8, 63]_5$` | `390,624` | `True` | `62` / `63` / `63` | $A_{63}=728$, $A_{64}=2,716$, $A_{65}=5,924$, $A_{66}=11,504$, $A_{67}=18,316$, $A_{68}=24,132$ |

All four codes satisfy `best_1punc_d = d - 1`, `parity_ext_d = d`, and `best_1short_d = d`, confirming that neither single-coordinate puncturing, standard parity extension, nor single-coordinate shortening yields an immediate secondary bound improvement beyond the four primary parameters.

## Finite-Field Representation & Explicit Coordinate Definitions

- **$\mathbb{F}_3 = \mathbb{Z}/3\mathbb{Z}$:** symbols `0, 1, 2`.
- **$\mathbb{F}_4 = \mathbb{F}_2[\omega]/(\omega^2 + \omega + 1)$:** symbols `0 = 0`, `1 = 1`, `2 = \omega`, `3 = \omega^2`.
- **$\mathbb{F}_5 = \mathbb{Z}/5\mathbb{Z}$:** symbols `0, 1, 2, 3, 4`.

Each code is given explicitly in reduced row echelon form in `codes/*.txt` and equals the puncturing of the stated algebraic parent code on the $0$-indexed coordinate subset $P$:

### `gf3_n230_k10_d142` — $[230, 10, 142]_3$

- **Parent code:** Ternary BCH code `[242, 10, 153]_3` (`d_des = 153, b = 91`, 3-weight 9-divisible with weights `153, 162, 171`).
- **Punctured coordinates ($0$-indexed, $|P| = 12$):** `[19, 25, 38, 39, 48, 52, 60, 80, 140, 143, 190, 207]`
- **Prior `codetables.de` record (`2001-12-17`):** $[230, 10, 141]_3$ (Puncturing of shortened Construction X `[243, 11, 153]_3` (BCH `242, 153, 91`)); upper bound `146`.
- **Explicit generator matrix:** [`codes/gf3_n230_k10_d142.txt`](codes/gf3_n230_k10_d142.txt) (reduced row echelon form over $\mathbb{F}_3$, SHA-256 `dcaeca7a1df8928c...`).

### `gf4_n222_k12_d144` — $[222, 12, 144]_4$

- **Parent code:** 3-coordinate shortening `[253, 12, 172]_4` of extended quaternary BCH `[256, 15, 172]_4` (`d_des = 171, b = 1`, 4-divisible).
- **Punctured coordinates ($0$-indexed, $|P| = 31$):** `[5, 6, 9, 12, 26, 27, 39, 47, 57, 60, 63, 64, 66, 76, 78, 81, 86, 96, 105, 140, 148, 174, 177, 178, 191, 195, 210, 229, 235, 244, 252]`
- **Prior `codetables.de` record (`2008-05-17`):** $[222, 12, 143]_4$ (Shortening and puncturing of extended BCH `[256, 15, 172]_4` via `[225, 13, 145]_4`); upper bound `155`.
- **Explicit generator matrix:** [`codes/gf4_n222_k12_d144.txt`](codes/gf4_n222_k12_d144.txt) (reduced row echelon form over $\mathbb{F}_4$, SHA-256 `94878e97eae436b3...`).

### `gf4_n217_k12_d140` — $[217, 12, 140]_4$

- **Parent code:** 3-coordinate shortening `[253, 12, 172]_4` of extended quaternary BCH `[256, 15, 172]_4` (`d_des = 171, b = 1`, 4-divisible).
- **Punctured coordinates ($0$-indexed, $|P| = 36$):** `[0, 5, 9, 16, 24, 31, 40, 41, 44, 47, 49, 53, 56, 63, 64, 69, 70, 74, 88, 92, 95, 101, 106, 116, 118, 137, 140, 142, 164, 168, 172, 191, 202, 211, 214, 231]`
- **Prior `codetables.de` record (`2008-05-17`):** $[217, 12, 139]_4$ (Shortening and puncturing of BCH `[255, 14, 172]_4` (`b = 0`) via `[223, 14, 142]_4`); upper bound `151`.
- **Explicit generator matrix:** [`codes/gf4_n217_k12_d140.txt`](codes/gf4_n217_k12_d140.txt) (reduced row echelon form over $\mathbb{F}_4$, SHA-256 `7ce07b88fab9d186...`).

### `gf5_n91_k8_d63` — $[91, 8, 63]_5$

- **Parent code:** Quinary constacyclic-by-2 code `[126, 8, 95]_5` (4-weight 5-divisible with weights `95, 100, 105, 125`).
- **Punctured coordinates ($0$-indexed, $|P| = 35$):** `[2, 3, 7, 9, 20, 21, 22, 24, 28, 30, 32, 35, 38, 41, 44, 45, 51, 53, 54, 59, 62, 76, 79, 80, 82, 85, 95, 97, 98, 99, 105, 108, 115, 116, 125]`
- **Prior `codetables.de` record (`2003-07-07`):** $[91, 8, 62]_5$ (Puncturing of constacyclic-by-2 code `[126, 8, 95]_5`); upper bound `67`.
- **Explicit generator matrix:** [`codes/gf5_n91_k8_d63.txt`](codes/gf5_n91_k8_d63.txt) (reduced row echelon form over $\mathbb{F}_5$, SHA-256 `7755d0adefc98c92...`).


### Parent Code Definitions

1. **Ternary BCH $[242, 10, 153]_3$:** Narrow-sense BCH code of length $n_0 = 3^5 - 1 = 242$, designed distance $153$, offset $b = 91$, over $\mathbb{F}_3$. Its non-zero $3$-cyclotomic cosets are $C_1 = \{1, 3, 9, 27, 81\}$ and $C_{10} = \{10, 30, 90, 28, 84\}$, giving an exact 3-weight $9$-divisible spectrum ($A_{153} = 21{,}780$, $A_{162} = 19{,}844$, $A_{171} = 17{,}424$).
2. **Shortened Extended Quaternary BCH $[253, 12, 172]_4$:** Obtained by shortening the extended narrow-sense BCH code $[256, 15, 172]_4$ ($d_{\text{des}} = 171, b = 1$ over $\mathbb{F}_4$, defined via $\mathbb{F}_{2^8} = \mathbb{F}_2[\alpha]/(\alpha^8 + \alpha^4 + \alpha^3 + \alpha^2 + 1)$ with $\omega = \alpha^{85}$) at coordinates $\{0, 1, 255\}$. Its spectrum is $4$-divisible with $A_{172} = 324{,}000$.
3. **Quinary Constacyclic $[126, 8, 95]_5$:** Length-$126$ constacyclic code over $\mathbb{F}_5$ with shift constant $2$ (the `codetables.de` optimal `[126, 8, 95]_5` parent), having a 4-weight $5$-divisible spectrum ($A_{95} = 126{,}000$, $A_{100} = 78{,}120$, $A_{105} = 186{,}000$, $A_{125} = 504$).

## Independent Verification

### 1. Zero-Dependency Python 3 Exhaustive Verifier (`~4s` total)

```bash
python3 verify_codes.py
```

Verifies SHA-256 checksums, full rank $k$, projective distinctness of columns, exhaustive minimum distance $d$, exact $A_d$, exact low-weight spectrum $A_d \dots A_{d+5}$ across all $q^k - 1$ nonzero codewords, and a single-entry negative mutation control for every code.

### 2. Standalone C++20 Exhaustive Verifier (`< 0.2s` total)

```bash
g++ -O3 -std=c++20 -fopenmp verify_codes.cpp -o verify_codes && ./verify_codes
```

### 3. Magma & SageMath Independent Verification

```bash
magma verify_magma.m
sage verify_sage.sage
```

### 4. Checksum Verification

```bash
sha256sum -c SHA256SUMS
```

## References

- M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, online database at [`https://www.codetables.de/`](https://www.codetables.de/), accessed `2026-12-13` (entries `GF(3) [230, 10]`, `GF(4) [222, 12]`, `GF(4) [217, 12]`, `GF(5) [91, 8]`).
- A. E. Brouwer, *Bounds on the size of linear codes*, in *Handbook of Coding Theory* (V. S. Pless and W. C. Huffman, eds.), Elsevier, 1998, pp. 295–461.
- R. N. Daskalov and E. Metodieva, *The Linear Programming Bound for Ternary and Quaternary Linear Codes*, 2002.

## License

Released under the [MIT License](LICENSE).
