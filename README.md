# A Hadamard matrix of order 6876

`H6876.txt.gz` holds a matrix H with 6876 rows of 6876 entries, written `+` for 1 and `-` for −1, such that H·Hᵀ = 6876·I.

- SHA-256 of the uncompressed text: `a9f67047a301ba31ee78ad3d420bdf3a8e23a536dc9914403a182d30119d9708`
- To check it: `python3 verify.py` (Python 3.10 or later, standard library only, under a minute). The script tests all 23,636,250 pairs of rows, then rebuilds the matrix from the base in `base-95.json` and compares it with the file.
- DOI of the matrix file: [10.5281/zenodo.24990858](https://doi.org/10.5281/zenodo.24990858) (Zenodo).

## Is the order new?

6876 = 4 · 9 · 191. The Hadamard Matrix Explorer (math74.com/Hadamard, version 68) listed 6876 among the orders below 10,000 with no known Hadamard matrix when its list was fetched on 9 December 2026 at 01:28, 01:41 and 01:49 UTC. We are not aware of an earlier construction. If you know of one, please open an issue in this repository.

## Construction

For a sequence x on Z_m write x*(t) = x(−t) and P_x(s) = Σ_t x(t)·x(t+s).

**Aligned base** (here m = 95, file `base-95.json`). Four pairs (u_i, v_i), i = 1..4, of sequences on Z_m with entries 0, 1, −1 such that

1. the supports of u_i and v_i are complementary in Z_m;
2. the supports of u_1 and u_2 are symmetric (closed under t → −t);
3. supp u_4 = −(Z_m ∖ supp u_3);
4. Σ_i P_{u_i}(s) = −2 and Σ_i P_{v_i}(s) = 0 for every s ≠ 0;
5. the u_i have 2m − 1 non-zero entries in all.

Conditions 1, 4 and 5 say that the four sign functions u_i(t) + (−1)^z·v_i(t) on Z_2 × Z_m have total periodic autocorrelation −4 at every non-zero shift. Conditions 2 and 3 restrict where the two halves of each function agree. In this base the sums of u_1..u_4 are 0, 0, 1, 0 and all eight sequences are fixed by the multipliers 1, 11, 26 of Z_95.

**Lift of width 9.** Take the Golay pair a = (1, 1, 1, −1), b = (1, 1, −1, 1) of length L = 4, put c_k = −b_{L−1−k}, d_k = a_{L−1−k}, and let ζ generate Z_9. Four sign functions on Z_9 × Z_2 × Z_m are given by a u-part U_j and a v-part V_j on Z_9 × Z_m, with value U_j + (−1)^z·V_j (exponents of ζ modulo 9, sums over k = 0..L−1):

| j | U_j | V_j |
|---|---|---|
| 1 | Σ ζ^k (c_k u_3 + a_k u_4*) + ζ^L u_1 | ζ^L v_1* + Σ ζ^(L+1+k) (b_k v_3* − d_k v_4) |
| 2 | u_2 + Σ ζ^(L+1+k) (a_k u_3* − c_k u_4) | v_2* + Σ ζ^(1+k) (−d_k v_3 − b_k v_4*) |
| 3 | Σ ζ^(1+k) a_k u_1* + Σ ζ^(L+2+k) b_k u_2 − ζ^(L+1) u_4 | Σ ζ^(1+k) a_k v_1* + Σ ζ^(L+2+k) b_k v_2 + ζ^(L+1) v_4 |
| 4 | Σ ζ^(1+k) c_k u_1* + Σ ζ^(L+2+k) d_k u_2 − ζ^(L+1) u_3* | Σ ζ^(1+k) c_k v_1* + Σ ζ^(L+2+k) d_k v_2 + ζ^(L+1) v_3* |

Their total periodic autocorrelation is −36 at the non-zero shifts of the subgroup {0} × Z_2 × Z_m and 0 at every other shift. The same formulas give width 2L + 1 for any Golay pair of length L; we have checked them exactly for L = 1, 2, 4, 8 and have not written out a general proof.

**Matrix.** The Goethals–Seidel array of the four functions over Z_9 × Z_2 × Z_95 (order 4 · 1710 = 6840), with 36 further rows and columns that are constant on the cosets of the subgroup (`border-36.json`). `verify.py` contains the exact layout.

## Credit

Building such a matrix from a base on Z_2 × Z_m by a fixed substitution is, as far as we can tell, due to Tomasz Miller and Padraig Ó Catháin. The Explorer's data files credit them with the matrices of orders 2676 and 4460, which come from a base of length 111 at widths 3 and 5; we read the construction off those two files, and it is not published as far as we know. New here, to our knowledge: the lift for a Golay pair of any length with its border (width 9 is the case used), and the base of length 95, which was found by an exact computer search.

## Files

| File | Content |
|---|---|
| `H6876.txt.gz` | the matrix, gzip of 6876 lines of 6876 characters |
| `base-95.json` | the aligned base of length 95 |
| `border-36.json` | the 36 border rows and columns in compressed form |
| `verify.py` | the two checks described above |
| `SHA256SUMS` | hashes of the files above |
| `LICENSE-DATA.txt`, `LICENSE-CODE.txt` | the licences, see below |

## Licence

- The matrix, the base, the border and the text of this page: Creative Commons Attribution 4.0 International (CC BY 4.0), in `LICENSE-DATA.txt`. To give credit, name Yair Lavi and cite the DOI above.
- `verify.py`: MIT licence, in `LICENSE-CODE.txt`.

## Author

Yair Lavi. Corrections and questions: please open an issue in this repository.

## Acknowledgements

This work was carried out with the help of AI models: OpenAI's Sol and Astra, and Anthropic's Claude Fable.
