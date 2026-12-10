# Permanental Dominance for Ordinary Immanants Beyond Order 16,810,000, Linear-Rank Regimes, and All-Order Split Hooks

**Authors:** Peiwei Wu and Qian Peng (`qianpeng@student.unimelb.edu.au`, corresponding author)

## Overview

This repository contains the manuscript (`main.pdf`, `main.tex`) and a self-contained standard-library Python 3 verification suite (`verify_all.py` and `scripts/`) establishing five quantitative and structural advances on Lieb's permanental dominance conjecture $I_\lambda(A) \le \operatorname{per}(A)$ for complex Hermitian positive semidefinite matrices $A \in \mathbb{C}^{n\times n}$:

1. **Ordinary and non-split alternating dominance for all $n \ge 16{,}810{,}000$ (Theorem 1.1):** $I_\lambda(A) \le \operatorname{per}(A)$ holds unconditionally for every order $n \ge 16{,}810{,}000$, every complex Hermitian PSD matrix $A$ (singular or nonsingular), and every partition $\lambda \vdash n$ (and hence for every non-split alternating-group character $\chi \in \widehat{A_n}$), lowering the asymptotic threshold from $10^{132}$ by more than $5.9 \times 10^{124}\times$. Independent of $\delta(\lambda)\le 13$ and $n\le 211$.
2. **Breaking the one-row PPT width barrier to $C=4$ (Theorem 1.2):** proves that $C_* = 4.0752057\ldots$ is the exact obstruction threshold of the one-row partial-transpose algebra on even rectangles (first failing $q=4r$ at $(r,q)=(246,984)$), and breaks past it via a product-state symmetric-marginal bound to obtain the uniform all-order width constant $C=4$ ($q \ge 4r$), together with hereditary boundary closures including $q \ge \lceil 5b/4\rceil$.
3. **All-$n\ge 212$ derangement bounds and order-$212$ regimes (Theorem 1.3):** establishes $\sum_{k=2}^n |T_k(R)| \le \exp(4\|R\|_F^2/\sqrt{n}) - 1$ for $\|R\|_F \le n^{1/3}/16$ and every $n \ge 212$ (plus local balls $\|R\|_F \le 1/2$ and $\||R|\|_{\mathrm{op}} \le 1/100$). At the first open order $n=212$, narrows surviving cores to $74$ shapes inside a $184$-partition enclosure $\mathcal{E}$, proves $|r_\lambda(\sigma)| \le 1/80$ uniformly on $S_{212}\setminus\{e\}$, closes $\mathcal{E}$ for $\|R\|_F \le 101/100$, $\||R|\|_{\mathrm{op}} \le 1/4$, $\operatorname{rank}(A) \le 34$, and $\sum_{j>34}\alpha_j(A) \le 3/4$, and rules out single $k=1$ and $k=q=2$ marked-swap exits.
4. **All-order linear-rank regimes and ellipsoidal OU cap (Theorem 1.4):** proves ordinary dominance for every $n\ge 1$ whenever $\operatorname{rank}(A) \le \max(20, \lfloor\sqrt{n}\rfloor, \lfloor n/30\rfloor)$, for all rank-boundary rectangles $(q^R)$, for full-rank spectral tails $\sum_{j>r}\alpha_j \le n/8$ ($r \le n/140$), and via an ellipsoidal sphere-Jensen / Ornstein--Uhlenbeck block Gaussian moment cap up to linear rank $0.58n$ ($n/5$ for $n\ge 16{,}384$; $n/3$ for $n\ge 65{,}536$; $n/2$ for $n\ge 1{,}638{,}400$; $11n/20$ for $n\ge 9{,}998{,}244$; $29n/50$ for $n\ge 400{,}000{,}000$).
5. **All-order split self-conjugate hooks (Theorem 1.5):** proves $d_{\lambda^\pm}^{A_{2k+1}}(A) \le \operatorname{per}(A)$ for every $k \ge 1$ and every complex Hermitian PSD matrix $A$ of order $2k+1$ on both split $A_{2k+1}$-constituents of $(k+1, 1^k)$, with the exact sharp $n=3$ deficit constant attained on a complex rank-$2$ circulant.

## Repository Contents

- `main.pdf` — compiled manuscript (18 pages).
- `main.tex` — LaTeX source (compiles cleanly with `tectonic main.tex` with zero warnings).
- `verify_all.py` — master pure-stdlib Python 3 verification runner dispatching all seven certificate modules under `scripts/`:
  - `scripts/certify_threshold_16810000.py` — exact-rational certification of Theorem 1.1 ($n \ge 16{,}810{,}000$, $2{,}045$ finite probability shells, doubling tail, and $28$ direct-$S_k$ tail bands).
  - `scripts/verify_width_four_and_derangement_212.py` — exact-rational verification of Theorem 1.2 (including first PPT failure at $(246, 984)$), Theorem 1.3(a), and the $74$ surviving cores at $n=212$.
  - `scripts/verify_order_212_balls_and_swaps.py` — exact-rational verification of Theorem 1.3(b),(c) (uniform $|r_\lambda|\le 1/80$, balls $101/100$ and $1/4$, rank $34$ / tail $3/4$, and single-swap obstructions).
  - `scripts/verify_width_four_and_low_rank.py` — exact-rational verification of Theorem 1.2(b), $\operatorname{rank}(A) \le \max(20, \lfloor\sqrt{n}\rfloor)$, and all rank-boundary rectangles $(q^R)$.
  - `scripts/verify_schur_cap_and_rank_tail.py` — exact-rational verification of global $\operatorname{rank}(A) \le n/30$, spectral tail $r \le n/140$, the $u \le 1/2$ ball, and the strict-box $(51^7, 14^7)$ transposition example.
  - `scripts/verify_ellipsoidal_linear_rank.py` — exact-rational verification of Theorem 1.4(b) (Table 1) and the untyped two-row swap obstruction on squares.
  - `scripts/verify_split_hooks_and_stretch.py` — exact-rational verification of Theorem 1.5 and the stretch criterion $q \ge \lceil 5b/4\rceil$.
- `CITATION.cff`, `.zenodo.json`, `LICENSE`, `SHA256SUMS.txt` — citation metadata, license, and cryptographic checksums.

## Running the Verification Suite

Only the Python 3 standard library is required (no third-party packages; zero `assert` statements; explicit `RuntimeError` guards):

```bash
python3 -I -B verify_all.py
python3 -O verify_all.py
```

Both invocations complete in roughly 11 seconds (under 40 MB RAM) with byte-identical output and exit code `0`.

## Author Contributions and Use of AI

Peiwei Wu and Qian Peng conceived the research program, posed the problems, directed the proof strategy, and take responsibility for the content of the paper. AI assistants (Codex and Antigravity) contributed to proof exploration, verification scripting, and manuscript drafting.

## License

Code is released under the MIT License (`LICENSE`); the manuscript text is released under CC-BY-4.0.
