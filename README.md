# Permanental Dominance for Ordinary Immanants of Order at Least 16,810,000, Linear-Rank Bounds, and Split Hooks

**Authors:** Peiwei Wu and Qian Peng (`qianpeng@student.unimelb.edu.au`, corresponding author)

## Overview

This repository contains the complete 39-page manuscript (`main.pdf`, `main.tex`) and a self-contained standard-library Python 3 verification suite (`verify_all.py` and eight modules under `scripts/`) establishing six quantitative and structural advances on Lieb's permanental dominance conjecture $I_\lambda(A) \le \operatorname{per}(A)$ for complex Hermitian positive semidefinite matrices $A \in \mathbb{C}^{n\times n}$:

1. **Ordinary and non-split alternating dominance for all $n \ge 16{,}810{,}000$ (Theorem 1.1):** $I_\lambda(A) \le \operatorname{per}(A)$ holds unconditionally for every order $n \ge 16{,}810{,}000$, every complex Hermitian PSD matrix $A$ (singular or nonsingular), and every partition $\lambda \vdash n$, and hence for every non-split alternating-group character $\chi \in \widehat{A_n}$ (lowering the asymptotic threshold from $10^{132}$ by more than $5.9 \times 10^{124}\times$, independently of $\delta(\lambda)\le 13$ and $n\le 211$).
2. **Breaking the one-row PPT width barrier to $C=4$ (Theorem 1.2):** proves that $C_* = 4.0752057\ldots$ is the exact asymptotic obstruction threshold for normalized signed comparison operators in the one-row partial-transpose Pieri algebra on even rectangles (first failing $q=4r$ at $(r,q)=(246,984)$), breaks past it via a product-state symmetric-marginal bound to obtain the uniform all-order width constant $C=4$ ($q \ge 4r$), and establishes hereditary boundary closures including $q \ge \lceil 5b/4\rceil$.
3. **Random $m$-coloring permanent lower bounds and complete all-$n\ge 212$ Frobenius closure (Theorem 1.3):** proves cutoff-free permanent lower bounds via independent random $m$-coloring ($\operatorname{per}(A) \ge 1 + \frac{u^2}{m}(\frac{1}{2}-\frac{q}{3(1-q)})$ for $q = \||R|\|_{\mathrm{op}}/m \le 1/2$; $\log\operatorname{per}(A) \ge \frac{19u^2}{72m}$ for $m \ge 4u$; $\log\operatorname{per}(A) \ge \frac{17}{256}\sqrt{u}$ for $u \ge 1/2$), pairs them with all-$n\ge 212$ derangement bounds ($C_{\mathrm{der}}=4$ at $c_{\mathrm{eff}}=1/16$; $31/10$ at $1/20$; $17/4$ at $1/16$ on the relaxed box $w \le (1019/250)\sqrt{n}$), and completely closes ordinary and non-split alternating dominance for **every $n \ge 212$, every $\lambda \vdash n$, and every correlation matrix satisfying $\|R\|_F \le \max(1/2, n^{1/3}/16)$ or $\||R|\|_{\mathrm{op}} \le 1/100$** (independently of $\delta \le 13$ and $n \le 211$).
4. **Order-$212$ local closures and single-swap obstructions (Theorem 1.4):** narrows surviving cores at the first open order $n=212$ to $74$ shapes inside a $184$-partition enclosure $\mathcal{E}$, proves $|r_\lambda(\sigma)| \le 1/80$ uniformly on $S_{212}\setminus\{e\}$ via pooled star transpositions, closes $\mathcal{E}$ for $\|R\|_F \le 101/100$, $\||R|\|_{\mathrm{op}} \le 1/4$, $\operatorname{rank}(A) \le 34$, and $\sum_{j>34}\alpha_j(A) \le 3/4$, and rules out single $k=1$, $k=q=2$, and $(14^{14})$ marked-swap exits.
5. **All-order linear-rank regimes and ellipsoidal Ornstein--Uhlenbeck cap (Theorem 1.5):** proves ordinary dominance for every $n\ge 1$ whenever $\operatorname{rank}(A) \le n/30$ or $\sum_{j>r}\alpha_j \le n/8$ ($r \le n/140$) independently of $\delta\le 13$ (and up to $\max(20, \lfloor\sqrt{n}\rfloor)$ and all boundary rectangles $(q^R)$ using $\delta\le 13$), and establishes an ellipsoidal sphere-Jensen / Ornstein--Uhlenbeck block Gaussian moment cap with zero quadratic Frobenius slope closing linear rank up to $0.58n$ ($n/5$ from $16{,}384$; $n/3$ from $65{,}536$; $n/2$ from $1{,}638{,}400$; $11n/20$ from $9{,}998{,}244$; $29n/50$ from $400{,}000{,}000$).
6. **All-order split self-conjugate hooks (Theorem 1.6):** proves $d_{\lambda^\pm}^{A_{2k+1}}(A) \le \operatorname{per}(A)$ for every $k \ge 1$ and every complex Hermitian PSD matrix $A$ of order $2k+1$ on both split $A_{2k+1}$-constituents of $(k+1, 1^k)$, with explicit prefactor $<\sqrt{3}/2$ for $k\ge 2$ and the sharp $n=3$ deficit constant $K_3 = \frac{(1-x_*)\sqrt{4x_*-1}}{\sqrt{3}(5x_*-1)} \approx 0.36437$ ($x_*=(\sqrt{6}-1)/5$) attained on a complex rank-$2$ circulant.

## Repository Contents

- `main.pdf` — compiled manuscript (39 pages).
- `main.tex` — LaTeX source (compiles cleanly with `tectonic main.tex` with zero warnings).
- `verify_all.py` — master pure-stdlib Python 3 verification runner dispatching all eight certificate modules under `scripts/`:
  - `scripts/certify_threshold_16810000.py` — exact-rational certification of Theorem 1.1 ($n \ge 16{,}810{,}000$, $2{,}045$ finite probability shells, doubling tail, and $29$ two-scale direct-$S_k$ tail bands covering all $J < k \le n$ for every $u \ge 1$, minimum logarithmic margin $+5{,}203.0$).
  - `scripts/verify_width_four_and_derangement_212.py` — exact-rational verification of Theorem 1.2 (including first $q=4r$ PPT failure at $(246, 984)$), the connected character estimates of Theorem 1.3, and the $74$ surviving cores at $n=212$.
  - `scripts/verify_random_m_coloring_frobenius.py` — exact-rational verification of the cutoff-free random $m$-coloring permanent lower bound ($1{,}000$ subintervals on $[1/2, 1]$ and handoffs), exact Gaussian-rational matrix diagnostics, and the order-$212$ negative-equicorrelation obstruction.
  - `scripts/verify_order_212_balls_and_swaps.py` — exact-rational verification of Theorem 1.4 (uniform $|r_\lambda|\le 1/80$, balls $101/100$ and $1/4$, rank $34$ / tail $3/4$, and single-swap obstructions).
  - `scripts/verify_width_four_and_low_rank.py` — exact-rational verification of Theorem 1.2(b), $\operatorname{rank}(A) \le \max(20, \lfloor\sqrt{n}\rfloor)$, and all rank-boundary rectangles $(q^R)$.
  - `scripts/verify_schur_cap_and_rank_tail.py` — exact-rational verification of global $\operatorname{rank}(A) \le n/30$, spectral tail $r \le n/140$, the $u \le 1/2$ Frobenius ball, and the strict-box $(51^7, 14^7)$ transposition example.
  - `scripts/verify_ellipsoidal_linear_rank.py` — exact-rational verification of Theorem 1.5(b) (Table 1) and the untyped two-row swap obstruction on squares.
  - `scripts/verify_split_hooks_and_stretch.py` — exact-rational verification of Theorem 1.6 and the stretch criterion $q \ge \lceil 5b/4\rceil$.
- `CITATION.cff`, `.zenodo.json`, `LICENSE`, `SHA256SUMS.txt` — citation metadata, license, and cryptographic checksums.

## Running the Verification Suite

Only the Python 3 standard library is required (no third-party packages; zero `assert` statements; explicit `RuntimeError` guards):

```bash
python3 -I -B verify_all.py
python3 -O verify_all.py
```

Both invocations complete in roughly 12 seconds (under 40 MB RAM) with byte-identical output and exit code `0`.

## Author Contributions and Use of AI

Peiwei Wu and Qian Peng conceived the research program, posed the problems, directed the proof strategy, and take responsibility for the content of the paper. AI assistants (Codex and Antigravity) contributed to proof exploration, verification scripting, and manuscript drafting.

## License

Code is released under the MIT License (`LICENSE`); the manuscript text is released under CC-BY-4.0.
