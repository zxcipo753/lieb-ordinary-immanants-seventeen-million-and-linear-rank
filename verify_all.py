#!/usr/bin/env python3
"""Master exact-rational verification runner for all certificates in the preprint:
  1. scripts/certify_threshold_16810000.py           (Theorem 1.1: ordinary S_n dominance for all n >= 16,810,000)
  2. scripts/verify_width_four_and_derangement_212.py (Theorems 1.2 & 1.3: C=4, 1-row PPT barrier, all-n>=212 derangement)
  3. scripts/verify_random_m_coloring_frobenius.py   (Theorem 1.3: random m-coloring permanent bound & all-n>=212 Frobenius closure)
  4. scripts/verify_order_212_balls_and_swaps.py     (Theorem 1.4: n=212 |r|<=1/80, balls 101/100 & 1/4, rank 34, swap obstructions)
  5. scripts/verify_width_four_and_low_rank.py       (Theorems 1.2 & 1.5: C=4 product prices, rank<=20, rank<=sqrt(n), rectangles)
  6. scripts/verify_schur_cap_and_rank_tail.py       (Theorems 1.3 & 1.5: Schur cap, u<=1/2 ball, rank<=n/30, spectral tail r<=n/140)
  7. scripts/verify_ellipsoidal_linear_rank.py       (Theorem 1.5: ellipsoidal sphere-Jensen & OU cap up to 0.58n, 3/4 ball)
  8. scripts/verify_split_hooks_and_stretch.py       (Theorems 1.2 & 1.6: all-order split hooks (k+1,1^k)^+- and q>=ceil(5b/4))

Zero ast.Assert nodes across all modules; pure Python 3 stdlib; byte-identical under `-I -B` and `-O`.
"""

import ast
import pathlib
import subprocess
import sys

SCRIPTS = [
    "certify_threshold_16810000.py",
    "verify_width_four_and_derangement_212.py",
    "verify_random_m_coloring_frobenius.py",
    "verify_order_212_balls_and_swaps.py",
    "verify_width_four_and_low_rank.py",
    "verify_schur_cap_and_rank_tail.py",
    "verify_ellipsoidal_linear_rank.py",
    "verify_split_hooks_and_stretch.py",
]


def main():
    root = pathlib.Path(__file__).resolve().parent
    scripts_dir = root / "scripts"

    # 1. Verify zero ast.Assert nodes across verify_all.py and all 8 modules
    all_py = [root / "verify_all.py"] + [scripts_dir / name for name in SCRIPTS]
    for p in all_py:
        tree = ast.parse(p.read_text(encoding="utf-8"))
        asserts = [node for node in ast.walk(tree) if isinstance(node, ast.Assert)]
        if asserts:
            raise RuntimeError(f"Found {len(asserts)} ast.Assert nodes in {p.name}")
    print(f"AST check passed: 0 ast.Assert nodes across {len(all_py)} Python files.")

    # 2. Propagate isolation/optimization flags consistently to child processes
    flags = []
    if sys.flags.isolated:
        flags.append("-I")
    if sys.flags.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.optimize:
        flags.append("-" + "O" * sys.flags.optimize)

    for idx, name in enumerate(SCRIPTS, 1):
        script_path = scripts_dir / name
        print(f"[{idx}/{len(SCRIPTS)}] Running {name} ...")
        proc = subprocess.run(
            [sys.executable, *flags, str(script_path)],
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            sys.stderr.write(proc.stdout)
            sys.stderr.write(proc.stderr)
            raise RuntimeError(f"{name} exited with status {proc.returncode}")
        for line in proc.stdout.strip().splitlines():
            print(f"    {line}")

    print(f"ALL {len(SCRIPTS)} EXACT-RATIONAL VERIFICATION MODULES PASSED.")


if __name__ == "__main__":
    main()
