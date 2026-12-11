#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT_DIR"

echo "=== 1. Deterministic Stoll 2-Descent for H_2 and H_{4/3} (PARI/GP) ==="
gp -q verifiers/ab2_gaudron_rank4/ab2_2selmer_h2_h43.gp

echo ""
echo "=== 2. 100-Digit mpmath.iv Audit of Explicit Gaudron Lemma ==="
python3 verifiers/ab2_gaudron_rank4/verify_gaudron_lemma_v161.py

echo ""
echo "=== 3. Symbolic Verification of Corrected P_lim Formula ==="
python3 verifiers/ab2_gaudron_rank4/verify_plim_v161.py

echo ""
echo "=== ALL v161 REMEDIATION AUDITS PASSED 100% ==="
