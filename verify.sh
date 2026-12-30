#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 FLINT_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

if [[ "${PYTHONOPTIMIZE:-}" != "" && "${PYTHONOPTIMIZE:-}" != "0" ]]; then
  echo "ERROR: PYTHONOPTIMIZE must be unset or 0" >&2
  exit 2
fi

PY="python3 -B"

echo "=== [1/7] Run Theorem 1-4 proofs (SymPy + 80-dps python-flint Arb) ==="
$PY scripts/prove_theorem_1.py
$PY scripts/prove_theorem_2.py
$PY scripts/prove_theorem_3.py
$PY scripts/prove_theorem_4.py

if [[ "${RERUN_OPT:-0}" == "1" ]]; then
  echo "=== [1a/7] Rerun mesh-converged 1D variational suite (scripts/exp_1d_refine.py) ==="
  $PY scripts/exp_1d_refine.py
fi

if [[ -f data/opt_1d_slurm.json ]]; then
  echo "=== [1b/7] Run Theorem 5 mesh-converged 1D variational audit ==="
  $PY scripts/prove_theorem_5.py
fi

echo "=== [2/7] Run dynamic primary-source printed-PDF audit ==="
$PY scripts/audit_literature.py

echo "=== [3/7] Compile & run zero-warning ISO C++17 cross-check ==="
g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o cpp/crosscheck
REBUILD_CPP=0 $PY scripts/check_cpp_agreement.py

echo "=== [4/7] Run 34-test adversarial tamper suite ==="
$PY tests/tamper_suite.py

echo "=== [5/7] Verify SHA-256 manifest.json ==="
$PY scripts/make_manifest.py verify

echo "=== [6/7] Run hygiene / zero-leak / zero-PYC / balanced-math validator ==="
$PY scripts/check_hygiene.py

echo "=== [7/7] Clean compiled binary ==="
rm -f cpp/crosscheck
echo "VERIFY_ALL=PASS"
