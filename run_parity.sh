#!/usr/bin/env bash
# ==============================================================================
# J-PARC MLF BL05 Velocity-Stratified & Space-Charge Audit Runner (v3.0.0-v2)
# Usage:
#   bash ./run_parity.sh          # Compile + summary + 27-entry C++/Python parity
#   bash ./run_parity.sh --mc     # Also run & diff 10,000-trial C++/Python MC
# ==============================================================================
set -euo pipefail

RUN_MC=0
if [[ "${1:-}" == "--mc" || "${1:-}" == "--full" ]]; then
    RUN_MC=1
fi

echo "[1/4] Compiling bl05_velocity_audit.cpp under strict IEEE-754 binary64 flags..."
g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Wconversion -Wsign-conversion -Werror \
    -fno-fast-math -ffp-contract=off bl05_velocity_audit.cpp -o bl05_velocity_audit -lm

echo "[2/4] Running deterministic physics, Table 1/2, and CKM summary..."
./bl05_velocity_audit --config bl05_audit_config.ini

echo "[3/4] Verifying C++17 engine against 27-entry golden_bl05_fixture.json..."
./bl05_velocity_audit --config bl05_audit_config.ini --verify-golden golden_bl05_fixture.json

echo "[4/4] Verifying Python/NumPy engine against 27-entry golden_bl05_fixture.json..."
python3 verify_bl05_v3_golden.py --config bl05_audit_config.ini --verify-golden golden_bl05_fixture.json

if [[ "${RUN_MC}" -eq 1 ]]; then
    echo "[MC] Running 10,000-trial non-nested Monte Carlo calibration in C++17 and Python..."
    TMP_CPP=$(mktemp)
    TMP_PY=$(mktemp)
    trap 'rm -f "${TMP_CPP}" "${TMP_PY}"' EXIT
    ./bl05_velocity_audit --config bl05_audit_config.ini --verify-golden golden_bl05_fixture.json --run-mc 10000 | tee "${TMP_CPP}"
    python3 verify_bl05_v3_golden.py --config bl05_audit_config.ini --verify-golden golden_bl05_fixture.json --run-mc 10000 | tee "${TMP_PY}"
    grep "Regime (" "${TMP_CPP}" > "${TMP_CPP}.rows"
    grep "Regime (" "${TMP_PY}" > "${TMP_PY}.rows"
    diff -u "${TMP_CPP}.rows" "${TMP_PY}.rows"
    rm -f "${TMP_CPP}.rows" "${TMP_PY}.rows"
    echo "[OK] C++17 and Python 10,000-trial Monte Carlo quantiles and powers match identically."
fi
