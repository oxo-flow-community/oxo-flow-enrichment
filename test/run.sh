#!/usr/bin/env bash
# Acceptance test for the oxo-flow-enrichment port.
# Usage: ./test/run.sh            (uses ./main.oxoflow)
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}
PYTHON=${PYTHON:-python3}

echo "==> offline static checks (docs, mirror, fixtures, fail-closed, env pins)"
"$PYTHON" test/check_static.py

echo "==> numeric and regression checks (LOLA OR, overlap parsing, zero-result reruns, CLI args)"
"$PYTHON" test/test_numeric.py

echo "==> executed branch checks (gated tool scripts via stubs; LOLA/RcisTarget/pycisTarget/plot)"
"$PYTHON" test/test_branches.py

echo "==> gated-branch engine plan checks (default-off branches; stub pycisTarget command)"
OXO="$OXO" "$PYTHON" test/test_gated_engine.py

echo "==> rendered gated-shell checks (all 14 gated instances; success/failure/stale/guard/mutation)"
OXO="$OXO" "$PYTHON" test/test_gated_rendered.py

echo "==> validate"
"$OXO" validate main.oxoflow

echo "==> lint (warnings are acceptable, errors are not)"
"$OXO" lint main.oxoflow

echo "==> dry-run with default config"
"$OXO" dry-run main.oxoflow > /tmp/oxo-dryrun-$$.txt 2>&1
# Engine headline wording changed in oxo-flow 0.20.1 (#432): the old
# "DAG: (dry-run) N rules would execute" became "Plan: would run: ...".
# Accept either so CI passes with both the latest release and older pins.
grep -qE "would (execute|run)" /tmp/oxo-dryrun-$$.txt

echo "==> debug: expanded commands contain no literal placeholders"
# All scatter fans now have statically non-empty domains (region_sets,
# rnk_sets); a literal {gene_set}/{region_set}/{config.*} left in the debug
# output means an expansion regressed. WARN lines are filtered because the
# engine quotes raw patterns there.
"$OXO" debug main.oxoflow > /tmp/oxo-debug-$$.txt 2>&1
grep -v WARN /tmp/oxo-debug-$$.txt | grep -Eq '\{config\.|\{region_set\}|\{gene_set\}' && { echo "unexpanded placeholders in debug output"; exit 1; } || true

# Engine-native versions.yml export (env_export replacement): the declared
# pins from envs/*.yaml, one entry per rule — diff this in CI to catch
# undeclared dependency drift. Requires oxo-flow >= 0.17.0.
"$OXO" report --versions-yml /tmp/oxo-versions-$$.yml main.oxoflow 2>/dev/null
grep -q "^software:" /tmp/oxo-versions-$$.yml || { echo "versions.yml export missing software section"; exit 1; }
n_software=$(grep -c "^  - key:" /tmp/oxo-versions-$$.yml)
[ "$n_software" -ge 40 ] || { echo "versions.yml export has only $n_software entries (expected >= 40)"; exit 1; }

echo "PASS"
