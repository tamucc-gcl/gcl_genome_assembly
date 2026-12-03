#!/usr/bin/env bash
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
: "${NEXTFLOW_TEST_JAR:?Set Nextflow 23.10.1 jar}"
: "${JAVA_TEST_BIN:?Set Java 17 executable}"
root=${PRIVATE_TEST_ROOT:-/tmp/private-evidence-checks}
python3 "$repo/tests/setup_private_evidence_checks.py" "$root"
for sample in A B; do
    meryl count k=21 memory=1 threads=1 "$root/$sample.reads.fa" output "$root/$sample.meryl" > "$root/$sample.count.out" 2> "$root/$sample.count.err"
done
python3 "$repo/tests/setup_private_evidence_checks.py" "$root" manifest
cat > "$root/check.config" <<'CONFIG'
process.executor='local'
process.cpus=1
process.memory='1 GB'
process.maxForks=1
process { withName:'.*' { cpus=1; memory='1 GB' } }
conda.enabled=false
docker.enabled=false
singularity.enabled=false
CONFIG
mkdir -p "$root/launch";cd "$root/launch"
java_opens=()
for package in java.lang java.io java.nio java.net java.util java.util.concurrent.locks java.util.concurrent.atomic java.nio.file.spi sun.nio.ch sun.nio.fs sun.net.www.protocol.http sun.net.www.protocol.https sun.net.www.protocol.ftp sun.net.www.protocol.file jdk.internal.misc jdk.internal.vm java.util.regex; do
    java_opens+=("--add-opens=java.base/$package=ALL-UNNAMED")
done
export JAVA_TOOL_OPTIONS="${java_opens[*]} --add-exports=java.management/com.sun.jmx.mbeanserver=ALL-UNNAMED --add-opens=java.management/com.sun.jmx.mbeanserver=ALL-UNNAMED"
for pass in first resume; do
    options=();[[ "$pass" != resume ]] || options+=(-resume)
    "$JAVA_TEST_BIN" -jar "$NEXTFLOW_TEST_JAR" -log "$root/$pass.log" run "$repo/scripts/comparisons/private_evidence_pilot.nf" \
        -c "$root/check.config" -w "$root/work" -ansi-log false --private_inputs "$root/inputs.json" --outdir "$root/results" "${options[@]}"
done
[[ $(grep -c 'Cached process >' "$root/resume.log") -eq 10 ]]
python3 "$repo/tests/setup_private_evidence_checks.py" "$root" verify
# The same entry point must finish with all read databases unavailable, without a counting task.
python3 - "$root" <<'PY'
import json,sys
from pathlib import Path
root=Path(sys.argv[1]);m=json.loads((root/'inputs.json').read_text())
for row in m['reads']:row.update(status='not_assessed',reason='No retained compatible full-read DB')
(root/'missing.json').write_text(json.dumps(m))
PY
"$JAVA_TEST_BIN" -jar "$NEXTFLOW_TEST_JAR" -log "$root/missing.log" run "$repo/scripts/comparisons/private_evidence_pilot.nf" \
    -c "$root/check.config" -w "$root/work" -ansi-log false --private_inputs "$root/missing.json" --outdir "$root/missing_results" -resume
grep -q 'Read evidence is \*\*not assessed\*\*' "$root/missing_results/report/report/private_evidence_report.md"
! grep -q 'Submitted process > PRIVATE_QUERY_MERS' "$root/missing.log"
echo 'PASS: ordinary Nextflow cache reuse and unavailable-read branch'
bash "$repo/tests/run_private_staging_checks.sh"
