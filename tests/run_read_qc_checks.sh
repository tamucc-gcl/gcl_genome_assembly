#!/usr/bin/env bash
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
: "${VG_TEST_BIN:?Set native VG executable}"
: "${NEXTFLOW_TEST_JAR:?Set Nextflow 23.10.1 jar}"
: "${JAVA_TEST_BIN:?Set Java 17 executable}"
root=${READ_QC_TEST_ROOT:-/tmp/production-read-qc-checks}
python3 "$repo/tests/setup_read_qc_checks.py" "$root"
mkdir -p "$root/launch";cd "$root/launch"
java_opens=()
for package in java.lang java.io java.nio java.net java.util java.util.concurrent.locks java.util.concurrent.atomic java.nio.file.spi sun.nio.ch sun.nio.fs sun.net.www.protocol.http sun.net.www.protocol.https sun.net.www.protocol.ftp sun.net.www.protocol.file jdk.internal.misc jdk.internal.vm java.util.regex; do
    java_opens+=("--add-opens=java.base/$package=ALL-UNNAMED")
done
export JAVA_TOOL_OPTIONS="${java_opens[*]} --add-exports=java.management/com.sun.jmx.mbeanserver=ALL-UNNAMED --add-opens=java.management/com.sun.jmx.mbeanserver=ALL-UNNAMED"
for pass in first resume; do
    options=();[[ "$pass" != resume ]] || options+=(-resume)
    "$JAVA_TEST_BIN" -jar "$NEXTFLOW_TEST_JAR" -log "$root/$pass.log" run "$root/entry.nf" \
        -c "$root/check.config" -w "$root/work" -ansi-log false "${options[@]}"
done
[[ $(grep -c 'Cached process >' "$root/resume.log") -eq 12 ]]
python3 "$repo/tests/setup_read_qc_checks.py" "$root" verify
python3 "$repo/tests/setup_read_qc_reuse_checks.py" "$root"
"$JAVA_TEST_BIN" -jar "$NEXTFLOW_TEST_JAR" -log "$root/reuse.log" run "$root/entry.nf" \
    -c "$root/check.config" -c "$root/reuse.config" -params-file "$root/reuse-inputs/read_qc_params.json" \
    -w "$root/work" -ansi-log false -resume
python3 - "$root" <<'PY'
import csv,json,sys
from pathlib import Path
out=Path(sys.argv[1])/'results/pangenome/1/qc/reads'
rows=list(csv.DictReader(open(out/'read_qc_cohort.tsv'),delimiter='\t'))
assert all(r['reused_alignment']=='TRUE' for r in rows),rows
assert json.loads((out/'index/reuse.json').read_text())['status']=='reused'
print('PASS: explicit pilot handoff reused native indexes, samples and GAFs with costly VG commands disabled')
PY
