#!/usr/bin/env bash
# Uses already installed native binaries; no task-time dependency installation.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
: "${ODGI_TEST_BIN:?Set native ODGI 0.9.4 executable}"
: "${NEXTFLOW_TEST_JAR:?Set Nextflow 23.10.1 all jar}"
: "${JAVA_TEST_BIN:?Set Java 17 executable}"
root=${GRETL_PILOT_TEST_ROOT:-/tmp/gretl-pilot-checks}
python3 "$repo/tests/setup_gretl_pilot_checks.py" "$root"
mkdir -p "$root/launch";cd "$root/launch"
java_opens=()
for package in java.lang java.io java.nio java.net java.util java.util.concurrent.locks java.util.concurrent.atomic java.nio.file.spi sun.nio.ch sun.nio.fs sun.net.www.protocol.http sun.net.www.protocol.https sun.net.www.protocol.ftp sun.net.www.protocol.file jdk.internal.misc jdk.internal.vm java.util.regex; do
    java_opens+=("--add-opens=java.base/$package=ALL-UNNAMED")
done
export JAVA_TOOL_OPTIONS="${java_opens[*]} --add-exports=java.management/com.sun.jmx.mbeanserver=ALL-UNNAMED --add-opens=java.management/com.sun.jmx.mbeanserver=ALL-UNNAMED"
for pass in first resume; do
    options=();[[ "$pass" != resume ]] || options+=(-resume)
    "$JAVA_TEST_BIN" -jar "$NEXTFLOW_TEST_JAR" -log "$root/$pass.log" run "$repo/scripts/comparisons/gretl_pilot.nf" \
        -c "$root/check.config" -w "$root/work" -ansi-log false "${options[@]}"
done
[[ $(grep -c 'Cached process >' "$root/resume.log") -eq 4 ]]
python3 - "$root/results" <<'PY'
import csv,hashlib,json,re,sys
from pathlib import Path
root=Path(sys.argv[1]);report=root/'report/pilot_report.md'
for target in re.findall(r'!?\[[^\]]*\]\(([^)]+)\)',report.read_text()):
    assert (report.parent/target).is_file(),target
assert (report.parent/'gretl_groups.png').stat().st_size>1000
with (report.parent/'validation.tsv').open() as handle:checks=list(csv.DictReader(handle,delimiter='\t'))
assert sum(r['status']=='PASS' for r in checks)==2
assert set(json.loads((root/'prepared/expected.json').read_text())['groupings']['individual'])=={'A'}
with (root/'prepared/extraction_preparation.tsv').open() as handle:preparation=next(csv.DictReader(handle,delimiter='\t'))
assert 'disposable odgi sort -O' in preparation['input_id_policy']
assert int(preparation['required_free_bytes'])==2*int(preparation['source_bytes'])
source=root.parent/'source/pangenome/1/1.og'
assert int(preparation['source_bytes'])==source.stat().st_size
with (root.parent/'baseline/pangenome/1/qc/graph_qc_provenance.tsv').open() as handle:identity=next(csv.DictReader(handle,delimiter='\t'))
assert hashlib.sha256(source.read_bytes()).hexdigest()==identity['sha256']
print('PASS: sparse-ID input compaction, four actual pilot tasks, native metrics, figure/report links and four cached tasks')
PY
