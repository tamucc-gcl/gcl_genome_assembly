#!/usr/bin/env bash
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
: "${OPTIONAL_TEST_ROOT:?Set native Linux output directory}"
: "${NEXTFLOW_TEST_CLASSPATH:?Set Nextflow 23.10.1 application classpath}"
: "${SWAVE_TEST_SOURCE:?Set pinned source directory}"
: "${SWAVE_TEST_NATIVE_BIN:?Set declared native environment bin}"
: "${PANGROWTH_TEST_ARCHIVE:?Set pinned Pangrowth source archive}"
export MINIMAP2_TEST_BIN=$(command -v minimap2)
python3 "$repo/tests/test_private_minimap2_ambiguity.py"
python3 "$repo/tests/test_private_evidence_units.py"
python3 "$repo/tests/setup_pangenome_optional_checks.py" "$OPTIONAL_TEST_ROOT"
mkdir -p "$OPTIONAL_TEST_ROOT/launch";cd "$OPTIONAL_TEST_ROOT/launch"
java_opens=()
for package in java.lang java.io java.nio java.net java.util java.util.concurrent.locks java.util.concurrent.atomic java.nio.file.spi sun.nio.ch sun.nio.fs sun.net.www.protocol.http sun.net.www.protocol.https sun.net.www.protocol.ftp sun.net.www.protocol.file jdk.internal.misc jdk.internal.vm java.util.regex; do
    java_opens+=("--add-opens=java.base/$package=ALL-UNNAMED")
done
export JAVA_TOOL_OPTIONS="${java_opens[*]} --add-exports=java.management/com.sun.jmx.mbeanserver=ALL-UNNAMED --add-opens=java.management/com.sun.jmx.mbeanserver=ALL-UNNAMED"
for pass in first resume; do
    args=();[[ "$pass" != resume ]] || args+=(-resume)
    java -cp "$NEXTFLOW_TEST_CLASSPATH" nextflow.cli.Launcher -log "$OPTIONAL_TEST_ROOT/$pass.log" \
        run "$OPTIONAL_TEST_ROOT/main.nf" -c "$repo/nextflow.config" -c "$OPTIONAL_TEST_ROOT/check.config" \
        -w "$OPTIONAL_TEST_ROOT/work" -ansi-log false -with-trace "$OPTIONAL_TEST_ROOT/$pass.tsv" "${args[@]}"
done
python3 - "$OPTIONAL_TEST_ROOT" <<'PY'
import csv,re,sys
from pathlib import Path
root=Path(sys.argv[1])
with (root/'resume.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
native=[r for r in rows if not r['name'].startswith(('MAIN_REPORTING:','RUN_PROVENANCE:'))]
assert native and all(r['status']=='CACHED' for r in native),[(r['name'],r['status']) for r in native if r['status']!='CACHED']
for report in (root/'results/pangenome').rglob('*.md'):
    for target in re.findall(r'!?\[[^\]]*\]\(([^)]+)\)',report.read_text()):
        if not re.match(r'^(?:https?:|#)',target):assert (report.parent/target).is_file(),(report,target)
swave=root/'results/pangenome/1/variants/swave'
with (swave/'site_outcomes.tsv').open() as f:
    outcomes=list(csv.DictReader(f,delimiter='\t'))
assert len(outcomes)==7 and {r['chromosome']:r['native_types'] for r in outcomes}=={
    'control':'','ins':'INS','del':'DEL','dup':'DUP','inv':'INV','invdup':'invDUP','complex':'DEL+INV'}
assert len({r['event_keys'] for r in outcomes if r['event_keys']})==6
hub=root/'results/reports/main/pangenome_1.md'
for target in re.findall(r'!?\[[^\]]*\]\(([^)]+)\)',hub.read_text()):
    if not re.match(r'^(?:https?:|#)',target):assert (hub.parent/target).is_file(),target
print('PASS:',len(native),'consumer tasks cached; current-run main report regenerated; every optional detail/main graph report link resolves')
import json
provenance=json.loads((root/'results/provenance/run_provenance.json').read_text())
assert len(provenance['sources'])==6 and provenance['issues']==0,provenance
print('PASS: mixed optional version outputs and Gretl-shaped bundle reach provenance/main report with six unique sources and zero issues')
PY
