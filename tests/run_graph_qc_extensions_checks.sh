#!/usr/bin/env bash
# Requires existing Python 3.11/numpy 1.26.4, ODGI 0.9.4, R plotting packages,
# Nextflow 23.10.1 and Java 17. No task installs or downloads dependencies.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
: "${ODGI_TEST_BIN:?Set ODGI_TEST_BIN to the native odgi executable}"
: "${NEXTFLOW_TEST_JAR:?Set NEXTFLOW_TEST_JAR to the Nextflow 23.10.1 all jar}"
: "${JAVA_TEST_BIN:?Set JAVA_TEST_BIN to the Java 17 executable}"
root=${GRAPH_QC_TEST_ROOT:-/tmp/graph-qc-extensions-checks}
python3 "$repo/tests/setup_graph_qc_extensions_checks.py" "$root"
mkdir -p "$root/launch"
cd "$root/launch"
java_opens=()
for package in java.lang java.io java.nio java.net java.util java.util.concurrent.locks java.util.concurrent.atomic java.nio.file.spi sun.nio.ch sun.nio.fs sun.net.www.protocol.http sun.net.www.protocol.https sun.net.www.protocol.ftp sun.net.www.protocol.file jdk.internal.misc jdk.internal.vm java.util.regex; do
    java_opens+=("--add-opens=java.base/$package=ALL-UNNAMED")
done
export JAVA_TOOL_OPTIONS="${java_opens[*]} --add-exports=java.management/com.sun.jmx.mbeanserver=ALL-UNNAMED --add-opens=java.management/com.sun.jmx.mbeanserver=ALL-UNNAMED"
for pass in first resume; do
    options=()
    [[ "$pass" != resume ]] || options+=(-resume)
    "$JAVA_TEST_BIN" -jar "$NEXTFLOW_TEST_JAR" -log "$root/$pass.log" run "$root/check.nf" \
        -c "$root/check.config" -w "$root/work" -ansi-log false "${options[@]}"
done
[[ $(grep -c 'Cached process >' "$root/resume.log") -eq 7 ]]
python3 - "$root/results/pangenome/1" <<'PY'
import csv,json,re,sys
from pathlib import Path
p=Path(sys.argv[1])
assert json.loads((p/'qc/degree/node_degree_summary.json').read_text())['nodes']==4
with (p/'qc/retained/construction_gaf_summary.tsv').open() as handle:
    rows=list(csv.DictReader(handle,delimiter='\t'))
assert int(rows[0]['unique_query_covered_bp'])==100
assert int(rows[0]['summed_query_span_bp'])==120
for relative in ['sharing/variability/growth_variability.png','qc/retained/graph_evidence.png','qc/degree/node_degree.png']:
    assert (p/relative).stat().st_size>1000,relative
for report in p.rglob('*.md'):
    for target in re.findall(r'!?\[[^\]]*\]\(([^)]+)\)',report.read_text()):
        assert (report.parent/target).is_file(),(report,target)
print('PASS: seven real-tool tasks, retained evidence, rendered figures, and seven cached tasks on resume')
PY
