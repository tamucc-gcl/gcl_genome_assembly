#!/usr/bin/env bash
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
: "${ODGI_TEST_BIN:?Set native ODGI executable}"
: "${NEXTFLOW_TEST_JAR:?Set Nextflow 23.10.1 jar}"
: "${JAVA_TEST_BIN:?Set Java 17 executable}"
root=${COMPONENT_TEST_ROOT:-/tmp/component-chromosome-checks}
python3 "$repo/tests/setup_component_checks.py" "$root"
mkdir -p "$root/launch";cd "$root/launch"
java_opens=()
for package in java.lang java.io java.nio java.net java.util java.util.concurrent.locks java.util.concurrent.atomic java.nio.file.spi sun.nio.ch sun.nio.fs sun.net.www.protocol.http sun.net.www.protocol.https sun.net.www.protocol.ftp sun.net.www.protocol.file jdk.internal.misc jdk.internal.vm java.util.regex; do
    java_opens+=("--add-opens=java.base/$package=ALL-UNNAMED")
done
export JAVA_TOOL_OPTIONS="${java_opens[*]} --add-exports=java.management/com.sun.jmx.mbeanserver=ALL-UNNAMED --add-opens=java.management/com.sun.jmx.mbeanserver=ALL-UNNAMED"
for pass in first resume; do
    options=();[[ "$pass" != resume ]] || options+=(-resume)
    "$JAVA_TEST_BIN" -jar "$NEXTFLOW_TEST_JAR" -log "$root/$pass.log" run "$repo/scripts/comparisons/component_chromosome_qc.nf" \
        -c "$root/check.config" -w "$root/work" -ansi-log false "${options[@]}"
done
[[ $(grep -c 'Cached process >' "$root/resume.log") -eq 3 ]]
python3 "$repo/tests/setup_component_checks.py" "$root" verify
