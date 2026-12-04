#!/usr/bin/env bash
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
: "${SWAVE_TEST_ROOT:?Set a native Linux path without spaces}"
: "${SWAVE_TEST_SOURCE:?Set the pinned Swave 1.6 directory}"
: "${SWAVE_TEST_NATIVE_BIN:?Set Python 3.7 native Swave environment bin directory}"
: "${SWAVE_TEST_VALIDATION_BIN:?Set Python 3.11/R/Java validation environment bin directory}"
: "${NEXTFLOW_TEST_JAR:?Set Nextflow 23.10.1 jar}"
export PATH="$SWAVE_TEST_VALIDATION_BIN:/usr/bin:/bin"
python3 "$repo/tests/test_swave_pilot.py"
python3 "$repo/tests/test_swave_report.py"
python3 "$repo/tests/setup_swave_pilot_checks.py" "$SWAVE_TEST_ROOT" "$SWAVE_TEST_SOURCE"
cat > "$SWAVE_TEST_ROOT/check.config" <<CONFIG
process.executor='local'
process { withName:'.*' { cpus=1; memory='2 GB'; beforeScript='export PATH=$SWAVE_TEST_VALIDATION_BIN:/usr/bin:/bin' }; withName:'SWAVE_NATIVE' { beforeScript='export PATH=$SWAVE_TEST_NATIVE_BIN:/usr/bin:/bin' } }
conda.enabled=false
singularity.enabled=false
docker.enabled=false
CONFIG
java_opens=()
for package in java.lang java.io java.nio java.net java.util java.util.concurrent.locks java.util.concurrent.atomic java.nio.file.spi sun.nio.ch sun.nio.fs sun.net.www.protocol.http sun.net.www.protocol.https sun.net.www.protocol.ftp sun.net.www.protocol.file jdk.internal.misc jdk.internal.vm java.util.regex; do
    java_opens+=("--add-opens=java.base/$package=ALL-UNNAMED")
done
export JAVA_TOOL_OPTIONS="${java_opens[*]} --add-exports=java.management/com.sun.jmx.mbeanserver=ALL-UNNAMED --add-opens=java.management/com.sun.jmx.mbeanserver=ALL-UNNAMED"
mkdir -p "$SWAVE_TEST_ROOT/launch";cd "$SWAVE_TEST_ROOT/launch"
nextflow_command=("${JAVA_TEST_BIN:-java}" -jar "$NEXTFLOW_TEST_JAR")
if [[ -n "${NEXTFLOW_TEST_CLASSPATH:-}" ]]; then
    nextflow_command=("${JAVA_TEST_BIN:-java}" -cp "$NEXTFLOW_TEST_CLASSPATH" nextflow.cli.Launcher)
fi
for pass in first resume; do
    options=();[[ "$pass" != resume ]] || options+=(-resume)
    "${nextflow_command[@]}" -log "$SWAVE_TEST_ROOT/$pass.log" run "$repo/scripts/comparisons/swave_pilot.nf" \
        -c "$SWAVE_TEST_ROOT/check.config" -params-file "$SWAVE_TEST_ROOT/params.json" -w "$SWAVE_TEST_ROOT/work" -ansi-log false "${options[@]}"
done
[[ $(grep -c 'Cached process >' "$SWAVE_TEST_ROOT/resume.log") -eq 6 ]]
python3 "$repo/tests/setup_swave_pilot_checks.py" "$SWAVE_TEST_ROOT" "$SWAVE_TEST_SOURCE" verify
