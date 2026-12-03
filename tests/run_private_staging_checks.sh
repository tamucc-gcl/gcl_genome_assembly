#!/usr/bin/env bash
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
: "${NEXTFLOW_TEST_JAR:?Set Nextflow 23.10.1 jar}"
: "${JAVA_TEST_BIN:?Set Java 17 executable}"
root=${PRIVATE_STAGING_TEST_ROOT:-/tmp/private-staging-checks}
mkdir -p "$root/launch"
cat > "$root/check.config" <<'CONFIG'
trace.overwrite=true
process.executor='local'
process.cpus=1
process.memory='1 GB'
process.scratch='/tmp'
process.stageInMode='copy'
conda.enabled=false
CONFIG
python3 - "$root" <<'PY'
import gzip,sys
from pathlib import Path
root=Path(sys.argv[1])
with gzip.open(root/'A copy.fastq.gz','wt') as f:f.write('@read\n'+'ACGT'*25+'\n+\n'+'I'*100+'\n')
PY
java_opens=()
for package in java.lang java.io java.nio java.net java.util java.util.concurrent.locks java.util.concurrent.atomic java.nio.file.spi sun.nio.ch sun.nio.fs sun.net.www.protocol.http sun.net.www.protocol.https sun.net.www.protocol.ftp sun.net.www.protocol.file jdk.internal.misc jdk.internal.vm java.util.regex; do
    java_opens+=("--add-opens=java.base/$package=ALL-UNNAMED")
done
export JAVA_TOOL_OPTIONS="${java_opens[*]} --add-exports=java.management/com.sun.jmx.mbeanserver=ALL-UNNAMED --add-opens=java.management/com.sun.jmx.mbeanserver=ALL-UNNAMED"
cd "$root/launch"
"$JAVA_TEST_BIN" -jar "$NEXTFLOW_TEST_JAR" -log "$root/nextflow.log" run "$repo/tests/private_staging_fixture.nf" \
    -c "$root/check.config" -w "$root/work" -ansi-log false --reads "$root/A copy.fastq.gz" -with-trace "$root/trace.tsv"
python3 - "$root" "$repo" <<'PY'
import csv,importlib.util,json,sys
from pathlib import Path
root=Path(sys.argv[1]);repo=Path(sys.argv[2])
spec=importlib.util.spec_from_file_location('preflight',repo/'scripts/comparisons/prepare_private_evidence_pilot.py')
module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
with open(root/'trace.tsv') as f:tasks=list(csv.DictReader(f,delimiter='\t'))
assert len(tasks)==1 and tasks[0]['status']=='COMPLETED' and tasks[0]['exit']=='0'
task,=list((root/'work').glob(tasks[0]['hash']+'*'))
assert not (task/'A copy.fastq.gz').exists(),'Native scratch input should not survive in retained work'
source,provenance=module.staged_read_source(task,'A copy.fastq.gz')
assert source.resolve()==(root/'A copy.fastq.gz').resolve()
assert (task/'A.meryl/merylIndex').stat().st_size>0
command=(task/'.command.sh').read_text()
assert "printf 'meryl\t%s\n'" in command,'Expected the actual multiline version-record format'
assert module.count_input(command,21)=='A copy.fastq.gz'
try:module.count_input(command,19)
except ValueError:pass
else:raise AssertionError('Wrong k should be rejected')
assert provenance['verification_method']=='retained_nextflow_staging'
(root/'native_staging_acceptance.json').write_text(json.dumps(dict(status='PASS',real_build_meryl_module=True,multiline_version_printf=True,scratch_copy_input_removed=True,original_source_verified=True),indent=2)+'\n')
print('PASS: real BUILD_MERYL_DB under Nextflow 23.10.1: multiline printf, count arguments and scratch-copy provenance')
PY
