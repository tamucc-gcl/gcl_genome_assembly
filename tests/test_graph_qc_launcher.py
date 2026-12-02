"""Exercise Slurm spool execution and synced pipeline copies without Git metadata."""
import csv
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

LAUNCHER=Path(__file__).resolve().parents[1]/'scripts/comparisons/run_graph_qc_reporting.sh'


@unittest.skipIf(os.name=='nt','Requires the Linux shell used on CREST')
class GraphQCLauncherTests(unittest.TestCase):
    def test_spooled_launcher_uses_submission_directory_without_git(self):
        self.exercise_launcher()

    def test_extensions_launcher_uses_submission_directory_and_baseline(self):
        self.exercise_launcher(extensions=True)

    def test_gretl_launcher_uses_submission_directory_and_baseline(self):
        self.exercise_launcher(extensions=True,gretl=True)

    def test_full_gretl_launcher_uses_submission_directory(self):
        self.exercise_launcher(extensions=True,gretl=True,full=True)

    def test_pangrowth_launcher_uses_submission_directory(self):
        self.exercise_launcher(extensions=True,pangrowth=True)

    def test_component_launcher_uses_submission_directory(self):
        self.exercise_launcher(extensions=True,components=True)

    def exercise_launcher(self,extensions=False,gretl=False,full=False,pangrowth=False,components=False):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);project=root/'project';pipeline=project/'gcl_genome_assembly'
            files=['main.nf','nextflow.config','scripts/comparisons/graph_qc_reporting.nf',
                   'modules/pangenome_qc_reporting.nf','modules/pangenome_growth_fit.nf',
                   'modules/pangenome_sharing_plots.nf','py_scripts/pangenome_qc_report.py',
                   'py_scripts/pangenome_growth_fit.py','py_scripts/pangenome_sharing.py',
                   'r_scripts/pangenome_sharing_plots.R']
            if extensions:
                files=['main.nf','nextflow.config','scripts/comparisons/graph_qc_extensions.nf',
                    'modules/pangenome_qc_extensions.nf','py_scripts/pangenome_variability.py',
                    'py_scripts/pangenome_qc_evidence.py','py_scripts/pangenome_sharing.py',
                    'py_scripts/pangenome_growth_fit.py','py_scripts/pangenome_source_audit.py',
                    'r_scripts/pangenome_qc_extensions.R']
            if gretl:
                files=['main.nf','nextflow.config','scripts/comparisons/gretl_pilot.nf',
                       'scripts/comparisons/gretl_pilot.py','scripts/comparisons/gretl_pilot.R']
            if full:
                files=['main.nf','nextflow.config','modules/pangenome_gretl.nf','py_scripts/pangenome_gretl.py',
                       'py_scripts/pangenome_gretl_report.py','r_scripts/pangenome_gretl.R','scripts/comparisons/gretl_full_qc.nf']
            if pangrowth:
                files=['main.nf','nextflow.config','scripts/comparisons/pangrowth_pilot.nf',
                       'scripts/comparisons/pangrowth_pilot.py','scripts/comparisons/pangrowth_pilot.R',
                       'environments/pangrowth-pilot.yaml']
            if components:
                files=['main.nf','nextflow.config','modules/pangenome_components.nf',
                    'py_scripts/pangenome_component_inputs.py','py_scripts/pangenome_components.py',
                    'py_scripts/pangenome_regional.py','py_scripts/pangenome_build_qc.py',
                    'r_scripts/pangenome_components.R','scripts/comparisons/component_chromosome_qc.nf']
            for name in files:
                p=pipeline/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_text('fixture\n')
            source=project/'genome_assembly';sharing=source/'pangenome/1/sharing'
            sharing.mkdir(parents=True)
            for name in ['denominators.json','sharing_summary.tsv','haplotype.hist.tsv','individual.hist.tsv',
                         'haplotype.growth.tsv','individual.growth.tsv','haplotype.groups.tsv','individual.groups.tsv']:
                (sharing/name).write_text('fixture\n')
            (sharing.parent/'pangenome_identity.tsv').write_text('fixture\n')
            baseline=project/'accepted/results';baseline_qc=baseline/'pangenome/1/qc'
            baseline_qc.mkdir(parents=True)
            (baseline_qc/'graph_qc_provenance.tsv').write_text('fixture\n')
            spool=root/'spool/job123/slurm_script';spool.parent.mkdir(parents=True)
            entry='graph_qc_extensions.nf' if extensions else 'graph_qc_reporting.nf'
            launcher=LAUNCHER.with_name('run_graph_qc_extensions.sh') if extensions else LAUNCHER
            if gretl:entry='gretl_pilot.nf';launcher=LAUNCHER.with_name('run_gretl_pilot.sh')
            if full:entry='gretl_full_qc.nf';launcher=LAUNCHER.with_name('run_gretl_full_qc.sh')
            if pangrowth:entry='pangrowth_pilot.nf';launcher=LAUNCHER.with_name('run_pangrowth_pilot.sh')
            if components:entry='component_chromosome_qc.nf';launcher=LAUNCHER.with_name('run_component_chromosome_qc.sh')
            shutil.copyfile(launcher,spool)
            envfile=root/'bash-env';envfile.write_text('module() { :; }\n')
            bin_dir=root/'bin';bin_dir.mkdir()
            fake=bin_dir/'nextflow'
            fake.write_text('''#!/usr/bin/env bash
set -euo pipefail
[[ "$1" == -log && "$3" == -c && "$4" == "$EXPECTED_PIPELINE/nextflow.config" ]]
[[ "$5" == run && "$6" == "$EXPECTED_PIPELINE/scripts/comparisons/$EXPECTED_ENTRY" ]]
printf 'fixture Nextflow reached\\n' > "$2"
mkdir -p "$EXPECTED_RUN/results"
''')
            fake.chmod(0o755)
            env=os.environ.copy();env.update(SLURM_SUBMIT_DIR=str(project),SLURM_JOB_ID='123',
                BASH_ENV=str(envfile),PATH=str(bin_dir)+os.pathsep+env['PATH'],EXPECTED_PIPELINE=str(pipeline),EXPECTED_ENTRY=entry,
                EXPECTED_RUN=str(project/'comparisons/check'))
            env.pop('GCL_PIPELINE_DIR',None)
            out=project/'comparisons/check'
            arguments=[str(source),str(baseline),'1',str(out)] if extensions else [str(source),'1',str(out)]
            if full:arguments=[str(source),'1',str(out)]
            result=subprocess.run(['bash',str(spool)]+arguments,cwd=root,
                                  env=env,capture_output=True,text=True)
            self.assertEqual(result.returncode,0,result.stdout+result.stderr)
            self.assertNotIn('not a git repository',result.stderr)
            if not extensions:self.assertIn('Git metadata not supplied',(out/'inputs/source.tsv').read_text())
            elif full:self.assertTrue((out/'inputs/pangenome_identity.tsv').is_file())
            elif not pangrowth and not components:self.assertTrue((out/'inputs/accepted_graph_identity.tsv').is_file())
            with (out/'inputs/pipeline_sha256.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual(len(rows),8 if components else 6 if full else 5 if pangrowth else 4 if gretl else 9)
            self.assertTrue(all(len(row['sha256'])==64 for row in rows))
            self.assertTrue(Path(str(out)+'.review.tar.gz').is_file())
            self.assertTrue((out/'nextflow-123.log').is_file())


if __name__=='__main__':unittest.main()
