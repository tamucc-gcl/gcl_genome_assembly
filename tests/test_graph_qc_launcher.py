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
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);project=root/'project';pipeline=project/'gcl_genome_assembly'
            files=['main.nf','nextflow.config','scripts/comparisons/graph_qc_reporting.nf',
                   'modules/pangenome_qc_reporting.nf','modules/pangenome_growth_fit.nf',
                   'modules/pangenome_sharing_plots.nf','py_scripts/pangenome_qc_report.py',
                   'py_scripts/pangenome_growth_fit.py','py_scripts/pangenome_sharing.py',
                   'r_scripts/pangenome_sharing_plots.R']
            for name in files:
                p=pipeline/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_text('fixture\n')
            source=project/'genome_assembly';sharing=source/'pangenome/1/sharing'
            sharing.mkdir(parents=True)
            for name in ['denominators.json','sharing_summary.tsv','haplotype.hist.tsv','individual.hist.tsv',
                         'haplotype.growth.tsv','individual.growth.tsv','haplotype.groups.tsv','individual.groups.tsv']:
                (sharing/name).write_text('fixture\n')
            spool=root/'spool/job123/slurm_script';spool.parent.mkdir(parents=True)
            shutil.copyfile(LAUNCHER,spool)
            envfile=root/'bash-env';envfile.write_text('module() { :; }\n')
            bin_dir=root/'bin';bin_dir.mkdir()
            fake=bin_dir/'nextflow'
            fake.write_text('''#!/usr/bin/env bash
set -euo pipefail
[[ "$1" == -log && "$3" == -c && "$4" == "$EXPECTED_PIPELINE/nextflow.config" ]]
[[ "$5" == run && "$6" == "$EXPECTED_PIPELINE/scripts/comparisons/graph_qc_reporting.nf" ]]
printf 'fixture Nextflow reached\\n' > "$2"
''')
            fake.chmod(0o755)
            env=os.environ.copy();env.update(SLURM_SUBMIT_DIR=str(project),SLURM_JOB_ID='123',
                BASH_ENV=str(envfile),PATH=str(bin_dir)+os.pathsep+env['PATH'],EXPECTED_PIPELINE=str(pipeline))
            env.pop('GCL_PIPELINE_DIR',None)
            out=project/'comparisons/check'
            result=subprocess.run(['bash',str(spool),str(source),'1',str(out)],cwd=root,
                                  env=env,capture_output=True,text=True)
            self.assertEqual(result.returncode,0,result.stdout+result.stderr)
            self.assertNotIn('not a git repository',result.stderr)
            self.assertIn('Git metadata not supplied',(out/'inputs/source.tsv').read_text())
            with (out/'inputs/pipeline_sha256.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual(len(rows),9)
            self.assertTrue(all(len(row['sha256'])==64 for row in rows))
            self.assertTrue(Path(str(out)+'.review.tar.gz').is_file())
            self.assertTrue((out/'nextflow-123.log').is_file())


if __name__=='__main__':unittest.main()
