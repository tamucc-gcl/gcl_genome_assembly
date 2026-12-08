"""Exercise scratch-backed Nextflow staging without executing the runner."""
import json
import shlex
import sys
import tempfile
import unittest
from pathlib import Path

repo = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(repo/'scripts/comparisons'))
from replay_pangenome_reports import main_spec


class ReportInputs(unittest.TestCase):
    def test_scratch(self):
        with tempfile.TemporaryDirectory(dir=repo/'comparisons') as tmp:
            root = Path(tmp)
            task = root/'task'
            task.mkdir()
            spec = dict(eligibility='assembly_eligibility.json',name_maps=['names/a.tsv'],
                        qc='qc/a.tsv',paintings=[],versions=['versions/v.tsv'],
                        verifications=[],decisions='decisions/NO_REPORT_INPUT')
            (task/'.command.sh').write_text("cat > report_spec.json <<'REPORT_SPEC'\n"+json.dumps(spec)+"\nREPORT_SPEC\n")
            commands = ['nxf_stage() {']
            for dest in ['assembly_eligibility.json','names/a.tsv','qc/a.tsv','versions/v.tsv','decisions/NO_REPORT_INPUT']:
                src = root/'work space'/dest
                src.parent.mkdir(parents=True,exist_ok=True)
                src.write_text(dest)
                prefix = 'mkdir -p '+str(Path(dest).parent)+' && ' if '/' in dest else ''
                cmd = 'cp -fRL ' if dest.startswith('qc/') else 'ln -s '
                commands.append('    '+prefix+cmd+shlex.quote(str(src))+' '+dest)
            runner = task/'.command.run'
            runner.write_text('\n'.join(commands+['}']))
            data = main_spec(task)
            self.assertEqual(Path(data['qc']).read_text(),'qc/a.tsv')
            self.assertEqual(Path(data['name_maps'][0]).read_text(),'names/a.tsv')
            runner.write_text('\n'.join(commands[:-1]+['ln -s '+shlex.quote(str(root/'other'))+' assembly_eligibility.json','}']))
            with self.assertRaises(ValueError) as err:
                main_spec(task)
            for key in ['assembly_eligibility.json','decisions/NO_REPORT_INPUT']:
                self.assertIn(key,str(err.exception))


if __name__=='__main__':
    unittest.main()
