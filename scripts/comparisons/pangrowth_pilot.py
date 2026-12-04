"""Compatibility entry point; runtime implementation lives in py_scripts."""
import runpy,sys
from pathlib import Path
runtime=Path(__file__).resolve().parents[2]/'py_scripts'
sys.path.insert(0,str(runtime))
globals().update(runpy.run_path(str(runtime/Path(__file__).name),run_name=__name__))
