"""Use the existing checked N128 scheduling overlay and substitute diagnostic only."""
import runpy
from pathlib import Path
import lifecycle
from stream_b import diagnostics
lifecycle.diagnostics=diagnostics
runpy.run_path(str(Path(__file__).with_name('adaptive.py')),run_name='__main__')
