"""dqi-source: import helper for the extracted source at ~/dqi-source/src (tests only)."""
import sys, os
from pathlib import Path
import kickmix as km
SRC = Path(os.path.expanduser('~/dqi-source/src/blocks/dqi/pro-q18-900/source'))
sys.modules['circ'] = km
sys.path[:0] = [str(SRC / 'playbook/kit/decoder'), str(SRC / 'playbook/kit'), str(SRC)]
