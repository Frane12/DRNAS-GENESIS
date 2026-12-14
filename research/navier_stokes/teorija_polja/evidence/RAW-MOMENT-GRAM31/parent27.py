"""Reuse unchanged FORCE27 and DEFECT30 reference code."""
import sys
from pathlib import Path
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'RAW-CURL-DEFECT30'))
sys.path.insert(0,str(base/'RAW-TERMINAL-FORCE27'))
from check27 import NS, CUTS, NU, T, cross
