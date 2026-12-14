"""Reuse unchanged FORCE27 parent solver."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'RAW-TERMINAL-FORCE27'))
from check27 import NS,CUTS,NU,cross
