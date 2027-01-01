"""DRNAS CORE integration. Existing kernels retained."""
from pathlib import Path

VERSION = (Path(__file__).resolve().parents[2] / "INTEGRATION_VERSION").read_text().strip()
