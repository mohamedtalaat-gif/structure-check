"""structure-check: strict validation of PDB and mmCIF structure files. A file is refused and never repaired. MIT licence."""
from .api import VERSION, Refused, analyze, check_bytes, check_file, read_bytes
from .atom import Atom
from .report import canonical, rules_sha256

__version__ = VERSION
__all__ = ['Atom', 'Refused', 'VERSION', 'analyze', 'canonical', 'check_bytes', 'check_file', 'read_bytes', 'rules_sha256']
