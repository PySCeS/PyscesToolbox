"""Print the meta block and top-level keys of reference JSON files (plain or gzipped).

Usage: show_meta.py FILE [FILE ...]
"""

import gzip
import json
import sys
from pathlib import Path

for name in sys.argv[1:]:
    path = Path(name)
    raw = path.read_bytes()
    data = json.loads(gzip.decompress(raw) if path.suffix == '.gz' else raw)
    print('==', path.name, list(data))
    for k, v in data['meta'].items():
        print('  ', k, ':', v)
