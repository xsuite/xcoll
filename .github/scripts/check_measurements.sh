#!/usr/bin/env bash
set -euo pipefail

"$BENCH_ENV/bin/python" - <<'PYCODE' >> "$GITHUB_OUTPUT"
import json
from pathlib import Path
has_data = False
for path in Path('benchmarks/results').rglob('*.json'):
    try:
        data = json.loads(path.read_text(encoding='utf-8'))
    except (OSError, ValueError):
        continue
    has_data |= bool(data.get('benchmarks'))
print('measured=' + ('true' if has_data else 'false'))
PYCODE
if [ "$(find benchmarks/results -name '*.json' -print -quit 2>/dev/null)" = '' ]; then
  echo 'No benchmark output: all optional cases may have been skipped.'
fi
