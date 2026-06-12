import sys
from pathlib import Path
import re

# Import local functions from the script
sys.path.append('.')
try:
    from audit_canonical_namespace_coverage import direct_candidates_from_test_file, collect_test_evidence
except ImportError as e:
    print(f"Import error: {e}")
    sys.exit(1)

# 1. Inspect judge_op_ids.h for fb_reflect_positions define/name
judge_op_ids_path = Path('src/judge/judge_op_ids.h')
print(f'Looking in: {judge_op_ids_path}')
if judge_op_ids_path.exists():
    content = judge_op_ids_path.read_text()
    for line in content.splitlines():
        if 'fb_reflect_positions' in line:
            print(f'Found in judge_op_ids.h: {line.strip()}')
else:
    print('judge_op_ids.h not found')

# 2. direct_candidates_from_test_file result
test_file = Path('tests/geodl/test_fb_reflect_positions_basic.c')
if test_file.exists():
    candidates = direct_candidates_from_test_file(test_file)
    print(f'direct_candidates_from_test_file: {candidates}')
else:
    print(f'{test_file} not found')

# 3. collect_test_evidence result
direct_map, indirect_map = collect_test_evidence(Path('.'))
op = 'fb_reflect_positions'
print(f'audit for {op}:')
print(f'  Direct: {direct_map.get(op, [])}')
print(f'  Indirect: {indirect_map.get(op, [])}')
