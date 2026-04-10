import os
import re
import glob

test_dir = 'C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/tests'
c_files = glob.glob(os.path.join(test_dir, '*.c'))

covered_ops = set()

for c_file in c_files:
    with open(c_file, 'r', encoding='utf-8') as f:
        text = f.read()
        
        # Match TEST_CASE("op_name") or TEST_CASE("op_name...") 
        matches = re.findall(r'TEST_CASE\s*\(\s*"([a-zA-Z0-9_]+)', text)
        for m in matches:
            covered_ops.add(m.lower())

with open('C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/all_operations_expected.txt', 'r') as f:
    expected_ops = [line.strip().lower() for line in f if line.strip()]

missing_ops = [op for op in expected_ops if op not in covered_ops]

print(f"Total expected ops: {len(expected_ops)}")
print(f"Total covered ops: {len(covered_ops)}")
print(f"Missing ops: {len(missing_ops)}")

with open('C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/missing_ops_appendix.txt', 'w') as f:
    for op in missing_ops:
        f.write(op + '\n')
