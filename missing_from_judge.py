import re, os, glob

with open('C:/Users/cires/OneDrive/Documents/projects/faster-blaster/src/judge/judge_op_ids.h', 'r', encoding='utf-8') as f:
    text = f.read()

matches = re.findall(r'^#define\s+FB_OP_([A-Z0-9_]+)\s+\d+', text, re.MULTILINE)
op_ids = {m.lower() for m in matches if not m.startswith('_') and not m.endswith('_BEGIN') and not m.endswith('_END')}
print('Judge ops:', len(op_ids))

c_files = glob.glob('C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/tests/**/*.c', recursive=True)
covered_ops = set()
for f in c_files:
    with open(f, 'r', encoding='utf-8') as cfile:
        content = cfile.read()
    for t in re.findall(r'TEST_CASE\s*\(\s*"([a-zA-Z0-9_]+)', content):
        covered_ops.add(t.lower())

print('Covered ops:', len(covered_ops))

missing = sorted(list(op_ids - covered_ops))
print('Missing ops:', len(missing))

with open('C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/missing_from_judge.txt', 'w', encoding='utf-8') as f:
    f.write('\n'.join(missing) + '\n')
