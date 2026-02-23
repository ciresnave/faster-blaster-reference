import re

with open('CMakeFiles/rules.ninja', 'r') as f:
    content = f.read()

content = re.sub(r'\s*-Wl,--out-implib,\$TARGET_IMPLIB', '', content)
content = re.sub(r'\s*-Wl,--major-image-version,0,--minor-image-version,0', '', content)

with open('CMakeFiles/rules.ninja', 'w') as f:
    f.write(content)

matches = re.findall(r'out-implib|major-image', content)
print(f'Patched rules.ninja. Remaining matches: {len(matches)}')
