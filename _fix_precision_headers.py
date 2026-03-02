from pathlib import Path
import re

ROOT = Path('C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference')

DECL_PAT = re.compile(r'^(void|int|float|double|size_t|bool|fb_\w+_t)\s+(fb_[a-z])')
ALREADY  = re.compile(r'^FBR_EXPORT\s')

inner_headers = [
    ROOT / 'include' / 'faster-blaster' / 'precision_config.h',
    ROOT / 'include' / 'faster-blaster' / 'precision_dispatch.h',
    ROOT / 'include' / 'faster-blaster' / 'precision_types.h',
]

for hp in inner_headers:
    text = hp.read_text(encoding='utf-8')
    if 'fbr_export.h' not in text:
        # inject after #define GUARD line
        guard_def = re.compile(r'^(#define\s+\S+_H\b.*)', re.MULTILINE)
        m = guard_def.search(text)
        if m:
            text = text[:m.end()] + '\n\n#include "fbr_export.h"' + text[m.end():]

    lines = text.splitlines(keepends=True)
    changed = 0
    new_lines = []
    for line in lines:
        stripped = line.lstrip()
        if DECL_PAT.match(stripped) and not ALREADY.match(stripped):
            indent = line[: len(line) - len(stripped)]
            new_lines.append(f"{indent}FBR_EXPORT {stripped}")
            changed += 1
        else:
            new_lines.append(line)
    hp.write_text(''.join(new_lines), encoding='utf-8')
    print(f"{hp.name}: {changed} declarations annotated")
