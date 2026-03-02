from pathlib import Path
import re

p = Path('src/utils/ieee754.c')
text = p.read_text()

# Replace #include <string.h> with proper includes
text = text.replace('#include <string.h>', '#include "fbr_export.h"\n#include <math.h>')

# Annotate function definitions: only at start of line (zero indent)
DECL_PAT = re.compile(r'^(void|int|float|double|size_t|bool|fb_\w+_t)\s+(fb_[a-z])', re.MULTILINE)
text = DECL_PAT.sub(r'FBR_EXPORT \1 \2', text)

p.write_text(text)
print('OK')
