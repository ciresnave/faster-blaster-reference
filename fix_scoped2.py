with open('CMakeLists.txt', 'r', encoding='utf-8') as f:
    content = f.read()
comp_marker = 'list(FILTER LAPACK_COMP_SOURCES EXCLUDE REGEX'
shared_marker = 'SHARED DLL DUPLICATE'
dend = content.find(comp_marker, content.find(shared_marker))
dstart = content.rfind('list(FILTER LAPACK_DRIVER_SOURCES EXCLUDE REGEX', 0, dend)
block = content[dstart:dend]
# Fix: replace plain .c patterns with _ref.c within DRIVER block only
import re
def fix(b):
    for p,r2 in [('getrf','getrf_ref'),('getri','getri_ref'),('geqrf','geqrf_ref'),
                 ('potrf','potrf_ref'),('potri','potri_ref'),('orgqr','orgqr_ref'),
                 ('ormqr','ormqr_ref'),('syev','syev_ref')]:
        b = b.replace(p+r'\.\.c', r2+r'\.\.c')
    return b
fixed = fix(block)
if fixed != block:
    with open('CMakeLists.txt','w',encoding='utf-8') as f:
        f.write(content[:dstart]+fixed+content[dend:])
    print('OK')
else:
    print('FAIL no change; first 60 chars of block:',repr(block[:60]))
