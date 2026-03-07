with open('CMakeLists.txt', 'r', encoding='utf-8') as f:
    content = f.read()
shared_marker = 'SHARED DLL DUPLICATE'
comp_marker = 'list(FILTER LAPACK_COMP_SOURCES EXCLUDE REGEX'
dend = content.find(comp_marker, content.find(shared_marker))
dstart = content.rfind('list(FILTER LAPACK_DRIVER_SOURCES EXCLUDE REGEX', 0, dend)
block = content[dstart:dend]
# chr(92) = backslash
BS = chr(92)
fixes = [
    ('getrf' + BS+BS + '.c', 'getrf_ref' + BS+BS + '.c'),
    ('getri' + BS+BS + '.c', 'getri_ref' + BS+BS + '.c'),
    ('geqrf' + BS+BS + '.c', 'geqrf_ref' + BS+BS + '.c'),
    ('potrf' + BS+BS + '.c', 'potrf_ref' + BS+BS + '.c'),
    ('potri' + BS+BS + '.c', 'potri_ref' + BS+BS + '.c'),
    ('orgqr' + BS+BS + '.c', 'orgqr_ref' + BS+BS + '.c'),
    ('ormqr' + BS+BS + '.c', 'ormqr_ref' + BS+BS + '.c'),
    ('syev' + BS+BS + '.c',  'syev_ref' + BS+BS + '.c'),
]
fixed = block
for bad, good in fixes:
    if bad in fixed:
        fixed = fixed.replace(bad, good)
        print('Fixed:', bad[-10:])
    else:
        print('NOT FOUND:', repr(bad[-10:]))
if fixed != block:
    with open('CMakeLists.txt', 'w', encoding='utf-8') as f:
        f.write(content[:dstart] + fixed + content[dend:])
    print('Saved OK')
else:
    print('No changes to driver block')
