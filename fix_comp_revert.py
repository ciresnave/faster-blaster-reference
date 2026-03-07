BS = chr(92)  # single backslash
BB = BS + BS  # double backslash as in CMake file

with open('CMakeLists.txt', 'r', encoding='utf-8') as f:
    content = f.read()
orig = content

# -- 1. Revert COMP block: restore _ref.c patterns for potrf/getrf etc. --
comp_marker = 'list(FILTER LAPACK_COMP_SOURCES EXCLUDE REGEX'
aux_marker = 'list(FILTER LAPACK_AUX_SOURCES EXCLUDE REGEX'
shared_marker = 'SHARED DLL DUPLICATE'
cstart = content.find(comp_marker, content.find(shared_marker))
cend = content.find(aux_marker, cstart)
block = content[cstart:cend]
print('COMP block len:', len(block))

# Change [sdcz]potrf\\.c$ back to [sdcz]potrf_ref\\.c$ (and similar)
ops = ['potrf','potrs','potri','getrf','getri','getrs','geqrf','geqp3','gerqf']
fixed = block
for op in ops:
    bad = '[sdcz]' + op + BB + '.c'
    good = '[sdcz]' + op + '_ref' + BB + '.c'
    if bad in fixed:
        fixed = fixed.replace(bad, good)
        print('Reverted:', op)
    else:
        print('NOT FOUND:', op)

if fixed != block:
    content = content[:cstart] + fixed + content[cend:]

# -- 2. Add decomposition glob --
eigen_line = 'file(GLOB LAPACK_EIGEN_SOURCES "src/lapack/eigenvalue/*.c")\n'
decomp_glob = 'file(GLOB LAPACK_DECOMP_SOURCES "src/lapack/decomposition/*.c")\n'
if 'LAPACK_DECOMP_SOURCES' not in content and eigen_line in content:
    content = content.replace(eigen_line, eigen_line + decomp_glob, 1)
    print('Added decomp glob')

# -- 3. Add to ALL_SOURCES --
eigen_src = '    ${LAPACK_EIGEN_SOURCES}\n'
decomp_src = '    ${LAPACK_DECOMP_SOURCES}\n'
if '${LAPACK_DECOMP_SOURCES}' not in content and eigen_src in content:
    content = content.replace(eigen_src, eigen_src + decomp_src, 1)
    print('Added decomp to ALL_SOURCES')

if content != orig:
    with open('CMakeLists.txt', 'w', encoding='utf-8') as f:
        f.write(content)
    print('Saved')
else:
    print('No changes')
