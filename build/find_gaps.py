import os

base = "C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference"

def get_names(path):
    if not os.path.exists(path):
        return set()
    return {f[:-2] for f in os.listdir(path) if f.endswith('.c')}

def get_test_names(path):
    if not os.path.exists(path):
        return set()
    result = set()
    for f in os.listdir(path):
        if f.endswith('.c'):
            name = f[:-2]  # strip .c
            # strip test_ prefix
            if name.startswith('test_'):
                name = name[5:]
            # strip _basic suffix
            if name.endswith('_basic'):
                name = name[:-6]
            result.add(name)
    return result

categories = [
    ('lapack_computational', 'src/lapack/computational', 'tests/lapack_computational'),
    ('lapack_auxiliary',     'src/lapack/auxiliary',     'tests/lapack_auxiliary'),
    ('lapack_drivers',       'src/lapack/drivers',       'tests/lapack_drivers'),
    ('lapack_decomp',        'src/lapack/decomposition',  'tests/lapack_computational'),
]

for label, srcdir, tstdir in categories:
    srcs = get_names(os.path.join(base, srcdir))
    tsts = get_test_names(os.path.join(base, tstdir))
    missing = sorted(srcs - tsts)
    print(f"\n=== {label}: {len(srcs)} src, {len(tsts)} tests, {len(missing)} missing ===")
    for m in missing:
        print(f"  {m}")
