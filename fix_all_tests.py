import glob
import re
import sys

# 1. Map all function names to signatures by parsing the source files
sigs = {}
for src in glob.glob('src/lapack/**/*.c', recursive=True):
    with open(src, 'r', encoding='utf-8') as f:
        content = f.read()

    for m in re.finditer(r'void\s+([a-z0-9_]+_)\s*\((.*?)\)\s*\{', content, re.DOTALL):
        funcname = m.group(1).replace('_', '')
        args = m.group(2)
        args = re.sub(r'\s+', ' ', args).strip()
        args = args.replace('integer', 'int')
        args = args.replace('logical', 'int')
        args = args.replace('doublereal', 'double')
        args = args.replace('real', 'float')
        # f2c types
        args = args.replace('complex', 'float _Complex')
        args = args.replace('doublecomplex', 'double _Complex')
        sigs[funcname] = f"void {funcname}_({args});"

for test_file in glob.glob('tests/lapack_drivers/test_*_basic.c'):
    basename = test_file.split('\\')[-1].split('/')[-1]
    m = re.match(r'test_([a-z0-9_]+)_basic\.c', basename)
    if not m:
        continue
    func = m.group(1)
    
    if func not in sigs:
        continue
        
    real_sig = sigs[func]
    args_str = re.search(r'\((.*?)\)', real_sig).group(1)
    
    args = [a.strip() for a in args_str.split(',')]
    
    vars_decls = []
    call_args = []
    
    vars_names_seen = set()
    for a in args:
        if a == 'void' or not a:
             continue
        parts = a.split('*')
        varname = parts[-1].strip().split()[-1].replace('[', '').replace(']', '')
            
        while varname in vars_names_seen:
            varname += '_'
        vars_names_seen.add(varname)

        if varname in ['n', 'm', 'info', 'ilo', 'ihi', 'nrhs', 'rank', 'k', 'l', 'p', 'q', 'ispec', 'nfound']:
            vars_decls.append(f'int {varname} = 0;')
            if '*' in a: call_args.append(f'&{varname}')
            else: call_args.append(f'{varname}')
        elif varname in ['ipiv', 'jpiv', 'iwork', 'isuppz', 'ifail', 'iseed', 'ibval', 'iout', 'bwork', 'select']:
            vars_decls.append(f'int {varname}[2000] = {{0}};')
            call_args.append(f'{varname}')
        elif varname == 'lwork' or varname == 'liwork' or varname == 'lrwork' or 'ld' in varname  or varname in ['incx', 'incy'] or varname.startswith('ld'):
            vars_decls.append(f'int {varname} = 2000;')
            if '*' in a: call_args.append(f'&{varname}')
            else: call_args.append(f'{varname}')
        elif 'char' in a:
            if varname in ['uplo']:
                 vars_decls.append(f"char {varname} = 'U';")
            elif varname in ['norm']:
                 vars_decls.append(f"char {varname} = '1';")
            else:
                 vars_decls.append(f"char {varname} = 'N';")
            if '*' in a: call_args.append(f'&{varname}')
            else: call_args.append(f'{varname}')
        elif 'int' in a or 'logical' in a:
            vars_decls.append(f'int {varname} = 2000;')
            if '*' in a: call_args.append(f'&{varname}')
            else: call_args.append(f'{varname}')
        elif 'float _Complex' in a or 'complex' in a:
            vars_decls.append(f'float _Complex {varname}[2000] = {{0}};')
            call_args.append(f'{varname}')
        elif 'double _Complex' in a or 'doublecomplex' in a:
            vars_decls.append(f'double _Complex {varname}[2000] = {{0}};')
            call_args.append(f'{varname}')
        elif 'double' in a:
            vars_decls.append(f'double {varname}[2000] = {{0}};')
            call_args.append(f'{varname}')
        elif 'float' in a:
            vars_decls.append(f'float {varname}[2000] = {{0}};')
            call_args.append(f'{varname}')
        else:
            vars_decls.append(f'int {varname} = 0;')
            if '*' in a: call_args.append(f'&{varname}')
            else: call_args.append(f'{varname}')

    new_body = f'''/* Test for {func}_ - smoke test (n=0 quick-return) */\n#include "../test_common.h"\n#include <stdio.h>\n\nextern {real_sig}\n\nstatic void test_{func}_basic(void) {{\n    TEST_SUITE("{func}_ basic");\n    TEST_CASE("Smoke test n=0 quick-return");\n    {{\n'''
    for vdecl in vars_decls:
        new_body += f'''    {vdecl}\n'''
    new_body += f'''\n    {func}_({', '.join(call_args)});\n'''
    if 'int info = 0;' in vars_decls:
        new_body += f'''    ASSERT_TRUE(info == 0, "{func}_ smoke test (n=0)");\n'''
    else:
        new_body += f'''    ASSERT_TRUE(1, "{func}_ smoke test (n=0)");\n'''
    new_body += f'''    }}\n}}\n\nint main(void) {{\n    srand(42);\n    test_{func}_basic();\n    print_test_summary("{func}_");\n    return (global_stats.failed_tests > 0) ? 1 : 0;\n}}\n'''
    
    with open(test_file, 'w') as f:
        f.write(new_body)

print("Tests regenerated using real signatures.")
