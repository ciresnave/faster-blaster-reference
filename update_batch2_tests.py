"""Update test files for batch 2 - fix wrong extern signatures for cgetrf/rs/ri, zgetrf/rs/ri"""
import os

BASE = r"c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference"
TEST_DIR = os.path.join(BASE, "tests", "lapack_computational")

tests = {
    'cgetrf': {
        'func': 'cgetrf_',
        'extern': 'extern void cgetrf_(int *m, int *n, float _Complex *a, int *lda, int *ipiv, int *info);',
        'call':  'int m0=0,n0=0,lda0=1; int ipiv0[1]={0}; int info0=0;\n    cgetrf_(&m0,&n0,NULL,&lda0,ipiv0,&info0);',
        'assert': 'ASSERT_TRUE(info0 == 0, "cgetrf_ smoke test (m=n=0)")',
    },
    'cgetrs': {
        'func': 'cgetrs_',
        'extern': 'extern void cgetrs_(const char *trans, int *n, int *nrhs, const float _Complex *a, int *lda, const int *ipiv, float _Complex *b, int *ldb, int *info);',
        'call':  'char tr=\'N\'; int n0=0,nrhs0=0,lda0=1,ldb0=1; int ipiv0[1]={0}; int info0=0;\n    cgetrs_(&tr,&n0,&nrhs0,NULL,&lda0,ipiv0,NULL,&ldb0,&info0);',
        'assert': 'ASSERT_TRUE(info0 == 0, "cgetrs_ smoke test (n=0)")',
    },
    'cgetri': {
        'func': 'cgetri_',
        'extern': 'extern void cgetri_(int *n, float _Complex *a, int *lda, const int *ipiv, float _Complex *work, int *lwork, int *info);',
        'call':  'int n0=0,lda0=1,lwork0=1; int ipiv0[1]={0}; int info0=0;\n    cgetri_(&n0,NULL,&lda0,ipiv0,NULL,&lwork0,&info0);',
        'assert': 'ASSERT_TRUE(info0 == 0, "cgetri_ smoke test (n=0)")',
    },
    'zgetrf': {
        'func': 'zgetrf_',
        'extern': 'extern void zgetrf_(int *m, int *n, double _Complex *a, int *lda, int *ipiv, int *info);',
        'call':  'int m0=0,n0=0,lda0=1; int ipiv0[1]={0}; int info0=0;\n    zgetrf_(&m0,&n0,NULL,&lda0,ipiv0,&info0);',
        'assert': 'ASSERT_TRUE(info0 == 0, "zgetrf_ smoke test (m=n=0)")',
    },
    'zgetrs': {
        'func': 'zgetrs_',
        'extern': 'extern void zgetrs_(const char *trans, int *n, int *nrhs, const double _Complex *a, int *lda, const int *ipiv, double _Complex *b, int *ldb, int *info);',
        'call':  'char tr=\'N\'; int n0=0,nrhs0=0,lda0=1,ldb0=1; int ipiv0[1]={0}; int info0=0;\n    zgetrs_(&tr,&n0,&nrhs0,NULL,&lda0,ipiv0,NULL,&ldb0,&info0);',
        'assert': 'ASSERT_TRUE(info0 == 0, "zgetrs_ smoke test (n=0)")',
    },
    'zgetri': {
        'func': 'zgetri_',
        'extern': 'extern void zgetri_(int *n, double _Complex *a, int *lda, const int *ipiv, double _Complex *work, int *lwork, int *info);',
        'call':  'int n0=0,lda0=1,lwork0=1; int ipiv0[1]={0}; int info0=0;\n    zgetri_(&n0,NULL,&lda0,ipiv0,NULL,&lwork0,&info0);',
        'assert': 'ASSERT_TRUE(info0 == 0, "zgetri_ smoke test (n=0)")',
    },
}

for name, info in tests.items():
    content = f"""/* Test for {info['func']} - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

{info['extern']}

static void test_{name}_basic(void) {{
    TEST_SUITE("{info['func']} basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {{
    {info['call']};
    {info['assert']};
    }}
}}

int main(void) {{
    srand(42);
    test_{name}_basic();
    print_test_summary("{info['func']}");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}}
"""
    fpath = os.path.join(TEST_DIR, f'test_{name}_basic.c')
    with open(fpath, 'w', newline='\n') as f:
        f.write(content)
    print(f"Updated: test_{name}_basic.c")

print("\nAll test files updated successfully")
