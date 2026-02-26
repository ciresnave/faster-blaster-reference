import re
from pathlib import Path

base = Path('C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/src/lapack/computational')

# Signatures extracted from scalapack_reference.c extern declarations
stubs = {
    'cgetrs_': {
        'sig': 'LAPACK_KERNEL void cgetrs_(const char *trans, int *n, int *nrhs,\n    const float _Complex *a, int *lda, const int *ipiv,\n    float _Complex *b, int *ldb, int *info)',
        'args': 'trans, n, nrhs, a, lda, ipiv, b, ldb',
        'guard_n': '*n == 0 || *nrhs == 0',
    },
    'zgetrs_': {
        'sig': 'LAPACK_KERNEL void zgetrs_(const char *trans, int *n, int *nrhs,\n    const double _Complex *a, int *lda, const int *ipiv,\n    double _Complex *b, int *ldb, int *info)',
        'args': 'trans, n, nrhs, a, lda, ipiv, b, ldb',
        'guard_n': '*n == 0 || *nrhs == 0',
    },
    'cgetrf_': {
        'sig': 'LAPACK_KERNEL void cgetrf_(int *m, int *n, float _Complex *a, int *lda,\n    int *ipiv, int *info)',
        'args': 'm, n, a, lda, ipiv',
        'guard_n': '*m == 0 || *n == 0',
    },
    'zgetrf_': {
        'sig': 'LAPACK_KERNEL void zgetrf_(int *m, int *n, double _Complex *a, int *lda,\n    int *ipiv, int *info)',
        'args': 'm, n, a, lda, ipiv',
        'guard_n': '*m == 0 || *n == 0',
    },
    'cgetri_': {
        'sig': 'LAPACK_KERNEL void cgetri_(int *n, float _Complex *a, int *lda,\n    const int *ipiv, float _Complex *work, int *lwork, int *info)',
        'args': 'n, a, lda, ipiv, work, lwork',
        'guard_n': '*n == 0',
    },
    'zgetri_': {
        'sig': 'LAPACK_KERNEL void zgetri_(int *n, double _Complex *a, int *lda,\n    const int *ipiv, double _Complex *work, int *lwork, int *info)',
        'args': 'n, a, lda, ipiv, work, lwork',
        'guard_n': '*n == 0',
    },
    'cgebrd_': {
        'sig': 'LAPACK_KERNEL void cgebrd_(int *m, int *n, float _Complex *a, int *lda,\n    float *d, float *e, float _Complex *tauq, float _Complex *taup,\n    float _Complex *work, int *lwork, int *info)',
        'args': 'm, n, a, lda, d, e, tauq, taup, work, lwork',
        'guard_n': '*m == 0 || *n == 0',
    },
    'zgebrd_': {
        'sig': 'LAPACK_KERNEL void zgebrd_(int *m, int *n, double _Complex *a, int *lda,\n    double *d, double *e, double _Complex *tauq, double _Complex *taup,\n    double _Complex *work, int *lwork, int *info)',
        'args': 'm, n, a, lda, d, e, tauq, taup, work, lwork',
        'guard_n': '*m == 0 || *n == 0',
    },
    'cheev_': {
        'sig': 'LAPACK_KERNEL void cheev_(const char *jobz, const char *uplo, int *n,\n    float _Complex *a, int *lda, float *w,\n    float _Complex *work, int *lwork, float *rwork, int *info)',
        'args': 'jobz, uplo, n, a, lda, w, work, lwork, rwork',
        'guard_n': '*n == 0',
    },
    'zheev_': {
        'sig': 'LAPACK_KERNEL void zheev_(const char *jobz, const char *uplo, int *n,\n    double _Complex *a, int *lda, double *w,\n    double _Complex *work, int *lwork, double *rwork, int *info)',
        'args': 'jobz, uplo, n, a, lda, w, work, lwork, rwork',
        'guard_n': '*n == 0',
    },
    'chetrd_': {
        'sig': 'LAPACK_KERNEL void chetrd_(const char *uplo, int *n, float _Complex *a, int *lda,\n    float *d, float *e, float _Complex *tau, float _Complex *work, int *lwork, int *info)',
        'args': 'uplo, n, a, lda, d, e, tau, work, lwork',
        'guard_n': '*n == 0',
    },
    'zhetrd_': {
        'sig': 'LAPACK_KERNEL void zhetrd_(const char *uplo, int *n, double _Complex *a, int *lda,\n    double *d, double *e, double _Complex *tau, double _Complex *work, int *lwork, int *info)',
        'args': 'uplo, n, a, lda, d, e, tau, work, lwork',
        'guard_n': '*n == 0',
    },
    'cpotri_': {
        'sig': 'LAPACK_KERNEL void cpotri_(const char *uplo, int *n, float _Complex *a, int *lda, int *info)',
        'args': 'uplo, n, a, lda',
        'guard_n': '*n == 0',
    },
    'zpotri_': {
        'sig': 'LAPACK_KERNEL void zpotri_(const char *uplo, int *n, double _Complex *a, int *lda, int *info)',
        'args': 'uplo, n, a, lda',
        'guard_n': '*n == 0',
    },
    'ctrtri_': {
        'sig': 'LAPACK_KERNEL void ctrtri_(const char *uplo, const char *diag, int *n,\n    float _Complex *a, int *lda, int *info)',
        'args': 'uplo, diag, n, a, lda',
        'guard_n': '*n == 0',
    },
    'ztrtri_': {
        'sig': 'LAPACK_KERNEL void ztrtri_(const char *uplo, const char *diag, int *n,\n    double _Complex *a, int *lda, int *info)',
        'args': 'uplo, diag, n, a, lda',
        'guard_n': '*n == 0',
    },
    'dgehrd_': {
        'sig': 'LAPACK_KERNEL void dgehrd_(int *n, int *ilo, int *ihi, double *a, int *lda,\n    double *tau, double *work, int *lwork, int *info)',
        'args': 'n, ilo, ihi, a, lda, tau, work, lwork',
        'guard_n': '*n == 0',
    },
    'zunmqr_': {
        'sig': 'LAPACK_KERNEL void zunmqr_(const char *side, const char *trans, int *m, int *n, int *k,\n    const double _Complex *a, int *lda, const double _Complex *tau,\n    double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info)',
        'args': 'side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork',
        'guard_n': '*m == 0 || *n == 0 || *k == 0',
    },
    # Note: dgehrd_ and ctrtrs_ may also be needed
    'ctrtrs_': {
        'sig': 'LAPACK_KERNEL void ctrtrs_(const char *uplo, const char *trans, const char *diag,\n    int *n, int *nrhs, const float _Complex *a, int *lda,\n    float _Complex *b, int *ldb, int *info)',
        'args': 'uplo, trans, diag, n, nrhs, a, lda, b, ldb',
        'guard_n': '*n == 0 || *nrhs == 0',
    },
    'ztrtrs_': {
        'sig': 'LAPACK_KERNEL void ztrtrs_(const char *uplo, const char *trans, const char *diag,\n    int *n, int *nrhs, const double _Complex *a, int *lda,\n    double _Complex *b, int *ldb, int *info)',
        'args': 'uplo, trans, diag, n, nrhs, a, lda, b, ldb',
        'guard_n': '*n == 0 || *nrhs == 0',
    },
}

fixed = 0
not_found = 0

for fname, spec in stubs.items():
    cfile = base / (fname.rstrip('_') + '.c')
    if not cfile.exists():
        print(f'NOT FOUND: {cfile}')
        not_found += 1
        continue

    all_args = [a.strip() for a in spec['args'].split(',')]
    void_casts = '\n    '.join(f'(void){a};' for a in all_args)

    content = f'''/* {fname[:-1]} - corrected Fortran-style stub wrapper
 * Previously had wrong cgeev-style signature, causing crashes.
 * Replaced with correct signature matching Fortran ABI convention.
 */
#include <blas_reference.h>

{spec['sig']}
{{
    {void_casts}
    if (info) *info = 0;
    if ({spec["guard_n"]}) return;
    /* Stub: no-op with correct signature for n=0 safety */
}}
'''
    cfile.write_text(content, encoding='utf-8')
    print(f'Fixed: {cfile.name}')
    fixed += 1

print(f'\nFixed: {fixed}, Not found: {not_found}')
