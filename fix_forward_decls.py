#!/usr/bin/env python3
"""Fix old stub declarations in lapack_forward_decls.h"""
import re

fpath = r'c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\include\lapack_forward_decls.h'

with open(fpath, 'r', encoding='utf-8') as f:
    content = f.read()

replacements = [
    ('void cgttrf(int *info);',
     'void cgttrf(int *n, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *du2, int *ipiv, int *info);'),
    ('void cgttrs(int *info);',
     'void cgttrs(const char *trans, const int *n, const int *nrhs, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *du2, const int *ipiv, float _Complex *B, const int *ldb, int *info);'),
    ('void cpttrf(int *info);',
     'void cpttrf(int *n, float *d, float _Complex *e, int *info);'),
    ('void cpttrs(int *info);',
     'void cpttrs(const char *uplo, const int *n, const int *nrhs, const float *d, const float _Complex *e, float _Complex *B, const int *ldb, int *info);'),
    ('void zgttrf(int *info);',
     'void zgttrf(int *n, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *du2, int *ipiv, int *info);'),
    ('void zgttrs(int *info);',
     'void zgttrs(const char *trans, const int *n, const int *nrhs, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *du2, const int *ipiv, double _Complex *B, const int *ldb, int *info);'),
    ('void zpttrf(int *info);',
     'void zpttrf(int *n, double *d, double _Complex *e, int *info);'),
    ('void zpttrs(int *info);',
     'void zpttrs(const char *uplo, const int *n, const int *nrhs, const double *d, const double _Complex *e, double _Complex *B, const int *ldb, int *info);'),
    ('void dgelq2(int *info);',
     'void dgelq2(int *m, int *n, double *A, int *lda, double *tau, double *work, int *info);'),
    ('void dgeql2(int *info);',
     'void dgeql2(int *m, int *n, double *A, int *lda, double *tau, double *work, int *info);'),
    ('void dgerq2(int *info);',
     'void dgerq2(int *m, int *n, double *A, int *lda, double *tau, double *work, int *info);'),
    ('void sgelq2(int *info);',
     'void sgelq2(int *m, int *n, float *A, int *lda, float *tau, float *work, int *info);'),
    ('void sgeql2(int *info);',
     'void sgeql2(int *m, int *n, float *A, int *lda, float *tau, float *work, int *info);'),
    ('void sgerq2(int *info);',
     'void sgerq2(int *m, int *n, float *A, int *lda, float *tau, float *work, int *info);'),
]

for old, new in replacements:
    count = content.count(old)
    content = content.replace(old, new)
    print(f"  {old[:40]:40s} -> replaced {count} occurrence(s)")

with open(fpath, 'w', encoding='utf-8') as f:
    f.write(content)

print("Done - lapack_forward_decls.h updated successfully")
