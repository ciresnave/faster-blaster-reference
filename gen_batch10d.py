#!/usr/bin/env python3
"""Batch 10d: Packed pos-def + pos-def tridiagonal routines (16 functions)"""
import os
BASE = os.path.dirname(os.path.abspath(__file__))
SRC  = os.path.join(BASE, "src", "scalapack", "scalapack_reference.c")
HDR  = os.path.join(BASE, "include", "scalapack_reference.h")

EXTERNS = r"""
/* Packed pos-def + pos-def tridiagonal routines (Batch 10d) */
extern void sppsv_(const char *uplo, int *n, int *nrhs,
                   float *ap, float *b, int *ldb, int *info);
extern void dppsv_(const char *uplo, int *n, int *nrhs,
                   double *ap, double *b, int *ldb, int *info);
extern void cppsv_(const char *uplo, int *n, int *nrhs,
                   float _Complex *ap, float _Complex *b, int *ldb, int *info);
extern void zppsv_(const char *uplo, int *n, int *nrhs,
                   double _Complex *ap, double _Complex *b, int *ldb, int *info);
extern void sptsv_(int *n, int *nrhs,
                   float *d, float *e, float *b, int *ldb, int *info);
extern void dptsv_(int *n, int *nrhs,
                   double *d, double *e, double *b, int *ldb, int *info);
extern void cptsv_(int *n, int *nrhs,
                   float *d, float _Complex *e, float _Complex *b, int *ldb, int *info);
extern void zptsv_(int *n, int *nrhs,
                   double *d, double _Complex *e, double _Complex *b, int *ldb, int *info);
extern void spttrf_(int *n, float *d, float *e, int *info);
extern void dpttrf_(int *n, double *d, double *e, int *info);
extern void cpttrf_(int *n, float *d, float _Complex *e, int *info);
extern void zpttrf_(int *n, double *d, double _Complex *e, int *info);
extern void spttrs_(int *n, int *nrhs,
                    const float *d, const float *e, float *b, int *ldb, int *info);
extern void dpttrs_(int *n, int *nrhs,
                    const double *d, const double *e, double *b, int *ldb, int *info);
extern void cpttrs_(const char *uplo, int *n, int *nrhs,
                    const float *d, const float _Complex *e,
                    float _Complex *b, int *ldb, int *info);
extern void zpttrs_(const char *uplo, int *n, int *nrhs,
                    const double *d, const double _Complex *e,
                    double _Complex *b, int *ldb, int *info);
"""

IMPLS = r"""
/* ========================================================================
 * Batch 10d: Packed pos-def + pos-def tridiagonal routines
 * ======================================================================== */

/* psppsv — packed pos-def solve */
void psppsv_(const char *uplo, int *n, int *nrhs,
             float *ap, int *iap, int *jap, int *descap,
             float *b, int *ib, int *jb, int *descb, int *info) {
    (void)iap; (void)jap; (void)descap;
    (void)ib; (void)jb; (void)descb;
    int ldb = *n;
    sppsv_(uplo, n, nrhs, ap, b, &ldb, info);
}
void psppsv(const char *uplo, int *n, int *nrhs,
            float *ap, int *iap, int *jap, int *descap,
            float *b, int *ib, int *jb, int *descb, int *info) {
    psppsv_(uplo, n, nrhs, ap, iap, jap, descap, b, ib, jb, descb, info);
}

void pdppsv_(const char *uplo, int *n, int *nrhs,
             double *ap, int *iap, int *jap, int *descap,
             double *b, int *ib, int *jb, int *descb, int *info) {
    (void)iap; (void)jap; (void)descap;
    (void)ib; (void)jb; (void)descb;
    int ldb = *n;
    dppsv_(uplo, n, nrhs, ap, b, &ldb, info);
}
void pdppsv(const char *uplo, int *n, int *nrhs,
            double *ap, int *iap, int *jap, int *descap,
            double *b, int *ib, int *jb, int *descb, int *info) {
    pdppsv_(uplo, n, nrhs, ap, iap, jap, descap, b, ib, jb, descb, info);
}

void pcppsv_(const char *uplo, int *n, int *nrhs,
             float _Complex *ap, int *iap, int *jap, int *descap,
             float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)iap; (void)jap; (void)descap;
    (void)ib; (void)jb; (void)descb;
    int ldb = *n;
    cppsv_(uplo, n, nrhs, ap, b, &ldb, info);
}
void pcppsv(const char *uplo, int *n, int *nrhs,
            float _Complex *ap, int *iap, int *jap, int *descap,
            float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pcppsv_(uplo, n, nrhs, ap, iap, jap, descap, b, ib, jb, descb, info);
}

void pzppsv_(const char *uplo, int *n, int *nrhs,
             double _Complex *ap, int *iap, int *jap, int *descap,
             double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)iap; (void)jap; (void)descap;
    (void)ib; (void)jb; (void)descb;
    int ldb = *n;
    zppsv_(uplo, n, nrhs, ap, b, &ldb, info);
}
void pzppsv(const char *uplo, int *n, int *nrhs,
            double _Complex *ap, int *iap, int *jap, int *descap,
            double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pzppsv_(uplo, n, nrhs, ap, iap, jap, descap, b, ib, jb, descb, info);
}

/* psptsv — sym pos-def tridiagonal solve */
void psptsv_(int *n, int *nrhs,
             float *d, float *e, int *je,
             float *b, int *ib, int *jb, int *descb,
             float *work, int *lwork, int *info) {
    (void)je; (void)ib; (void)jb; (void)descb;
    (void)lwork; (void)work;
    int ldb = *n;
    sptsv_(n, nrhs, d, e, b, &ldb, info);
}
void psptsv(int *n, int *nrhs,
            float *d, float *e, int *je,
            float *b, int *ib, int *jb, int *descb,
            float *work, int *lwork, int *info) {
    psptsv_(n, nrhs, d, e, je, b, ib, jb, descb, work, lwork, info);
}

void pdptsv_(int *n, int *nrhs,
             double *d, double *e, int *je,
             double *b, int *ib, int *jb, int *descb,
             double *work, int *lwork, int *info) {
    (void)je; (void)ib; (void)jb; (void)descb;
    (void)lwork; (void)work;
    int ldb = *n;
    dptsv_(n, nrhs, d, e, b, &ldb, info);
}
void pdptsv(int *n, int *nrhs,
            double *d, double *e, int *je,
            double *b, int *ib, int *jb, int *descb,
            double *work, int *lwork, int *info) {
    pdptsv_(n, nrhs, d, e, je, b, ib, jb, descb, work, lwork, info);
}

void pcptsv_(int *n, int *nrhs,
             float *d, float _Complex *e, int *je,
             float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *work, int *lwork, int *info) {
    (void)je; (void)ib; (void)jb; (void)descb;
    (void)lwork; (void)work;
    int ldb = *n;
    cptsv_(n, nrhs, d, e, b, &ldb, info);
}
void pcptsv(int *n, int *nrhs,
            float *d, float _Complex *e, int *je,
            float _Complex *b, int *ib, int *jb, int *descb,
            float _Complex *work, int *lwork, int *info) {
    pcptsv_(n, nrhs, d, e, je, b, ib, jb, descb, work, lwork, info);
}

void pzptsv_(int *n, int *nrhs,
             double *d, double _Complex *e, int *je,
             double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *work, int *lwork, int *info) {
    (void)je; (void)ib; (void)jb; (void)descb;
    (void)lwork; (void)work;
    int ldb = *n;
    zptsv_(n, nrhs, d, e, b, &ldb, info);
}
void pzptsv(int *n, int *nrhs,
            double *d, double _Complex *e, int *je,
            double _Complex *b, int *ib, int *jb, int *descb,
            double _Complex *work, int *lwork, int *info) {
    pzptsv_(n, nrhs, d, e, je, b, ib, jb, descb, work, lwork, info);
}

/* pspttrf — pos-def tridiagonal Cholesky factorization */
void pspttrf_(int *n, float *d, float *e, int *info) {
    spttrf_(n, d, e, info);
}
void pspttrf(int *n, float *d, float *e, int *info) {
    pspttrf_(n, d, e, info);
}

void pdpttrf_(int *n, double *d, double *e, int *info) {
    dpttrf_(n, d, e, info);
}
void pdpttrf(int *n, double *d, double *e, int *info) {
    pdpttrf_(n, d, e, info);
}

void pcpttrf_(int *n, float *d, float _Complex *e, int *info) {
    cpttrf_(n, d, e, info);
}
void pcpttrf(int *n, float *d, float _Complex *e, int *info) {
    pcpttrf_(n, d, e, info);
}

void pzpttrf_(int *n, double *d, double _Complex *e, int *info) {
    zpttrf_(n, d, e, info);
}
void pzpttrf(int *n, double *d, double _Complex *e, int *info) {
    pzpttrf_(n, d, e, info);
}

/* pspttrs — pos-def tridiagonal triangular solve */
void pspttrs_(int *n, int *nrhs,
              const float *d, const float *e, int *je,
              float *b, int *ib, int *jb, int *descb,
              float *work, int *lwork, int *info) {
    (void)je; (void)ib; (void)jb; (void)descb;
    (void)lwork; (void)work;
    int ldb = *n;
    spttrs_(n, nrhs, d, e, b, &ldb, info);
}
void pspttrs(int *n, int *nrhs,
             const float *d, const float *e, int *je,
             float *b, int *ib, int *jb, int *descb,
             float *work, int *lwork, int *info) {
    pspttrs_(n, nrhs, d, e, je, b, ib, jb, descb, work, lwork, info);
}

void pdpttrs_(int *n, int *nrhs,
              const double *d, const double *e, int *je,
              double *b, int *ib, int *jb, int *descb,
              double *work, int *lwork, int *info) {
    (void)je; (void)ib; (void)jb; (void)descb;
    (void)lwork; (void)work;
    int ldb = *n;
    dpttrs_(n, nrhs, d, e, b, &ldb, info);
}
void pdpttrs(int *n, int *nrhs,
             const double *d, const double *e, int *je,
             double *b, int *ib, int *jb, int *descb,
             double *work, int *lwork, int *info) {
    pdpttrs_(n, nrhs, d, e, je, b, ib, jb, descb, work, lwork, info);
}

void pcpttrs_(const char *uplo, int *n, int *nrhs,
              const float *d, const float _Complex *e, int *je,
              float _Complex *b, int *ib, int *jb, int *descb,
              float _Complex *work, int *lwork, int *info) {
    (void)je; (void)ib; (void)jb; (void)descb;
    (void)lwork; (void)work;
    int ldb = *n;
    cpttrs_(uplo, n, nrhs, d, e, b, &ldb, info);
}
void pcpttrs(const char *uplo, int *n, int *nrhs,
             const float *d, const float _Complex *e, int *je,
             float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *work, int *lwork, int *info) {
    pcpttrs_(uplo, n, nrhs, d, e, je, b, ib, jb, descb, work, lwork, info);
}

void pzpttrs_(const char *uplo, int *n, int *nrhs,
              const double *d, const double _Complex *e, int *je,
              double _Complex *b, int *ib, int *jb, int *descb,
              double _Complex *work, int *lwork, int *info) {
    (void)je; (void)ib; (void)jb; (void)descb;
    (void)lwork; (void)work;
    int ldb = *n;
    zpttrs_(uplo, n, nrhs, d, e, b, &ldb, info);
}
void pzpttrs(const char *uplo, int *n, int *nrhs,
             const double *d, const double _Complex *e, int *je,
             double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *work, int *lwork, int *info) {
    pzpttrs_(uplo, n, nrhs, d, e, je, b, ib, jb, descb, work, lwork, info);
}
"""

HDR_DECLS = r"""
/* Batch 10d: Packed pos-def + pos-def tridiagonal routines */
void psppsv_(const char *uplo, int *n, int *nrhs, float *ap, int *iap, int *jap, int *descap, float *b, int *ib, int *jb, int *descb, int *info);
void psppsv(const char *uplo, int *n, int *nrhs, float *ap, int *iap, int *jap, int *descap, float *b, int *ib, int *jb, int *descb, int *info);
void pdppsv_(const char *uplo, int *n, int *nrhs, double *ap, int *iap, int *jap, int *descap, double *b, int *ib, int *jb, int *descb, int *info);
void pdppsv(const char *uplo, int *n, int *nrhs, double *ap, int *iap, int *jap, int *descap, double *b, int *ib, int *jb, int *descb, int *info);
void pcppsv_(const char *uplo, int *n, int *nrhs, float _Complex *ap, int *iap, int *jap, int *descap, float _Complex *b, int *ib, int *jb, int *descb, int *info);
void pcppsv(const char *uplo, int *n, int *nrhs, float _Complex *ap, int *iap, int *jap, int *descap, float _Complex *b, int *ib, int *jb, int *descb, int *info);
void pzppsv_(const char *uplo, int *n, int *nrhs, double _Complex *ap, int *iap, int *jap, int *descap, double _Complex *b, int *ib, int *jb, int *descb, int *info);
void pzppsv(const char *uplo, int *n, int *nrhs, double _Complex *ap, int *iap, int *jap, int *descap, double _Complex *b, int *ib, int *jb, int *descb, int *info);
void psptsv_(int *n, int *nrhs, float *d, float *e, int *je, float *b, int *ib, int *jb, int *descb, float *work, int *lwork, int *info);
void psptsv(int *n, int *nrhs, float *d, float *e, int *je, float *b, int *ib, int *jb, int *descb, float *work, int *lwork, int *info);
void pdptsv_(int *n, int *nrhs, double *d, double *e, int *je, double *b, int *ib, int *jb, int *descb, double *work, int *lwork, int *info);
void pdptsv(int *n, int *nrhs, double *d, double *e, int *je, double *b, int *ib, int *jb, int *descb, double *work, int *lwork, int *info);
void pcptsv_(int *n, int *nrhs, float *d, float _Complex *e, int *je, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *work, int *lwork, int *info);
void pcptsv(int *n, int *nrhs, float *d, float _Complex *e, int *je, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *work, int *lwork, int *info);
void pzptsv_(int *n, int *nrhs, double *d, double _Complex *e, int *je, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *work, int *lwork, int *info);
void pzptsv(int *n, int *nrhs, double *d, double _Complex *e, int *je, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *work, int *lwork, int *info);
void pspttrf_(int *n, float *d, float *e, int *info);
void pspttrf(int *n, float *d, float *e, int *info);
void pdpttrf_(int *n, double *d, double *e, int *info);
void pdpttrf(int *n, double *d, double *e, int *info);
void pcpttrf_(int *n, float *d, float _Complex *e, int *info);
void pcpttrf(int *n, float *d, float _Complex *e, int *info);
void pzpttrf_(int *n, double *d, double _Complex *e, int *info);
void pzpttrf(int *n, double *d, double _Complex *e, int *info);
void pspttrs_(int *n, int *nrhs, const float *d, const float *e, int *je, float *b, int *ib, int *jb, int *descb, float *work, int *lwork, int *info);
void pspttrs(int *n, int *nrhs, const float *d, const float *e, int *je, float *b, int *ib, int *jb, int *descb, float *work, int *lwork, int *info);
void pdpttrs_(int *n, int *nrhs, const double *d, const double *e, int *je, double *b, int *ib, int *jb, int *descb, double *work, int *lwork, int *info);
void pdpttrs(int *n, int *nrhs, const double *d, const double *e, int *je, double *b, int *ib, int *jb, int *descb, double *work, int *lwork, int *info);
void pcpttrs_(const char *uplo, int *n, int *nrhs, const float *d, const float _Complex *e, int *je, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *work, int *lwork, int *info);
void pcpttrs(const char *uplo, int *n, int *nrhs, const float *d, const float _Complex *e, int *je, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *work, int *lwork, int *info);
void pzpttrs_(const char *uplo, int *n, int *nrhs, const double *d, const double _Complex *e, int *je, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *work, int *lwork, int *info);
void pzpttrs(const char *uplo, int *n, int *nrhs, const double *d, const double _Complex *e, int *je, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *work, int *lwork, int *info);
"""

with open(SRC, "r", encoding="utf-8") as f:
    src_text = f.read()
MARKER = "\n/* GE driver routines (Batch 8) */"
assert MARKER in src_text
src_text = src_text.replace(MARKER, EXTERNS + MARKER, 1)
with open(SRC, "w", encoding="utf-8") as f:
    f.write(src_text)
print("[SRC] Externs inserted")

with open(SRC, "a", encoding="utf-8") as f:
    f.write(IMPLS)
print("[SRC] Implementations appended")

with open(HDR, "r", encoding="utf-8") as f:
    hdr_text = f.read()
ENDIF = "#endif /* SCALAPACK_REFERENCE_H */"
assert ENDIF in hdr_text
hdr_text = hdr_text.replace(ENDIF, HDR_DECLS + "\n" + ENDIF, 1)
with open(HDR, "w", encoding="utf-8") as f:
    f.write(hdr_text)
print("[HDR] Declarations inserted. Done.")
