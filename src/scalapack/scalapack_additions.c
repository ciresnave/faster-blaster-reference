/*
 * scalapack_additions.c - Additional ScaLAPACK operations
 *
 * Single-process LAPACK fallback implementations for ScaLAPACK operations
 * not covered in scalapack_reference.c. All distributed parameters are ignored.
 */

#include "fbr_export.h"
#include "scalapack_reference.h"
#include "blas_l1_reference.h"
#include "blas_l2_reference.h"
#include "blas_l3_reference.h"
#include "lapack_drivers_reference.h"
#include "lapack_computational_reference.h"
#include "lapack_auxiliary_reference.h"
#include "complex_math_builtins.h"
#include <string.h>

/* Forward declarations: orthogonal/unitary matrix generation (real) */
extern void sorgrq_(int *m, int *n, int *k, float *A, int *lda, float *tau, float *work, int *lwork, int *info);
extern void sorgql_(const int *m, const int *n, const int *k, float *A, const int *lda,
                    const float *tau, float *work, const int *lwork, int *info);
extern void sorglq_(const int *m, const int *n, const int *k, float *A, const int *lda,
                    const float *tau, float *work, const int *lwork, int *info);
extern void sormrq_(char *side, char *trans, int *m, int *n, int *k, float *A, int *lda, float *tau, float *C, int *ldc,
                    float *work, int *lwork, int *info);
extern void sormql_(const char *side, const char *trans, const int *m, const int *n,
                    const int *k, const float *A, const int *lda, const float *tau,
                    float *C, const int *ldc, float *work, const int *lwork, int *info);
extern void sormlq_(const char *side, const char *trans, const int *m, const int *n,
                    const int *k, const float *A, const int *lda, const float *tau,
                    float *C, const int *ldc, float *work, const int *lwork, int *info);

extern void dorgrq_(int *m, int *n, int *k, double *A, int *lda, double *tau, double *work, int *lwork, int *info);
extern void dorgql_(const int *m, const int *n, const int *k, double *A, const int *lda,
                    const double *tau, double *work, const int *lwork, int *info);
extern void dorglq_(const int *m, const int *n, const int *k, double *A, const int *lda,
                    const double *tau, double *work, const int *lwork, int *info);
extern void dormrq_(char *side, char *trans, int *m, int *n, int *k, double *A, int *lda, double *tau, double *C,
                    int *ldc, double *work, int *lwork, int *info);
extern void dormql_(const char *side, const char *trans, const int *m, const int *n,
                    const int *k, const double *A, const int *lda, const double *tau,
                    double *C, const int *ldc, double *work, const int *lwork, int *info);
extern void dormlq_(const char *side, const char *trans, const int *m, const int *n,
                    const int *k, const double *A, const int *lda, const double *tau,
                    double *C, const int *ldc, double *work, const int *lwork, int *info);

/* Forward declarations: unitary matrix generation (complex single) */
extern void cungrq_(int *m, int *n, int *k, float _Complex *a, int *lda,
                    const float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void cungql_(int *m, int *n, int *k, float _Complex *a, int *lda,
                    const float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void cunglq_(int *m, int *n, int *k, float _Complex *a, int *lda,
                    const float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void cunmrq_(char *side, char *trans, int *m, int *n, int *k, float _Complex *a, int *lda, float _Complex *tau,
                    float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
extern void cunmql_(char *side, char *trans, int *m, int *n, int *k,
                    const float _Complex *a, int *lda, const float _Complex *tau,
                    float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
extern void cunmlq_(char *side, char *trans, int *m, int *n, int *k,
                    const float _Complex *a, int *lda, const float _Complex *tau,
                    float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);

/* Forward declarations: unitary matrix generation (complex double) */
extern void zungrq_(int *m, int *n, int *k, double _Complex *a, int *lda,
                    const double _Complex *tau, double _Complex *work, int *lwork, int *info);
extern void zungql_(int *m, int *n, int *k, double _Complex *a, int *lda,
                    const double _Complex *tau, double _Complex *work, int *lwork, int *info);
extern void zunglq_(int *m, int *n, int *k, double _Complex *a, int *lda,
                    const double _Complex *tau, double _Complex *work, int *lwork, int *info);
extern void zunmrq_(char *side, char *trans, int *m, int *n, int *k, double _Complex *a, int *lda, double _Complex *tau,
                    double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info);
extern void zunmql_(char *side, char *trans, int *m, int *n, int *k,
                    const double _Complex *a, int *lda, const double _Complex *tau,
                    double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info);
extern void zunmlq_(char *side, char *trans, int *m, int *n, int *k,
                    const double _Complex *a, int *lda, const double _Complex *tau,
                    double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info);

/* ===========================================================================
 * ORTHOGONAL MATRIX GENERATION - PSORGxx / PDORGxx / PCUNGxx / PZUNGxx
 * =========================================================================== */

/* psorgrq: generate matrix Q from RQ factorization */
FBR_EXPORT void psorgrq_(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca,
                          const float *tau, float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = (*m > 1) ? *m : 1;
    sorgrq_(m, n, k, a, &lda, (float *)tau, work, lwork, info);
}
FBR_EXPORT void psorgrq(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca,
                         const float *tau, float *work, int *lwork, int *info) {
    psorgrq_(m, n, k, a, ia, ja, desca, tau, work, lwork, info);
}

/* psorgql: generate matrix Q from QL factorization */
FBR_EXPORT void psorgql_(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca,
                          const float *tau, float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = (*m > 1) ? *m : 1;
    sorgql_(m, n, k, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void psorgql(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca,
                         const float *tau, float *work, int *lwork, int *info) {
    psorgql_(m, n, k, a, ia, ja, desca, tau, work, lwork, info);
}

/* psorglq: generate matrix Q from LQ factorization */
FBR_EXPORT void psorglq_(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca,
                          const float *tau, float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = (*m > 1) ? *m : 1;
    sorglq_(m, n, k, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void psorglq(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca,
                         const float *tau, float *work, int *lwork, int *info) {
    psorglq_(m, n, k, a, ia, ja, desca, tau, work, lwork, info);
}

/* psormrq: apply Q from RQ factorization */
FBR_EXPORT void psormrq_(const char *side, const char *trans, int *m, int *n, int *k,
                          const float *a, int *ia, int *ja, int *desca, const float *tau,
                          float *c, int *ic, int *jc, int *descc, float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca; (void)ic; (void)jc; (void)descc;
    char side_local = *side;
    char trans_local = *trans;
    int lda = (*k > 1) ? *k : 1, ldc = (*m > 1) ? *m : 1;
    sormrq_(&side_local, &trans_local, m, n, k, (float *)a, &lda, (float *)tau, c, &ldc, work, lwork, info);
}
FBR_EXPORT void psormrq(const char *side, const char *trans, int *m, int *n, int *k,
                         const float *a, int *ia, int *ja, int *desca, const float *tau,
                         float *c, int *ic, int *jc, int *descc, float *work, int *lwork, int *info) {
    psormrq_(side, trans, m, n, k, a, ia, ja, desca, tau, c, ic, jc, descc, work, lwork, info);
}

/* psormql: apply Q from QL factorization */
FBR_EXPORT void psormql_(const char *side, const char *trans, int *m, int *n, int *k,
                          const float *a, int *ia, int *ja, int *desca, const float *tau,
                          float *c, int *ic, int *jc, int *descc, float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca; (void)ic; (void)jc; (void)descc;
    int lda = (*k > 1) ? *k : 1, ldc = (*m > 1) ? *m : 1;
    sormql_(side, trans, m, n, k, a, &lda, tau, c, &ldc, work, lwork, info);
}
FBR_EXPORT void psormql(const char *side, const char *trans, int *m, int *n, int *k,
                         const float *a, int *ia, int *ja, int *desca, const float *tau,
                         float *c, int *ic, int *jc, int *descc, float *work, int *lwork, int *info) {
    psormql_(side, trans, m, n, k, a, ia, ja, desca, tau, c, ic, jc, descc, work, lwork, info);
}

/* psormlq: apply Q from LQ factorization */
FBR_EXPORT void psormlq_(const char *side, const char *trans, int *m, int *n, int *k,
                          const float *a, int *ia, int *ja, int *desca, const float *tau,
                          float *c, int *ic, int *jc, int *descc, float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca; (void)ic; (void)jc; (void)descc;
    int lda = (*k > 1) ? *k : 1, ldc = (*m > 1) ? *m : 1;
    sormlq_(side, trans, m, n, k, a, &lda, tau, c, &ldc, work, lwork, info);
}
FBR_EXPORT void psormlq(const char *side, const char *trans, int *m, int *n, int *k,
                         const float *a, int *ia, int *ja, int *desca, const float *tau,
                         float *c, int *ic, int *jc, int *descc, float *work, int *lwork, int *info) {
    psormlq_(side, trans, m, n, k, a, ia, ja, desca, tau, c, ic, jc, descc, work, lwork, info);
}

/* pdorgrq/pdorgql/pdorglq */
FBR_EXPORT void pdorgrq_(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca,
                          const double *tau, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = (*m > 1) ? *m : 1;
    dorgrq_(m, n, k, a, &lda, (double *)tau, work, lwork, info);
}
FBR_EXPORT void pdorgrq(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca,
                         const double *tau, double *work, int *lwork, int *info) {
    pdorgrq_(m, n, k, a, ia, ja, desca, tau, work, lwork, info);
}

FBR_EXPORT void pdorgql_(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca,
                          const double *tau, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = (*m > 1) ? *m : 1;
    dorgql_(m, n, k, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pdorgql(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca,
                         const double *tau, double *work, int *lwork, int *info) {
    pdorgql_(m, n, k, a, ia, ja, desca, tau, work, lwork, info);
}

FBR_EXPORT void pdorglq_(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca,
                          const double *tau, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = (*m > 1) ? *m : 1;
    dorglq_(m, n, k, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pdorglq(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca,
                         const double *tau, double *work, int *lwork, int *info) {
    pdorglq_(m, n, k, a, ia, ja, desca, tau, work, lwork, info);
}

/* pdormrq/pdormql/pdormlq */
FBR_EXPORT void pdormrq_(const char *side, const char *trans, int *m, int *n, int *k,
                          const double *a, int *ia, int *ja, int *desca, const double *tau,
                          double *c, int *ic, int *jc, int *descc, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca; (void)ic; (void)jc; (void)descc;
    char side_local = *side;
    char trans_local = *trans;
    int lda = (*k > 1) ? *k : 1, ldc = (*m > 1) ? *m : 1;
    dormrq_(&side_local, &trans_local, m, n, k, (double *)a, &lda, (double *)tau, c, &ldc, work, lwork, info);
}
FBR_EXPORT void pdormrq(const char *side, const char *trans, int *m, int *n, int *k,
                         const double *a, int *ia, int *ja, int *desca, const double *tau,
                         double *c, int *ic, int *jc, int *descc, double *work, int *lwork, int *info) {
    pdormrq_(side, trans, m, n, k, a, ia, ja, desca, tau, c, ic, jc, descc, work, lwork, info);
}

FBR_EXPORT void pdormql_(const char *side, const char *trans, int *m, int *n, int *k,
                          const double *a, int *ia, int *ja, int *desca, const double *tau,
                          double *c, int *ic, int *jc, int *descc, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca; (void)ic; (void)jc; (void)descc;
    int lda = (*k > 1) ? *k : 1, ldc = (*m > 1) ? *m : 1;
    dormql_(side, trans, m, n, k, a, &lda, tau, c, &ldc, work, lwork, info);
}
FBR_EXPORT void pdormql(const char *side, const char *trans, int *m, int *n, int *k,
                         const double *a, int *ia, int *ja, int *desca, const double *tau,
                         double *c, int *ic, int *jc, int *descc, double *work, int *lwork, int *info) {
    pdormql_(side, trans, m, n, k, a, ia, ja, desca, tau, c, ic, jc, descc, work, lwork, info);
}

FBR_EXPORT void pdormlq_(const char *side, const char *trans, int *m, int *n, int *k,
                          const double *a, int *ia, int *ja, int *desca, const double *tau,
                          double *c, int *ic, int *jc, int *descc, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca; (void)ic; (void)jc; (void)descc;
    int lda = (*k > 1) ? *k : 1, ldc = (*m > 1) ? *m : 1;
    dormlq_(side, trans, m, n, k, a, &lda, tau, c, &ldc, work, lwork, info);
}
FBR_EXPORT void pdormlq(const char *side, const char *trans, int *m, int *n, int *k,
                         const double *a, int *ia, int *ja, int *desca, const double *tau,
                         double *c, int *ic, int *jc, int *descc, double *work, int *lwork, int *info) {
    pdormlq_(side, trans, m, n, k, a, ia, ja, desca, tau, c, ic, jc, descc, work, lwork, info);
}

/* pcungrq/pcungql/pcunglq */
FBR_EXPORT void pcungrq_(int *m, int *n, int *k, float _Complex *a, int *ia, int *ja, int *desca,
                          const float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = (*m > 1) ? *m : 1;
    cungrq_(m, n, k, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pcungrq(int *m, int *n, int *k, float _Complex *a, int *ia, int *ja, int *desca,
                         const float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    pcungrq_(m, n, k, a, ia, ja, desca, tau, work, lwork, info);
}

FBR_EXPORT void pcungql_(int *m, int *n, int *k, float _Complex *a, int *ia, int *ja, int *desca,
                          const float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = (*m > 1) ? *m : 1;
    cungql_(m, n, k, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pcungql(int *m, int *n, int *k, float _Complex *a, int *ia, int *ja, int *desca,
                         const float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    pcungql_(m, n, k, a, ia, ja, desca, tau, work, lwork, info);
}

FBR_EXPORT void pcunglq_(int *m, int *n, int *k, float _Complex *a, int *ia, int *ja, int *desca,
                          const float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = (*m > 1) ? *m : 1;
    cunglq_(m, n, k, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pcunglq(int *m, int *n, int *k, float _Complex *a, int *ia, int *ja, int *desca,
                         const float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    pcunglq_(m, n, k, a, ia, ja, desca, tau, work, lwork, info);
}

/* pcunmrq/pcunmql/pcunmlq */
FBR_EXPORT void pcunmrq_(const char *side, const char *trans, int *m, int *n, int *k,
                          const float _Complex *a, int *ia, int *ja, int *desca,
                          const float _Complex *tau, float _Complex *c, int *ic, int *jc,
                          int *descc, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca; (void)ic; (void)jc; (void)descc;
    char side_local = *side;
    char trans_local = *trans;
    int lda = (*k > 1) ? *k : 1, ldc = (*m > 1) ? *m : 1;
    cunmrq_(&side_local, &trans_local, m, n, k, (float _Complex *)a, &lda, (float _Complex *)tau, c, &ldc, work, lwork,
            info);
}
FBR_EXPORT void pcunmrq(const char *side, const char *trans, int *m, int *n, int *k,
                         const float _Complex *a, int *ia, int *ja, int *desca,
                         const float _Complex *tau, float _Complex *c, int *ic, int *jc,
                         int *descc, float _Complex *work, int *lwork, int *info) {
    pcunmrq_(side, trans, m, n, k, a, ia, ja, desca, tau, c, ic, jc, descc, work, lwork, info);
}

FBR_EXPORT void pcunmql_(const char *side, const char *trans, int *m, int *n, int *k,
                          const float _Complex *a, int *ia, int *ja, int *desca,
                          const float _Complex *tau, float _Complex *c, int *ic, int *jc,
                          int *descc, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca; (void)ic; (void)jc; (void)descc;
    int lda = (*k > 1) ? *k : 1, ldc = (*m > 1) ? *m : 1;
    cunmql_((char *)side, (char *)trans, m, n, k, a, &lda, tau, c, &ldc, work, lwork, info);
}
FBR_EXPORT void pcunmql(const char *side, const char *trans, int *m, int *n, int *k,
                         const float _Complex *a, int *ia, int *ja, int *desca,
                         const float _Complex *tau, float _Complex *c, int *ic, int *jc,
                         int *descc, float _Complex *work, int *lwork, int *info) {
    pcunmql_(side, trans, m, n, k, a, ia, ja, desca, tau, c, ic, jc, descc, work, lwork, info);
}

FBR_EXPORT void pcunmlq_(const char *side, const char *trans, int *m, int *n, int *k,
                          const float _Complex *a, int *ia, int *ja, int *desca,
                          const float _Complex *tau, float _Complex *c, int *ic, int *jc,
                          int *descc, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca; (void)ic; (void)jc; (void)descc;
    int lda = (*k > 1) ? *k : 1, ldc = (*m > 1) ? *m : 1;
    cunmlq_((char *)side, (char *)trans, m, n, k, a, &lda, tau, c, &ldc, work, lwork, info);
}
FBR_EXPORT void pcunmlq(const char *side, const char *trans, int *m, int *n, int *k,
                         const float _Complex *a, int *ia, int *ja, int *desca,
                         const float _Complex *tau, float _Complex *c, int *ic, int *jc,
                         int *descc, float _Complex *work, int *lwork, int *info) {
    pcunmlq_(side, trans, m, n, k, a, ia, ja, desca, tau, c, ic, jc, descc, work, lwork, info);
}

/* pzungrq/pzungql/pzunglq */
FBR_EXPORT void pzungrq_(int *m, int *n, int *k, double _Complex *a, int *ia, int *ja, int *desca,
                          const double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = (*m > 1) ? *m : 1;
    zungrq_(m, n, k, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pzungrq(int *m, int *n, int *k, double _Complex *a, int *ia, int *ja, int *desca,
                         const double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    pzungrq_(m, n, k, a, ia, ja, desca, tau, work, lwork, info);
}

FBR_EXPORT void pzungql_(int *m, int *n, int *k, double _Complex *a, int *ia, int *ja, int *desca,
                          const double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = (*m > 1) ? *m : 1;
    zungql_(m, n, k, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pzungql(int *m, int *n, int *k, double _Complex *a, int *ia, int *ja, int *desca,
                         const double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    pzungql_(m, n, k, a, ia, ja, desca, tau, work, lwork, info);
}

FBR_EXPORT void pzunglq_(int *m, int *n, int *k, double _Complex *a, int *ia, int *ja, int *desca,
                          const double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = (*m > 1) ? *m : 1;
    zunglq_(m, n, k, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pzunglq(int *m, int *n, int *k, double _Complex *a, int *ia, int *ja, int *desca,
                         const double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    pzunglq_(m, n, k, a, ia, ja, desca, tau, work, lwork, info);
}

/* pzunmrq/pzunmql/pzunmlq */
FBR_EXPORT void pzunmrq_(const char *side, const char *trans, int *m, int *n, int *k,
                          const double _Complex *a, int *ia, int *ja, int *desca,
                          const double _Complex *tau, double _Complex *c, int *ic, int *jc,
                          int *descc, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca; (void)ic; (void)jc; (void)descc;
    char side_local = *side;
    char trans_local = *trans;
    int lda = (*k > 1) ? *k : 1, ldc = (*m > 1) ? *m : 1;
    zunmrq_(&side_local, &trans_local, m, n, k, (double _Complex *)a, &lda, (double _Complex *)tau, c, &ldc, work,
            lwork, info);
}
FBR_EXPORT void pzunmrq(const char *side, const char *trans, int *m, int *n, int *k,
                         const double _Complex *a, int *ia, int *ja, int *desca,
                         const double _Complex *tau, double _Complex *c, int *ic, int *jc,
                         int *descc, double _Complex *work, int *lwork, int *info) {
    pzunmrq_(side, trans, m, n, k, a, ia, ja, desca, tau, c, ic, jc, descc, work, lwork, info);
}

FBR_EXPORT void pzunmql_(const char *side, const char *trans, int *m, int *n, int *k,
                          const double _Complex *a, int *ia, int *ja, int *desca,
                          const double _Complex *tau, double _Complex *c, int *ic, int *jc,
                          int *descc, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca; (void)ic; (void)jc; (void)descc;
    int lda = (*k > 1) ? *k : 1, ldc = (*m > 1) ? *m : 1;
    zunmql_((char *)side, (char *)trans, m, n, k, a, &lda, tau, c, &ldc, work, lwork, info);
}
FBR_EXPORT void pzunmql(const char *side, const char *trans, int *m, int *n, int *k,
                         const double _Complex *a, int *ia, int *ja, int *desca,
                         const double _Complex *tau, double _Complex *c, int *ic, int *jc,
                         int *descc, double _Complex *work, int *lwork, int *info) {
    pzunmql_(side, trans, m, n, k, a, ia, ja, desca, tau, c, ic, jc, descc, work, lwork, info);
}

FBR_EXPORT void pzunmlq_(const char *side, const char *trans, int *m, int *n, int *k,
                          const double _Complex *a, int *ia, int *ja, int *desca,
                          const double _Complex *tau, double _Complex *c, int *ic, int *jc,
                          int *descc, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca; (void)ic; (void)jc; (void)descc;
    int lda = (*k > 1) ? *k : 1, ldc = (*m > 1) ? *m : 1;
    zunmlq_((char *)side, (char *)trans, m, n, k, a, &lda, tau, c, &ldc, work, lwork, info);
}
FBR_EXPORT void pzunmlq(const char *side, const char *trans, int *m, int *n, int *k,
                         const double _Complex *a, int *ia, int *ja, int *desca,
                         const double _Complex *tau, double _Complex *c, int *ic, int *jc,
                         int *descc, double _Complex *work, int *lwork, int *info) {
    pzunmlq_(side, trans, m, n, k, a, ia, ja, desca, tau, c, ic, jc, descc, work, lwork, info);
}

/* ===========================================================================
 * PBLAS Level 1: Missing operations
 * =========================================================================== */

/* psiamax / pdiamax: real absolute maximum index */
FBR_EXPORT void psiamax_(int *n, int *indx, const float *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    float amax = 0.0f;
    *indx = 0;
    int nn = *n, inc = *incx;
    for (int i = 0; i < nn; i++) {
        float v = x[i * inc];
        if (v < 0.0f) v = -v;
        if (v > amax) { amax = v; *indx = i + 1; }
    }
}
FBR_EXPORT void psiamax(int *n, int *indx, const float *x, int *ix, int *jx, int *descx, int *incx) {
    psiamax_(n, indx, x, ix, jx, descx, incx);
}

FBR_EXPORT void pdiamax_(int *n, int *indx, const double *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    double amax = 0.0;
    *indx = 0;
    int nn = *n, inc = *incx;
    for (int i = 0; i < nn; i++) {
        double v = x[i * inc];
        if (v < 0.0) v = -v;
        if (v > amax) { amax = v; *indx = i + 1; }
    }
}
FBR_EXPORT void pdiamax(int *n, int *indx, const double *x, int *ix, int *jx, int *descx, int *incx) {
    pdiamax_(n, indx, x, ix, jx, descx, incx);
}

/* pciamax / pziamax: complex absolute-value maximum index */
FBR_EXPORT void pciamax_(int *n, int *indx, const float _Complex *x, int *ix, int *jx, int *descx,
                          int *incx) {
    (void)ix; (void)jx; (void)descx;
    float amax = 0.0f;
    *indx = 0;
    int nn = *n, inc = *incx;
    for (int i = 0; i < nn; i++) {
        float re = crealf(x[i * inc]);
        float im = cimagf(x[i * inc]);
        float mag = (re < 0.0f ? -re : re) + (im < 0.0f ? -im : im);
        if (mag > amax) { amax = mag; *indx = i + 1; }
    }
}
FBR_EXPORT void pciamax(int *n, int *indx, const float _Complex *x, int *ix, int *jx, int *descx,
                         int *incx) {
    pciamax_(n, indx, x, ix, jx, descx, incx);
}

FBR_EXPORT void pziamax_(int *n, int *indx, const double _Complex *x, int *ix, int *jx, int *descx,
                          int *incx) {
    (void)ix; (void)jx; (void)descx;
    double amax = 0.0;
    *indx = 0;
    int nn = *n, inc = *incx;
    for (int i = 0; i < nn; i++) {
        double re = creal(x[i * inc]);
        double im = cimag(x[i * inc]);
        double mag = (re < 0.0 ? -re : re) + (im < 0.0 ? -im : im);
        if (mag > amax) { amax = mag; *indx = i + 1; }
    }
}
FBR_EXPORT void pziamax(int *n, int *indx, const double _Complex *x, int *ix, int *jx, int *descx,
                         int *incx) {
    pziamax_(n, indx, x, ix, jx, descx, incx);
}

/* psrot / pdrot: apply plane rotation */
FBR_EXPORT void psrot_(int *n, float *x, int *ix, int *jx, int *descx, int *incx,
                        float *y, int *iy, int *jy, int *descy, int *incy, float *c, float *s) {
    (void)ix; (void)jx; (void)descx; (void)iy; (void)jy; (void)descy;
    int nn = *n, xi = *incx, yi = *incy;
    const float cv = *c, sv = *s;
    for (int i = 0; i < nn; i++) {
        float tmp = cv * x[i * xi] + sv * y[i * yi];
        y[i * yi] = -sv * x[i * xi] + cv * y[i * yi];
        x[i * xi] = tmp;
    }
}
FBR_EXPORT void psrot(int *n, float *x, int *ix, int *jx, int *descx, int *incx,
                       float *y, int *iy, int *jy, int *descy, int *incy, float *c, float *s) {
    psrot_(n, x, ix, jx, descx, incx, y, iy, jy, descy, incy, c, s);
}

FBR_EXPORT void pdrot_(int *n, double *x, int *ix, int *jx, int *descx, int *incx,
                        double *y, int *iy, int *jy, int *descy, int *incy, double *c, double *s) {
    (void)ix; (void)jx; (void)descx; (void)iy; (void)jy; (void)descy;
    int nn = *n, xi = *incx, yi = *incy;
    const double cv = *c, sv = *s;
    for (int i = 0; i < nn; i++) {
        double tmp = cv * x[i * xi] + sv * y[i * yi];
        y[i * yi] = -sv * x[i * xi] + cv * y[i * yi];
        x[i * xi] = tmp;
    }
}
FBR_EXPORT void pdrot(int *n, double *x, int *ix, int *jx, int *descx, int *incx,
                       double *y, int *iy, int *jy, int *descy, int *incy, double *c, double *s) {
    pdrot_(n, x, ix, jx, descx, incx, y, iy, jy, descy, incy, c, s);
}
