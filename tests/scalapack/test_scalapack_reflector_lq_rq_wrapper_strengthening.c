/*
 * test_scalapack_reflector_lq_rq_wrapper_strengthening.c - Assertion-heavy
 * coverage for ScaLAPACK reflector and LQ/RQ wrapper families.
 */

#include "../../include/scalapack_reference.h"
#include "../test_common.h"

#include <stdio.h>
#include <string.h>

/* NOLINTBEGIN(readability-identifier-naming, readability-isolate-declaration) */

extern void pslarf_(const char *side, int *m, int *n, const float *v, int *iv, int *jv, int *descv, int *incv,
                    const float *tau, float *c, int *ic, int *jc, int *descc, float *work);
extern void pdlarf_(const char *side, int *m, int *n, const double *v, int *iv, int *jv, int *descv, int *incv,
                    const double *tau, double *c, int *ic, int *jc, int *descc, double *work);
extern void pclarf_(const char *side, int *m, int *n, const float _Complex *v, int *iv, int *jv, int *descv,
                    int *incv, const float _Complex *tau, float _Complex *c, int *ic, int *jc, int *descc,
                    float _Complex *work);
extern void pzlarf_(const char *side, int *m, int *n, const double _Complex *v, int *iv, int *jv, int *descv,
                    int *incv, const double _Complex *tau, double _Complex *c, int *ic, int *jc, int *descc,
                    double _Complex *work);

extern void pslarfb_(const char *side, const char *trans, const char *direct, const char *storev, int *m, int *n,
                     int *k, const float *v, int *iv, int *jv, int *descv, const float *t, int *it, int *jt,
                     int *desct, float *c, int *ic, int *jc, int *descc, float *work, int *ldwork);
extern void pdlarfb_(const char *side, const char *trans, const char *direct, const char *storev, int *m, int *n,
                     int *k, const double *v, int *iv, int *jv, int *descv, const double *t, int *it, int *jt,
                     int *desct, double *c, int *ic, int *jc, int *descc, double *work, int *ldwork);
extern void pclarfb_(const char *side, const char *trans, const char *direct, const char *storev, int *m, int *n,
                     int *k, const float _Complex *v, int *iv, int *jv, int *descv, const float _Complex *t,
                     int *it, int *jt, int *desct, float _Complex *c, int *ic, int *jc, int *descc,
                     float _Complex *work, int *ldwork);
extern void pzlarfb_(const char *side, const char *trans, const char *direct, const char *storev, int *m, int *n,
                     int *k, const double _Complex *v, int *iv, int *jv, int *descv, const double _Complex *t,
                     int *it, int *jt, int *desct, double _Complex *c, int *ic, int *jc, int *descc,
                     double _Complex *work, int *ldwork);

extern void pslarft_(const char *direct, const char *storev, int *n, int *k, const float *v, int *iv, int *jv,
                     int *descv, const float *tau, float *t, int *it, int *jt, int *desct);
extern void pdlarft_(const char *direct, const char *storev, int *n, int *k, const double *v, int *iv, int *jv,
                     int *descv, const double *tau, double *t, int *it, int *jt, int *desct);
extern void pclarft_(const char *direct, const char *storev, int *n, int *k, const float _Complex *v, int *iv,
                     int *jv, int *descv, const float _Complex *tau, float _Complex *t, int *it, int *jt,
                     int *desct);
extern void pzlarft_(const char *direct, const char *storev, int *n, int *k, const double _Complex *v, int *iv,
                     int *jv, int *descv, const double _Complex *tau, double _Complex *t, int *it, int *jt,
                     int *desct);

extern void pslauum_(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *info);
extern void pdlauum_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *info);
extern void pclauum_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info);
extern void pzlauum_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info);

extern void psorglq_(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca, const float *tau,
                     float *work, int *lwork, int *info);
extern void pdorglq_(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca, const double *tau,
                     double *work, int *lwork, int *info);
extern void pcunglq_(int *m, int *n, int *k, float _Complex *a, int *ia, int *ja, int *desca,
                     const float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void pzunglq_(int *m, int *n, int *k, double _Complex *a, int *ia, int *ja, int *desca,
                     const double _Complex *tau, double _Complex *work, int *lwork, int *info);

extern void psorgql_(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca, const float *tau,
                     float *work, int *lwork, int *info);
extern void pdorgql_(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca, const double *tau,
                     double *work, int *lwork, int *info);
extern void pcungql_(int *m, int *n, int *k, float _Complex *a, int *ia, int *ja, int *desca,
                     const float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void pzungql_(int *m, int *n, int *k, double _Complex *a, int *ia, int *ja, int *desca,
                     const double _Complex *tau, double _Complex *work, int *lwork, int *info);

extern void psorgrq_(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca, const float *tau,
                     float *work, int *lwork, int *info);
extern void pdorgrq_(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca, const double *tau,
                     double *work, int *lwork, int *info);
extern void pcungrq_(int *m, int *n, int *k, float _Complex *a, int *ia, int *ja, int *desca,
                     const float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void pzungrq_(int *m, int *n, int *k, double _Complex *a, int *ia, int *ja, int *desca,
                     const double _Complex *tau, double _Complex *work, int *lwork, int *info);

extern void psormlq_(const char *side, const char *trans, int *m, int *n, int *k, const float *a, int *ia, int *ja,
                     int *desca, const float *tau, float *c, int *ic, int *jc, int *descc, float *work,
                     int *lwork, int *info);
extern void pdormlq_(const char *side, const char *trans, int *m, int *n, int *k, const double *a, int *ia,
                     int *ja, int *desca, const double *tau, double *c, int *ic, int *jc, int *descc,
                     double *work, int *lwork, int *info);
extern void pcunmlq_(const char *side, const char *trans, int *m, int *n, int *k, const float _Complex *a,
                     int *ia, int *ja, int *desca, const float _Complex *tau, float _Complex *c, int *ic, int *jc,
                     int *descc, float _Complex *work, int *lwork, int *info);
extern void pzunmlq_(const char *side, const char *trans, int *m, int *n, int *k, const double _Complex *a,
                     int *ia, int *ja, int *desca, const double _Complex *tau, double _Complex *c, int *ic,
                     int *jc, int *descc, double _Complex *work, int *lwork, int *info);

extern void psormql_(const char *side, const char *trans, int *m, int *n, int *k, const float *a, int *ia, int *ja,
                     int *desca, const float *tau, float *c, int *ic, int *jc, int *descc, float *work,
                     int *lwork, int *info);
extern void pdormql_(const char *side, const char *trans, int *m, int *n, int *k, const double *a, int *ia,
                     int *ja, int *desca, const double *tau, double *c, int *ic, int *jc, int *descc,
                     double *work, int *lwork, int *info);
extern void pcunmql_(const char *side, const char *trans, int *m, int *n, int *k, const float _Complex *a,
                     int *ia, int *ja, int *desca, const float _Complex *tau, float _Complex *c, int *ic, int *jc,
                     int *descc, float _Complex *work, int *lwork, int *info);
extern void pzunmql_(const char *side, const char *trans, int *m, int *n, int *k, const double _Complex *a,
                     int *ia, int *ja, int *desca, const double _Complex *tau, double _Complex *c, int *ic,
                     int *jc, int *descc, double _Complex *work, int *lwork, int *info);

extern void psormrq_(const char *side, const char *trans, int *m, int *n, int *k, const float *a, int *ia, int *ja,
                     int *desca, const float *tau, float *c, int *ic, int *jc, int *descc, float *work,
                     int *lwork, int *info);
extern void pdormrq_(const char *side, const char *trans, int *m, int *n, int *k, const double *a, int *ia,
                     int *ja, int *desca, const double *tau, double *c, int *ic, int *jc, int *descc,
                     double *work, int *lwork, int *info);
extern void pcunmrq_(const char *side, const char *trans, int *m, int *n, int *k, const float _Complex *a,
                     int *ia, int *ja, int *desca, const float _Complex *tau, float _Complex *c, int *ic, int *jc,
                     int *descc, float _Complex *work, int *lwork, int *info);
extern void pzunmrq_(const char *side, const char *trans, int *m, int *n, int *k, const double _Complex *a,
                     int *ia, int *ja, int *desca, const double _Complex *tau, double _Complex *c, int *ic,
                     int *jc, int *descc, double _Complex *work, int *lwork, int *info);

extern void slarf_(const char *side, const int *m, const int *n, const float *v, const int *incv, const float *tau,
                   float *c, const int *ldc, float *work);
extern void dlarf_(const char *side, const int *m, const int *n, const double *v, const int *incv,
                   const double *tau, double *c, const int *ldc, double *work);
extern void clarf_(char *side, char *trans, int *m, int *n, float _Complex *v, int *incv, float _Complex *tau,
                   float _Complex *c, int *ldc);
extern void zlarf_(char *side, char *trans, int *m, int *n, double _Complex *v, int *incv, double _Complex *tau,
                   double _Complex *c, int *ldc);

extern void slarfb_(const char *side, const char *trans, const char *direct, const char *storev, const int *m,
                    const int *n, const int *k, const float *v, const int *ldv, const float *t, const int *ldt,
                    float *c, const int *ldc, float *work, const int *ldwork);
extern void dlarfb_(const char *side, const char *trans, const char *direct, const char *storev, const int *m,
                    const int *n, const int *k, const double *v, const int *ldv, const double *t, const int *ldt,
                    double *c, const int *ldc, double *work, const int *ldwork);
extern void clarfb_(const char *side, const char *trans, const char *direct, const char *storev, const int *m,
                    const int *n, const int *k, const float _Complex *v, const int *ldv, const float _Complex *t,
                    const int *ldt, float _Complex *c, const int *ldc, float _Complex *work, const int *ldwork);
extern void zlarfb_(const char *side, const char *trans, const char *direct, const char *storev, const int *m,
                    const int *n, const int *k, const double _Complex *v, const int *ldv, const double _Complex *t,
                    const int *ldt, double _Complex *c, const int *ldc, double _Complex *work, const int *ldwork);

extern void slarft_(char *direct, char *storev, int *n, int *k, float *v, int *ldv, float *tau, float *t,
                    int *ldt, int *info);
extern void dlarft_(char *direct, char *storev, int *n, int *k, double *v, int *ldv, double *tau, double *t,
                    int *ldt, int *info);
extern void clarft_(const char *direct, const char *storev, const int *n, const int *k, const float _Complex *v,
                    const int *ldv, const float _Complex *tau, float _Complex *t, const int *ldt);
extern void zlarft_(const char *direct, const char *storev, const int *n, const int *k, const double _Complex *v,
                    const int *ldv, const double _Complex *tau, double _Complex *t, const int *ldt);

extern void slauum_(char *uplo, int *n, float *a, int *lda, int *info);
extern void dlauum_(char *uplo, int *n, double *a, int *lda, int *info);
extern void clauum_(char *uplo, int *n, float _Complex *a, int *lda, int *info);
extern void zlauum_(char *uplo, int *n, double _Complex *a, int *lda, int *info);

extern void sorglq_(const int *m, const int *n, const int *k, float *a, const int *lda, const float *tau,
                    float *work, const int *lwork, int *info);
extern void dorglq_(const int *m, const int *n, const int *k, double *a, const int *lda, const double *tau,
                    double *work, const int *lwork, int *info);
extern void cunglq_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau,
                    float _Complex *work, int *lwork, int *info);
extern void zunglq_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau,
                    double _Complex *work, int *lwork, int *info);

extern void sorgql_(const int *m, const int *n, const int *k, float *a, const int *lda, const float *tau,
                    float *work, const int *lwork, int *info);
extern void dorgql_(const int *m, const int *n, const int *k, double *a, const int *lda, const double *tau,
                    double *work, const int *lwork, int *info);
extern void cungql_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau,
                    float _Complex *work, int *lwork, int *info);
extern void zungql_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau,
                    double _Complex *work, int *lwork, int *info);

extern void sorgrq_(int *m, int *n, int *k, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
extern void dorgrq_(int *m, int *n, int *k, double *a, int *lda, double *tau, double *work, int *lwork,
                    int *info);
extern void cungrq_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau,
                    float _Complex *work, int *lwork, int *info);
extern void zungrq_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau,
                    double _Complex *work, int *lwork, int *info);

extern void sormlq_(const char *side, const char *trans, const int *m, const int *n, const int *k, const float *a,
                    const int *lda, const float *tau, float *c, const int *ldc, float *work, const int *lwork,
                    int *info);
extern void dormlq_(const char *side, const char *trans, const int *m, const int *n, const int *k,
                    const double *a, const int *lda, const double *tau, double *c, const int *ldc, double *work,
                    const int *lwork, int *info);
extern void cunmlq_(char *side, char *trans, int *m, int *n, int *k, const float _Complex *a, int *lda,
                    const float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork,
                    int *info);
extern void zunmlq_(char *side, char *trans, int *m, int *n, int *k, const double _Complex *a, int *lda,
                    const double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork,
                    int *info);

extern void sormql_(const char *side, const char *trans, const int *m, const int *n, const int *k, const float *a,
                    const int *lda, const float *tau, float *c, const int *ldc, float *work, const int *lwork,
                    int *info);
extern void dormql_(const char *side, const char *trans, const int *m, const int *n, const int *k,
                    const double *a, const int *lda, const double *tau, double *c, const int *ldc, double *work,
                    const int *lwork, int *info);
extern void cunmql_(char *side, char *trans, int *m, int *n, int *k, const float _Complex *a, int *lda,
                    const float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork,
                    int *info);
extern void zunmql_(char *side, char *trans, int *m, int *n, int *k, const double _Complex *a, int *lda,
                    const double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork,
                    int *info);

extern void sormrq_(char *side, char *trans, int *m, int *n, int *k, float *a, int *lda, float *tau, float *c,
                    int *ldc, float *work, int *lwork, int *info);
extern void dormrq_(char *side, char *trans, int *m, int *n, int *k, double *a, int *lda, double *tau,
                    double *c, int *ldc, double *work, int *lwork, int *info);
extern void cunmrq_(char *side, char *trans, int *m, int *n, int *k, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
extern void zunmrq_(char *side, char *trans, int *m, int *n, int *k, double _Complex *a, int *lda,
                    double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork,
                    int *info);

static float _Complex c32(float real_part, float imag_part) {
    return csetf(real_part, imag_part);
}

static double _Complex c64(double real_part, double imag_part) {
    return cset(real_part, imag_part);
}

static void fill_desc(int desc[9], int base_value) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = base_value + index;
    }
}

static void assert_c32_eq(float _Complex actual, float real_part, float imag_part, float tol, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), real_part, tol, label);
    ASSERT_EQ_FLT(cimagf(actual), imag_part, tol, label);
}

static void assert_c64_eq(double _Complex actual, double real_part, double imag_part, double tol, const char *label) {
    ASSERT_EQ_DBL(creal(actual), real_part, tol, label);
    ASSERT_EQ_DBL(cimag(actual), imag_part, tol, label);
}

static void assert_f32_array_eq(const float *actual, const float *expected, int count, float tol, const char *label) {
    char item_label[96];

    for (int index = 0; index < count; ++index) {
        snprintf(item_label, sizeof(item_label), "%s[%d]", label, index);
        ASSERT_EQ_FLT(actual[index], expected[index], tol, item_label);
    }
}

static void assert_f64_array_eq(const double *actual, const double *expected, int count, double tol,
                                const char *label) {
    char item_label[96];

    for (int index = 0; index < count; ++index) {
        snprintf(item_label, sizeof(item_label), "%s[%d]", label, index);
        ASSERT_EQ_DBL(actual[index], expected[index], tol, item_label);
    }
}

static void assert_c32_array_eq(const float _Complex *actual, const float _Complex *expected, int count, float tol,
                                const char *label) {
    char item_label[96];

    for (int index = 0; index < count; ++index) {
        snprintf(item_label, sizeof(item_label), "%s[%d]", label, index);
        assert_c32_eq(actual[index], crealf(expected[index]), cimagf(expected[index]), tol, item_label);
    }
}

static void assert_c64_array_eq(const double _Complex *actual, const double _Complex *expected, int count,
                                double tol, const char *label) {
    char item_label[96];

    for (int index = 0; index < count; ++index) {
        snprintf(item_label, sizeof(item_label), "%s[%d]", label, index);
        assert_c64_eq(actual[index], creal(expected[index]), cimag(expected[index]), tol, item_label);
    }
}

static void test_plarf_family(void) {
    TEST_CASE("p?larf matches the underlying Householder reflector routines");

    {
        char side = 'L';
        int m = 2;
        int n = 2;
        int incv = 1;
        int ldc = 2;
        int iv = 7;
        int jv = 9;
        int ic = 11;
        int jc = 13;
        int descv[9];
        int descc[9];
        float v[2] = {1.0F, 0.0F};
        float tau = 1.0F;
        float direct_c[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float wrapper_c[4];
        float direct_work[2] = {0.0F, 0.0F};
        float wrapper_work[2] = {0.0F, 0.0F};

        fill_desc(descv, 100);
        fill_desc(descc, 200);
        memcpy(wrapper_c, direct_c, sizeof(direct_c));

        slarf_(&side, &m, &n, v, &incv, &tau, direct_c, &ldc, direct_work);
        pslarf_(&side, &m, &n, v, &iv, &jv, descv, &incv, &tau, wrapper_c, &ic, &jc, descc, wrapper_work);

        assert_f32_array_eq(wrapper_c, direct_c, 4, 1.0e-6F, "pslarf matrix");
    }

    {
        char side = 'R';
        int m = 2;
        int n = 2;
        int incv = 1;
        int ldc = 2;
        int iv = 5;
        int jv = 7;
        int ic = 9;
        int jc = 11;
        int descv[9];
        int descc[9];
        double v[2] = {1.0, 0.0};
        double tau = 1.0;
        double direct_c[4] = {1.0, 2.0, 3.0, 4.0};
        double wrapper_c[4];
        double direct_work[2] = {0.0, 0.0};
        double wrapper_work[2] = {0.0, 0.0};

        fill_desc(descv, 300);
        fill_desc(descc, 400);
        memcpy(wrapper_c, direct_c, sizeof(direct_c));

        dlarf_(&side, &m, &n, v, &incv, &tau, direct_c, &ldc, direct_work);
        pdlarf_(&side, &m, &n, v, &iv, &jv, descv, &incv, &tau, wrapper_c, &ic, &jc, descc, wrapper_work);

        assert_f64_array_eq(wrapper_c, direct_c, 4, 1.0e-12, "pdlarf matrix");
    }

    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int incv = 1;
        int ldc = 2;
        int iv = 3;
        int jv = 5;
        int ic = 7;
        int jc = 9;
        int descv[9];
        int descc[9];
        float _Complex v[2] = {c32(1.0F, 0.0F), c32(0.0F, 0.0F)};
        float _Complex tau = c32(1.0F, 0.0F);
        float _Complex direct_c[4] = {c32(1.0F, 0.0F), c32(2.0F, 1.0F), c32(3.0F, -1.0F), c32(4.0F, 0.5F)};
        float _Complex wrapper_c[4];
        float _Complex wrapper_work[2] = {0};

        fill_desc(descv, 500);
        fill_desc(descc, 600);
        memcpy(wrapper_c, direct_c, sizeof(direct_c));

        clarf_(&side, &trans, &m, &n, v, &incv, &tau, direct_c, &ldc);
        pclarf_(&side, &m, &n, v, &iv, &jv, descv, &incv, &tau, wrapper_c, &ic, &jc, descc, wrapper_work);

        assert_c32_array_eq(wrapper_c, direct_c, 4, 1.0e-6F, "pclarf matrix");
    }

    {
        char side = 'R';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int incv = 1;
        int ldc = 2;
        int iv = 2;
        int jv = 4;
        int ic = 6;
        int jc = 8;
        int descv[9];
        int descc[9];
        double _Complex v[2] = {c64(1.0, 0.0), c64(0.0, 0.0)};
        double _Complex tau = c64(1.0, 0.0);
        double _Complex direct_c[4] = {c64(1.0, 0.0), c64(2.0, -1.0), c64(3.0, 1.0), c64(4.0, 0.5)};
        double _Complex wrapper_c[4];
        double _Complex wrapper_work[2] = {0};

        fill_desc(descv, 700);
        fill_desc(descc, 800);
        memcpy(wrapper_c, direct_c, sizeof(direct_c));

        zlarf_(&side, &trans, &m, &n, v, &incv, &tau, direct_c, &ldc);
        pzlarf_(&side, &m, &n, v, &iv, &jv, descv, &incv, &tau, wrapper_c, &ic, &jc, descc, wrapper_work);

        assert_c64_array_eq(wrapper_c, direct_c, 4, 1.0e-12, "pzlarf matrix");
    }
}

static void test_plarfb_family(void) {
    TEST_CASE("p?larfb matches the underlying block Householder routines");

    {
        char side = 'L';
        char trans = 'N';
        char direct = 'F';
        char storev = 'C';
        int m = 2;
        int n = 2;
        int k = 2;
        int ldv = 2;
        int ldt = 2;
        int ldc = 2;
        int ldwork = 2;
        int iv = 3;
        int jv = 5;
        int it = 7;
        int jt = 9;
        int ic = 11;
        int jc = 13;
        int descv[9];
        int desct[9];
        int descc[9];
        float v[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        float t[4] = {1.0F, 0.0F, 0.0F, 0.5F};
        float direct_c[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float wrapper_c[4];
        float direct_work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float wrapper_work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        fill_desc(descv, 900);
        fill_desc(desct, 1000);
        fill_desc(descc, 1100);
        memcpy(wrapper_c, direct_c, sizeof(direct_c));

        slarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, direct_c, &ldc, direct_work,
                &ldwork);
        pslarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &iv, &jv, descv, t, &it, &jt, desct, wrapper_c,
                 &ic, &jc, descc, wrapper_work, &ldwork);

        assert_f32_array_eq(wrapper_c, direct_c, 4, 1.0e-6F, "pslarfb matrix");
    }

    {
        char side = 'R';
        char trans = 'N';
        char direct = 'F';
        char storev = 'C';
        int m = 2;
        int n = 2;
        int k = 2;
        int ldv = 2;
        int ldt = 2;
        int ldc = 2;
        int ldwork = 2;
        int iv = 13;
        int jv = 15;
        int it = 17;
        int jt = 19;
        int ic = 21;
        int jc = 23;
        int descv[9];
        int desct[9];
        int descc[9];
        double v[4] = {1.0, 0.0, 0.0, 1.0};
        double t[4] = {1.0, 0.0, 0.0, 0.5};
        double direct_c[4] = {1.0, 2.0, 3.0, 4.0};
        double wrapper_c[4];
        double direct_work[4] = {0.0, 0.0, 0.0, 0.0};
        double wrapper_work[4] = {0.0, 0.0, 0.0, 0.0};

        fill_desc(descv, 1200);
        fill_desc(desct, 1300);
        fill_desc(descc, 1400);
        memcpy(wrapper_c, direct_c, sizeof(direct_c));

        dlarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, direct_c, &ldc, direct_work,
                &ldwork);
        pdlarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &iv, &jv, descv, t, &it, &jt, desct, wrapper_c,
                 &ic, &jc, descc, wrapper_work, &ldwork);

        assert_f64_array_eq(wrapper_c, direct_c, 4, 1.0e-12, "pdlarfb matrix");
    }

    {
        char side = 'L';
        char trans = 'N';
        char direct = 'F';
        char storev = 'C';
        int m = 2;
        int n = 2;
        int k = 2;
        int ldv = 2;
        int ldt = 2;
        int ldc = 2;
        int ldwork = 2;
        int iv = 25;
        int jv = 27;
        int it = 29;
        int jt = 31;
        int ic = 33;
        int jc = 35;
        int descv[9];
        int desct[9];
        int descc[9];
        float _Complex v[4] = {c32(1.0F, 0.0F), c32(0.0F, 0.0F), c32(0.0F, 0.0F), c32(1.0F, 0.0F)};
        float _Complex t[4] = {c32(1.0F, 0.0F), c32(0.0F, 0.0F), c32(0.0F, 0.0F), c32(0.5F, 0.0F)};
        float _Complex direct_c[4] = {c32(1.0F, 0.0F), c32(2.0F, 1.0F), c32(3.0F, -1.0F), c32(4.0F, 0.5F)};
        float _Complex wrapper_c[4];
        float _Complex direct_work[4] = {0};
        float _Complex wrapper_work[4] = {0};

        fill_desc(descv, 1500);
        fill_desc(desct, 1600);
        fill_desc(descc, 1700);
        memcpy(wrapper_c, direct_c, sizeof(direct_c));

        clarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, direct_c, &ldc, direct_work,
                &ldwork);
        pclarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &iv, &jv, descv, t, &it, &jt, desct, wrapper_c,
                 &ic, &jc, descc, wrapper_work, &ldwork);

        assert_c32_array_eq(wrapper_c, direct_c, 4, 1.0e-6F, "pclarfb matrix");
    }

    {
        char side = 'R';
        char trans = 'N';
        char direct = 'F';
        char storev = 'C';
        int m = 2;
        int n = 2;
        int k = 2;
        int ldv = 2;
        int ldt = 2;
        int ldc = 2;
        int ldwork = 2;
        int iv = 37;
        int jv = 39;
        int it = 41;
        int jt = 43;
        int ic = 45;
        int jc = 47;
        int descv[9];
        int desct[9];
        int descc[9];
        double _Complex v[4] = {c64(1.0, 0.0), c64(0.0, 0.0), c64(0.0, 0.0), c64(1.0, 0.0)};
        double _Complex t[4] = {c64(1.0, 0.0), c64(0.0, 0.0), c64(0.0, 0.0), c64(0.5, 0.0)};
        double _Complex direct_c[4] = {c64(1.0, 0.0), c64(2.0, 1.0), c64(3.0, -1.0), c64(4.0, 0.5)};
        double _Complex wrapper_c[4];
        double _Complex direct_work[4] = {0};
        double _Complex wrapper_work[4] = {0};

        fill_desc(descv, 1800);
        fill_desc(desct, 1900);
        fill_desc(descc, 2000);
        memcpy(wrapper_c, direct_c, sizeof(direct_c));

        zlarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, direct_c, &ldc, direct_work,
                &ldwork);
        pzlarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &iv, &jv, descv, t, &it, &jt, desct, wrapper_c,
                 &ic, &jc, descc, wrapper_work, &ldwork);

        assert_c64_array_eq(wrapper_c, direct_c, 4, 1.0e-12, "pzlarfb matrix");
    }
}

static void test_plarft_family(void) {
    TEST_CASE("p?larft matches the underlying triangular reflector builders");

    {
        char direct = 'F';
        char storev = 'C';
        int n = 3;
        int k = 2;
        int ldv = 3;
        int ldt = 2;
        int iv = 5;
        int jv = 7;
        int it = 9;
        int jt = 11;
        int descv[9];
        int desct[9];
        float v[6] = {1.0F, 1.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float tau[2] = {2.0F, 3.0F};
        float direct_t[4] = {-1.0F, -1.0F, -1.0F, -1.0F};
        float wrapper_t[4] = {-1.0F, -1.0F, -1.0F, -1.0F};
        int info = -1;

        fill_desc(descv, 2100);
        fill_desc(desct, 2200);

        slarft_(&direct, &storev, &n, &k, v, &ldv, tau, direct_t, &ldt, &info);
        pslarft_(&direct, &storev, &n, &k, v, &iv, &jv, descv, tau, wrapper_t, &it, &jt, desct);

        ASSERT_EQ_INT(info, 0, "slarft info");
        assert_f32_array_eq(wrapper_t, direct_t, 4, 1.0e-6F, "pslarft T");
    }

    {
        char direct = 'B';
        char storev = 'R';
        int n = 3;
        int k = 1;
        int ldv = 1;
        int ldt = 1;
        int iv = 13;
        int jv = 15;
        int it = 17;
        int jt = 19;
        int descv[9];
        int desct[9];
        double v[3] = {1.0, -2.0, 3.0};
        double tau[1] = {0.75};
        double direct_t[1] = {0.0};
        double wrapper_t[1] = {0.0};
        int info = -1;

        fill_desc(descv, 2300);
        fill_desc(desct, 2400);

        dlarft_(&direct, &storev, &n, &k, v, &ldv, tau, direct_t, &ldt, &info);
        pdlarft_(&direct, &storev, &n, &k, v, &iv, &jv, descv, tau, wrapper_t, &it, &jt, desct);

        ASSERT_EQ_INT(info, 0, "dlarft info");
        assert_f64_array_eq(wrapper_t, direct_t, 1, 1.0e-12, "pdlarft T");
    }

    {
        char direct = 'F';
        char storev = 'C';
        int n = 3;
        int k = 2;
        int ldv = 3;
        int ldt = 2;
        int iv = 21;
        int jv = 23;
        int it = 25;
        int jt = 27;
        int descv[9];
        int desct[9];
        float _Complex v[6] = {c32(1.0F, 0.0F), c32(0.0F, 0.0F), c32(0.0F, 0.0F),
                               c32(0.0F, 0.0F), c32(1.0F, 0.0F), c32(0.0F, 0.0F)};
        float _Complex tau[2] = {c32(2.0F, 0.0F), c32(3.0F, 0.0F)};
        float _Complex direct_t[4] = {c32(-1.0F, 0.0F), c32(-1.0F, 0.0F), c32(-1.0F, 0.0F), c32(-1.0F, 0.0F)};
        float _Complex wrapper_t[4] = {c32(-1.0F, 0.0F), c32(-1.0F, 0.0F), c32(-1.0F, 0.0F), c32(-1.0F, 0.0F)};

        fill_desc(descv, 2500);
        fill_desc(desct, 2600);

        clarft_(&direct, &storev, &n, &k, v, &ldv, tau, direct_t, &ldt);
        pclarft_(&direct, &storev, &n, &k, v, &iv, &jv, descv, tau, wrapper_t, &it, &jt, desct);

        assert_c32_array_eq(wrapper_t, direct_t, 4, 1.0e-6F, "pclarft T");
    }

    {
        char direct = 'F';
        char storev = 'C';
        int n = 3;
        int k = 2;
        int ldv = 3;
        int ldt = 2;
        int iv = 29;
        int jv = 31;
        int it = 33;
        int jt = 35;
        int descv[9];
        int desct[9];
        double _Complex v[6] = {c64(1.0, 0.0), c64(0.0, 0.0), c64(0.0, 0.0), c64(0.0, 0.0), c64(1.0, 0.0),
                                c64(0.0, 0.0)};
        double _Complex tau[2] = {c64(2.0, 0.0), c64(3.0, 0.0)};
        double _Complex direct_t[4] = {c64(-1.0, 0.0), c64(-1.0, 0.0), c64(-1.0, 0.0), c64(-1.0, 0.0)};
        double _Complex wrapper_t[4] = {c64(-1.0, 0.0), c64(-1.0, 0.0), c64(-1.0, 0.0), c64(-1.0, 0.0)};

        fill_desc(descv, 2700);
        fill_desc(desct, 2800);

        zlarft_(&direct, &storev, &n, &k, v, &ldv, tau, direct_t, &ldt);
        pzlarft_(&direct, &storev, &n, &k, v, &iv, &jv, descv, tau, wrapper_t, &it, &jt, desct);

        assert_c64_array_eq(wrapper_t, direct_t, 4, 1.0e-12, "pzlarft T");
    }
}

static void test_plauum_family(void) {
    TEST_CASE("p?lauum matches the underlying triangular matrix products");

    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int ia = 5;
        int ja = 7;
        int desca[9];
        float direct_a[4] = {1.0F, 0.0F, 2.0F, 3.0F};
        float wrapper_a[4];
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 2900);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        slauum_(&uplo, &n, direct_a, &lda, &direct_info);
        pslauum_(&uplo, &n, wrapper_a, &ia, &ja, desca, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "pslauum info");
        assert_f32_array_eq(wrapper_a, direct_a, 4, 1.0e-6F, "pslauum matrix");
    }

    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int ia = 9;
        int ja = 11;
        int desca[9];
        double direct_a[4] = {1.0, 2.0, 0.0, 3.0};
        double wrapper_a[4];
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 3000);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        dlauum_(&uplo, &n, direct_a, &lda, &direct_info);
        pdlauum_(&uplo, &n, wrapper_a, &ia, &ja, desca, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "pdlauum info");
        assert_f64_array_eq(wrapper_a, direct_a, 4, 1.0e-12, "pdlauum matrix");
    }

    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int ia = 13;
        int ja = 15;
        int desca[9];
        float _Complex direct_a[4] = {c32(1.0F, 0.0F), c32(0.0F, 0.0F), c32(2.0F, 1.0F), c32(3.0F, 0.0F)};
        float _Complex wrapper_a[4];
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 3100);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        clauum_(&uplo, &n, direct_a, &lda, &direct_info);
        pclauum_(&uplo, &n, wrapper_a, &ia, &ja, desca, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "pclauum info");
        assert_c32_array_eq(wrapper_a, direct_a, 4, 1.0e-6F, "pclauum matrix");
    }

    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int ia = 17;
        int ja = 19;
        int desca[9];
        double _Complex direct_a[4] = {c64(1.0, 0.0), c64(2.0, -1.0), c64(0.0, 0.0), c64(3.0, 0.0)};
        double _Complex wrapper_a[4];
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 3200);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        zlauum_(&uplo, &n, direct_a, &lda, &direct_info);
        pzlauum_(&uplo, &n, wrapper_a, &ia, &ja, desca, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "pzlauum info");
        assert_c64_array_eq(wrapper_a, direct_a, 4, 1.0e-12, "pzlauum matrix");
    }
}

static void test_porglq_family(void) {
    TEST_CASE("p?orglq and p?unglq match the underlying generators");

    {
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int lwork = 2;
        int ia = 5;
        int ja = 7;
        int desca[9];
        float direct_a[2] = {9.0F, 0.0F};
        float wrapper_a[2];
        float tau[1] = {2.0F};
        float direct_work[2] = {0.0F, 0.0F};
        float wrapper_work[2] = {0.0F, 0.0F};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 3300);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        sorglq_(&m, &n, &k, direct_a, &lda, tau, direct_work, &lwork, &direct_info);
        psorglq_(&m, &n, &k, wrapper_a, &ia, &ja, desca, tau, wrapper_work, &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "psorglq info");
        assert_f32_array_eq(wrapper_a, direct_a, 2, 1.0e-6F, "psorglq matrix");
    }

    {
        int m = 2;
        int n = 2;
        int k = 0;
        int lda = 2;
        int lwork = 2;
        int ia = 9;
        int ja = 11;
        int desca[9];
        double direct_a[4] = {5.0, 6.0, 7.0, 8.0};
        double wrapper_a[4];
        double tau[1] = {0.0};
        double direct_work[2] = {0.0, 0.0};
        double wrapper_work[2] = {0.0, 0.0};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 3400);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        dorglq_(&m, &n, &k, direct_a, &lda, tau, direct_work, &lwork, &direct_info);
        pdorglq_(&m, &n, &k, wrapper_a, &ia, &ja, desca, tau, wrapper_work, &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "pdorglq info");
        assert_f64_array_eq(wrapper_a, direct_a, 4, 1.0e-12, "pdorglq matrix");
    }

    {
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int lwork = 2;
        int ia = 13;
        int ja = 15;
        int desca[9];
        float _Complex direct_a[2] = {c32(9.0F, 0.0F), c32(0.0F, 0.0F)};
        float _Complex wrapper_a[2];
        float _Complex tau[1] = {c32(2.0F, 0.0F)};
        float _Complex direct_work[2] = {0};
        float _Complex wrapper_work[2] = {0};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 3500);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        cunglq_(&m, &n, &k, direct_a, &lda, tau, direct_work, &lwork, &direct_info);
        pcunglq_(&m, &n, &k, wrapper_a, &ia, &ja, desca, tau, wrapper_work, &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "pcunglq info");
        assert_c32_array_eq(wrapper_a, direct_a, 2, 1.0e-6F, "pcunglq matrix");
    }

    {
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int lwork = 2;
        int ia = 17;
        int ja = 19;
        int desca[9];
        double _Complex direct_a[2] = {c64(9.0, 0.0), c64(0.0, 0.0)};
        double _Complex wrapper_a[2];
        double _Complex tau[1] = {c64(2.0, 0.0)};
        double _Complex direct_work[2] = {0};
        double _Complex wrapper_work[2] = {0};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 3600);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        zunglq_(&m, &n, &k, direct_a, &lda, tau, direct_work, &lwork, &direct_info);
        pzunglq_(&m, &n, &k, wrapper_a, &ia, &ja, desca, tau, wrapper_work, &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "pzunglq info");
        assert_c64_array_eq(wrapper_a, direct_a, 2, 1.0e-12, "pzunglq matrix");
    }
}

static void test_porgql_family(void) {
    TEST_CASE("p?orgql and p?ungql match the underlying generators");

    {
        int m = 2;
        int n = 1;
        int k = 1;
        int lda = 2;
        int lwork = 1;
        int ia = 5;
        int ja = 7;
        int desca[9];
        float direct_a[2] = {0.0F, 9.0F};
        float wrapper_a[2];
        float tau[1] = {2.0F};
        float direct_work[1] = {0.0F};
        float wrapper_work[1] = {0.0F};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 3700);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        sorgql_(&m, &n, &k, direct_a, &lda, tau, direct_work, &lwork, &direct_info);
        psorgql_(&m, &n, &k, wrapper_a, &ia, &ja, desca, tau, wrapper_work, &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "psorgql info");
        assert_f32_array_eq(wrapper_a, direct_a, 2, 1.0e-6F, "psorgql matrix");
    }

    {
        int m = 2;
        int n = 1;
        int k = 1;
        int lda = 2;
        int lwork = 1;
        int ia = 9;
        int ja = 11;
        int desca[9];
        double direct_a[2] = {0.0, 9.0};
        double wrapper_a[2];
        double tau[1] = {2.0};
        double direct_work[1] = {0.0};
        double wrapper_work[1] = {0.0};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 3800);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        dorgql_(&m, &n, &k, direct_a, &lda, tau, direct_work, &lwork, &direct_info);
        pdorgql_(&m, &n, &k, wrapper_a, &ia, &ja, desca, tau, wrapper_work, &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "pdorgql info");
        assert_f64_array_eq(wrapper_a, direct_a, 2, 1.0e-12, "pdorgql matrix");
    }

    {
        int m = 2;
        int n = 1;
        int k = 1;
        int lda = 2;
        int lwork = 1;
        int ia = 13;
        int ja = 15;
        int desca[9];
        float _Complex direct_a[2] = {c32(0.0F, 0.0F), c32(9.0F, 0.0F)};
        float _Complex wrapper_a[2];
        float _Complex tau[1] = {c32(2.0F, 0.0F)};
        float _Complex direct_work[1] = {0};
        float _Complex wrapper_work[1] = {0};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 3900);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        cungql_(&m, &n, &k, direct_a, &lda, tau, direct_work, &lwork, &direct_info);
        pcungql_(&m, &n, &k, wrapper_a, &ia, &ja, desca, tau, wrapper_work, &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "pcungql info");
        assert_c32_array_eq(wrapper_a, direct_a, 2, 1.0e-6F, "pcungql matrix");
    }

    {
        int m = 2;
        int n = 1;
        int k = 1;
        int lda = 2;
        int lwork = 1;
        int ia = 17;
        int ja = 19;
        int desca[9];
        double _Complex direct_a[2] = {c64(0.0, 0.0), c64(9.0, 0.0)};
        double _Complex wrapper_a[2];
        double _Complex tau[1] = {c64(2.0, 0.0)};
        double _Complex direct_work[1] = {0};
        double _Complex wrapper_work[1] = {0};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 4000);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        zungql_(&m, &n, &k, direct_a, &lda, tau, direct_work, &lwork, &direct_info);
        pzungql_(&m, &n, &k, wrapper_a, &ia, &ja, desca, tau, wrapper_work, &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "pzungql info");
        assert_c64_array_eq(wrapper_a, direct_a, 2, 1.0e-12, "pzungql matrix");
    }
}

static void test_porgrq_family(void) {
    TEST_CASE("p?orgrq and p?ungrq match the underlying generators");

    {
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int lwork = 2;
        int ia = 5;
        int ja = 7;
        int desca[9];
        float direct_a[2] = {9.0F, 0.0F};
        float wrapper_a[2];
        float tau[1] = {2.0F};
        float direct_work[2] = {0.0F, 0.0F};
        float wrapper_work[2] = {0.0F, 0.0F};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 4100);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        sorgrq_(&m, &n, &k, direct_a, &lda, tau, direct_work, &lwork, &direct_info);
        psorgrq_(&m, &n, &k, wrapper_a, &ia, &ja, desca, tau, wrapper_work, &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "psorgrq info");
        assert_f32_array_eq(wrapper_a, direct_a, 2, 1.0e-6F, "psorgrq matrix");
    }

    {
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int lwork = 2;
        int ia = 9;
        int ja = 11;
        int desca[9];
        double direct_a[2] = {9.0, 0.0};
        double wrapper_a[2];
        double tau[1] = {2.0};
        double direct_work[2] = {0.0, 0.0};
        double wrapper_work[2] = {0.0, 0.0};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 4200);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        dorgrq_(&m, &n, &k, direct_a, &lda, tau, direct_work, &lwork, &direct_info);
        pdorgrq_(&m, &n, &k, wrapper_a, &ia, &ja, desca, tau, wrapper_work, &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "pdorgrq info");
        assert_f64_array_eq(wrapper_a, direct_a, 2, 1.0e-12, "pdorgrq matrix");
    }

    {
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int lwork = 2;
        int ia = 13;
        int ja = 15;
        int desca[9];
        float _Complex direct_a[2] = {c32(9.0F, 0.0F), c32(0.0F, 0.0F)};
        float _Complex wrapper_a[2];
        float _Complex tau[1] = {c32(2.0F, 0.0F)};
        float _Complex direct_work[2] = {0};
        float _Complex wrapper_work[2] = {0};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 4300);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        cungrq_(&m, &n, &k, direct_a, &lda, tau, direct_work, &lwork, &direct_info);
        pcungrq_(&m, &n, &k, wrapper_a, &ia, &ja, desca, tau, wrapper_work, &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "pcungrq info");
        assert_c32_array_eq(wrapper_a, direct_a, 2, 1.0e-6F, "pcungrq matrix");
    }

    {
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int lwork = 2;
        int ia = 17;
        int ja = 19;
        int desca[9];
        double _Complex direct_a[2] = {c64(9.0, 0.0), c64(0.0, 0.0)};
        double _Complex wrapper_a[2];
        double _Complex tau[1] = {c64(2.0, 0.0)};
        double _Complex direct_work[2] = {0};
        double _Complex wrapper_work[2] = {0};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 4400);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        zungrq_(&m, &n, &k, direct_a, &lda, tau, direct_work, &lwork, &direct_info);
        pzungrq_(&m, &n, &k, wrapper_a, &ia, &ja, desca, tau, wrapper_work, &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "pzungrq info");
        assert_c64_array_eq(wrapper_a, direct_a, 2, 1.0e-12, "pzungrq matrix");
    }
}

static void test_pormlq_family(void) {
    TEST_CASE("p?ormlq and p?unmlq match the underlying applications");

    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        int lda = 1;
        int ldc = 2;
        int lwork = 2;
        int ia = 5;
        int ja = 7;
        int ic = 9;
        int jc = 11;
        int desca[9];
        int descc[9];
        float a[2] = {0.0F, 0.0F};
        float tau[1] = {2.0F};
        float direct_c[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        float wrapper_c[4];
        float direct_work[2] = {0.0F, 0.0F};
        float wrapper_work[2] = {0.0F, 0.0F};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 4500);
        fill_desc(descc, 4600);
        memcpy(wrapper_c, direct_c, sizeof(direct_c));

        sormlq_(&side, &trans, &m, &n, &k, a, &lda, tau, direct_c, &ldc, direct_work, &lwork, &direct_info);
        psormlq_(&side, &trans, &m, &n, &k, a, &ia, &ja, desca, tau, wrapper_c, &ic, &jc, descc, wrapper_work,
                 &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "psormlq info");
        assert_f32_array_eq(wrapper_c, direct_c, 4, 1.0e-6F, "psormlq matrix");
    }

    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        int lda = 1;
        int ldc = 2;
        int lwork = 2;
        int ia = 13;
        int ja = 15;
        int ic = 17;
        int jc = 19;
        int desca[9];
        int descc[9];
        double a[2] = {0.0, 0.0};
        double tau[1] = {2.0};
        double direct_c[4] = {1.0, 3.0, 2.0, 4.0};
        double wrapper_c[4];
        double direct_work[2] = {0.0, 0.0};
        double wrapper_work[2] = {0.0, 0.0};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 4700);
        fill_desc(descc, 4800);
        memcpy(wrapper_c, direct_c, sizeof(direct_c));

        dormlq_(&side, &trans, &m, &n, &k, a, &lda, tau, direct_c, &ldc, direct_work, &lwork, &direct_info);
        pdormlq_(&side, &trans, &m, &n, &k, a, &ia, &ja, desca, tau, wrapper_c, &ic, &jc, descc, wrapper_work,
                 &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "pdormlq info");
        assert_f64_array_eq(wrapper_c, direct_c, 4, 1.0e-12, "pdormlq matrix");
    }

    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        int lda = 1;
        int ldc = 2;
        int lwork = 2;
        int ia = 21;
        int ja = 23;
        int ic = 25;
        int jc = 27;
        int desca[9];
        int descc[9];
        float _Complex a[2] = {c32(0.0F, 0.0F), c32(0.0F, 0.0F)};
        float _Complex tau[1] = {c32(2.0F, 0.0F)};
        float _Complex direct_c[4] = {c32(1.0F, 0.0F), c32(3.0F, 0.0F), c32(2.0F, 1.0F), c32(4.0F, -1.0F)};
        float _Complex wrapper_c[4];
        float _Complex direct_work[2] = {0};
        float _Complex wrapper_work[2] = {0};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 4900);
        fill_desc(descc, 5000);
        memcpy(wrapper_c, direct_c, sizeof(direct_c));

        cunmlq_(&side, &trans, &m, &n, &k, a, &lda, tau, direct_c, &ldc, direct_work, &lwork, &direct_info);
        pcunmlq_(&side, &trans, &m, &n, &k, a, &ia, &ja, desca, tau, wrapper_c, &ic, &jc, descc, wrapper_work,
                 &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "pcunmlq info");
        assert_c32_array_eq(wrapper_c, direct_c, 4, 1.0e-6F, "pcunmlq matrix");
    }

    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        int lda = 1;
        int ldc = 2;
        int lwork = 2;
        int ia = 29;
        int ja = 31;
        int ic = 33;
        int jc = 35;
        int desca[9];
        int descc[9];
        double _Complex a[2] = {c64(0.0, 0.0), c64(0.0, 0.0)};
        double _Complex tau[1] = {c64(2.0, 0.0)};
        double _Complex direct_c[4] = {c64(1.0, 0.0), c64(3.0, 0.0), c64(2.0, 1.0), c64(4.0, -1.0)};
        double _Complex wrapper_c[4];
        double _Complex direct_work[2] = {0};
        double _Complex wrapper_work[2] = {0};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 5100);
        fill_desc(descc, 5200);
        memcpy(wrapper_c, direct_c, sizeof(direct_c));

        zunmlq_(&side, &trans, &m, &n, &k, a, &lda, tau, direct_c, &ldc, direct_work, &lwork, &direct_info);
        pzunmlq_(&side, &trans, &m, &n, &k, a, &ia, &ja, desca, tau, wrapper_c, &ic, &jc, descc, wrapper_work,
                 &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "pzunmlq info");
        assert_c64_array_eq(wrapper_c, direct_c, 4, 1.0e-12, "pzunmlq matrix");
    }
}

static void test_pormql_family(void) {
    TEST_CASE("p?ormql and p?unmql match the underlying applications");

    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        int lda = 1;
        int ldc = 2;
        int lwork = 2;
        int ia = 5;
        int ja = 7;
        int ic = 9;
        int jc = 11;
        int desca[9];
        int descc[9];
        float a[2] = {0.0F, 0.0F};
        float tau[1] = {2.0F};
        float direct_c[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        float wrapper_c[4];
        float direct_work[2] = {0.0F, 0.0F};
        float wrapper_work[2] = {0.0F, 0.0F};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 5300);
        fill_desc(descc, 5400);
        memcpy(wrapper_c, direct_c, sizeof(direct_c));

        sormql_(&side, &trans, &m, &n, &k, a, &lda, tau, direct_c, &ldc, direct_work, &lwork, &direct_info);
        psormql_(&side, &trans, &m, &n, &k, a, &ia, &ja, desca, tau, wrapper_c, &ic, &jc, descc, wrapper_work,
                 &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "psormql info");
        assert_f32_array_eq(wrapper_c, direct_c, 4, 1.0e-6F, "psormql matrix");
    }

    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        int lda = 1;
        int ldc = 2;
        int lwork = 2;
        int ia = 13;
        int ja = 15;
        int ic = 17;
        int jc = 19;
        int desca[9];
        int descc[9];
        double a[2] = {0.0, 0.0};
        double tau[1] = {2.0};
        double direct_c[4] = {1.0, 3.0, 2.0, 4.0};
        double wrapper_c[4];
        double direct_work[2] = {0.0, 0.0};
        double wrapper_work[2] = {0.0, 0.0};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 5500);
        fill_desc(descc, 5600);
        memcpy(wrapper_c, direct_c, sizeof(direct_c));

        dormql_(&side, &trans, &m, &n, &k, a, &lda, tau, direct_c, &ldc, direct_work, &lwork, &direct_info);
        pdormql_(&side, &trans, &m, &n, &k, a, &ia, &ja, desca, tau, wrapper_c, &ic, &jc, descc, wrapper_work,
                 &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "pdormql info");
        assert_f64_array_eq(wrapper_c, direct_c, 4, 1.0e-12, "pdormql matrix");
    }

    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        int lda = 1;
        int ldc = 2;
        int lwork = 2;
        int ia = 21;
        int ja = 23;
        int ic = 25;
        int jc = 27;
        int desca[9];
        int descc[9];
        float _Complex a[2] = {c32(0.0F, 0.0F), c32(0.0F, 0.0F)};
        float _Complex tau[1] = {c32(2.0F, 0.0F)};
        float _Complex direct_c[4] = {c32(1.0F, 0.0F), c32(3.0F, 0.0F), c32(2.0F, -1.0F), c32(4.0F, 1.0F)};
        float _Complex wrapper_c[4];
        float _Complex direct_work[2] = {0};
        float _Complex wrapper_work[2] = {0};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 5700);
        fill_desc(descc, 5800);
        memcpy(wrapper_c, direct_c, sizeof(direct_c));

        cunmql_(&side, &trans, &m, &n, &k, a, &lda, tau, direct_c, &ldc, direct_work, &lwork, &direct_info);
        pcunmql_(&side, &trans, &m, &n, &k, a, &ia, &ja, desca, tau, wrapper_c, &ic, &jc, descc, wrapper_work,
                 &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "pcunmql info");
        assert_c32_array_eq(wrapper_c, direct_c, 4, 1.0e-6F, "pcunmql matrix");
    }

    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        int lda = 1;
        int ldc = 2;
        int lwork = 2;
        int ia = 29;
        int ja = 31;
        int ic = 33;
        int jc = 35;
        int desca[9];
        int descc[9];
        double _Complex a[2] = {c64(0.0, 0.0), c64(0.0, 0.0)};
        double _Complex tau[1] = {c64(2.0, 0.0)};
        double _Complex direct_c[4] = {c64(1.0, 0.0), c64(3.0, 0.0), c64(2.0, -1.0), c64(4.0, 1.0)};
        double _Complex wrapper_c[4];
        double _Complex direct_work[2] = {0};
        double _Complex wrapper_work[2] = {0};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 5900);
        fill_desc(descc, 6000);
        memcpy(wrapper_c, direct_c, sizeof(direct_c));

        zunmql_(&side, &trans, &m, &n, &k, a, &lda, tau, direct_c, &ldc, direct_work, &lwork, &direct_info);
        pzunmql_(&side, &trans, &m, &n, &k, a, &ia, &ja, desca, tau, wrapper_c, &ic, &jc, descc, wrapper_work,
                 &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "pzunmql info");
        assert_c64_array_eq(wrapper_c, direct_c, 4, 1.0e-12, "pzunmql matrix");
    }
}

static void test_pormrq_family(void) {
    TEST_CASE("p?ormrq and p?unmrq match the underlying applications");

    {
        char side = 'R';
        char trans = 'N';
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int ldc = 1;
        int lwork = 1;
        int ia = 5;
        int ja = 7;
        int ic = 9;
        int jc = 11;
        int desca[9];
        int descc[9];
        float direct_a[2] = {1.0F, -1.0F};
        float wrapper_a[2];
        float direct_tau[1] = {1.0F};
        float wrapper_tau[1] = {1.0F};
        float direct_c[2] = {2.0F, 3.0F};
        float wrapper_c[2];
        float direct_work[1] = {0.0F};
        float wrapper_work[1] = {0.0F};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 6100);
        fill_desc(descc, 6200);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_c, direct_c, sizeof(direct_c));

        sormrq_(&side, &trans, &m, &n, &k, direct_a, &lda, direct_tau, direct_c, &ldc, direct_work, &lwork,
                &direct_info);
        psormrq_(&side, &trans, &m, &n, &k, wrapper_a, &ia, &ja, desca, wrapper_tau, wrapper_c, &ic, &jc, descc,
                 wrapper_work, &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "psormrq info");
        assert_f32_array_eq(wrapper_c, direct_c, 2, 1.0e-6F, "psormrq matrix");
    }

    {
        char side = 'R';
        char trans = 'N';
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int ldc = 1;
        int lwork = 1;
        int ia = 13;
        int ja = 15;
        int ic = 17;
        int jc = 19;
        int desca[9];
        int descc[9];
        double direct_a[2] = {1.0, -1.0};
        double wrapper_a[2];
        double direct_tau[1] = {1.0};
        double wrapper_tau[1] = {1.0};
        double direct_c[2] = {2.0, 3.0};
        double wrapper_c[2];
        double direct_work[1] = {0.0};
        double wrapper_work[1] = {0.0};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 6300);
        fill_desc(descc, 6400);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_c, direct_c, sizeof(direct_c));

        dormrq_(&side, &trans, &m, &n, &k, direct_a, &lda, direct_tau, direct_c, &ldc, direct_work, &lwork,
                &direct_info);
        pdormrq_(&side, &trans, &m, &n, &k, wrapper_a, &ia, &ja, desca, wrapper_tau, wrapper_c, &ic, &jc, descc,
                 wrapper_work, &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "pdormrq info");
        assert_f64_array_eq(wrapper_c, direct_c, 2, 1.0e-12, "pdormrq matrix");
    }

    {
        char side = 'R';
        char trans = 'N';
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int ldc = 1;
        int lwork = 1;
        int ia = 21;
        int ja = 23;
        int ic = 25;
        int jc = 27;
        int desca[9];
        int descc[9];
        float _Complex direct_a[2] = {c32(1.0F, 0.0F), c32(-1.0F, 0.0F)};
        float _Complex wrapper_a[2];
        float _Complex direct_tau[1] = {c32(1.0F, 0.0F)};
        float _Complex wrapper_tau[1] = {c32(1.0F, 0.0F)};
        float _Complex direct_c[2] = {c32(2.0F, 0.0F), c32(3.0F, 1.0F)};
        float _Complex wrapper_c[2];
        float _Complex direct_work[1] = {0};
        float _Complex wrapper_work[1] = {0};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 6500);
        fill_desc(descc, 6600);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_c, direct_c, sizeof(direct_c));

        cunmrq_(&side, &trans, &m, &n, &k, direct_a, &lda, direct_tau, direct_c, &ldc, direct_work, &lwork,
                &direct_info);
        pcunmrq_(&side, &trans, &m, &n, &k, wrapper_a, &ia, &ja, desca, wrapper_tau, wrapper_c, &ic, &jc, descc,
                 wrapper_work, &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "pcunmrq info");
        assert_c32_array_eq(wrapper_c, direct_c, 2, 1.0e-6F, "pcunmrq matrix");
    }

    {
        char side = 'R';
        char trans = 'N';
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int ldc = 1;
        int lwork = 1;
        int ia = 29;
        int ja = 31;
        int ic = 33;
        int jc = 35;
        int desca[9];
        int descc[9];
        double _Complex direct_a[2] = {c64(1.0, 0.0), c64(-1.0, 0.0)};
        double _Complex wrapper_a[2];
        double _Complex direct_tau[1] = {c64(1.0, 0.0)};
        double _Complex wrapper_tau[1] = {c64(1.0, 0.0)};
        double _Complex direct_c[2] = {c64(2.0, 0.0), c64(3.0, 1.0)};
        double _Complex wrapper_c[2];
        double _Complex direct_work[1] = {0};
        double _Complex wrapper_work[1] = {0};
        int direct_info = -1;
        int wrapper_info = -1;

        fill_desc(desca, 6700);
        fill_desc(descc, 6800);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_c, direct_c, sizeof(direct_c));

        zunmrq_(&side, &trans, &m, &n, &k, direct_a, &lda, direct_tau, direct_c, &ldc, direct_work, &lwork,
                &direct_info);
        pzunmrq_(&side, &trans, &m, &n, &k, wrapper_a, &ia, &ja, desca, wrapper_tau, wrapper_c, &ic, &jc, descc,
                 wrapper_work, &lwork, &wrapper_info);

        ASSERT_EQ_INT(wrapper_info, direct_info, "pzunmrq info");
        assert_c64_array_eq(wrapper_c, direct_c, 2, 1.0e-12, "pzunmrq matrix");
    }
}

int main(void) {
    srand(42);

    test_plarf_family();
    test_plarfb_family();
    test_plarft_family();
    test_plauum_family();
    test_porglq_family();
    test_porgql_family();
    test_porgrq_family();
    test_pormlq_family();
    test_pormql_family();
    test_pormrq_family();

    print_test_summary("ScaLAPACK reflector and LQ/RQ wrapper strengthening");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

/* NOLINTEND(readability-identifier-naming, readability-isolate-declaration) */