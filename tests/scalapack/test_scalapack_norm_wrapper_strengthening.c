/*
 * test_scalapack_norm_wrapper_strengthening.c - Assertion-heavy coverage for
 * smoke-only ScaLAPACK norm wrapper families.
 */

#include "../../include/scalapack_reference.h"
#include "../test_common.h"

/* NOLINTBEGIN(readability-identifier-naming, readability-isolate-declaration) */

extern float pslangb_(const char *norm, int *n, int *kl, int *ku, const float *ab, int *jab, int *descab,
                      float *work);
extern double pdlangb_(const char *norm, int *n, int *kl, int *ku, const double *ab, int *jab, int *descab,
                       double *work);
extern float pclangb_(const char *norm, int *n, int *kl, int *ku, const float _Complex *ab, int *jab, int *descab,
                      float *rwork);
extern double pzlangb_(const char *norm, int *n, int *kl, int *ku, const double _Complex *ab, int *jab, int *descab,
                       double *rwork);

extern float pslange_(const char *norm, int *m, int *n, const float *a, int *ia, int *ja, int *desca, float *work);
extern double pdlange_(const char *norm, int *m, int *n, const double *a, int *ia, int *ja, int *desca,
                       double *work);
extern float pclange_(const char *norm, int *m, int *n, const float _Complex *a, int *ia, int *ja, int *desca,
                      float *rwork);
extern double pzlange_(const char *norm, int *m, int *n, const double _Complex *a, int *ia, int *ja, int *desca,
                       double *rwork);

extern float pclanhb_(const char *norm, const char *uplo, int *n, int *k, const float _Complex *ab, int *jab,
                      int *descab, float *rwork);
extern double pzlanhb_(const char *norm, const char *uplo, int *n, int *k, const double _Complex *ab, int *jab,
                       int *descab, double *rwork);

extern float pclanhe_(const char *norm, const char *uplo, int *n, const float _Complex *a, int *ia, int *ja,
                      int *desca, float *rwork);
extern double pzlanhe_(const char *norm, const char *uplo, int *n, const double _Complex *a, int *ia, int *ja,
                       int *desca, double *rwork);

extern float pslanhs_(const char *norm, int *n, const float *a, int *ia, int *ja, int *desca, float *work);
extern double pdlanhs_(const char *norm, int *n, const double *a, int *ia, int *ja, int *desca, double *work);
extern float pclanhs_(const char *norm, int *n, const float _Complex *a, int *ia, int *ja, int *desca,
                      float *rwork);
extern double pzlanhs_(const char *norm, int *n, const double _Complex *a, int *ia, int *ja, int *desca,
                       double *rwork);

extern float pslansy_(const char *norm, const char *uplo, int *n, const float *a, int *ia, int *ja, int *desca,
                      float *work);
extern double pdlansy_(const char *norm, const char *uplo, int *n, const double *a, int *ia, int *ja, int *desca,
                       double *work);
extern float pclansy_(const char *norm, const char *uplo, int *n, const float _Complex *a, int *ia, int *ja,
                      int *desca, float *rwork);
extern double pzlansy_(const char *norm, const char *uplo, int *n, const double _Complex *a, int *ia, int *ja,
                       int *desca, double *rwork);

extern float pslantb_(const char *norm, const char *uplo, const char *diag, int *n, int *k, const float *ab,
                      int *jab, int *descab, float *work);
extern double pdlantb_(const char *norm, const char *uplo, const char *diag, int *n, int *k, const double *ab,
                       int *jab, int *descab, double *work);
extern float pclantb_(const char *norm, const char *uplo, const char *diag, int *n, int *k, const float _Complex *ab,
                      int *jab, int *descab, float *rwork);
extern double pzlantb_(const char *norm, const char *uplo, const char *diag, int *n, int *k,
                       const double _Complex *ab, int *jab, int *descab, double *rwork);

extern float pslantr_(const char *norm, const char *uplo, const char *diag, int *m, int *n, const float *a, int *ia,
                      int *ja, int *desca, float *work);
extern double pdlantr_(const char *norm, const char *uplo, const char *diag, int *m, int *n, const double *a,
                       int *ia, int *ja, int *desca, double *work);
extern float pclantr_(const char *norm, const char *uplo, const char *diag, int *m, int *n, const float _Complex *a,
                      int *ia, int *ja, int *desca, float *rwork);
extern double pzlantr_(const char *norm, const char *uplo, const char *diag, int *m, int *n,
                       const double _Complex *a, int *ia, int *ja, int *desca, double *rwork);

static float _Complex c32(float real_part, float imag_part) {
    return csetf(real_part, imag_part);
}

static double _Complex c64(double real_part, double imag_part) {
    return cset(real_part, imag_part);
}

static void test_plange_family(void) {
    TEST_CASE("p?lange returns expected general matrix norms");

    char norm = '1';
    int m = 2, n = 3, ia = 1, ja = 1;
    int desca[9] = {0};
    float work_s[2] = {0.0F, 0.0F};
    double work_d[2] = {0.0, 0.0};
    float a_s[6] = {1.0F, 2.0F, -3.0F, 4.0F, 5.0F, -6.0F};
    double a_d[6] = {1.0, 2.0, -3.0, 4.0, 5.0, -6.0};
    float _Complex a_c[6] = {c32(1.0F, 0.0F), c32(2.0F, 0.0F), c32(-3.0F, 0.0F), c32(4.0F, 0.0F),
                             c32(5.0F, 0.0F), c32(-6.0F, 0.0F)};
    double _Complex a_z[6] = {c64(1.0, 0.0), c64(2.0, 0.0), c64(-3.0, 0.0),
                              c64(4.0, 0.0), c64(5.0, 0.0), c64(-6.0, 0.0)};

    ASSERT_EQ_FLT(pslange_(&norm, &m, &n, a_s, &ia, &ja, desca, work_s), 11.0F, 1.0e-6F, "pslange 1-norm");
    ASSERT_EQ_DBL(pdlange_(&norm, &m, &n, a_d, &ia, &ja, desca, work_d), 11.0, 1.0e-12, "pdlange 1-norm");
    ASSERT_EQ_FLT(pclange_(&norm, &m, &n, a_c, &ia, &ja, desca, work_s), 11.0F, 1.0e-6F, "pclange 1-norm");
    ASSERT_EQ_DBL(pzlange_(&norm, &m, &n, a_z, &ia, &ja, desca, work_d), 11.0, 1.0e-12, "pzlange 1-norm");
}

static void test_plangb_family(void) {
    TEST_CASE("p?langb ignores unused band storage and returns the max magnitude");

    char norm = 'M';
    int n = 3, kl = 1, ku = 1, jab = 1;
    int descab[9] = {0};
    float work_s[3] = {0.0F, 0.0F, 0.0F};
    double work_d[3] = {0.0, 0.0, 0.0};
    float ab_s[9] = {99.0F, 1.0F, 3.0F, 2.0F, 4.0F, 6.0F, 5.0F, 7.0F, 88.0F};
    double ab_d[9] = {99.0, 1.0, 3.0, 2.0, 4.0, 6.0, 5.0, 7.0, 88.0};
    float _Complex ab_c[9] = {c32(99.0F, 0.0F), c32(1.0F, 0.0F), c32(3.0F, 0.0F), c32(2.0F, 0.0F),
                              c32(4.0F, 0.0F), c32(6.0F, 0.0F), c32(5.0F, 0.0F), c32(7.0F, 0.0F), c32(88.0F, 0.0F)};
    double _Complex ab_z[9] = {c64(99.0, 0.0), c64(1.0, 0.0), c64(3.0, 0.0), c64(2.0, 0.0), c64(4.0, 0.0),
                               c64(6.0, 0.0), c64(5.0, 0.0), c64(7.0, 0.0), c64(88.0, 0.0)};

    ASSERT_EQ_FLT(pslangb_(&norm, &n, &kl, &ku, ab_s, &jab, descab, work_s), 7.0F, 1.0e-6F, "pslangb max");
    ASSERT_EQ_DBL(pdlangb_(&norm, &n, &kl, &ku, ab_d, &jab, descab, work_d), 7.0, 1.0e-12, "pdlangb max");
    ASSERT_EQ_FLT(pclangb_(&norm, &n, &kl, &ku, ab_c, &jab, descab, work_s), 7.0F, 1.0e-6F, "pclangb max");
    ASSERT_EQ_DBL(pzlangb_(&norm, &n, &kl, &ku, ab_z, &jab, descab, work_d), 7.0, 1.0e-12, "pzlangb max");
}

static void test_planhs_family(void) {
    TEST_CASE("p?lanhs ignores entries below the first subdiagonal");

    char norm = 'M';
    int n = 3, ia = 1, ja = 1;
    int desca[9] = {0};
    float work_s[3] = {0.0F, 0.0F, 0.0F};
    double work_d[3] = {0.0, 0.0, 0.0};
    float a_s[9] = {1.0F, 2.0F, 99.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 8.0F};
    double a_d[9] = {1.0, 2.0, 99.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0};
    float _Complex a_c[9] = {c32(1.0F, 0.0F), c32(2.0F, 0.0F), c32(99.0F, 0.0F), c32(3.0F, 0.0F),
                             c32(4.0F, 0.0F), c32(5.0F, 0.0F), c32(6.0F, 0.0F), c32(7.0F, 0.0F), c32(8.0F, 0.0F)};
    double _Complex a_z[9] = {c64(1.0, 0.0), c64(2.0, 0.0), c64(99.0, 0.0), c64(3.0, 0.0), c64(4.0, 0.0),
                              c64(5.0, 0.0), c64(6.0, 0.0), c64(7.0, 0.0), c64(8.0, 0.0)};

    ASSERT_EQ_FLT(pslanhs_(&norm, &n, a_s, &ia, &ja, desca, work_s), 8.0F, 1.0e-6F, "pslanhs max");
    ASSERT_EQ_DBL(pdlanhs_(&norm, &n, a_d, &ia, &ja, desca, work_d), 8.0, 1.0e-12, "pdlanhs max");
    ASSERT_EQ_FLT(pclanhs_(&norm, &n, a_c, &ia, &ja, desca, work_s), 8.0F, 1.0e-6F, "pclanhs max");
    ASSERT_EQ_DBL(pzlanhs_(&norm, &n, a_z, &ia, &ja, desca, work_d), 8.0, 1.0e-12, "pzlanhs max");
}

static void test_plansy_family(void) {
    TEST_CASE("p?lansy reconstructs the symmetric matrix from one triangle");

    char norm = '1', uplo = 'U';
    int n = 3, ia = 1, ja = 1;
    int desca[9] = {0};
    float work_s[3] = {0.0F, 0.0F, 0.0F};
    double work_d[3] = {0.0, 0.0, 0.0};
    float a_s[9] = {1.0F, 99.0F, 99.0F, 2.0F, 4.0F, 99.0F, 3.0F, 5.0F, 6.0F};
    double a_d[9] = {1.0, 99.0, 99.0, 2.0, 4.0, 99.0, 3.0, 5.0, 6.0};
    float _Complex a_c[9] = {c32(1.0F, 0.0F), c32(99.0F, 1.0F), c32(99.0F, -1.0F), c32(2.0F, 0.0F),
                             c32(4.0F, 0.0F), c32(99.0F, 2.0F), c32(3.0F, 0.0F), c32(5.0F, 0.0F), c32(6.0F, 0.0F)};
    double _Complex a_z[9] = {c64(1.0, 0.0), c64(99.0, 1.0), c64(99.0, -1.0), c64(2.0, 0.0), c64(4.0, 0.0),
                              c64(99.0, 2.0), c64(3.0, 0.0), c64(5.0, 0.0), c64(6.0, 0.0)};

    ASSERT_EQ_FLT(pslansy_(&norm, &uplo, &n, a_s, &ia, &ja, desca, work_s), 14.0F, 1.0e-6F, "pslansy 1-norm");
    ASSERT_EQ_DBL(pdlansy_(&norm, &uplo, &n, a_d, &ia, &ja, desca, work_d), 14.0, 1.0e-12, "pdlansy 1-norm");
    ASSERT_EQ_FLT(pclansy_(&norm, &uplo, &n, a_c, &ia, &ja, desca, work_s), 14.0F, 1.0e-6F, "pclansy 1-norm");
    ASSERT_EQ_DBL(pzlansy_(&norm, &uplo, &n, a_z, &ia, &ja, desca, work_d), 14.0, 1.0e-12, "pzlansy 1-norm");
}

static void test_planhe_family(void) {
    TEST_CASE("p?lanhe reconstructs the Hermitian matrix from one triangle");

    char norm = '1', uplo = 'U';
    int n = 3, ia = 1, ja = 1;
    int desca[9] = {0};
    float rwork_s[3] = {0.0F, 0.0F, 0.0F};
    double rwork_d[3] = {0.0, 0.0, 0.0};
    float _Complex a_c[9] = {c32(1.0F, 0.0F), c32(99.0F, 1.0F), c32(99.0F, -1.0F), c32(2.0F, 0.0F),
                             c32(4.0F, 0.0F), c32(99.0F, 2.0F), c32(3.0F, 0.0F), c32(5.0F, 0.0F), c32(6.0F, 0.0F)};
    double _Complex a_z[9] = {c64(1.0, 0.0), c64(99.0, 1.0), c64(99.0, -1.0), c64(2.0, 0.0), c64(4.0, 0.0),
                              c64(99.0, 2.0), c64(3.0, 0.0), c64(5.0, 0.0), c64(6.0, 0.0)};

    ASSERT_EQ_FLT(pclanhe_(&norm, &uplo, &n, a_c, &ia, &ja, desca, rwork_s), 14.0F, 1.0e-6F, "pclanhe 1-norm");
    ASSERT_EQ_DBL(pzlanhe_(&norm, &uplo, &n, a_z, &ia, &ja, desca, rwork_d), 14.0, 1.0e-12, "pzlanhe 1-norm");
}

static void test_plantb_family(void) {
    TEST_CASE("p?lantb honors unit diagonals in triangular band storage");

    char norm = '1', uplo = 'U', diag = 'U';
    int n = 3, k = 1, jab = 1;
    int descab[9] = {0};
    float work_s[3] = {0.0F, 0.0F, 0.0F};
    double work_d[3] = {0.0, 0.0, 0.0};
    float ab_s[6] = {88.0F, 99.0F, 2.0F, 99.0F, 3.0F, 99.0F};
    double ab_d[6] = {88.0, 99.0, 2.0, 99.0, 3.0, 99.0};
    float _Complex ab_c[6] = {c32(88.0F, 0.0F), c32(99.0F, 0.0F), c32(2.0F, 0.0F),
                              c32(99.0F, 0.0F), c32(3.0F, 0.0F), c32(99.0F, 0.0F)};
    double _Complex ab_z[6] = {c64(88.0, 0.0), c64(99.0, 0.0), c64(2.0, 0.0),
                               c64(99.0, 0.0), c64(3.0, 0.0), c64(99.0, 0.0)};

    ASSERT_EQ_FLT(pslantb_(&norm, &uplo, &diag, &n, &k, ab_s, &jab, descab, work_s), 4.0F, 1.0e-6F,
                  "pslantb 1-norm");
    ASSERT_EQ_DBL(pdlantb_(&norm, &uplo, &diag, &n, &k, ab_d, &jab, descab, work_d), 4.0, 1.0e-12,
                  "pdlantb 1-norm");
    ASSERT_EQ_FLT(pclantb_(&norm, &uplo, &diag, &n, &k, ab_c, &jab, descab, work_s), 4.0F, 1.0e-6F,
                  "pclantb 1-norm");
    ASSERT_EQ_DBL(pzlantb_(&norm, &uplo, &diag, &n, &k, ab_z, &jab, descab, work_d), 4.0, 1.0e-12,
                  "pzlantb 1-norm");
}

static void test_plantr_family(void) {
    TEST_CASE("p?lantr ignores the opposite triangle and unit-diagonal storage");

    char norm = '1', uplo = 'U', diag = 'U';
    int m = 3, n = 3, ia = 1, ja = 1;
    int desca[9] = {0};
    float work_s[3] = {0.0F, 0.0F, 0.0F};
    double work_d[3] = {0.0, 0.0, 0.0};
    float a_s[9] = {99.0F, 77.0F, 77.0F, 2.0F, 99.0F, 77.0F, 3.0F, 5.0F, 99.0F};
    double a_d[9] = {99.0, 77.0, 77.0, 2.0, 99.0, 77.0, 3.0, 5.0, 99.0};
    float _Complex a_c[9] = {c32(99.0F, 0.0F), c32(77.0F, 1.0F), c32(77.0F, -1.0F), c32(2.0F, 0.0F),
                             c32(99.0F, 0.0F), c32(77.0F, 2.0F), c32(3.0F, 0.0F), c32(5.0F, 0.0F), c32(99.0F, 0.0F)};
    double _Complex a_z[9] = {c64(99.0, 0.0), c64(77.0, 1.0), c64(77.0, -1.0), c64(2.0, 0.0), c64(99.0, 0.0),
                              c64(77.0, 2.0), c64(3.0, 0.0), c64(5.0, 0.0), c64(99.0, 0.0)};

    ASSERT_EQ_FLT(pslantr_(&norm, &uplo, &diag, &m, &n, a_s, &ia, &ja, desca, work_s), 9.0F, 1.0e-6F,
                  "pslantr 1-norm");
    ASSERT_EQ_DBL(pdlantr_(&norm, &uplo, &diag, &m, &n, a_d, &ia, &ja, desca, work_d), 9.0, 1.0e-12,
                  "pdlantr 1-norm");
    ASSERT_EQ_FLT(pclantr_(&norm, &uplo, &diag, &m, &n, a_c, &ia, &ja, desca, work_s), 9.0F, 1.0e-6F,
                  "pclantr 1-norm");
    ASSERT_EQ_DBL(pzlantr_(&norm, &uplo, &diag, &m, &n, a_z, &ia, &ja, desca, work_d), 9.0, 1.0e-12,
                  "pzlantr 1-norm");
}

static void test_planhb_family(void) {
    TEST_CASE("p?lanhb reconstructs Hermitian band norms from the stored band");

    char norm = '1', uplo = 'U';
    int n = 3, k = 1, jab = 1;
    int descab[9] = {0};
    double work_d[3] = {0.0, 0.0, 0.0};
    float work_s[3] = {0.0F, 0.0F, 0.0F};
    float _Complex ab_c[6] = {c32(88.0F, 0.0F), c32(1.0F, 0.0F), c32(2.0F, 0.0F),
                              c32(4.0F, 0.0F), c32(5.0F, 0.0F), c32(6.0F, 0.0F)};
    double _Complex ab_z[6] = {c64(88.0, 0.0), c64(1.0, 0.0), c64(2.0, 0.0), c64(4.0, 0.0), c64(5.0, 0.0),
                               c64(6.0, 0.0)};

    ASSERT_EQ_FLT(pclanhb_(&norm, &uplo, &n, &k, ab_c, &jab, descab, work_s), 11.0F, 1.0e-6F,
                  "pclanhb 1-norm");
    ASSERT_EQ_DBL(pzlanhb_(&norm, &uplo, &n, &k, ab_z, &jab, descab, work_d), 11.0, 1.0e-12,
                  "pzlanhb 1-norm");
}

int main(void) {
    test_plange_family();
    test_plangb_family();
    test_planhs_family();
    test_plansy_family();
    test_planhe_family();
    test_plantb_family();
    test_plantr_family();
    test_planhb_family();

    print_test_summary("ScaLAPACK norm wrapper strengthening");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

/* NOLINTEND(readability-identifier-naming, readability-isolate-declaration) */

/* End of ScaLAPACK norm wrapper strengthening tests. */
