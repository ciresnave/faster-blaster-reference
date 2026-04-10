#include "complex_math_builtins.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* Forward declarations - Fortran *_ API (all params by pointer) */
extern float slange_(const char *norm, const int *m, const int *n, const float *A, const int *lda, float *work);
extern double dlange_(const char *norm, const int *m, const int *n, const double *A, const int *lda, double *work);
extern float clange_(const char *norm, const int *m, const int *n, const float _Complex *A, const int *lda,
                     float *work);
extern double zlange_(const char *norm, const int *m, const int *n, const double _Complex *A, const int *lda,
                      double *work);
extern float slangb_(char *norm, int *n, int *kl, int *ku, float *ab, int *ldab, float *work);
extern double dlangb_(char *norm, int *n, int *kl, int *ku, double *ab, int *ldab, double *work);
extern float clangb_(char *norm, int *n, int *kl, int *ku, float _Complex *ab, int *ldab, float *rwork);
extern double zlangb_(char *norm, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, double *rwork);
extern float slangt_(char *norm, int *n, float *dl, float *d, float *du);
extern double dlangt_(char *norm, int *n, double *dl, double *d, double *du);
extern float clangt_(char *norm, int *n, float _Complex *dl, float _Complex *d, float _Complex *du);
extern double zlangt_(char *norm, int *n, double _Complex *dl, double _Complex *d, double _Complex *du);
extern float slansb_(char *norm, char *uplo, int *n, int *k, float *ab, int *ldab, float *work);
extern double dlansb_(char *norm, char *uplo, int *n, int *k, double *ab, int *ldab, double *work);
extern float clansb_(char *norm, char *uplo, int *n, int *k, float _Complex *ab, int *ldab, float *work);
extern double zlansb_(char *norm, char *uplo, int *n, int *k, double _Complex *ab, int *ldab, double *work);
extern float slansp_(char *norm, char *uplo, int *n, float *ap, float *work);
extern double dlansp_(char *norm, char *uplo, int *n, double *ap, double *work);
extern float clansp_(char *norm, char *uplo, int *n, float _Complex *ap, float *work);
extern double zlansp_(char *norm, char *uplo, int *n, double _Complex *ap, double *work);
extern float slansy_(const char *norm, const char *uplo, const int *n, const float *A, const int *lda, float *work);
extern double dlansy_(const char *norm, const char *uplo, const int *n, const double *A, const int *lda, double *work);
extern float clansy_(const char *norm, const char *uplo, const int *n, const float _Complex *A, const int *lda,
                     float *work);
extern double zlansy_(const char *norm, const char *uplo, const int *n, const double _Complex *A, const int *lda,
                      double *work);
extern float slanhe_(char *norm, char *uplo, int *n, float *a, int *lda, float *work);
extern double dlanhe_(char *norm, char *uplo, int *n, double *a, int *lda, double *work);
extern float clanhe_(char *norm, char *uplo, int *n, float _Complex *a, int *lda, float *work);
extern double zlanhe_(char *norm, char *uplo, int *n, double _Complex *a, int *lda, double *work);
extern float clanhb_(char *norm, char *uplo, int *n, int *k, float _Complex *ab, int *ldab, float *work);
extern double zlanhb_(char *norm, char *uplo, int *n, int *k, double _Complex *ab, int *ldab, double *work);
extern float clanhp_(char *norm, char *uplo, int *n, float _Complex *ap, float *work);
extern double zlanhp_(char *norm, char *uplo, int *n, double _Complex *ap, double *work);
extern float slanst_(char *norm, int *n, float *d, float *e);
extern double dlanst_(char *norm, int *n, double *d, double *e);
extern void slacon_(int *n, float *v, float *x, float *est, int *kase);
extern void dlacon_(int *n, double *v, double *x, double *est, int *kase);
extern void clacon_(int *n, float _Complex *v, float _Complex *x, float *est, int *kase);
extern void zlacon_(int *n, double *v, double *x, double *est, int *kase);
extern float slanhs_(const char *norm, int *n, float *a, int *lda, float *work);
extern double dlanhs_(const char *norm, int *n, double *a, int *lda, double *work);
extern float clanhs_(char *norm, int *n, float _Complex *a, int *lda, float *work);
extern double zlanhs_(char *norm, int *n, double _Complex *a, int *lda, double *work);
extern float clantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n,
                     const float _Complex *a, const int *lda, float *work);
extern double zlantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n,
                      const double _Complex *a, const int *lda, double *work);
extern float slantb_(char *norm, char *uplo, char *diag, int *n, int *k, float *ab, int *ldab, float *work);
extern double dlantb_(char *norm, char *uplo, char *diag, int *n, int *k, double *ab, int *ldab, double *work);
extern float clantb_(char *norm, char *uplo, char *diag, int *n, int *k, float _Complex *ab, int *ldab, float *rwork);
extern double zlantb_(char *norm, char *uplo, char *diag, int *n, int *k, double _Complex *ab, int *ldab,
                      double *rwork);
extern float slantp_(char *norm, char *uplo, char *diag, int *n, float *ap, float *work);
extern double dlantp_(char *norm, char *uplo, char *diag, int *n, double *ap, double *work);
extern float clantp_(char *norm, char *uplo, char *diag, int *n, float _Complex *ap, float *rwork);
extern double zlantp_(char *norm, char *uplo, char *diag, int *n, double _Complex *ap, double *rwork);
extern float slantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n, const float *a,
                     const int *lda, float *work);
extern double dlantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n, const double *a,
                      const int *lda, double *work);

/* Newly tested operations */
extern void slas2_(float *a, float *b, float *c, float *rt1, float *rt2);
extern void dlas2_(double *a, double *b, double *c, double *rt1, double *rt2);
extern void slar2v_(int *n, float *x, int *incx, float *y, int *incy, float *c, float *s, int *incc);
extern void dlar2v_(int *n, double *x, int *incx, double *y, int *incy, double *c, double *s, int *incc);

/* Test counters */
static int total_tests = 0;
static int passed_tests = 0;
static int failed_tests = 0;

static int float_equal(float a, float b, float tol) {
    if (a == b) return 1;
    float diff = fabsf(a - b);
    float maxabs = fmaxf(fabsf(a), fabsf(b));
    return diff <= tol * (1.0f + maxabs);
}

static int double_equal(double a, double b, double tol) {
    if (a == b) return 1;
    double diff = fabs(a - b);
    double maxabs = fmax(fabs(a), fabs(b));
    return diff <= tol * (1.0 + maxabs);
}

/* ========== SLANGE Tests ========== */

static void test_slange_max_norm(void) {
    printf("  Test: SLANGE Max Norm... ");
    total_tests++;
    float A[] = {1.0f, 2.0f, 3.0f, 4.0f};
    float result = slange_(&(char){'M'}, &(int){2}, &(int){2}, A, &(int){2}, NULL);
    float expected = 4.0f;
    if (float_equal(result, expected, 1e-5f)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.6f, expected %.6f)\n", result, expected); failed_tests++; }
}

static void test_slange_frobenius_norm(void) {
    printf("  Test: SLANGE Frobenius Norm... ");
    total_tests++;
    float A[] = {1.0f, 2.0f, 3.0f, 4.0f};
    float result = slange_(&(char){'F'}, &(int){2}, &(int){2}, A, &(int){2}, NULL);
    float expected = sqrtf(30.0f);
    if (float_equal(result, expected, 1e-5f)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.6f, expected %.6f)\n", result, expected); failed_tests++; }
}

static void test_slange_one_norm(void) {
    printf("  Test: SLANGE One Norm... ");
    total_tests++;
    float A[] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
    float result = slange_(&(char){'O'}, &(int){2}, &(int){3}, A, &(int){2}, NULL);
    float expected = 11.0f;
    if (float_equal(result, expected, 1e-5f)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.6f, expected %.6f)\n", result, expected); failed_tests++; }
}

static void test_slange_inf_norm(void) {
    printf("  Test: SLANGE Infinity Norm... ");
    total_tests++;
    float A[] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
    float result = slange_(&(char){'I'}, &(int){3}, &(int){2}, A, &(int){2}, NULL);
    float expected = 8.0f;
    if (float_equal(result, expected, 1e-5f)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.6f, expected %.6f)\n", result, expected); failed_tests++; }
}

/* ========== DLANGE Tests ========== */

static void test_dlange_max_norm(void) {
    printf("  Test: DLANGE Max Norm... ");
    total_tests++;
    double A[] = {1.0, 2.0, 3.0, 4.0};
    double result = dlange_(&(char){'M'}, &(int){2}, &(int){2}, A, &(int){2}, NULL);
    double expected = 4.0;
    if (double_equal(result, expected, 1e-10)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.10f, expected %.10f)\n", result, expected); failed_tests++; }
}

static void test_dlange_frobenius_norm(void) {
    printf("  Test: DLANGE Frobenius Norm... ");
    total_tests++;
    double A[] = {1.0, 2.0, 3.0, 4.0};
    double result = dlange_(&(char){'F'}, &(int){2}, &(int){2}, A, &(int){2}, NULL);
    double expected = sqrt(30.0);
    if (double_equal(result, expected, 1e-10)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.10f, expected %.10f)\n", result, expected); failed_tests++; }
}

static void test_dlange_one_norm(void) {
    printf("  Test: DLANGE One Norm... ");
    total_tests++;
    double A[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    double result = dlange_(&(char){'O'}, &(int){2}, &(int){3}, A, &(int){2}, NULL);
    double expected = 11.0;
    if (double_equal(result, expected, 1e-10)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.10f, expected %.10f)\n", result, expected); failed_tests++; }
}

static void test_dlange_inf_norm(void) {
    printf("  Test: DLANGE Infinity Norm... ");
    total_tests++;
    double A[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    double result = dlange_(&(char){'I'}, &(int){3}, &(int){2}, A, &(int){2}, NULL);
    double expected = 8.0;
    if (double_equal(result, expected, 1e-10)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.10f, expected %.10f)\n", result, expected); failed_tests++; }
}

/* ========== SLANTR / DLANTR Tests ========== */

static void test_slantr_upper_norms(void) {
    printf("  Test: SLANTR upper norms... ");
    total_tests++;
    {
        int m = 3;
        int n = 3;
        int lda = 3;
        float work[3] = {0.0f, 0.0f, 0.0f};
        float a[] = {2.0f, 0.0f, 0.0f, -1.0f, 5.0f, 0.0f, 3.0f, -2.0f, 4.0f};
        float max_norm = slantr_("M", "U", "N", &m, &n, a, &lda, work);
        float one_norm = slantr_("O", "U", "N", &m, &n, a, &lda, work);
        float inf_norm = slantr_("I", "U", "N", &m, &n, a, &lda, work);
        float fro_norm = slantr_("F", "U", "N", &m, &n, a, &lda, work);

        if (float_equal(max_norm, 5.0f, 1e-5f) && float_equal(one_norm, 9.0f, 1e-5f) &&
            float_equal(inf_norm, 7.0f, 1e-5f) && float_equal(fro_norm, sqrtf(59.0f), 1e-5f)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f O=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_dlantr_unit_diagonal(void) {
    printf("  Test: DLANTR unit diagonal ignores stored diagonal... ");
    total_tests++;
    {
        int m = 3;
        int n = 3;
        int lda = 3;
        double work[3] = {0.0, 0.0, 0.0};
        double a[] = {9.0, -2.0, 3.0, 0.0, 8.0, -4.0, 0.0, 0.0, 7.0};
        double max_norm = dlantr_("m", "l", "u", &m, &n, a, &lda, work);
        double one_norm = dlantr_("1", "L", "U", &m, &n, a, &lda, work);
        double inf_norm = dlantr_("I", "L", "U", &m, &n, a, &lda, work);
        double fro_norm = dlantr_("E", "L", "U", &m, &n, a, &lda, work);

        if (double_equal(max_norm, 4.0, 1e-12) && double_equal(one_norm, 6.0, 1e-12) &&
            double_equal(inf_norm, 8.0, 1e-12) && double_equal(fro_norm, sqrt(32.0), 1e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f 1=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_slantb_upper_norms(void) {
    printf("  Test: SLANTB upper norms... ");
    total_tests++;
    {
        int n = 4;
        int k = 1;
        int ldab = 2;
        float ab[] = {0.0F, 2.0F, 4.0F, 5.0F, -2.0F, -1.0F, 6.0F, 3.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float max_norm = slantb_("M", "U", "N", &n, &k, ab, &ldab, work);
        float one_norm = slantb_("O", "U", "N", &n, &k, ab, &ldab, work);
        float inf_norm = slantb_("I", "U", "N", &n, &k, ab, &ldab, work);
        float fro_norm = slantb_("F", "U", "N", &n, &k, ab, &ldab, work);

        if (float_equal(max_norm, 6.0F, 1.0e-5F) && float_equal(one_norm, 9.0F, 1.0e-5F) &&
            float_equal(inf_norm, 7.0F, 1.0e-5F) && float_equal(fro_norm, sqrtf(95.0F), 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f O=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_dlantb_lower_unit_diagonal(void) {
    printf("  Test: DLANTB unit diagonal ignores stored diagonal... ");
    total_tests++;
    {
        int n = 4;
        int k = 1;
        int ldab = 2;
        double ab[] = {9.0, 4.0, 8.0, -2.0, 7.0, 6.0, 5.0, 0.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};
        double max_norm = dlantb_("m", "l", "u", &n, &k, ab, &ldab, work);
        double one_norm = dlantb_("o", "l", "u", &n, &k, ab, &ldab, work);
        double inf_norm = dlantb_("i", "l", "u", &n, &k, ab, &ldab, work);
        double fro_norm = dlantb_("e", "l", "u", &n, &k, ab, &ldab, work);

        if (double_equal(max_norm, 6.0, 1.0e-12) && double_equal(one_norm, 7.0, 1.0e-12) &&
            double_equal(inf_norm, 7.0, 1.0e-12) && double_equal(fro_norm, sqrt(60.0), 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f O=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_clantb_unit_diagonal(void) {
    printf("  Test: CLANTB unit diagonal ignores stored diagonal... ");
    total_tests++;
    {
        int n = 4;
        int k = 1;
        int ldab = 2;
        float _Complex ab[] = {9.0F + (9.0F * _Complex_I),  1.0F + (2.0F * _Complex_I), 8.0F - (8.0F * _Complex_I),
                               -3.0F + (4.0F * _Complex_I), 7.0F + (1.0F * _Complex_I), 2.0F - (1.0F * _Complex_I),
                               5.0F + (0.0F * _Complex_I),  0.0F + (0.0F * _Complex_I)};
        float rwork[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float max_norm = clantb_("m", "l", "u", &n, &k, ab, &ldab, rwork);
        float one_norm = clantb_("1", "L", "U", &n, &k, ab, &ldab, rwork);
        float inf_norm = clantb_("I", "L", "U", &n, &k, ab, &ldab, rwork);
        float fro_norm = clantb_("E", "L", "U", &n, &k, ab, &ldab, rwork);

        if (float_equal(max_norm, 5.0F, 1.0e-5F) && float_equal(one_norm, 6.0F, 1.0e-5F) &&
            float_equal(inf_norm, 6.0F, 1.0e-5F) && float_equal(fro_norm, sqrtf(39.0F), 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f 1=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_zlantb_upper_norms(void) {
    printf("  Test: ZLANTB upper norms... ");
    total_tests++;
    {
        int n = 4;
        int k = 1;
        int ldab = 2;
        double _Complex ab[] = {0.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I),  1.0 + (2.0 * _Complex_I),
                                3.0 - (4.0 * _Complex_I), -2.0 + (0.0 * _Complex_I), -1.0 + (0.0 * _Complex_I),
                                4.0 - (3.0 * _Complex_I), -8.0 + (6.0 * _Complex_I)};
        double rwork[4] = {0.0, 0.0, 0.0, 0.0};
        double max_norm = zlantb_("M", "U", "N", &n, &k, ab, &ldab, rwork);
        double one_norm = zlantb_("1", "U", "N", &n, &k, ab, &ldab, rwork);
        double inf_norm = zlantb_("I", "U", "N", &n, &k, ab, &ldab, rwork);
        double fro_norm = zlantb_("F", "U", "N", &n, &k, ab, &ldab, rwork);

        if (double_equal(max_norm, 10.0, 1.0e-12) && double_equal(one_norm, 15.0, 1.0e-12) &&
            double_equal(inf_norm, 10.0, 1.0e-12) && double_equal(fro_norm, sqrt(164.0), 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f 1=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_slantp_upper_norms(void) {
    printf("  Test: SLANTP upper norms... ");
    total_tests++;
    {
        int n = 3;
        float ap[] = {2.0F, -3.0F, 5.0F, 4.0F, -1.0F, 6.0F};
        float work[3] = {0.0F, 0.0F, 0.0F};
        float max_norm = slantp_("M", "U", "N", &n, ap, work);
        float one_norm = slantp_("O", "U", "N", &n, ap, work);
        float inf_norm = slantp_("I", "U", "N", &n, ap, work);
        float fro_norm = slantp_("F", "U", "N", &n, ap, work);

        if (float_equal(max_norm, 6.0F, 1.0e-5F) && float_equal(one_norm, 11.0F, 1.0e-5F) &&
            float_equal(inf_norm, 9.0F, 1.0e-5F) && float_equal(fro_norm, sqrtf(91.0F), 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f O=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_dlantp_upper_norms(void) {
    printf("  Test: DLANTP upper norms... ");
    total_tests++;
    {
        int n = 3;
        double ap[] = {2.0, -3.0, 5.0, 4.0, -1.0, 6.0};
        double work[3] = {0.0, 0.0, 0.0};
        double max_norm = dlantp_("M", "U", "N", &n, ap, work);
        double one_norm = dlantp_("O", "U", "N", &n, ap, work);
        double inf_norm = dlantp_("I", "U", "N", &n, ap, work);
        double fro_norm = dlantp_("F", "U", "N", &n, ap, work);

        if (double_equal(max_norm, 6.0, 1.0e-12) && double_equal(one_norm, 11.0, 1.0e-12) &&
            double_equal(inf_norm, 9.0, 1.0e-12) && double_equal(fro_norm, sqrt(91.0), 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f O=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_clantp_unit_diagonal(void) {
    printf("  Test: CLANTP unit diagonal ignores stored diagonal... ");
    total_tests++;
    {
        int n = 3;
        float _Complex ap[] = {9.0F + (9.0F * _Complex_I), 1.0F + (2.0F * _Complex_I), -3.0F + (4.0F * _Complex_I),
                               8.0F - (8.0F * _Complex_I), 2.0F - (1.0F * _Complex_I), 7.0F + (1.0F * _Complex_I)};
        float rwork[3] = {0.0F, 0.0F, 0.0F};
        float max_norm = clantp_("m", "l", "u", &n, ap, rwork);
        float one_norm = clantp_("1", "L", "U", &n, ap, rwork);
        float inf_norm = clantp_("I", "L", "U", &n, ap, rwork);
        float fro_norm = clantp_("E", "L", "U", &n, ap, rwork);

        if (float_equal(max_norm, 5.0F, 1.0e-5F) && float_equal(one_norm, 8.23606798F, 5.0e-5F) &&
            float_equal(inf_norm, 8.23606798F, 5.0e-5F) && float_equal(fro_norm, sqrtf(38.0F), 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f 1=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_zlantp_unit_diagonal(void) {
    printf("  Test: ZLANTP unit diagonal ignores stored diagonal... ");
    total_tests++;
    {
        int n = 3;
        double _Complex ap[] = {9.0 + (9.0 * _Complex_I), 1.0 + (2.0 * _Complex_I), -3.0 + (4.0 * _Complex_I),
                                8.0 - (8.0 * _Complex_I), 2.0 - (1.0 * _Complex_I), 7.0 + (1.0 * _Complex_I)};
        double rwork[3] = {0.0, 0.0, 0.0};
        double max_norm = zlantp_("m", "l", "u", &n, ap, rwork);
        double one_norm = zlantp_("1", "L", "U", &n, ap, rwork);
        double inf_norm = zlantp_("I", "L", "U", &n, ap, rwork);
        double fro_norm = zlantp_("E", "L", "U", &n, ap, rwork);

        if (double_equal(max_norm, 5.0, 1.0e-12) && double_equal(one_norm, 8.2360679774997898, 1.0e-12) &&
            double_equal(inf_norm, 8.2360679774997898, 1.0e-12) && double_equal(fro_norm, sqrt(38.0), 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f 1=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_slacon_iterative_estimate(void) {
    printf("  Test: SLACON iterative estimate... ");
    total_tests++;
    {
        int n = 2;
        float v[2] = {0.0F, 0.0F};
        float x[2] = {0.0F, 0.0F};
        float est = -1.0F;
        int kase = 0;

        slacon_(&n, v, x, &est, &kase);
        v[0] = 3.0F;
        v[1] = 4.0F;
        slacon_(&n, v, x, &est, &kase);

        if (kase == 2 && float_equal(est, 5.0F, 1.0e-5F) && float_equal(x[0], 0.70710678F, 1.0e-5F) &&
            float_equal(x[1], 0.70710678F, 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (kase=%d est=%.6f x=[%.6f, %.6f])\n", kase, est, x[0], x[1]);
            failed_tests++;
        }
    }
}

static void test_dlacon_iterative_estimate(void) {
    printf("  Test: DLACON iterative estimate... ");
    total_tests++;
    {
        int n = 2;
        double v[2] = {0.0, 0.0};
        double x[2] = {0.0, 0.0};
        double est = -1.0;
        int kase = 0;

        dlacon_(&n, v, x, &est, &kase);
        v[0] = 3.0;
        v[1] = 4.0;
        dlacon_(&n, v, x, &est, &kase);

        if (kase == 2 && double_equal(est, 5.0, 1.0e-12) && double_equal(x[0], 0.7071067811865475, 1.0e-12) &&
            double_equal(x[1], 0.7071067811865475, 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (kase=%d est=%.10f x=[%.10f, %.10f])\n", kase, est, x[0], x[1]);
            failed_tests++;
        }
    }
}

static void test_clacon_iterative_estimate(void) {
    printf("  Test: CLACON iterative estimate... ");
    total_tests++;
    {
        int n = 2;
        float _Complex v[2] = {(0.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I))};
        float _Complex x[2] = {(0.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I))};
        float est = -1.0F;
        int kase = 0;

        clacon_(&n, v, x, &est, &kase);
        v[0] = 3.0F + (4.0F * _Complex_I);
        clacon_(&n, v, x, &est, &kase);

        if (kase == 2 && float_equal(est, 5.0F, 1.0e-5F) && float_equal(crealf(x[0]), 0.70710678F, 1.0e-5F) &&
            float_equal(cimagf(x[0]), 0.0F, 1.0e-5F) && float_equal(crealf(x[1]), 0.70710678F, 1.0e-5F) &&
            float_equal(cimagf(x[1]), 0.0F, 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (kase=%d est=%.6f x0=(%.6f, %.6f) x1=(%.6f, %.6f))\n", kase, est, crealf(x[0]), cimagf(x[0]),
                   crealf(x[1]), cimagf(x[1]));
            failed_tests++;
        }
    }
}

static void test_zlacon_iterative_estimate(void) {
    printf("  Test: ZLACON iterative estimate... ");
    total_tests++;
    {
        int n = 2;
        double v[4] = {0.0, 0.0, 0.0, 0.0};
        double x[4] = {0.0, 0.0, 0.0, 0.0};
        double est = -1.0;
        int kase = 0;

        zlacon_(&n, v, x, &est, &kase);
        v[0] = 3.0;
        v[1] = 4.0;
        zlacon_(&n, v, x, &est, &kase);

        if (kase == 2 && double_equal(est, 5.0, 1.0e-12) && double_equal(x[0], 0.6, 1.0e-12) &&
            double_equal(x[1], 0.8, 1.0e-12) && double_equal(x[2], 1.0, 1.0e-12) && double_equal(x[3], 0.0, 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (kase=%d est=%.10f x=[%.10f, %.10f, %.10f, %.10f])\n", kase, est, x[0], x[1], x[2], x[3]);
            failed_tests++;
        }
    }
}

static void test_clantr_upper_norms(void) {
    printf("  Test: CLANTR upper norms... ");
    total_tests++;
    {
        int m = 3;
        int n = 3;
        int lda = 3;
        float work[3] = {0.0F, 0.0F, 0.0F};
        float _Complex a[] = {2.0F + 0.0F * _Complex_I,  0.0F + 0.0F * _Complex_I,  0.0F + 0.0F * _Complex_I,
                              -1.0F + 2.0F * _Complex_I, 3.0F - 4.0F * _Complex_I,  0.0F + 0.0F * _Complex_I,
                              1.0F - 1.0F * _Complex_I,  -2.0F + 0.0F * _Complex_I, -6.0F + 8.0F * _Complex_I};
        float max_norm = clantr_("M", "U", "N", &m, &n, a, &lda, work);
        float one_norm = clantr_("O", "U", "N", &m, &n, a, &lda, work);
        float inf_norm = clantr_("I", "U", "N", &m, &n, a, &lda, work);
        float fro_norm = clantr_("F", "U", "N", &m, &n, a, &lda, work);

        if (float_equal(max_norm, 10.0F, 1.0e-5F) && float_equal(one_norm, 13.41421356F, 5.0e-5F) &&
            float_equal(inf_norm, 10.0F, 1.0e-5F) && float_equal(fro_norm, sqrtf(140.0F), 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f O=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_zlantr_unit_diagonal(void) {
    printf("  Test: ZLANTR unit diagonal ignores stored diagonal... ");
    total_tests++;
    {
        int m = 3;
        int n = 3;
        int lda = 3;
        double work[3] = {0.0, 0.0, 0.0};
        double _Complex a[] = {9.0 + 9.0 * _Complex_I, 1.0 + 2.0 * _Complex_I, -3.0 + 4.0 * _Complex_I,
                               0.0 + 0.0 * _Complex_I, 8.0 - 8.0 * _Complex_I, 2.0 - 1.0 * _Complex_I,
                               0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I, 7.0 + 1.0 * _Complex_I};
        double max_norm = zlantr_("m", "l", "u", &m, &n, a, &lda, work);
        double one_norm = zlantr_("1", "L", "U", &m, &n, a, &lda, work);
        double inf_norm = zlantr_("I", "L", "U", &m, &n, a, &lda, work);
        double fro_norm = zlantr_("E", "L", "U", &m, &n, a, &lda, work);

        if (double_equal(max_norm, 5.0, 1.0e-12) && double_equal(one_norm, 8.2360679774997898, 1.0e-12) &&
            double_equal(inf_norm, 8.2360679774997898, 1.0e-12) && double_equal(fro_norm, sqrt(38.0), 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f 1=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

/* ========== CLANGE Tests ========== */

static void test_clange_max_norm(void) {
    printf("  Test: CLANGE Max Norm... ");
    total_tests++;
    float _Complex A[] = {1.0f + 1.0fi, 2.0f + 0.0fi, 0.0f + 3.0fi, 2.0f + 1.0fi};
    float result = clange_(&(char){'M'}, &(int){2}, &(int){2}, A, &(int){2}, NULL);
    float expected = 3.0f;
    if (float_equal(result, expected, 1e-5f)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.6f, expected %.6f)\n", result, expected); failed_tests++; }
}

static void test_clange_frobenius_norm(void) {
    printf("  Test: CLANGE Frobenius Norm... ");
    total_tests++;
    float _Complex A[] = {1.0f + 1.0fi, 2.0f + 0.0fi, 0.0f + 3.0fi, 2.0f + 1.0fi};
    float result = clange_(&(char){'F'}, &(int){2}, &(int){2}, A, &(int){2}, NULL);
    float expected = sqrtf(20.0f);
    if (float_equal(result, expected, 1e-5f)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.6f, expected %.6f)\n", result, expected); failed_tests++; }
}

static void test_clange_one_norm(void) {
    printf("  Test: CLANGE One Norm... ");
    total_tests++;
    float _Complex A[] = {1.0f + 1.0fi, 2.0f + 0.0fi, 0.0f + 3.0fi, 2.0f + 1.0fi, 1.0f, 1.0f};
    float result = clange_(&(char){'O'}, &(int){2}, &(int){3}, A, &(int){2}, NULL);
    float expected = 3.0f + sqrtf(5.0f);
    if (float_equal(result, expected, 1e-4f)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.6f, expected %.6f)\n", result, expected); failed_tests++; }
}

static void test_clange_inf_norm(void) {
    printf("  Test: CLANGE Infinity Norm... ");
    total_tests++;
    float _Complex A[] = {1.0f + 1.0fi, 2.0f + 0.0fi, 0.0f + 3.0fi, 2.0f + 1.0fi};
    float result = clange_(&(char){'I'}, &(int){2}, &(int){2}, A, &(int){2}, NULL);
    float expected = sqrtf(2.0f) + 3.0f;
    if (float_equal(result, expected, 1e-4f)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.6f, expected %.6f)\n", result, expected); failed_tests++; }
}

/* ========== ZLANGE Tests ========== */

static void test_zlange_max_norm(void) {
    printf("  Test: ZLANGE Max Norm... ");
    total_tests++;
    double _Complex A[] = {1.0 + 1.0i, 2.0 + 0.0i, 0.0 + 3.0i, 2.0 + 1.0i};
    double result = zlange_(&(char){'M'}, &(int){2}, &(int){2}, A, &(int){2}, NULL);
    double expected = 3.0;
    if (double_equal(result, expected, 1e-10)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.10f, expected %.10f)\n", result, expected); failed_tests++; }
}

static void test_zlange_frobenius_norm(void) {
    printf("  Test: ZLANGE Frobenius Norm... ");
    total_tests++;
    double _Complex A[] = {1.0 + 1.0i, 2.0 + 0.0i, 0.0 + 3.0i, 2.0 + 1.0i};
    double result = zlange_(&(char){'F'}, &(int){2}, &(int){2}, A, &(int){2}, NULL);
    double expected = sqrt(20.0);
    if (double_equal(result, expected, 1e-10)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.10f, expected %.10f)\n", result, expected); failed_tests++; }
}

static void test_zlange_one_norm(void) {
    printf("  Test: ZLANGE One Norm... ");
    total_tests++;
    double _Complex A[] = {1.0 + 1.0i, 2.0 + 0.0i, 0.0 + 3.0i, 2.0 + 1.0i, 1.0, 1.0};
    double result = zlange_(&(char){'O'}, &(int){2}, &(int){3}, A, &(int){2}, NULL);
    double expected = 3.0 + sqrt(5.0);
    if (double_equal(result, expected, 1e-10)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.10f, expected %.10f)\n", result, expected); failed_tests++; }
}

static void test_zlange_inf_norm(void) {
    printf("  Test: ZLANGE Infinity Norm... ");
    total_tests++;
    double _Complex A[] = {1.0 + 1.0i, 2.0 + 0.0i, 0.0 + 3.0i, 2.0 + 1.0i};
    double result = zlange_(&(char){'I'}, &(int){2}, &(int){2}, A, &(int){2}, NULL);
    double expected = sqrt(2.0) + 3.0;
    if (double_equal(result, expected, 1e-10)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.10f, expected %.10f)\n", result, expected); failed_tests++; }
}

static void test_slangb_norms(void) {
    printf("  Test: SLANGB mixed band norms... ");
    total_tests++;
    {
        int n = 4;
        int kl = 1;
        int ku = 2;
        int ldab = 4;
        float ab[] = {0.0F, 0.0F, 3.0F, 8.0F, 0.0F, -2.0F, -6.0F, -4.0F,
                      1.0F, 5.0F, 7.0F, 9.0F, 4.0F, -1.0F, 2.0F,  0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float max_norm = slangb_("M", &n, &kl, &ku, ab, &ldab, work);
        float one_norm = slangb_("O", &n, &kl, &ku, ab, &ldab, work);
        float inf_norm = slangb_("I", &n, &kl, &ku, ab, &ldab, work);
        float fro_norm = slangb_("E", &n, &kl, &ku, ab, &ldab, work);

        if (float_equal(max_norm, 9.0F, 1.0e-5F) && float_equal(one_norm, 22.0F, 1.0e-5F) &&
            float_equal(inf_norm, 23.0F, 1.0e-5F) && float_equal(fro_norm, sqrtf(306.0F), 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f O=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_dlangb_norms(void) {
    printf("  Test: DLANGB mixed band norms... ");
    total_tests++;
    {
        int n = 4;
        int kl = 1;
        int ku = 2;
        int ldab = 4;
        double ab[] = {0.0, 0.0, 3.0, 8.0, 0.0, -2.0, -6.0, -4.0, 1.0, 5.0, 7.0, 9.0, 4.0, -1.0, 2.0, 0.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};
        double max_norm = dlangb_("M", &n, &kl, &ku, ab, &ldab, work);
        double one_norm = dlangb_("O", &n, &kl, &ku, ab, &ldab, work);
        double inf_norm = dlangb_("I", &n, &kl, &ku, ab, &ldab, work);
        double fro_norm = dlangb_("E", &n, &kl, &ku, ab, &ldab, work);

        if (double_equal(max_norm, 9.0, 1.0e-12) && double_equal(one_norm, 22.0, 1.0e-12) &&
            double_equal(inf_norm, 23.0, 1.0e-12) && double_equal(fro_norm, sqrt(306.0), 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f O=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_clangb_norms(void) {
    printf("  Test: CLANGB mixed band norms... ");
    total_tests++;
    {
        int n = 4;
        int kl = 1;
        int ku = 2;
        int ldab = 4;
        float _Complex ab[] = {0.0F + (0.0F * _Complex_I),  0.0F + (0.0F * _Complex_I),  8.0F + (6.0F * _Complex_I),
                               7.0F + (24.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),  -2.0F + (0.0F * _Complex_I),
                               0.0F - (3.0F * _Complex_I),  0.0F + (4.0F * _Complex_I),  3.0F + (4.0F * _Complex_I),
                               0.0F + (5.0F * _Complex_I),  5.0F + (12.0F * _Complex_I), 9.0F + (12.0F * _Complex_I),
                               4.0F + (0.0F * _Complex_I),  1.0F + (0.0F * _Complex_I),  -4.0F + (3.0F * _Complex_I),
                               0.0F + (0.0F * _Complex_I)};
        float rwork[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float max_norm = clangb_("M", &n, &kl, &ku, ab, &ldab, rwork);
        float one_norm = clangb_("O", &n, &kl, &ku, ab, &ldab, rwork);
        float inf_norm = clangb_("I", &n, &kl, &ku, ab, &ldab, rwork);
        float fro_norm = clangb_("E", &n, &kl, &ku, ab, &ldab, rwork);

        if (float_equal(max_norm, 25.0F, 1.0e-5F) && float_equal(one_norm, 38.0F, 1.0e-5F) &&
            float_equal(inf_norm, 37.0F, 1.0e-5F) && float_equal(fro_norm, sqrtf(1240.0F), 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f O=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_zlangb_norms(void) {
    printf("  Test: ZLANGB mixed band norms... ");
    total_tests++;
    {
        int n = 4;
        int kl = 1;
        int ku = 2;
        int ldab = 4;
        double _Complex ab[] = {
            0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),  8.0 + (6.0 * _Complex_I),  7.0 + (24.0 * _Complex_I),
            0.0 + (0.0 * _Complex_I), -2.0 + (0.0 * _Complex_I), 0.0 - (3.0 * _Complex_I),  0.0 + (4.0 * _Complex_I),
            3.0 + (4.0 * _Complex_I), 0.0 + (5.0 * _Complex_I),  5.0 + (12.0 * _Complex_I), 9.0 + (12.0 * _Complex_I),
            4.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I),  -4.0 + (3.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};
        double rwork[4] = {0.0, 0.0, 0.0, 0.0};
        double max_norm = zlangb_("M", &n, &kl, &ku, ab, &ldab, rwork);
        double one_norm = zlangb_("O", &n, &kl, &ku, ab, &ldab, rwork);
        double inf_norm = zlangb_("I", &n, &kl, &ku, ab, &ldab, rwork);
        double fro_norm = zlangb_("E", &n, &kl, &ku, ab, &ldab, rwork);

        if (double_equal(max_norm, 25.0, 1.0e-12) && double_equal(one_norm, 38.0, 1.0e-12) &&
            double_equal(inf_norm, 37.0, 1.0e-12) && double_equal(fro_norm, sqrt(1240.0), 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f O=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_slangt_norms(void) {
    printf("  Test: SLANGT tridiagonal norms... ");
    total_tests++;
    {
        int n = 3;
        float dl[] = {8.0F, 1.0F};
        float d[] = {2.0F, 3.0F, 4.0F};
        float du[] = {5.0F, 7.0F};
        float max_norm = slangt_("M", &n, dl, d, du);
        float one_norm = slangt_("O", &n, dl, d, du);
        float inf_norm = slangt_("I", &n, dl, d, du);
        float fro_norm = slangt_("E", &n, dl, d, du);

        if (float_equal(max_norm, 8.0F, 1.0e-5F) && float_equal(one_norm, 11.0F, 1.0e-5F) &&
            float_equal(inf_norm, 18.0F, 1.0e-5F) && float_equal(fro_norm, sqrtf(168.0F), 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f O=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_dlangt_norms(void) {
    printf("  Test: DLANGT tridiagonal norms... ");
    total_tests++;
    {
        int n = 3;
        double dl[] = {8.0, 1.0};
        double d[] = {2.0, 3.0, 4.0};
        double du[] = {5.0, 7.0};
        double max_norm = dlangt_("m", &n, dl, d, du);
        double one_norm = dlangt_("1", &n, dl, d, du);
        double inf_norm = dlangt_("i", &n, dl, d, du);
        double fro_norm = dlangt_("F", &n, dl, d, du);

        if (double_equal(max_norm, 8.0, 1.0e-12) && double_equal(one_norm, 11.0, 1.0e-12) &&
            double_equal(inf_norm, 18.0, 1.0e-12) && double_equal(fro_norm, sqrt(168.0), 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f O=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_clangt_norms(void) {
    printf("  Test: CLANGT tridiagonal norms... ");
    total_tests++;
    {
        int n = 3;
        float _Complex dl[] = {8.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I)};
        float _Complex d[] = {2.0F + (0.0F * _Complex_I), 3.0F + (4.0F * _Complex_I), 4.0F + (0.0F * _Complex_I)};
        float _Complex du[] = {5.0F + (0.0F * _Complex_I), 0.0F + (7.0F * _Complex_I)};
        float max_norm = clangt_("M", &n, dl, d, du);
        float one_norm = clangt_("o", &n, dl, d, du);
        float inf_norm = clangt_("I", &n, dl, d, du);
        float fro_norm = clangt_("E", &n, dl, d, du);

        if (float_equal(max_norm, 8.0F, 1.0e-5F) && float_equal(one_norm, 11.0F, 1.0e-5F) &&
            float_equal(inf_norm, 20.0F, 1.0e-5F) && float_equal(fro_norm, sqrtf(184.0F), 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f O=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_zlangt_norms(void) {
    printf("  Test: ZLANGT tridiagonal norms... ");
    total_tests++;
    {
        int n = 3;
        double _Complex dl[] = {8.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I)};
        double _Complex d[] = {2.0 + (0.0 * _Complex_I), 3.0 + (4.0 * _Complex_I), 4.0 + (0.0 * _Complex_I)};
        double _Complex du[] = {5.0 + (0.0 * _Complex_I), 0.0 + (7.0 * _Complex_I)};
        double max_norm = zlangt_("M", &n, dl, d, du);
        double one_norm = zlangt_("1", &n, dl, d, du);
        double inf_norm = zlangt_("i", &n, dl, d, du);
        double fro_norm = zlangt_("f", &n, dl, d, du);

        if (double_equal(max_norm, 8.0, 1.0e-12) && double_equal(one_norm, 11.0, 1.0e-12) &&
            double_equal(inf_norm, 20.0, 1.0e-12) && double_equal(fro_norm, sqrt(184.0), 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f O=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_slansb_norms(void) {
    printf("  Test: SLANSB symmetric band norms... ");
    total_tests++;
    {
        char uplo = 'U';
        int n = 3;
        int k = 1;
        int ldab = 2;
        float ab[] = {0.0F, 1.0F, 2.0F, 5.0F, 3.0F, 6.0F};
        float work[3] = {0.0F, 0.0F, 0.0F};
        float max_norm = slansb_("M", &uplo, &n, &k, ab, &ldab, work);
        float one_norm = slansb_("O", &uplo, &n, &k, ab, &ldab, work);
        float inf_norm = slansb_("I", &uplo, &n, &k, ab, &ldab, work);
        float fro_norm = slansb_("F", &uplo, &n, &k, ab, &ldab, work);

        if (float_equal(max_norm, 6.0F, 1.0e-5F) && float_equal(one_norm, 10.0F, 1.0e-5F) &&
            float_equal(inf_norm, 10.0F, 1.0e-5F) && float_equal(fro_norm, sqrtf(88.0F), 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f O=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_dlansb_norms(void) {
    printf("  Test: DLANSB symmetric band norms... ");
    total_tests++;
    {
        char uplo = 'L';
        int n = 3;
        int k = 1;
        int ldab = 2;
        double ab[] = {1.0, 2.0, 5.0, 3.0, 6.0, 0.0};
        double work[3] = {0.0, 0.0, 0.0};
        double max_norm = dlansb_("m", &uplo, &n, &k, ab, &ldab, work);
        double one_norm = dlansb_("1", &uplo, &n, &k, ab, &ldab, work);
        double inf_norm = dlansb_("i", &uplo, &n, &k, ab, &ldab, work);
        double fro_norm = dlansb_("E", &uplo, &n, &k, ab, &ldab, work);

        if (double_equal(max_norm, 6.0, 1.0e-12) && double_equal(one_norm, 10.0, 1.0e-12) &&
            double_equal(inf_norm, 10.0, 1.0e-12) && double_equal(fro_norm, sqrt(88.0), 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f O=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_clansb_norms(void) {
    printf("  Test: CLANSB symmetric band norms... ");
    total_tests++;
    {
        char uplo = 'U';
        int n = 3;
        int k = 1;
        int ldab = 2;
        float _Complex ab[] = {0.0F + (0.0F * _Complex_I),  3.0F + (4.0F * _Complex_I), 8.0F + (0.0F * _Complex_I),
                               5.0F + (12.0F * _Complex_I), 0.0F + (7.0F * _Complex_I), 6.0F + (0.0F * _Complex_I)};
        float work[3] = {0.0F, 0.0F, 0.0F};
        float max_norm = clansb_("M", &uplo, &n, &k, ab, &ldab, work);
        float one_norm = clansb_("o", &uplo, &n, &k, ab, &ldab, work);
        float inf_norm = clansb_("I", &uplo, &n, &k, ab, &ldab, work);
        float fro_norm = clansb_("F", &uplo, &n, &k, ab, &ldab, work);

        if (float_equal(max_norm, 13.0F, 1.0e-5F) && float_equal(one_norm, 28.0F, 1.0e-5F) &&
            float_equal(inf_norm, 28.0F, 1.0e-5F) && float_equal(fro_norm, sqrtf(456.0F), 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f O=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_zlansb_norms(void) {
    printf("  Test: ZLANSB symmetric band norms... ");
    total_tests++;
    {
        char uplo = 'L';
        int n = 3;
        int k = 1;
        int ldab = 2;
        double _Complex ab[] = {3.0 + (4.0 * _Complex_I), 8.0 + (0.0 * _Complex_I), 5.0 + (12.0 * _Complex_I),
                                0.0 + (7.0 * _Complex_I), 6.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};
        double work[3] = {0.0, 0.0, 0.0};
        double max_norm = zlansb_("m", &uplo, &n, &k, ab, &ldab, work);
        double one_norm = zlansb_("1", &uplo, &n, &k, ab, &ldab, work);
        double inf_norm = zlansb_("i", &uplo, &n, &k, ab, &ldab, work);
        double fro_norm = zlansb_("e", &uplo, &n, &k, ab, &ldab, work);

        if (double_equal(max_norm, 13.0, 1.0e-12) && double_equal(one_norm, 28.0, 1.0e-12) &&
            double_equal(inf_norm, 28.0, 1.0e-12) && double_equal(fro_norm, sqrt(456.0), 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f O=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_slansp_norms(void) {
    printf("  Test: SLANSP symmetric packed norms... ");
    total_tests++;
    {
        char uplo = 'U';
        int n = 3;
        float ap[] = {1.0F, 2.0F, 5.0F, 0.0F, 3.0F, 6.0F};
        float work[3] = {0.0F, 0.0F, 0.0F};
        float max_norm = slansp_("M", &uplo, &n, ap, work);
        float one_norm = slansp_("O", &uplo, &n, ap, work);
        float inf_norm = slansp_("I", &uplo, &n, ap, work);
        float fro_norm = slansp_("F", &uplo, &n, ap, work);

        if (float_equal(max_norm, 6.0F, 1.0e-5F) && float_equal(one_norm, 10.0F, 1.0e-5F) &&
            float_equal(inf_norm, 10.0F, 1.0e-5F) && float_equal(fro_norm, sqrtf(88.0F), 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f O=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_dlansp_norms(void) {
    printf("  Test: DLANSP symmetric packed norms... ");
    total_tests++;
    {
        char uplo = 'L';
        int n = 3;
        double ap[] = {1.0, 2.0, 0.0, 5.0, 3.0, 6.0};
        double work[3] = {0.0, 0.0, 0.0};
        double max_norm = dlansp_("m", &uplo, &n, ap, work);
        double one_norm = dlansp_("1", &uplo, &n, ap, work);
        double inf_norm = dlansp_("i", &uplo, &n, ap, work);
        double fro_norm = dlansp_("E", &uplo, &n, ap, work);

        if (double_equal(max_norm, 6.0, 1.0e-12) && double_equal(one_norm, 10.0, 1.0e-12) &&
            double_equal(inf_norm, 10.0, 1.0e-12) && double_equal(fro_norm, sqrt(88.0), 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f O=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_clansp_norms(void) {
    printf("  Test: CLANSP symmetric packed norms... ");
    total_tests++;
    {
        char uplo = 'U';
        int n = 3;
        float _Complex ap[] = {3.0F + (4.0F * _Complex_I), 8.0F + (0.0F * _Complex_I), 5.0F + (12.0F * _Complex_I),
                               0.0F + (0.0F * _Complex_I), 0.0F + (7.0F * _Complex_I), 6.0F + (0.0F * _Complex_I)};
        float work[3] = {0.0F, 0.0F, 0.0F};
        float max_norm = clansp_("M", &uplo, &n, ap, work);
        float one_norm = clansp_("o", &uplo, &n, ap, work);
        float inf_norm = clansp_("I", &uplo, &n, ap, work);
        float fro_norm = clansp_("F", &uplo, &n, ap, work);

        if (float_equal(max_norm, 13.0F, 1.0e-5F) && float_equal(one_norm, 28.0F, 1.0e-5F) &&
            float_equal(inf_norm, 28.0F, 1.0e-5F) && float_equal(fro_norm, sqrtf(456.0F), 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f O=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_zlansp_norms(void) {
    printf("  Test: ZLANSP symmetric packed norms... ");
    total_tests++;
    {
        char uplo = 'L';
        int n = 3;
        double _Complex ap[] = {3.0 + (4.0 * _Complex_I),  8.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                5.0 + (12.0 * _Complex_I), 0.0 + (7.0 * _Complex_I), 6.0 + (0.0 * _Complex_I)};
        double work[3] = {0.0, 0.0, 0.0};
        double max_norm = zlansp_("m", &uplo, &n, ap, work);
        double one_norm = zlansp_("1", &uplo, &n, ap, work);
        double inf_norm = zlansp_("i", &uplo, &n, ap, work);
        double fro_norm = zlansp_("e", &uplo, &n, ap, work);

        if (double_equal(max_norm, 13.0, 1.0e-12) && double_equal(one_norm, 28.0, 1.0e-12) &&
            double_equal(inf_norm, 28.0, 1.0e-12) && double_equal(fro_norm, sqrt(456.0), 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f O=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_slansy_norms(void) {
    printf("  Test: SLANSY symmetric matrix norms... ");
    total_tests++;
    {
        int n = 2;
        int lda = 2;
        float a[] = {1.0F, 0.0F, 2.0F, 4.0F};
        float work[2] = {0.0F, 0.0F};
        float max_norm = slansy_("M", "U", &n, a, &lda, work);
        float one_norm = slansy_("1", "U", &n, a, &lda, work);
        float inf_norm = slansy_("I", "U", &n, a, &lda, work);
        float fro_norm = slansy_("F", "U", &n, a, &lda, work);

        if (float_equal(max_norm, 4.0F, 1.0e-5F) && float_equal(one_norm, 6.0F, 1.0e-5F) &&
            float_equal(inf_norm, 6.0F, 1.0e-5F) && float_equal(fro_norm, 5.0F, 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f O=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_dlansy_norms(void) {
    printf("  Test: DLANSY symmetric matrix norms... ");
    total_tests++;
    {
        int n = 3;
        int lda = 3;
        double a[] = {2.0, 0.0, 0.0, -1.0, 5.0, 0.0, 3.0, -2.0, 1.0};
        double work[3] = {0.0, 0.0, 0.0};
        double max_norm = dlansy_("m", "U", &n, a, &lda, work);
        double one_norm = dlansy_("O", "U", &n, a, &lda, work);
        double inf_norm = dlansy_("i", "U", &n, a, &lda, work);
        double fro_norm = dlansy_("E", "U", &n, a, &lda, work);

        if (double_equal(max_norm, 5.0, 1.0e-12) && double_equal(one_norm, 8.0, 1.0e-12) &&
            double_equal(inf_norm, 8.0, 1.0e-12) && double_equal(fro_norm, sqrt(58.0), 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f O=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_clansy_norms(void) {
    printf("  Test: CLANSY symmetric matrix norms... ");
    total_tests++;
    {
        int n = 2;
        int lda = 2;
        float work[2] = {0.0F, 0.0F};
        float _Complex a[] = {1.0F + (1.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 2.0F + (3.0F * _Complex_I),
                              4.0F - (1.0F * _Complex_I)};
        float max_norm = clansy_("M", "U", &n, a, &lda, work);
        float one_norm = clansy_("o", "U", &n, a, &lda, work);
        float inf_norm = clansy_("I", "U", &n, a, &lda, work);
        float fro_norm = clansy_("F", "U", &n, a, &lda, work);

        if (float_equal(max_norm, sqrtf(17.0F), 1.0e-5F) &&
            float_equal(one_norm, sqrtf(13.0F) + sqrtf(17.0F), 1.0e-5F) &&
            float_equal(inf_norm, sqrtf(13.0F) + sqrtf(17.0F), 1.0e-5F) &&
            float_equal(fro_norm, sqrtf(45.0F), 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f O=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_zlansy_norms(void) {
    printf("  Test: ZLANSY symmetric matrix norms... ");
    total_tests++;
    {
        int n = 2;
        int lda = 2;
        double work[2] = {0.0, 0.0};
        double _Complex a[] = {1.0 + (1.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 2.0 + (3.0 * _Complex_I),
                               4.0 - (1.0 * _Complex_I)};
        double max_norm = zlansy_("m", "U", &n, a, &lda, work);
        double one_norm = zlansy_("1", "U", &n, a, &lda, work);
        double inf_norm = zlansy_("i", "U", &n, a, &lda, work);
        double fro_norm = zlansy_("e", "U", &n, a, &lda, work);

        if (double_equal(max_norm, sqrt(17.0), 1.0e-12) && double_equal(one_norm, sqrt(13.0) + sqrt(17.0), 1.0e-12) &&
            double_equal(inf_norm, sqrt(13.0) + sqrt(17.0), 1.0e-12) && double_equal(fro_norm, sqrt(45.0), 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f O=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_slanhe_norms(void) {
    printf("  Test: SLANHE Hermitian matrix norms... ");
    total_tests++;
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        float a[] = {1.0F, 99.0F, 2.0F, 4.0F};
        float work[2] = {0.0F, 0.0F};
        float max_norm = slanhe_("M", &uplo, &n, a, &lda, work);
        float one_norm = slanhe_("1", &uplo, &n, a, &lda, work);
        float inf_norm = slanhe_("I", &uplo, &n, a, &lda, work);
        float fro_norm = slanhe_("F", &uplo, &n, a, &lda, work);

        if (float_equal(max_norm, 4.0F, 1.0e-5F) && float_equal(one_norm, 6.0F, 1.0e-5F) &&
            float_equal(inf_norm, 6.0F, 1.0e-5F) && float_equal(fro_norm, 5.0F, 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f O=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_dlanhe_norms(void) {
    printf("  Test: DLANHE Hermitian matrix norms... ");
    total_tests++;
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        double a[] = {1.0, 2.0, 99.0, 4.0};
        double work[2] = {0.0, 0.0};
        double max_norm = dlanhe_("m", &uplo, &n, a, &lda, work);
        double one_norm = dlanhe_("O", &uplo, &n, a, &lda, work);
        double inf_norm = dlanhe_("i", &uplo, &n, a, &lda, work);
        double fro_norm = dlanhe_("E", &uplo, &n, a, &lda, work);

        if (double_equal(max_norm, 4.0, 1.0e-12) && double_equal(one_norm, 6.0, 1.0e-12) &&
            double_equal(inf_norm, 6.0, 1.0e-12) && double_equal(fro_norm, 5.0, 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f O=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_clanhe_norms(void) {
    printf("  Test: CLANHE Hermitian matrix norms... ");
    total_tests++;
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        float _Complex a[] = {3.0F + (4.0F * _Complex_I), 99.0F + (99.0F * _Complex_I), 2.0F + (3.0F * _Complex_I),
                              4.0F - (1.0F * _Complex_I)};
        float work[2] = {0.0F, 0.0F};
        float max_norm = clanhe_("M", &uplo, &n, a, &lda, work);
        float one_norm = clanhe_("1", &uplo, &n, a, &lda, work);
        float inf_norm = clanhe_("I", &uplo, &n, a, &lda, work);
        float fro_norm = clanhe_("F", &uplo, &n, a, &lda, work);

        if (float_equal(max_norm, 4.0F, 1.0e-5F) && float_equal(one_norm, 4.0F + sqrtf(13.0F), 1.0e-5F) &&
            float_equal(inf_norm, 4.0F + sqrtf(13.0F), 1.0e-5F) && float_equal(fro_norm, sqrtf(51.0F), 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f O=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_zlanhe_norms(void) {
    printf("  Test: ZLANHE Hermitian matrix norms... ");
    total_tests++;
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        double _Complex a[] = {3.0 + (4.0 * _Complex_I), 2.0 + (3.0 * _Complex_I), 99.0 + (99.0 * _Complex_I),
                               4.0 - (1.0 * _Complex_I)};
        double work[2] = {0.0, 0.0};
        double max_norm = zlanhe_("m", &uplo, &n, a, &lda, work);
        double one_norm = zlanhe_("O", &uplo, &n, a, &lda, work);
        double inf_norm = zlanhe_("i", &uplo, &n, a, &lda, work);
        double fro_norm = zlanhe_("E", &uplo, &n, a, &lda, work);

        if (double_equal(max_norm, 4.0, 1.0e-12) && double_equal(one_norm, 4.0 + sqrt(13.0), 1.0e-12) &&
            double_equal(inf_norm, 4.0 + sqrt(13.0), 1.0e-12) && double_equal(fro_norm, sqrt(51.0), 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f O=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_clanhb_norms(void) {
    printf("  Test: CLANHB Hermitian band norms... ");
    total_tests++;
    {
        char uplo = 'U';
        int n = 2;
        int k = 1;
        int ldab = 2;
        float _Complex ab[] = {91.0F + (17.0F * _Complex_I), 3.0F + (4.0F * _Complex_I), 2.0F + (3.0F * _Complex_I),
                               4.0F - (1.0F * _Complex_I)};
        float work[2] = {0.0F, 0.0F};
        float max_norm = clanhb_("M", &uplo, &n, &k, ab, &ldab, work);
        float one_norm = clanhb_("1", &uplo, &n, &k, ab, &ldab, work);
        float inf_norm = clanhb_("I", &uplo, &n, &k, ab, &ldab, work);
        float fro_norm = clanhb_("F", &uplo, &n, &k, ab, &ldab, work);

        if (float_equal(max_norm, 4.0F, 1.0e-5F) && float_equal(one_norm, 4.0F + sqrtf(13.0F), 1.0e-5F) &&
            float_equal(inf_norm, 4.0F + sqrtf(13.0F), 1.0e-5F) && float_equal(fro_norm, sqrtf(51.0F), 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f O=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_zlanhb_norms(void) {
    printf("  Test: ZLANHB Hermitian band norms... ");
    total_tests++;
    {
        char uplo = 'L';
        int n = 2;
        int k = 1;
        int ldab = 2;
        double _Complex ab[] = {3.0 + (4.0 * _Complex_I), 2.0 + (3.0 * _Complex_I), 4.0 - (1.0 * _Complex_I),
                                91.0 + (17.0 * _Complex_I)};
        double work[2] = {0.0, 0.0};
        double max_norm = zlanhb_("m", &uplo, &n, &k, ab, &ldab, work);
        double one_norm = zlanhb_("O", &uplo, &n, &k, ab, &ldab, work);
        double inf_norm = zlanhb_("i", &uplo, &n, &k, ab, &ldab, work);
        double fro_norm = zlanhb_("E", &uplo, &n, &k, ab, &ldab, work);

        if (double_equal(max_norm, 4.0, 1.0e-12) && double_equal(one_norm, 4.0 + sqrt(13.0), 1.0e-12) &&
            double_equal(inf_norm, 4.0 + sqrt(13.0), 1.0e-12) && double_equal(fro_norm, sqrt(51.0), 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f O=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_clanhp_norms(void) {
    printf("  Test: CLANHP Hermitian packed norms... ");
    total_tests++;
    {
        char uplo = 'U';
        int n = 2;
        float _Complex ap[] = {3.0F + (4.0F * _Complex_I), 2.0F + (3.0F * _Complex_I), 4.0F - (1.0F * _Complex_I)};
        float work[2] = {0.0F, 0.0F};
        float max_norm = clanhp_("M", &uplo, &n, ap, work);
        float one_norm = clanhp_("1", &uplo, &n, ap, work);
        float inf_norm = clanhp_("I", &uplo, &n, ap, work);
        float fro_norm = clanhp_("F", &uplo, &n, ap, work);

        if (float_equal(max_norm, 4.0F, 1.0e-5F) && float_equal(one_norm, 4.0F + sqrtf(13.0F), 1.0e-5F) &&
            float_equal(inf_norm, 4.0F + sqrtf(13.0F), 1.0e-5F) && float_equal(fro_norm, sqrtf(51.0F), 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f O=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_zlanhp_norms(void) {
    printf("  Test: ZLANHP Hermitian packed norms... ");
    total_tests++;
    {
        char uplo = 'L';
        int n = 2;
        double _Complex ap[] = {3.0 + (4.0 * _Complex_I), 2.0 + (3.0 * _Complex_I), 4.0 - (1.0 * _Complex_I)};
        double work[2] = {0.0, 0.0};
        double max_norm = zlanhp_("m", &uplo, &n, ap, work);
        double one_norm = zlanhp_("O", &uplo, &n, ap, work);
        double inf_norm = zlanhp_("i", &uplo, &n, ap, work);
        double fro_norm = zlanhp_("E", &uplo, &n, ap, work);

        if (double_equal(max_norm, 4.0, 1.0e-12) && double_equal(one_norm, 4.0 + sqrt(13.0), 1.0e-12) &&
            double_equal(inf_norm, 4.0 + sqrt(13.0), 1.0e-12) && double_equal(fro_norm, sqrt(51.0), 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f O=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_slanst_norms(void) {
    printf("  Test: SLANST symmetric tridiagonal norms... ");
    total_tests++;
    {
        int n = 3;
        float d[] = {1.0F, 5.0F, 2.0F};
        float e[] = {3.0F, 4.0F};
        float max_norm = slanst_("M", &n, d, e);
        float one_norm = slanst_("1", &n, d, e);
        float inf_norm = slanst_("I", &n, d, e);
        float fro_norm = slanst_("F", &n, d, e);

        if (float_equal(max_norm, 5.0F, 1.0e-5F) && float_equal(one_norm, 12.0F, 1.0e-5F) &&
            float_equal(inf_norm, 12.0F, 1.0e-5F) && float_equal(fro_norm, sqrtf(80.0F), 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f O=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_dlanst_norms(void) {
    printf("  Test: DLANST symmetric tridiagonal norms... ");
    total_tests++;
    {
        int n = 3;
        double d[] = {1.0, 5.0, 2.0};
        double e[] = {3.0, 4.0};
        double max_norm = dlanst_("m", &n, d, e);
        double one_norm = dlanst_("O", &n, d, e);
        double inf_norm = dlanst_("i", &n, d, e);
        double fro_norm = dlanst_("e", &n, d, e);

        if (double_equal(max_norm, 5.0, 1.0e-12) && double_equal(one_norm, 12.0, 1.0e-12) &&
            double_equal(inf_norm, 12.0, 1.0e-12) && double_equal(fro_norm, sqrt(80.0), 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f O=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_slanhs_norms(void) {
    printf("  Test: SLANHS Hessenberg norms... ");
    total_tests++;
    {
        int n = 3;
        int lda = 3;
        float a[] = {1.0F, 2.0F, 0.0F, 4.0F, 5.0F, 3.0F, 7.0F, 8.0F, 6.0F};
        float work[3] = {0.0F, 0.0F, 0.0F};
        float max_norm = slanhs_("M", &n, a, &lda, work);
        float one_norm = slanhs_("O", &n, a, &lda, work);
        float inf_norm = slanhs_("I", &n, a, &lda, work);
        float fro_norm = slanhs_("E", &n, a, &lda, work);

        if (float_equal(max_norm, 8.0F, 1.0e-5F) && float_equal(one_norm, 21.0F, 1.0e-5F) &&
            float_equal(inf_norm, 15.0F, 1.0e-5F) && float_equal(fro_norm, sqrtf(204.0F), 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f O=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_dlanhs_norms(void) {
    printf("  Test: DLANHS Hessenberg norms... ");
    total_tests++;
    {
        int n = 3;
        int lda = 3;
        double a[] = {1.0, 2.0, 0.0, 4.0, 5.0, 3.0, 7.0, 8.0, 6.0};
        double work[3] = {0.0, 0.0, 0.0};
        double max_norm = dlanhs_("m", &n, a, &lda, work);
        double one_norm = dlanhs_("1", &n, a, &lda, work);
        double inf_norm = dlanhs_("i", &n, a, &lda, work);
        double fro_norm = dlanhs_("F", &n, a, &lda, work);

        if (double_equal(max_norm, 8.0, 1.0e-12) && double_equal(one_norm, 21.0, 1.0e-12) &&
            double_equal(inf_norm, 15.0, 1.0e-12) && double_equal(fro_norm, sqrt(204.0), 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f O=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_clanhs_norms(void) {
    printf("  Test: CLANHS Hessenberg norms... ");
    total_tests++;
    {
        int n = 3;
        int lda = 3;
        float _Complex a[] = {3.0F + (4.0F * _Complex_I), 2.0F + (0.0F * _Complex_I),  0.0F + (0.0F * _Complex_I),
                              8.0F + (0.0F * _Complex_I), 5.0F + (12.0F * _Complex_I), 4.0F + (0.0F * _Complex_I),
                              1.0F + (0.0F * _Complex_I), 0.0F + (7.0F * _Complex_I),  6.0F + (0.0F * _Complex_I)};
        float work[3] = {0.0F, 0.0F, 0.0F};
        float max_norm = clanhs_("M", &n, a, &lda, work);
        float one_norm = clanhs_("o", &n, a, &lda, work);
        float inf_norm = clanhs_("I", &n, a, &lda, work);
        float fro_norm = clanhs_("f", &n, a, &lda, work);

        if (float_equal(max_norm, 13.0F, 1.0e-5F) && float_equal(one_norm, 25.0F, 1.0e-5F) &&
            float_equal(inf_norm, 22.0F, 1.0e-5F) && float_equal(fro_norm, sqrtf(364.0F), 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.6f O=%.6f I=%.6f F=%.6f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

static void test_zlanhs_norms(void) {
    printf("  Test: ZLANHS Hessenberg norms... ");
    total_tests++;
    {
        int n = 3;
        int lda = 3;
        double _Complex a[] = {3.0 + (4.0 * _Complex_I), 2.0 + (0.0 * _Complex_I),  0.0 + (0.0 * _Complex_I),
                               8.0 + (0.0 * _Complex_I), 5.0 + (12.0 * _Complex_I), 4.0 + (0.0 * _Complex_I),
                               1.0 + (0.0 * _Complex_I), 0.0 + (7.0 * _Complex_I),  6.0 + (0.0 * _Complex_I)};
        double work[3] = {0.0, 0.0, 0.0};
        double max_norm = zlanhs_("M", &n, a, &lda, work);
        double one_norm = zlanhs_("1", &n, a, &lda, work);
        double inf_norm = zlanhs_("i", &n, a, &lda, work);
        double fro_norm = zlanhs_("E", &n, a, &lda, work);

        if (double_equal(max_norm, 13.0, 1.0e-12) && double_equal(one_norm, 25.0, 1.0e-12) &&
            double_equal(inf_norm, 22.0, 1.0e-12) && double_equal(fro_norm, sqrt(364.0), 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (M=%.10f O=%.10f I=%.10f F=%.10f)\n", max_norm, one_norm, inf_norm, fro_norm);
            failed_tests++;
        }
    }
}

/* ========== SLAS2 / DLAS2 Tests ========== */

/* Test: diagonal matrix [[3,0],[0,4]] → ssmin=3, ssmax=4 */
static void test_slas2_diagonal(void) {
    printf("  Test: SLAS2 diagonal matrix... ");
    total_tests++;
    float a = 3.0f, b = 0.0f, c = 4.0f, rt1, rt2;
    slas2_(&a, &b, &c, &rt1, &rt2);
    /* rt1=ssmin=3, rt2=ssmax=4 */
    if (float_equal(rt1, 3.0f, 1e-5f) && float_equal(rt2, 4.0f, 1e-5f)) {
        printf("PASSED\n"); passed_tests++;
    } else {
        printf("FAILED (rt1=%.6f rt2=%.6f, expected 3.0 4.0)\n", rt1, rt2); failed_tests++;
    }
}

/* Test: [[3,4],[0,0]] → ssmin=0, ssmax=5 */
static void test_slas2_rank1(void) {
    printf("  Test: SLAS2 rank-1 (h=0)... ");
    total_tests++;
    float a = 3.0f, b = 4.0f, c = 0.0f, rt1, rt2;
    slas2_(&a, &b, &c, &rt1, &rt2);
    /* ssmin=0, ssmax=5 (since sqrt(3^2+4^2)=5) */
    if (float_equal(rt1, 0.0f, 1e-5f) && float_equal(rt2, 5.0f, 1e-5f)) {
        printf("PASSED\n"); passed_tests++;
    } else {
        printf("FAILED (rt1=%.6f rt2=%.6f, expected 0.0 5.0)\n", rt1, rt2); failed_tests++;
    }
}

/* Test: DLAS2 diagonal matrix [[5,0],[0,12]] → ssmin=5, ssmax=12 */
static void test_dlas2_diagonal(void) {
    printf("  Test: DLAS2 diagonal matrix... ");
    total_tests++;
    double a = 5.0, b = 0.0, c = 12.0, rt1, rt2;
    dlas2_(&a, &b, &c, &rt1, &rt2);
    if (double_equal(rt1, 5.0, 1e-12) && double_equal(rt2, 12.0, 1e-12)) {
        printf("PASSED\n"); passed_tests++;
    } else {
        printf("FAILED (rt1=%.14f rt2=%.14f, expected 5.0 12.0)\n", rt1, rt2); failed_tests++;
    }
}

/* ========== SLAR2V / DLAR2V Tests ========== */

/* Test: identity rotation (c=1, s=0) → x unchanged */
static void test_slar2v_identity(void) {
    printf("  Test: SLAR2V identity rotation... ");
    total_tests++;
    float x[2] = {3.0f, 4.0f};
    float y[2] = {5.0f, 6.0f};
    float c[2] = {1.0f, 1.0f};
    float s[2] = {0.0f, 0.0f};
    int incc = 1;
    slar2v_(&(int){2}, x, &(int){1}, y, &(int){1}, c, s, &incc);
    if (float_equal(x[0], 3.0f, 1e-5f) && float_equal(y[0], 5.0f, 1e-5f)) {
        printf("PASSED\n"); passed_tests++;
    } else {
        printf("FAILED (x[0]=%.4f y[0]=%.4f, expected 3.0 5.0)\n", x[0], y[0]); failed_tests++;
    }
}

/* Test: 90-degree rotation (c=0, s=1) for n=1: x'=y, y'=-x */
static void test_slar2v_90deg(void) {
    printf("  Test: SLAR2V 90-degree rotation... ");
    total_tests++;
    float x[1] = {3.0f};
    float y[1] = {5.0f};
    float c[1] = {0.0f};  /* c=0, s=1 → x' = 0*x + 1*y = y, y' = -1*x + 0*y = -x */
    float s[1] = {1.0f};
    int incc = 1;
    slar2v_(&(int){1}, x, &(int){1}, y, &(int){1}, c, s, &incc);
    if (float_equal(x[0], 5.0f, 1e-5f) && float_equal(y[0], -3.0f, 1e-5f)) {
        printf("PASSED\n"); passed_tests++;
    } else {
        printf("FAILED (x=%.4f y=%.4f, expected 5.0 -3.0)\n", x[0], y[0]); failed_tests++;
    }
}

int main(void) {
    printf("\n===== LAPACK Auxiliary Function Tests =====\n\n");

    printf("SLANGE Tests (single precision):\n");
    test_slange_max_norm();
    test_slange_frobenius_norm();
    test_slange_one_norm();
    test_slange_inf_norm();

    printf("\nDLANGE Tests (double precision):\n");
    test_dlange_max_norm();
    test_dlange_frobenius_norm();
    test_dlange_one_norm();
    test_dlange_inf_norm();

    printf("\nCLANGE Tests (complex single precision):\n");
    test_clange_max_norm();
    test_clange_frobenius_norm();
    test_clange_one_norm();
    test_clange_inf_norm();

    printf("\nZLANGE Tests (complex double precision):\n");
    test_zlange_max_norm();
    test_zlange_frobenius_norm();
    test_zlange_one_norm();
    test_zlange_inf_norm();

    printf("\nSLANGB / DLANGB / CLANGB / ZLANGB Tests (general band norms):\n");
    test_slangb_norms();
    test_dlangb_norms();
    test_clangb_norms();
    test_zlangb_norms();

    printf("\nSLANGT / DLANGT / CLANGT / ZLANGT Tests (general tridiagonal norms):\n");
    test_slangt_norms();
    test_dlangt_norms();
    test_clangt_norms();
    test_zlangt_norms();

    printf("\nSLANSB / DLANSB / CLANSB / ZLANSB Tests (symmetric band norms):\n");
    test_slansb_norms();
    test_dlansb_norms();
    test_clansb_norms();
    test_zlansb_norms();

    printf("\nSLANSP / DLANSP / CLANSP / ZLANSP Tests (symmetric packed norms):\n");
    test_slansp_norms();
    test_dlansp_norms();
    test_clansp_norms();
    test_zlansp_norms();

    printf("\nSLANSY / DLANSY / CLANSY / ZLANSY Tests (symmetric matrix norms):\n");
    test_slansy_norms();
    test_dlansy_norms();
    test_clansy_norms();
    test_zlansy_norms();

    printf("\nSLANHE / DLANHE / CLANHE / ZLANHE Tests (Hermitian matrix norms):\n");
    test_slanhe_norms();
    test_dlanhe_norms();
    test_clanhe_norms();
    test_zlanhe_norms();

    printf("\nCLANHB / ZLANHB Tests (Hermitian band norms):\n");
    test_clanhb_norms();
    test_zlanhb_norms();

    printf("\nCLANHP / ZLANHP Tests (Hermitian packed norms):\n");
    test_clanhp_norms();
    test_zlanhp_norms();

    printf("\nSLANST / DLANST Tests (symmetric tridiagonal norms):\n");
    test_slanst_norms();
    test_dlanst_norms();

    printf("\nSLACON / DLACON / CLACON / ZLACON Tests (iterative 1-norm estimation):\n");
    test_slacon_iterative_estimate();
    test_dlacon_iterative_estimate();
    test_clacon_iterative_estimate();
    test_zlacon_iterative_estimate();

    printf("\nSLANHS / DLANHS / CLANHS / ZLANHS Tests (upper Hessenberg norms):\n");
    test_slanhs_norms();
    test_dlanhs_norms();
    test_clanhs_norms();
    test_zlanhs_norms();

    printf("\nSLANTB / DLANTB / CLANTB / ZLANTB Tests (triangular band norms):\n");
    test_slantb_upper_norms();
    test_dlantb_lower_unit_diagonal();
    test_clantb_unit_diagonal();
    test_zlantb_upper_norms();

    printf("\nSLANTP / DLANTP / CLANTP / ZLANTP Tests (triangular packed norms):\n");
    test_slantp_upper_norms();
    test_dlantp_upper_norms();
    test_clantp_unit_diagonal();
    test_zlantp_unit_diagonal();

    printf("\nCLANTR / ZLANTR Tests (complex triangular matrix norms):\n");
    test_clantr_upper_norms();
    test_zlantr_unit_diagonal();

    printf("\nSLANTR / DLANTR Tests (triangular matrix norms):\n");
    test_slantr_upper_norms();
    test_dlantr_unit_diagonal();

    printf("\nSLAS2 / DLAS2 Tests (2x2 triangular SVD):\n");
    test_slas2_diagonal();
    test_slas2_rank1();
    test_dlas2_diagonal();

    printf("\nSLAR2V / DLAR2V Tests (plane rotation application):\n");
    test_slar2v_identity();
    test_slar2v_90deg();

    printf("\n===== Test Summary =====\n");
    printf("Total:  %d\n", total_tests);
    printf("Passed: %d\n", passed_tests);
    printf("Failed: %d\n", failed_tests);
    printf("Success Rate: %.1f%%\n\n",
           (total_tests > 0) ? (100.0 * passed_tests / total_tests) : 0.0);

    return (failed_tests == 0) ? 0 : 1;
}
