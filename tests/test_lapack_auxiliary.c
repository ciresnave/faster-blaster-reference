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
extern float slanhe_(char *norm, char *uplo, int *n, float *a, int *lda, float *work);
extern double dlanhe_(char *norm, char *uplo, int *n, double *a, int *lda, double *work);
extern void slacon_(int *n, float *v, float *x, float *est, int *kase);
extern void dlacon_(int *n, double *v, double *x, double *est, int *kase);
extern void clacon_(int *n, float _Complex *v, float _Complex *x, float *est, int *kase);
extern void zlacon_(int *n, double _Complex *v, double _Complex *x, double *est, int *kase);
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
    return fabsf(a - b) <= tol;
}

static int double_equal(double a, double b, double tol) {
    return fabs(a - b) <= tol;
}

static void test_slacon_iterative_estimate(void) {
    printf("  Test: SLACON iterative estimate... ");
    total_tests++;
    {
        int n = 1;
        float v[1] = {0.0F};
        float x[1] = {0.0F};
        float est = -1.0F;
        int kase = 0;

        slacon_(&n, v, x, &est, &kase);
        x[0] = 3.0F;
        slacon_(&n, v, x, &est, &kase);

        if (kase == 2 && float_equal(est, 3.0F, 1.0e-5F) && float_equal(x[0], 1.0F, 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (kase=%d est=%.6f x=[%.6f])\n", kase, est, x[0]);
            failed_tests++;
        }
    }
}

static void test_dlacon_iterative_estimate(void) {
    printf("  Test: DLACON iterative estimate... ");
    total_tests++;
    {
        int n = 1;
        double v[1] = {0.0};
        double x[1] = {0.0};
        double est = -1.0;
        int kase = 0;

        dlacon_(&n, v, x, &est, &kase);
        x[0] = 3.0;
        dlacon_(&n, v, x, &est, &kase);

        if (kase == 2 && double_equal(est, 3.0, 1.0e-12) && double_equal(x[0], 1.0, 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (kase=%d est=%.10f x=[%.10f])\n", kase, est, x[0]);
            failed_tests++;
        }
    }
}

static void test_clacon_iterative_estimate(void) {
    printf("  Test: CLACON iterative estimate... ");
    total_tests++;
    {
        int n = 1;
        float _Complex v[1] = {(0.0F + (0.0F * _Complex_I))};
        float _Complex x[1] = {(0.0F + (0.0F * _Complex_I))};
        float est = -1.0F;
        int kase = 0;

        clacon_(&n, v, x, &est, &kase);
        x[0] = 3.0F + (4.0F * _Complex_I);
        clacon_(&n, v, x, &est, &kase);

        if (kase == 2 && float_equal(est, 5.0F, 1.0e-5F) && float_equal(crealf(x[0]), 0.6F, 1.0e-5F) &&
            float_equal(cimagf(x[0]), 0.8F, 1.0e-5F)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (kase=%d est=%.6f x0=(%.6f, %.6f))\n", kase, est, crealf(x[0]), cimagf(x[0]));
            failed_tests++;
        }
    }
}

static void test_zlacon_iterative_estimate(void) {
    printf("  Test: ZLACON iterative estimate... ");
    total_tests++;
    {
        int n = 1;
        double _Complex v[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex x[1] = {0.0 + 0.0 * _Complex_I};
        double est = -1.0;
        int kase = 0;

        zlacon_(&n, v, x, &est, &kase);
        x[0] = 3.0 + 4.0 * _Complex_I;
        zlacon_(&n, v, x, &est, &kase);

        if (kase == 2 && double_equal(est, 5.0, 1.0e-12) && double_equal(creal(x[0]), 0.6, 1.0e-12) &&
            double_equal(cimag(x[0]), 0.8, 1.0e-12)) {
            printf("PASSED\n");
            passed_tests++;
        } else {
            printf("FAILED (kase=%d est=%.10f x=(%.10f, %.10f))\n", kase, est, creal(x[0]), cimag(x[0]));
            failed_tests++;
        }
    }
}

/* ========== SLANGE / DLANGE Tests ========== */

static void test_slange_max_norm(void) {
    printf("  Test: SLANGE Max Norm... ");
    total_tests++;
    float A[] = {1.0f, 2.0f, 0.0f, 3.0f};
    float work[2] = {0.0f, 0.0f};
    float result = slange_(&(char){'M'}, &(int){2}, &(int){2}, A, &(int){2}, work);
    float expected = 3.0f;
    if (float_equal(result, expected, 1.0e-5f)) {
        printf("PASSED\n");
        passed_tests++;
    } else {
        printf("FAILED (got %.6f, expected %.6f)\n", result, expected);
        failed_tests++;
    }
}

static void test_slange_frobenius_norm(void) {
    printf("  Test: SLANGE Frobenius Norm... ");
    total_tests++;
    float A[] = {1.0f, 2.0f, 0.0f, 3.0f};
    float work[2] = {0.0f, 0.0f};
    float result = slange_(&(char){'F'}, &(int){2}, &(int){2}, A, &(int){2}, work);
    float expected = sqrtf(14.0f);
    if (float_equal(result, expected, 1.0e-5f)) {
        printf("PASSED\n");
        passed_tests++;
    } else {
        printf("FAILED (got %.6f, expected %.6f)\n", result, expected);
        failed_tests++;
    }
}

static void test_slange_one_norm(void) {
    printf("  Test: SLANGE One Norm... ");
    total_tests++;
    float A[] = {1.0f, 2.0f, 0.0f, 3.0f};
    float work[2] = {0.0f, 0.0f};
    float result = slange_(&(char){'O'}, &(int){2}, &(int){2}, A, &(int){2}, work);
    float expected = 3.0f;
    if (float_equal(result, expected, 1.0e-5f)) {
        printf("PASSED\n");
        passed_tests++;
    } else {
        printf("FAILED (got %.6f, expected %.6f)\n", result, expected);
        failed_tests++;
    }
}

static void test_slange_inf_norm(void) {
    printf("  Test: SLANGE Infinity Norm... ");
    total_tests++;
    float A[] = {1.0f, 2.0f, 0.0f, 3.0f};
    float work[2] = {0.0f, 0.0f};
    float result = slange_(&(char){'I'}, &(int){2}, &(int){2}, A, &(int){2}, work);
    float expected = 5.0f;
    if (float_equal(result, expected, 1.0e-5f)) {
        printf("PASSED\n");
        passed_tests++;
    } else {
        printf("FAILED (got %.6f, expected %.6f)\n", result, expected);
        failed_tests++;
    }
}

static void test_dlange_max_norm(void) {
    printf("  Test: DLANGE Max Norm... ");
    total_tests++;
    double A[] = {1.0, 2.0, 0.0, 3.0};
    double work[2] = {0.0, 0.0};
    double result = dlange_(&(char){'M'}, &(int){2}, &(int){2}, A, &(int){2}, work);
    double expected = 3.0;
    if (double_equal(result, expected, 1.0e-12)) {
        printf("PASSED\n");
        passed_tests++;
    } else {
        printf("FAILED (got %.10f, expected %.10f)\n", result, expected);
        failed_tests++;
    }
}

static void test_dlange_frobenius_norm(void) {
    printf("  Test: DLANGE Frobenius Norm... ");
    total_tests++;
    double A[] = {1.0, 2.0, 0.0, 3.0};
    double work[2] = {0.0, 0.0};
    double result = dlange_(&(char){'F'}, &(int){2}, &(int){2}, A, &(int){2}, work);
    double expected = sqrt(14.0);
    if (double_equal(result, expected, 1.0e-12)) {
        printf("PASSED\n");
        passed_tests++;
    } else {
        printf("FAILED (got %.10f, expected %.10f)\n", result, expected);
        failed_tests++;
    }
}

static void test_dlange_one_norm(void) {
    printf("  Test: DLANGE One Norm... ");
    total_tests++;
    double A[] = {1.0, 2.0, 0.0, 3.0};
    double work[2] = {0.0, 0.0};
    double result = dlange_(&(char){'O'}, &(int){2}, &(int){2}, A, &(int){2}, work);
    double expected = 3.0;
    if (double_equal(result, expected, 1.0e-12)) {
        printf("PASSED\n");
        passed_tests++;
    } else {
        printf("FAILED (got %.10f, expected %.10f)\n", result, expected);
        failed_tests++;
    }
}

static void test_dlange_inf_norm(void) {
    printf("  Test: DLANGE Infinity Norm... ");
    total_tests++;
    double A[] = {1.0, 2.0, 0.0, 3.0};
    double work[2] = {0.0, 0.0};
    double result = dlange_(&(char){'I'}, &(int){2}, &(int){2}, A, &(int){2}, work);
    double expected = 5.0;
    if (double_equal(result, expected, 1.0e-12)) {
        printf("PASSED\n");
        passed_tests++;
    } else {
        printf("FAILED (got %.10f, expected %.10f)\n", result, expected);
        failed_tests++;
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

    printf("\nSLANHE / DLANHE Tests (Hermitian matrix norms):\n");
    test_slanhe_norms();
    test_dlanhe_norms();

    printf("\nSLACON / DLACON / CLACON / ZLACON Tests (iterative 1-norm estimation):\n");
    test_slacon_iterative_estimate();
    test_dlacon_iterative_estimate();
    test_clacon_iterative_estimate();
    test_zlacon_iterative_estimate();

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
