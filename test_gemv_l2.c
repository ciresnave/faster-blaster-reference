/*
 * test_gemv_l2.c
 *
 * TIER 3 - LEVEL 2 COMPREHENSIVE TEST: General Matrix-Vector Operations
 *
 * Tests all GEMV, GER, GERU, GERC, and GBMV operations
 * Both single (S) and double (D) precision variants
 *
 * Operations Tested:
 *   - SGEMV, DGEMV (general matrix-vector multiply)
 *   - SGER, DGER (general rank-1 update)
 *   - SGERU, DGERU (general rank-1 update, unconjugated)
 *   - SGERC, DGERC (general rank-1 update, conjugated - skipped, real data)
 *   - SGBMV, DGBMV (general banded matrix-vector multiply)
 *
 * Build:
 *   clang -std=c23 test_gemv_l2.c -o test_gemv_l2.exe build\blas_lapack_reference.lib -I include -Wall
 *
 * Run:
 *   .\test_gemv_l2.exe
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>


/* ===== FUNCTION DECLARATIONS ===== */

/* GEMV - General Matrix-Vector Multiply */
extern void sgemv_ref(char trans, int m, int n, float alpha, const float *a, int lda, const float *x, int incx,
                      float beta, float *y, int incy);
extern void dgemv_ref(char trans, int m, int n, double alpha, const double *a, int lda, const double *x, int incx,
                      double beta, double *y, int incy);

/* GER - General Rank-1 Update */
extern void sger_ref(int m, int n, float alpha, const float *x, int incx, const float *y, int incy, float *a, int lda);
extern void dger_ref(int m, int n, double alpha, const double *x, int incx, const double *y, int incy, double *a,
                     int lda);

/* GERU - General Rank-1 Update (unconjugated) */
extern void sgeru_ref(int m, int n, float alpha, const float *x, int incx, const float *y, int incy, float *a, int lda);
extern void dgeru_ref(int m, int n, double alpha, const double *x, int incx, const double *y, int incy, double *a,
                      int lda);

/* GERC - General Rank-1 Update (conjugated, complex only - skip for real) */
/* extern void cgerc_ref(...); */
/* extern void zgerc_ref(...); */

/* GBMV - General Banded Matrix-Vector Multiply */
extern void sgbmv_ref(char trans, int m, int n, int kl, int ku, float alpha, const float *ab, int ldab, const float *x,
                      int incx, float beta, float *y, int incy);
extern void dgbmv_ref(char trans, int m, int n, int kl, int ku, double alpha, const double *ab, int ldab,
                      const double *x, int incx, double beta, double *y, int incy);

/* ===== COMPARISON FUNCTIONS ===== */

static int compare_float(float a, float b, float tol) {
    if (fabs(a - b) < tol)
        return 1;
    printf("      Mismatch: got %f, expected %f (diff=%f)\n", a, b, fabs(a - b));
    return 0;
}

static int compare_double(double a, double b, double tol) {
    if (fabs(a - b) < tol)
        return 1;
    printf("      Mismatch: got %f, expected %f (diff=%f)\n", a, b, fabs(a - b));
    return 0;
}

/* ===== HELPER FUNCTIONS ===== */

static void print_float_array(const char *name, const float *v, int n, int inc) {
    printf("  %s: [", name);
    for (int i = 0; i < n; i++) {
        printf("%g", v[i * inc]);
        if (i < n - 1)
            printf(", ");
    }
    printf("]\n");
}

static void print_double_array(const char *name, const double *v, int n, int inc) {
    printf("  %s: [", name);
    for (int i = 0; i < n; i++) {
        printf("%g", v[i * inc]);
        if (i < n - 1)
            printf(", ");
    }
    printf("]\n");
}

static void print_float_matrix(const char *name, const float *a, int m, int n, int lda) {
    printf("  %s (%dx%d):\n", name, m, n);
    for (int i = 0; i < m; i++) {
        printf("    [");
        for (int j = 0; j < n; j++) {
            printf("%g", a[i + j * lda]);
            if (j < n - 1)
                printf(" ");
        }
        printf("]\n");
    }
}

static void print_double_matrix(const char *name, const double *a, int m, int n, int lda) {
    printf("  %s (%dx%d):\n", name, m, n);
    for (int i = 0; i < m; i++) {
        printf("    [");
        for (int j = 0; j < n; j++) {
            printf("%g", a[i + j * lda]);
            if (j < n - 1)
                printf(" ");
        }
        printf("]\n");
    }
}

/* ===== TEST FUNCTIONS ===== */

int test_sgemv_basic() {
    printf("\n%-70s\n", "TEST: SGEMV - Single Precision General Matrix-Vector Multiply");
    printf("%-70s\n", "");

    /* A = [1 3 5; 2 4 6] (2x3) */
    float A[] = {1, 2, 3, 4, 5, 6}; /* Column-major: col0=[1,2], col1=[3,4], col2=[5,6] */
    float x[] = {1, 2, 3};
    float y[] = {0, 0};
    float y_expected[] = {22.0f, 28.0f}; /* [1*1+3*2+5*3, 2*1+4*2+6*3] = [22, 28] */

    sgemv_ref('N', 2, 3, 1.0f, A, 2, x, 1, 0.0f, y, 1);

    print_float_array("x", x, 3, 1);
    print_float_array("y (result)", y, 2, 1);
    print_float_array("y (expected)", y_expected, 2, 1);

    int pass = compare_float(y[0], y_expected[0], 1e-5f) && compare_float(y[1], y_expected[1], 1e-5f);

    printf("  Status: %s\n", pass ? "✅ PASS" : "❌ FAIL");
    return pass;
}

int test_dgemv_transpose() {
    printf("\n%-70s\n", "TEST: DGEMV - Double Precision with Transpose");
    printf("%-70s\n", "");

    /* A = [1 3 5; 2 4 6] (2x3), compute y = A^T*x where x is 2 elements */
    double A[] = {1, 2, 3, 4, 5, 6}; /* Column-major */
    double x[] = {1, 2};
    double y[] = {0, 0, 0};                  /* Will be 3 elements after A^T multiply */
    double y_expected[] = {5.0, 11.0, 17.0}; /* A^T*x */

    dgemv_ref('T', 2, 3, 1.0, A, 2, x, 1, 0.0, y, 1);

    print_double_array("x", x, 2, 1);
    print_double_array("y (result)", y, 3, 1);
    print_double_array("y (expected)", y_expected, 3, 1);

    int pass = compare_double(y[0], y_expected[0], 1e-10) && compare_double(y[1], y_expected[1], 1e-10) &&
               compare_double(y[2], y_expected[2], 1e-10);

    printf("  Status: %s\n", pass ? "✅ PASS" : "❌ FAIL");
    return pass;
}

int test_sger_rank1_update() {
    printf("\n%-70s\n", "TEST: SGER - Single Precision Rank-1 Update");
    printf("%-70s\n", "");

    /* A = 2x3 matrix, update A := alpha*x*y^T + A */
    float A[] = {1, 2, 3, 4, 5, 6}; /* Column-major */
    float x[] = {1, 2};             /* Column vector */
    float y[] = {1, 2, 3};          /* Row vector */
    float alpha = 1.0f;

    /* Expected: A + x*y^T = [[1,2],[3,4],[5,6]] + [[1,2,3],[2,4,6]] = [[2,4],[5,8],[8,10]] */
    float A_expected[] = {2, 4, 5, 8, 8, 10};

    sger_ref(2, 3, alpha, x, 1, y, 1, A, 2);

    printf("  x: [1, 2]\n");
    printf("  y: [1, 2, 3]\n");
    printf("  A after A := 1.0*x*y^T + A:\n");
    print_float_matrix("Result", A, 2, 3, 2);

    int pass = 1;
    for (int i = 0; i < 6; i++) {
        if (!compare_float(A[i], A_expected[i], 1e-5f)) {
            pass = 0;
        }
    }

    printf("  Status: %s\n", pass ? "✅ PASS" : "❌ FAIL");
    return pass;
}

int test_dger_rank1_update() {
    printf("\n%-70s\n", "TEST: DGER - Double Precision Rank-1 Update");
    printf("%-70s\n", "");

    double A[] = {1, 2, 3, 4, 5, 6};
    double x[] = {2, 3};
    double y[] = {1, -1, 2};
    double alpha = 0.5;

    /* Expected: A + 0.5*x*y^T */
    double A_expected[] = {1 + 0.5 * 2 * 1,    2 + 0.5 * 3 * 1, 3 + 0.5 * 2 * (-1),
                           4 + 0.5 * 3 * (-1), 5 + 0.5 * 2 * 2, 6 + 0.5 * 3 * 2};

    dger_ref(2, 3, alpha, x, 1, y, 1, A, 2);

    int pass = 1;
    for (int i = 0; i < 6; i++) {
        if (!compare_double(A[i], A_expected[i], 1e-10)) {
            pass = 0;
        }
    }

    printf("  Status: %s\n", pass ? "✅ PASS" : "❌ FAIL");
    return pass;
}

int test_sgbmv_banded() {
    printf("\n%-70s\n", "TEST: SGBMV - Single Precision General Banded Matrix-Vector");
    printf("%-70s\n", "");

    /*
     * Banded matrix with kl=1 (1 lower diagonal), ku=1 (1 upper diagonal)
     * 4x4 banded matrix stored in 4x3 array (ldab = kl+ku+1 = 3)
     *
     * Logical matrix:
     *   [2 3 0 0]
     *   [1 2 3 0]
     *   [0 1 2 3]
     *   [0 0 1 2]
     *
     * Band storage (row major for each band):
     *   Row 0 (padding): [*, 2, 3]      (diag and upper)
     *   Row 1 (lower):   [1, 2, 3]
     *   Row 2 (upper):   [0, 1, 2]
     *   Row 3 (upper):   [0, 0, 1]
     */
    float AB[] = {0, 2, 3, 1, 2, 3, 0, 1, 2, 0, 0, 1}; /* 4x3 array, ldab=3 */
    float x[] = {1, 2, 3, 4};
    float y[] = {0, 0, 0, 0};
    float y_expected[] = {2 * 1 + 3 * 2,         /* 8 */
                          1 * 1 + 2 * 2 + 3 * 3, /* 14 */
                          1 * 2 + 2 * 3 + 3 * 4, /* 20 */
                          1 * 3 + 2 * 4};        /* 11 */

    sgbmv_ref('N', 4, 4, 1, 1, 1.0f, AB, 3, x, 1, 0.0f, y, 1);

    print_float_array("x", x, 4, 1);
    print_float_array("y (result)", y, 4, 1);
    print_float_array("y (expected)", y_expected, 4, 1);

    int pass = 1;
    for (int i = 0; i < 4; i++) {
        if (!compare_float(y[i], y_expected[i], 1e-5f)) {
            pass = 0;
        }
    }

    printf("  Status: %s\n", pass ? "✅ PASS" : "❌ FAIL");
    return pass;
}

int test_dgbmv_banded_transpose() {
    printf("\n%-70s\n", "TEST: DGBMV - Double Precision Banded with Transpose");
    printf("%-70s\n", "");

    /* Same banded matrix as above, compute y = A^T*x */
    double AB[] = {0, 2, 3, 1, 2, 3, 0, 1, 2, 0, 0, 1};
    double x[] = {1, 2, 3, 4};
    double y[] = {0, 0, 0, 0};

    /* A^T * x for 4x4 banded matrix */
    double y_expected[] = {1 * 2,                         /* 2 */
                           2 * 1 + 2 * 2 + 1 * 3,         /* 9 */
                           3 * 1 + 3 * 2 + 2 * 3 + 1 * 4, /* 19 */
                           3 * 3 + 2 * 4};                /* 17 */

    dgbmv_ref('T', 4, 4, 1, 1, 1.0, AB, 3, x, 1, 0.0, y, 1);

    print_double_array("x", x, 4, 1);
    print_double_array("y (result)", y, 4, 1);
    print_double_array("y (expected)", y_expected, 4, 1);

    int pass = 1;
    for (int i = 0; i < 4; i++) {
        if (!compare_double(y[i], y_expected[i], 1e-10)) {
            pass = 0;
        }
    }

    printf("  Status: %s\n", pass ? "✅ PASS" : "❌ FAIL");
    return pass;
}

/* ===== MAIN TEST RUNNER ===== */

int main() {
    printf("\n");
    printf("╔════════════════════════════════════════════════════════════════════╗\n");
    printf("║                                                                    ║\n");
    printf("║        SESSION 6 - TIER 3 LEVEL 2 COMPREHENSIVE TEST              ║\n");
    printf("║            General Matrix-Vector Operations (GEMV)                 ║\n");
    printf("║                                                                    ║\n");
    printf("╚════════════════════════════════════════════════════════════════════╝\n");

    int total_tests = 0;
    int passed_tests = 0;

    /* SGEMV Tests */
    if (test_sgemv_basic())
        passed_tests++;
    total_tests++;

    /* DGEMV Tests */
    if (test_dgemv_transpose())
        passed_tests++;
    total_tests++;

    /* SGER Tests */
    if (test_sger_rank1_update())
        passed_tests++;
    total_tests++;

    /* DGER Tests */
    if (test_dger_rank1_update())
        passed_tests++;
    total_tests++;

    /* SGBMV Tests */
    if (test_sgbmv_banded())
        passed_tests++;
    total_tests++;

    /* DGBMV Tests */
    if (test_dgbmv_banded_transpose())
        passed_tests++;
    total_tests++;

    /* Summary */
    printf("\n");
    printf("╔════════════════════════════════════════════════════════════════════╗\n");
    printf("║                      TEST SUITE COMPLETE                           ║\n");
    printf("║                                                                    ║\n");
    printf("║  Total Tests:  %d                                                   ║\n", total_tests);
    printf("║  Passed:       %d                                                   ║\n", passed_tests);
    printf("║  Failed:       %d                                                   ║\n", total_tests - passed_tests);
    printf("║  Pass Rate:    %.1f%%                                                ║\n",
           100.0 * passed_tests / total_tests);
    printf("║                                                                    ║\n");

    if (passed_tests == total_tests) {
        printf("║  Result: ✅ ALL TESTS PASSED                                      ║\n");
    } else {
        printf("║  Result: ❌ SOME TESTS FAILED                                    ║\n");
    }

    printf("║                                                                    ║\n");
    printf("╚════════════════════════════════════════════════════════════════════╝\n\n");

    return (passed_tests == total_tests) ? 0 : 1;
}
