/**
 * @file test_gbmv_corrected.c
 * @brief Corrected tests for GBMV operations with proper band storage
 *
 * Band Storage Format (from NETLIB BLAS):
 * For an M x N matrix with KL subdiagonals and KU superdiagonals:
 * - Storage dimensions: (KL+KU+1) x N (or more rows if padded)
 * - Leading dimension: LDA >= KL+KU+1
 * - Indexing formula: A[i,j] is stored at AB[KU + i - j + j*LDA]
 * - Constraint: i-j must be in range [-KU, KL] to be in the band
 */

#include <math.h>
#include <stdio.h>
#include <string.h>


/* External function declarations */
extern void sgbmv_ref(char trans, int m, int n, int kl, int ku, float alpha, const float *ab, int ldab, const float *x,
                      int incx, float beta, float *y, int incy);

extern void dgbmv_ref(char trans, int m, int n, int kl, int ku, double alpha, const double *ab, int ldab,
                      const double *x, int incx, double beta, double *y, int incy);

/* Helper: Get element from band storage */
static float band_get_f32(const float *ab, int ldab, int m, int n, int kl, int ku, int i, int j) {
    if (i < 0 || i >= m || j < 0 || j >= n)
        return 0.0f;
    if (i - j > kl || j - i > ku)
        return 0.0f; /* Outside band */
    int idx = ku + i - j + j * ldab;
    return ab[idx];
}

/* Helper: Set element in band storage */
static void band_set_f32(float *ab, int ldab, int kl, int ku, int i, int j, float val) {
    int idx = ku + i - j + j * ldab;
    ab[idx] = val;
}

/* Helper: Print band matrix (debug) */
static void print_band_f32(const float *ab, int ldab, int m, int n, int kl, int ku) {
    printf("Band matrix (%d x %d, kl=%d, ku=%d, ldab=%d):\n", m, n, kl, ku, ldab);
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {
            float val = band_get_f32(ab, ldab, m, n, kl, ku, i, j);
            printf("%6.1f ", val);
        }
        printf("\n");
    }
    printf("\nRaw band storage (AB array):\n");
    printf("LDA=%d rows, N=%d columns:\n", ldab, n);
    for (int row = 0; row < ldab; row++) {
        for (int col = 0; col < n; col++) {
            printf("%6.1f ", ab[row + col * ldab]);
        }
        printf("\n");
    }
}

/* Compare floats */
static int compare_f32(float a, float b, float tol) {
    return fabsf(a - b) <= tol;
}

/* Test 1: SGBMV with 4x4 band (kl=1, ku=1) */
static void test_sgbmv_basic(void) {
    printf("\n=== TEST 1: SGBMV Basic 4x4 Banded ===\n");

    int m = 4, n = 4, kl = 1, ku = 1;
    int ldab = kl + ku + 1; /* = 3 */

    /* Band matrix (column-major, ldab=3):
       Logical matrix:
         [1 2 0 0]
         [3 4 5 0]
         [0 6 7 8]
         [0 0 9 10]

       Band storage (ldab=3):
         col0: [*, 1, 3]  (* = padding)
         col1: [2, 4, 6]
         col2: [0, 5, 7]
         col3: [0, 8, 9]
    */

    float ab[3 * 4];
    memset(ab, 0, sizeof(ab));

    /* Set matrix elements using band_set */
    band_set_f32(ab, ldab, kl, ku, 0, 0, 1.0f);
    band_set_f32(ab, ldab, kl, ku, 0, 1, 2.0f);
    band_set_f32(ab, ldab, kl, ku, 1, 0, 3.0f);
    band_set_f32(ab, ldab, kl, ku, 1, 1, 4.0f);
    band_set_f32(ab, ldab, kl, ku, 1, 2, 5.0f);
    band_set_f32(ab, ldab, kl, ku, 2, 1, 6.0f);
    band_set_f32(ab, ldab, kl, ku, 2, 2, 7.0f);
    band_set_f32(ab, ldab, kl, ku, 2, 3, 8.0f);
    band_set_f32(ab, ldab, kl, ku, 3, 2, 9.0f);
    band_set_f32(ab, ldab, kl, ku, 3, 3, 10.0f);

    printf("Band matrix setup:\n");
    print_band_f32(ab, ldab, m, n, kl, ku);

    /* Test: y = A*x */
    float x[] = {1.0f, 2.0f, 3.0f, 4.0f};
    float y[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    /* Expected: y = A*x
       y[0] = 1*1 + 2*2 = 5
       y[1] = 3*1 + 4*2 + 5*3 = 26
       y[2] = 6*2 + 7*3 + 8*4 = 59
       y[3] = 9*3 + 10*4 = 67
    */
    float expected[] = {5.0f, 26.0f, 59.0f, 67.0f};

    sgbmv_ref('N', m, n, kl, ku, 1.0f, ab, ldab, x, 1, 0.0f, y, 1);

    printf("\nInput x: [");
    for (int i = 0; i < 4; i++)
        printf(" %g", x[i]);
    printf(" ]\n");

    printf("Result y: [");
    for (int i = 0; i < 4; i++)
        printf(" %g", y[i]);
    printf(" ]\n");

    printf("Expected: [");
    for (int i = 0; i < 4; i++)
        printf(" %g", expected[i]);
    printf(" ]\n");

    int pass = 1;
    for (int i = 0; i < 4; i++) {
        if (!compare_f32(y[i], expected[i], 1e-5f)) {
            printf("FAIL at y[%d]: got %g, expected %g\n", i, y[i], expected[i]);
            pass = 0;
        }
    }

    printf("Status: %s\n", pass ? "✅ PASS" : "❌ FAIL");
}

/* Test 2: SGBMV with transpose */
static void test_sgbmv_transpose(void) {
    printf("\n=== TEST 2: SGBMV Transpose A^T*x ===\n");

    int m = 4, n = 4, kl = 1, ku = 1;
    int ldab = kl + ku + 1; /* = 3 */

    float ab[3 * 4];
    memset(ab, 0, sizeof(ab));

    /* Same matrix as Test 1 */
    band_set_f32(ab, ldab, kl, ku, 0, 0, 1.0f);
    band_set_f32(ab, ldab, kl, ku, 0, 1, 2.0f);
    band_set_f32(ab, ldab, kl, ku, 1, 0, 3.0f);
    band_set_f32(ab, ldab, kl, ku, 1, 1, 4.0f);
    band_set_f32(ab, ldab, kl, ku, 1, 2, 5.0f);
    band_set_f32(ab, ldab, kl, ku, 2, 1, 6.0f);
    band_set_f32(ab, ldab, kl, ku, 2, 2, 7.0f);
    band_set_f32(ab, ldab, kl, ku, 2, 3, 8.0f);
    band_set_f32(ab, ldab, kl, ku, 3, 2, 9.0f);
    band_set_f32(ab, ldab, kl, ku, 3, 3, 10.0f);

    float x[] = {1.0f, 2.0f, 3.0f, 4.0f};
    float y[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    /* Expected: y = A^T*x
       y[0] = 1*1 + 3*2 = 7
       y[1] = 2*1 + 4*2 + 6*3 = 28
       y[2] = 5*2 + 7*3 + 9*4 = 73
       y[3] = 8*3 + 10*4 = 64
    */
    float expected[] = {7.0f, 28.0f, 73.0f, 64.0f};

    sgbmv_ref('T', m, n, kl, ku, 1.0f, ab, ldab, x, 1, 0.0f, y, 1);

    printf("Result y (A^T*x): [");
    for (int i = 0; i < 4; i++)
        printf(" %g", y[i]);
    printf(" ]\n");

    printf("Expected: [");
    for (int i = 0; i < 4; i++)
        printf(" %g", expected[i]);
    printf(" ]\n");

    int pass = 1;
    for (int i = 0; i < 4; i++) {
        if (!compare_f32(y[i], expected[i], 1e-5f)) {
            printf("FAIL at y[%d]: got %g, expected %g\n", i, y[i], expected[i]);
            pass = 0;
        }
    }

    printf("Status: %s\n", pass ? "✅ PASS" : "❌ FAIL");
}

/* Test 3: DGBMV with scaling and offset */
static void test_dgbmv_scaled(void) {
    printf("\n=== TEST 3: DGBMV with alpha=2.0, beta=0.5 ===\n");

    int m = 3, n = 3, kl = 1, ku = 1;
    int ldab = kl + ku + 1; /* = 3 */

    double ab[3 * 3];
    memset(ab, 0, sizeof(ab));

    /* 3x3 banded matrix:
       [1 2 0]
       [3 4 5]
       [0 6 7]
    */

    int idx;
    idx = ku + 0 - 0 + 0 * ldab;
    ab[idx] = 1.0;
    idx = ku + 0 - 1 + 1 * ldab;
    ab[idx] = 2.0;
    idx = ku + 1 - 0 + 0 * ldab;
    ab[idx] = 3.0;
    idx = ku + 1 - 1 + 1 * ldab;
    ab[idx] = 4.0;
    idx = ku + 1 - 2 + 2 * ldab;
    ab[idx] = 5.0;
    idx = ku + 2 - 1 + 1 * ldab;
    ab[idx] = 6.0;
    idx = ku + 2 - 2 + 2 * ldab;
    ab[idx] = 7.0;

    double x[] = {1.0, 2.0, 3.0};
    double y[] = {10.0, 20.0, 30.0}; /* Non-zero initial values */

    /* Expected: y := alpha*A*x + beta*y
                    = 2.0*A*x + 0.5*y
       A*x = [1*1 + 2*2, 3*1 + 4*2 + 5*3, 6*2 + 7*3]
           = [5, 26, 33]
       2.0*A*x = [10, 52, 66]
       0.5*y = [5, 10, 15]
       result = [15, 62, 81]
    */
    double expected[] = {15.0, 62.0, 81.0};

    dgbmv_ref('N', m, n, kl, ku, 2.0, ab, ldab, x, 1, 0.5, y, 1);

    printf("Result y: [");
    for (int i = 0; i < 3; i++)
        printf(" %g", y[i]);
    printf(" ]\n");

    printf("Expected: [");
    for (int i = 0; i < 3; i++)
        printf(" %g", expected[i]);
    printf(" ]\n");

    int pass = 1;
    for (int i = 0; i < 3; i++) {
        if (fabs(y[i] - expected[i]) > 1e-10) {
            printf("FAIL at y[%d]: got %g, expected %g\n", i, y[i], expected[i]);
            pass = 0;
        }
    }

    printf("Status: %s\n", pass ? "✅ PASS" : "❌ FAIL");
}

int main(void) {
    printf("╔════════════════════════════════════════════════════════╗\n");
    printf("║  GBMV Banded Matrix Operations - CORRECTED TESTS       ║\n");
    printf("║  Using proper BLAS band storage format                 ║\n");
    printf("╚════════════════════════════════════════════════════════╝\n");

    test_sgbmv_basic();
    test_sgbmv_transpose();
    test_dgbmv_scaled();

    printf("\n╔════════════════════════════════════════════════════════╗\n");
    printf("║  Test Summary                                          ║\n");
    printf("║  Expected: 3/3 PASS if GBMV implementations correct    ║\n");
    printf("╚════════════════════════════════════════════════════════╝\n");

    return 0;
}
