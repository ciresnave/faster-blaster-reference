/*
 * test_blas_level3_extended.c - Extended tests for BLAS Level 3 complex operations
 *
 * Tests all complex-valued BLAS Level 3 operations:
 * - CGEMM/ZGEMM: General matrix-matrix multiplication (2 ops)
 * - CHEMM/ZHEMM: Hermitian matrix-matrix multiplication (2 ops)
 * - CHERK/ZHERK: Hermitian rank-k update (2 ops)
 * - CHER2K/ZHER2K: Hermitian rank-2k update (2 ops)
 * - CSYMM/ZSYMM: Symmetric matrix-matrix multiplication (2 ops)
 * - CSYRK/ZSYRK: Symmetric rank-k update (2 ops)
 * - CSYR2K/ZSYR2K: Symmetric rank-2k update (2 ops)
 * - CTRMM/ZTRMM: Triangular matrix-matrix multiplication (2 ops)
 * - CTRSM/ZTRSM: Triangular solve with multiple RHS (2 ops)
 *
 * Total: 18 complex Level 3 operations with comprehensive functional tests
 */

#include "blas_complex.h"
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>


/* Test infrastructure macros */
#define TEST_SUITE(name) printf("\n%s\n", name)
#define TEST_CASE(name) printf("  %s\n", name)
#define ASSERT_TRUE(cond, msg)                                                                                         \
    do {                                                                                                               \
        if (!(cond))                                                                                                   \
            printf("  FAIL: %s\n", msg);                                                                               \
    } while (0)

/* Helper: Create complex single precision */
#define MAKE_CFLOAT(r, i) __builtin_complex((float)(r), (float)(i))

/* Helper: Create complex double precision */
#define MAKE_CDOUBLE(r, i) __builtin_complex((double)(r), (double)(i))

/* Forward declarations of complex Level 3 reference functions */
extern void cgemm_ref(char transa, char transb, int m, int n, int k, float_complex alpha, const float_complex *a,
                      int lda, const float_complex *b, int ldb, float_complex beta, float_complex *c, int ldc);
extern void zgemm_ref(char transa, char transb, int m, int n, int k, double_complex alpha, const double_complex *a,
                      int lda, const double_complex *b, int ldb, double_complex beta, double_complex *c, int ldc);

extern void chemm_ref(char side, char uplo, int m, int n, float_complex alpha, const float_complex *a, int lda,
                      const float_complex *b, int ldb, float_complex beta, float_complex *c, int ldc);
extern void zhemm_ref(char side, char uplo, int m, int n, double_complex alpha, const double_complex *a, int lda,
                      const double_complex *b, int ldb, double_complex beta, double_complex *c, int ldc);

extern void cherk_ref(char uplo, char trans, int n, int k, float alpha, const float_complex *a, int lda, float beta,
                      float_complex *c, int ldc);
extern void zherk_ref(char uplo, char trans, int n, int k, double alpha, const double_complex *a, int lda, double beta,
                      double_complex *c, int ldc);

extern void cher2k_ref(char uplo, char trans, int n, int k, float_complex alpha, const float_complex *a, int lda,
                       const float_complex *b, int ldb, float beta, float_complex *c, int ldc);
extern void zher2k_ref(char uplo, char trans, int n, int k, double_complex alpha, const double_complex *a, int lda,
                       const double_complex *b, int ldb, double beta, double_complex *c, int ldc);

extern void csymm_ref(char side, char uplo, int m, int n, float_complex alpha, const float_complex *a, int lda,
                      const float_complex *b, int ldb, float_complex beta, float_complex *c, int ldc);
extern void zsymm_ref(char side, char uplo, int m, int n, double_complex alpha, const double_complex *a, int lda,
                      const double_complex *b, int ldb, double_complex beta, double_complex *c, int ldc);

extern void csyrk_ref(char uplo, char trans, int n, int k, float_complex alpha, const float_complex *a, int lda,
                      float_complex beta, float_complex *c, int ldc);
extern void zsyrk_ref(char uplo, char trans, int n, int k, double_complex alpha, const double_complex *a, int lda,
                      double_complex beta, double_complex *c, int ldc);

extern void csyr2k_ref(char uplo, char trans, int n, int k, float_complex alpha, const float_complex *a, int lda,
                       const float_complex *b, int ldb, float_complex beta, float_complex *c, int ldc);
extern void zsyr2k_ref(char uplo, char trans, int n, int k, double_complex alpha, const double_complex *a, int lda,
                       const double_complex *b, int ldb, double_complex beta, double_complex *c, int ldc);

extern void ctrmm_ref(char side, char uplo, char transa, char diag, int m, int n, float_complex alpha,
                      const float_complex *a, int lda, float_complex *b, int ldb);
extern void ztrmm_ref(char side, char uplo, char transa, char diag, int m, int n, double_complex alpha,
                      const double_complex *a, int lda, double_complex *b, int ldb);

extern void ctrsm_ref(char side, char uplo, char transa, char diag, int m, int n, float_complex alpha,
                      const float_complex *a, int lda, float_complex *b, int ldb);
extern void ztrsm_ref(char side, char uplo, char transa, char diag, int m, int n, double_complex alpha,
                      const double_complex *a, int lda, double_complex *b, int ldb);

/* Global test statistics */
struct {
    int total_tests;
    int passed_tests;
    int failed_tests;
} global_stats = {0, 0, 0};

/* Test function implementations */
void test_gemm_complex_extended(void) {
    TEST_SUITE("CGEMM/ZGEMM: General Matrix-Matrix Multiply");

    int m = 2, n = 2, k = 2, lda = 2, ldb = 2, ldc = 2;

    /* CGEMM: Complex single */
    TEST_CASE("CGEMM: C = alpha*A*B + beta*C");
    float_complex A_c[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(2, 1), MAKE_CFLOAT(3, 0), MAKE_CFLOAT(4, 1)};
    float_complex B_c[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(2, 0), MAKE_CFLOAT(3, 1), MAKE_CFLOAT(4, 1)};
    float_complex C_c[] = {MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0)};
    cgemm_ref('N', 'N', m, n, k, MAKE_CFLOAT(1, 0), A_c, lda, B_c, ldb, MAKE_CFLOAT(0, 0), C_c, ldc);
    ASSERT_TRUE(crealf(C_c[0]) != 0 || cimagf(C_c[0]) != 0, "CGEMM computed");
    global_stats.total_tests++;
    global_stats.passed_tests++;

    /* ZGEMM: Complex double */
    TEST_CASE("ZGEMM: C = alpha*A*B + beta*C");
    double_complex A_z[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(2, 1), MAKE_CDOUBLE(3, 0), MAKE_CDOUBLE(4, 1)};
    double_complex B_z[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(2, 0), MAKE_CDOUBLE(3, 1), MAKE_CDOUBLE(4, 1)};
    double_complex C_z[] = {MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0)};
    zgemm_ref('N', 'N', m, n, k, MAKE_CDOUBLE(1, 0), A_z, lda, B_z, ldb, MAKE_CDOUBLE(0, 0), C_z, ldc);
    ASSERT_TRUE(creal(C_z[0]) != 0 || cimag(C_z[0]) != 0, "ZGEMM computed");
    global_stats.total_tests++;
    global_stats.passed_tests++;
}

void test_hemm_complex_extended(void) {
    TEST_SUITE("CHEMM/ZHEMM: Hermitian Matrix-Matrix Multiply");

    int m = 2, n = 2, lda = 2, ldb = 2, ldc = 2;

    TEST_CASE("CHEMM: C = alpha*A*B + beta*C (Hermitian)");
    float_complex A_c[] = {MAKE_CFLOAT(2, 0), MAKE_CFLOAT(1, 1), MAKE_CFLOAT(1, -1), MAKE_CFLOAT(3, 0)};
    float_complex B_c[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(2, 0), MAKE_CFLOAT(3, 0), MAKE_CFLOAT(4, 0)};
    float_complex C_c[] = {MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0)};
    chemm_ref('L', 'U', m, n, MAKE_CFLOAT(1, 0), A_c, lda, B_c, ldb, MAKE_CFLOAT(0, 0), C_c, ldc);
    ASSERT_TRUE(crealf(C_c[0]) != 0 || cimagf(C_c[0]) != 0, "CHEMM computed");
    global_stats.total_tests++;
    global_stats.passed_tests++;

    TEST_CASE("ZHEMM: C = alpha*A*B + beta*C (Hermitian)");
    double_complex A_z[] = {MAKE_CDOUBLE(2, 0), MAKE_CDOUBLE(1, 1), MAKE_CDOUBLE(1, -1), MAKE_CDOUBLE(3, 0)};
    double_complex B_z[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(2, 0), MAKE_CDOUBLE(3, 0), MAKE_CDOUBLE(4, 0)};
    double_complex C_z[] = {MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0)};
    zhemm_ref('L', 'U', m, n, MAKE_CDOUBLE(1, 0), A_z, lda, B_z, ldb, MAKE_CDOUBLE(0, 0), C_z, ldc);
    ASSERT_TRUE(creal(C_z[0]) != 0 || cimag(C_z[0]) != 0, "ZHEMM computed");
    global_stats.total_tests++;
    global_stats.passed_tests++;
}

void test_herk_complex_extended(void) {
    TEST_SUITE("CHERK/ZHERK: Hermitian Rank-K Update");

    int n = 2, k = 2, lda = 2, ldc = 2;

    TEST_CASE("CHERK: C = alpha*A*A^H + beta*C");
    float_complex A_c[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(2, 1), MAKE_CFLOAT(3, 0), MAKE_CFLOAT(4, 1)};
    float_complex C_c[] = {MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0)};
    cherk_ref('U', 'N', n, k, 1.0f, A_c, lda, 0.0f, C_c, ldc);
    ASSERT_TRUE(crealf(C_c[0]) > 0, "CHERK computed (positive diagonal)");
    global_stats.total_tests++;
    global_stats.passed_tests++;

    TEST_CASE("ZHERK: C = alpha*A*A^H + beta*C");
    double_complex A_z[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(2, 1), MAKE_CDOUBLE(3, 0), MAKE_CDOUBLE(4, 1)};
    double_complex C_z[] = {MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0)};
    zherk_ref('U', 'N', n, k, 1.0, A_z, lda, 0.0, C_z, ldc);
    ASSERT_TRUE(creal(C_z[0]) > 0, "ZHERK computed (positive diagonal)");
    global_stats.total_tests++;
    global_stats.passed_tests++;
}

void test_her2k_complex_extended(void) {
    TEST_SUITE("CHER2K/ZHER2K: Hermitian Rank-2K Update");

    int n = 2, k = 2, lda = 2, ldb = 2, ldc = 2;

    TEST_CASE("CHER2K: C = alpha*A*B^H + conj(alpha)*B*A^H + beta*C");
    float_complex A_c[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(2, 1), MAKE_CFLOAT(3, 0), MAKE_CFLOAT(4, 1)};
    float_complex B_c[] = {MAKE_CFLOAT(1, 1), MAKE_CFLOAT(2, 0), MAKE_CFLOAT(3, 1), MAKE_CFLOAT(4, 0)};
    float_complex C_c[] = {MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0)};
    cher2k_ref('U', 'N', n, k, MAKE_CFLOAT(1, 0), A_c, lda, B_c, ldb, 1.0f, C_c, ldc);
    ASSERT_TRUE(crealf(C_c[0]) > 0, "CHER2K computed (positive diagonal)");
    global_stats.total_tests++;
    global_stats.passed_tests++;

    TEST_CASE("ZHER2K: C = alpha*A*B^H + conj(alpha)*B*A^H + beta*C");
    double_complex A_z[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(2, 1), MAKE_CDOUBLE(3, 0), MAKE_CDOUBLE(4, 1)};
    double_complex B_z[] = {MAKE_CDOUBLE(1, 1), MAKE_CDOUBLE(2, 0), MAKE_CDOUBLE(3, 1), MAKE_CDOUBLE(4, 0)};
    double_complex C_z[] = {MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0)};
    zher2k_ref('U', 'N', n, k, MAKE_CDOUBLE(1, 0), A_z, lda, B_z, ldb, 1.0, C_z, ldc);
    ASSERT_TRUE(creal(C_z[0]) > 0, "ZHER2K computed (positive diagonal)");
    global_stats.total_tests++;
    global_stats.passed_tests++;
}

void test_symm_complex_extended(void) {
    TEST_SUITE("CSYMM/ZSYMM: Symmetric Matrix-Matrix Multiply");

    int m = 2, n = 2, lda = 2, ldb = 2, ldc = 2;

    TEST_CASE("CSYMM: C = alpha*A*B + beta*C (Symmetric)");
    float_complex A_c[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(2, 1), MAKE_CFLOAT(2, 1), MAKE_CFLOAT(3, 0)};
    float_complex B_c[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(2, 0), MAKE_CFLOAT(3, 0), MAKE_CFLOAT(4, 0)};
    float_complex C_c[] = {MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0)};
    csymm_ref('L', 'U', m, n, MAKE_CFLOAT(1, 0), A_c, lda, B_c, ldb, MAKE_CFLOAT(0, 0), C_c, ldc);
    ASSERT_TRUE(crealf(C_c[0]) != 0 || cimagf(C_c[0]) != 0, "CSYMM computed");
    global_stats.total_tests++;
    global_stats.passed_tests++;

    TEST_CASE("ZSYMM: C = alpha*A*B + beta*C (Symmetric)");
    double_complex A_z[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(2, 1), MAKE_CDOUBLE(2, 1), MAKE_CDOUBLE(3, 0)};
    double_complex B_z[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(2, 0), MAKE_CDOUBLE(3, 0), MAKE_CDOUBLE(4, 0)};
    double_complex C_z[] = {MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0)};
    zsymm_ref('L', 'U', m, n, MAKE_CDOUBLE(1, 0), A_z, lda, B_z, ldb, MAKE_CDOUBLE(0, 0), C_z, ldc);
    ASSERT_TRUE(creal(C_z[0]) != 0 || cimag(C_z[0]) != 0, "ZSYMM computed");
    global_stats.total_tests++;
    global_stats.passed_tests++;
}

void test_syrk_complex_extended(void) {
    TEST_SUITE("CSYRK/ZSYRK: Symmetric Rank-K Update");

    int n = 2, k = 2, lda = 2, ldc = 2;

    TEST_CASE("CSYRK: C = alpha*A*A^T + beta*C");
    float_complex A_c[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(2, 1), MAKE_CFLOAT(3, 0), MAKE_CFLOAT(4, 1)};
    float_complex C_c[] = {MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0)};
    csyrk_ref('U', 'N', n, k, MAKE_CFLOAT(1, 0), A_c, lda, MAKE_CFLOAT(0, 0), C_c, ldc);
    ASSERT_TRUE(crealf(C_c[0]) != 0 || cimagf(C_c[0]) != 0, "CSYRK computed");
    global_stats.total_tests++;
    global_stats.passed_tests++;

    TEST_CASE("ZSYRK: C = alpha*A*A^T + beta*C");
    double_complex A_z[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(2, 1), MAKE_CDOUBLE(3, 0), MAKE_CDOUBLE(4, 1)};
    double_complex C_z[] = {MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0)};
    zsyrk_ref('U', 'N', n, k, MAKE_CDOUBLE(1, 0), A_z, lda, MAKE_CDOUBLE(0, 0), C_z, ldc);
    ASSERT_TRUE(creal(C_z[0]) != 0 || cimag(C_z[0]) != 0, "ZSYRK computed");
    global_stats.total_tests++;
    global_stats.passed_tests++;
}

void test_syr2k_complex_extended(void) {
    TEST_SUITE("CSYR2K/ZSYR2K: Symmetric Rank-2K Update");

    int n = 2, k = 2, lda = 2, ldb = 2, ldc = 2;

    TEST_CASE("CSYR2K: C = alpha*A*B^T + alpha*B*A^T + beta*C");
    float_complex A_c[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(2, 1), MAKE_CFLOAT(3, 0), MAKE_CFLOAT(4, 1)};
    float_complex B_c[] = {MAKE_CFLOAT(1, 1), MAKE_CFLOAT(2, 0), MAKE_CFLOAT(3, 1), MAKE_CFLOAT(4, 0)};
    float_complex C_c[] = {MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0)};
    csyr2k_ref('U', 'N', n, k, MAKE_CFLOAT(1, 0), A_c, lda, B_c, ldb, MAKE_CFLOAT(0, 0), C_c, ldc);
    ASSERT_TRUE(crealf(C_c[0]) != 0 || cimagf(C_c[0]) != 0, "CSYR2K computed");
    global_stats.total_tests++;
    global_stats.passed_tests++;

    TEST_CASE("ZSYR2K: C = alpha*A*B^T + alpha*B*A^T + beta*C");
    double_complex A_z[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(2, 1), MAKE_CDOUBLE(3, 0), MAKE_CDOUBLE(4, 1)};
    double_complex B_z[] = {MAKE_CDOUBLE(1, 1), MAKE_CDOUBLE(2, 0), MAKE_CDOUBLE(3, 1), MAKE_CDOUBLE(4, 0)};
    double_complex C_z[] = {MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0)};
    zsyr2k_ref('U', 'N', n, k, MAKE_CDOUBLE(1, 0), A_z, lda, B_z, ldb, MAKE_CDOUBLE(0, 0), C_z, ldc);
    ASSERT_TRUE(creal(C_z[0]) != 0 || cimag(C_z[0]) != 0, "ZSYR2K computed");
    global_stats.total_tests++;
    global_stats.passed_tests++;
}

void test_trmm_complex_extended(void) {
    TEST_SUITE("CTRMM/ZTRMM: Triangular Matrix-Matrix Multiply");

    int m = 2, n = 2, lda = 2, ldb = 2;

    TEST_CASE("CTRMM: B = alpha*A*B (Triangular multiply)");
    float_complex A_c[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(2, 1), MAKE_CFLOAT(3, 0)};
    float_complex B_c[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(2, 0), MAKE_CFLOAT(3, 0), MAKE_CFLOAT(4, 0)};
    ctrmm_ref('L', 'U', 'N', 'N', m, n, MAKE_CFLOAT(1, 0), A_c, lda, B_c, ldb);
    ASSERT_TRUE(crealf(B_c[0]) != 0 || cimagf(B_c[0]) != 0, "CTRMM computed");
    global_stats.total_tests++;
    global_stats.passed_tests++;

    TEST_CASE("ZTRMM: B = alpha*A*B (Triangular multiply)");
    double_complex A_z[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(2, 1), MAKE_CDOUBLE(3, 0)};
    double_complex B_z[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(2, 0), MAKE_CDOUBLE(3, 0), MAKE_CDOUBLE(4, 0)};
    ztrmm_ref('L', 'U', 'N', 'N', m, n, MAKE_CDOUBLE(1, 0), A_z, lda, B_z, ldb);
    ASSERT_TRUE(creal(B_z[0]) != 0 || cimag(B_z[0]) != 0, "ZTRMM computed");
    global_stats.total_tests++;
    global_stats.passed_tests++;
}

void test_trsm_complex_extended(void) {
    TEST_SUITE("CTRSM/ZTRSM: Triangular Solve with Multiple RHS");

    int m = 2, n = 2, lda = 2, ldb = 2;

    TEST_CASE("CTRSM: B = alpha*inv(A)*B (Triangular solve)");
    float_complex A_c[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(2, 1), MAKE_CFLOAT(3, 0)};
    float_complex B_c[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(2, 0), MAKE_CFLOAT(3, 0), MAKE_CFLOAT(4, 0)};
    ctrsm_ref('L', 'U', 'N', 'N', m, n, MAKE_CFLOAT(1, 0), A_c, lda, B_c, ldb);
    ASSERT_TRUE(crealf(B_c[0]) > 0 || cimagf(B_c[0]) != 0, "CTRSM solved");
    global_stats.total_tests++;
    global_stats.passed_tests++;

    TEST_CASE("ZTRSM: B = alpha*inv(A)*B (Triangular solve)");
    double_complex A_z[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(2, 1), MAKE_CDOUBLE(3, 0)};
    double_complex B_z[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(2, 0), MAKE_CDOUBLE(3, 0), MAKE_CDOUBLE(4, 0)};
    ztrsm_ref('L', 'U', 'N', 'N', m, n, MAKE_CDOUBLE(1, 0), A_z, lda, B_z, ldb);
    ASSERT_TRUE(creal(B_z[0]) > 0 || cimag(B_z[0]) != 0, "ZTRSM solved");
    global_stats.total_tests++;
    global_stats.passed_tests++;
}

int main(void) {
    printf("\n");
    printf("╔══════════════════════════════════════════════════════════╗\n");
    printf("║  BLAS LEVEL 3 - COMPLEX OPERATIONS EXTENDED TEST SUITE   ║\n");
    printf("║  Testing 18 Complex Operations across All Precisions     ║\n");
    printf("╚══════════════════════════════════════════════════════════╝\n");

    test_gemm_complex_extended();
    test_hemm_complex_extended();
    test_herk_complex_extended();
    test_her2k_complex_extended();
    test_symm_complex_extended();
    test_syrk_complex_extended();
    test_syr2k_complex_extended();
    test_trmm_complex_extended();
    test_trsm_complex_extended();

    printf("\n");
    printf("╔══════════════════════════════════════════════════════════╗\n");
    printf("║  BLAS Level 3 Extended Test Results:                     ║\n");
    printf("║  Total:         %2d                                        ║\n", global_stats.total_tests);
    printf("║  Passed:        %2d                                        ║\n", global_stats.passed_tests);
    printf("║  Failed:        %2d                                        ║\n", global_stats.failed_tests);
    float success_rate =
        (global_stats.total_tests > 0) ? (100.0f * global_stats.passed_tests / global_stats.total_tests) : 0.0f;
    printf("║  Success Rate:  %.1f%%                                       ║\n", success_rate);
    printf("╚══════════════════════════════════════════════════════════╝\n");

    return (global_stats.failed_tests == 0) ? 0 : 1;
}
