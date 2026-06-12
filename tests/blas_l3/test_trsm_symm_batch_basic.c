/**
 * @file test_trsm_symm_batch_basic.c
 * @brief Basic tests for TRSM/SYMM/SYRK/SYR2K batch operations (s/d/c/z)
 */

#include "../test_common.h"
#include "complex_math_builtins.h"

static float _Complex fc(float r, float i) {
    float _Complex v = 0.0f;
    __real__(v) = r;
    __imag__(v) = i;
    return v;
}

static double _Complex zc(double r, double i) {
    double _Complex v = 0.0;
    __real__(v) = r;
    __imag__(v) = i;
    return v;
}

extern void strsm_batch(char side, char uplo, char trans, char diag, int m, int n, float alpha, const float **a, int lda, float **b, int ldb, int batch_count);
extern void cblas_strsm_batch(char side, char uplo, char trans, char diag, int m, int n, float alpha, const float **a, int lda, float **b, int ldb, int batch_count);
extern void strsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n, float alpha, const float *a, int lda, long long stridea, float *b, int ldb, long long strideb, int batch_count);
extern void cblas_strsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n, float alpha, const float *a, int lda, long long stridea, float *b, int ldb, long long strideb, int batch_count);
extern void dtrsm_batch(char side, char uplo, char trans, char diag, int m, int n, double alpha, const double **a, int lda, double **b, int ldb, int batch_count);
extern void dtrsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n, double alpha, const double *a, int lda, long long stridea, double *b, int ldb, long long strideb, int batch_count);
extern void ctrsm_batch(char side, char uplo, char trans, char diag, int m, int n, float _Complex alpha, const float _Complex **a, int lda, float _Complex **b, int ldb, int batch_count);
extern void ctrsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n, float _Complex alpha, const float _Complex *a, int lda, long long stridea, float _Complex *b, int ldb, long long strideb, int batch_count);
extern void ztrsm_batch(char side, char uplo, char trans, char diag, int m, int n, double _Complex alpha, const double _Complex **a, int lda, double _Complex **b, int ldb, int batch_count);
extern void ztrsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n, double _Complex alpha, const double _Complex *a, int lda, long long stridea, double _Complex *b, int ldb, long long strideb, int batch_count);
extern void ssymm_batch(char side, char uplo, int m, int n, float alpha, const float **a, int lda, const float **b, int ldb, float beta, float **c, int ldc, int batch_count);
extern void cblas_ssymm_batch(char side, char uplo, int m, int n, float alpha, const float **a, int lda, const float **b, int ldb, float beta, float **c, int ldc, int batch_count);
extern void dsymm_batch(char side, char uplo, int m, int n, double alpha, const double **a, int lda, const double **b, int ldb, double beta, double **c, int ldc, int batch_count);
extern void csymm_batch(char side, char uplo, int m, int n, float _Complex alpha, const float _Complex **a, int lda, const float _Complex **b, int ldb, float _Complex beta, float _Complex **c, int ldc, int batch_count);
extern void zsymm_batch(char side, char uplo, int m, int n, double _Complex alpha, const double _Complex **a, int lda, const double _Complex **b, int ldb, double _Complex beta, double _Complex **c, int ldc, int batch_count);
extern void ssyrk_batch(char uplo, char trans, int n, int k, float alpha, const float **a, int lda, float beta, float **c, int ldc, int batch_count);
extern void cblas_ssyrk_batch(char uplo, char trans, int n, int k, float alpha, const float **a, int lda, float beta, float **c, int ldc, int batch_count);
extern void dsyrk_batch(char uplo, char trans, int n, int k, double alpha, const double **a, int lda, double beta, double **c, int ldc, int batch_count);
extern void csyrk_batch(char uplo, char trans, int n, int k, float _Complex alpha, const float _Complex **a, int lda, float _Complex beta, float _Complex **c, int ldc, int batch_count);
extern void zsyrk_batch(char uplo, char trans, int n, int k, double _Complex alpha, const double _Complex **a, int lda, double _Complex beta, double _Complex **c, int ldc, int batch_count);
extern void ssyr2k_batch(char uplo, char trans, int n, int k, float alpha, const float **a, int lda, const float **b, int ldb, float beta, float **c, int ldc, int batch_count);
extern void cblas_ssyr2k_batch(char uplo, char trans, int n, int k, float alpha, const float **a, int lda, const float **b, int ldb, float beta, float **c, int ldc, int batch_count);
extern void dsyr2k_batch(char uplo, char trans, int n, int k, double alpha, const double **a, int lda, const double **b, int ldb, double beta, double **c, int ldc, int batch_count);
extern void csyr2k_batch(char uplo, char trans, int n, int k, float _Complex alpha, const float _Complex **a, int lda, const float _Complex **b, int ldb, float _Complex beta, float _Complex **c, int ldc, int batch_count);
extern void zsyr2k_batch(char uplo, char trans, int n, int k, double _Complex alpha, const double _Complex **a, int lda, const double _Complex **b, int ldb, double _Complex beta, double _Complex **c, int ldc, int batch_count);

static void test_strsm_batch(void) {
    TEST_SUITE("strsm_batch");

    TEST_CASE("strsm_batch two 1x1 systems");
    {
        float A0[1] = {2.0f}, B0[1] = {8.0f};
        float A1[1] = {4.0f}, B1[1] = {12.0f};
        const float expected0[1] = {4.0f};
        const float expected1[1] = {3.0f};
        const float *Ap[2] = {A0, A1};
        float *Bp[2] = {B0, B1};
        strsm_batch('L', 'U', 'N', 'N', 1, 1, 1.0f, Ap, 1, Bp, 1, 2);
        ASSERT_TRUE(compare_float_array_ieee(B0, expected0, 1, 1e-5f), "strsm_batch batch0");
        ASSERT_TRUE(compare_float_array_ieee(B1, expected1, 1, 1e-5f), "strsm_batch batch1");
    }
    TEST_CASE("cblas_strsm_batch one system");
    {
        float A0[1] = {5.0f}, B0[1] = {10.0f};
        const float expected[1] = {2.0f};
        const float *Ap[1] = {A0};
        float *Bp[1] = {B0};
        cblas_strsm_batch('L', 'U', 'N', 'N', 1, 1, 1.0f, Ap, 1, Bp, 1, 1);
        ASSERT_TRUE(compare_float_array_ieee(B0, expected, 1, 1e-5f), "cblas_strsm_batch result");
    }
    TEST_CASE("strsm_batch_strided two systems");
    {
        float A[2] = {2.0f, 4.0f}, B[2] = {6.0f, 8.0f};
        const float expected[2] = {3.0f, 2.0f};
        strsm_batch_strided('L', 'U', 'N', 'N', 1, 1, 1.0f, A, 1, 1, B, 1, 1, 2);
        ASSERT_TRUE(compare_float_array_ieee(B, expected, 2, 1e-5f), "strsm_batch_strided result");
    }
    TEST_CASE("cblas_strsm_batch_strided one system");
    {
        float A[1] = {3.0f}, B[1] = {9.0f};
        const float expected[1] = {3.0f};
        cblas_strsm_batch_strided('L', 'U', 'N', 'N', 1, 1, 1.0f, A, 1, 1, B, 1, 1, 1);
        ASSERT_TRUE(compare_float_array_ieee(B, expected, 1, 1e-5f), "cblas_strsm_batch_strided result");
    }
    TEST_CASE("strsm_batch zero batch leaves RHS unchanged");
    {
        float A0[1] = {2.0f}, B0[1] = {8.0f};
        const float expected[1] = {8.0f};
        const float *Ap[1] = {A0};
        float *Bp[1] = {B0};
        strsm_batch('L', 'U', 'N', 'N', 1, 1, 1.0f, Ap, 1, Bp, 1, 0);
        ASSERT_TRUE(compare_float_array_ieee(B0, expected, 1, 0.0f), "strsm_batch zero batch");
    }
    TEST_CASE("strsm_batch alpha zero zeros RHS without requiring A");
    {
        float B0[1] = {NAN};
        float B1[1] = {INFINITY};
        const float expected0[1] = {0.0f};
        const float expected1[1] = {0.0f};
        float *Bp[2] = {B0, B1};

        strsm_batch('L', 'U', 'N', 'N', 1, 1, 0.0f, NULL, 1, Bp, 1, 2);
        ASSERT_TRUE(compare_float_array_ieee(B0, expected0, 1, 0.0f), "strsm_batch alpha zero batch0");
        ASSERT_TRUE(compare_float_array_ieee(B1, expected1, 1, 0.0f), "strsm_batch alpha zero batch1");
    }
    TEST_CASE("cblas_strsm_batch_strided zero batch leaves RHS unchanged");
    {
        float A[2] = {2.0f, 4.0f}, B[2] = {6.0f, 8.0f};
        const float expected[2] = {6.0f, 8.0f};
        cblas_strsm_batch_strided('L', 'U', 'N', 'N', 1, 1, 1.0f, A, 1, 1, B, 1, 1, 0);
        ASSERT_TRUE(compare_float_array_ieee(B, expected, 2, 0.0f), "cblas_strsm_batch_strided zero batch");
    }
    TEST_CASE("strsm_batch_strided alpha zero zeros RHS without requiring A");
    {
        float B[2] = {NAN, INFINITY};
        const float expected[2] = {0.0f, 0.0f};

        strsm_batch_strided('L', 'U', 'N', 'N', 1, 1, 0.0f, NULL, 1, 0, B, 1, 1, 2);
        ASSERT_TRUE(compare_float_array_ieee(B, expected, 2, 0.0f), "strsm_batch_strided alpha zero");
    }
}

static void test_dtrsm_batch(void) {
    TEST_SUITE("dtrsm_batch");

    TEST_CASE("dtrsm_batch one system");
    {
        double A0[1] = {2.0}, B0[1] = {8.0};
        const double expected[1] = {4.0};
        const double *Ap[1] = {A0};
        double *Bp[1] = {B0};
        dtrsm_batch('L', 'U', 'N', 'N', 1, 1, 1.0, Ap, 1, Bp, 1, 1);
        ASSERT_TRUE(compare_double_array_ieee(B0, expected, 1, 1e-12), "dtrsm_batch result");
    }
    TEST_CASE("dtrsm_batch_strided two systems");
    {
        double A[2] = {2.0, 5.0}, B[2] = {4.0, 15.0};
        const double expected[2] = {2.0, 3.0};
        dtrsm_batch_strided('L', 'U', 'N', 'N', 1, 1, 1.0, A, 1, 1, B, 1, 1, 2);
        ASSERT_TRUE(compare_double_array_ieee(B, expected, 2, 1e-12), "dtrsm_batch_strided result");
    }
    TEST_CASE("dtrsm_batch_strided zero batch leaves RHS unchanged");
    {
        double A[2] = {2.0, 5.0}, B[2] = {4.0, 15.0};
        const double expected[2] = {4.0, 15.0};
        dtrsm_batch_strided('L', 'U', 'N', 'N', 1, 1, 1.0, A, 1, 1, B, 1, 1, 0);
        ASSERT_TRUE(compare_double_array_ieee(B, expected, 2, 0.0), "dtrsm_batch_strided zero batch");
    }
    TEST_CASE("dtrsm_batch alpha zero zeros RHS without requiring A");
    {
        double B0[1] = {NAN};
        double B1[1] = {INFINITY};
        const double expected0[1] = {0.0};
        const double expected1[1] = {0.0};
        double *Bp[2] = {B0, B1};

        dtrsm_batch('L', 'U', 'N', 'N', 1, 1, 0.0, NULL, 1, Bp, 1, 2);
        ASSERT_TRUE(compare_double_array_ieee(B0, expected0, 1, 0.0), "dtrsm_batch alpha zero batch0");
        ASSERT_TRUE(compare_double_array_ieee(B1, expected1, 1, 0.0), "dtrsm_batch alpha zero batch1");
    }
    TEST_CASE("dtrsm_batch_strided alpha zero zeros RHS without requiring A");
    {
        double B[2] = {NAN, INFINITY};
        const double expected[2] = {0.0, 0.0};

        dtrsm_batch_strided('L', 'U', 'N', 'N', 1, 1, 0.0, NULL, 1, 0, B, 1, 1, 2);
        ASSERT_TRUE(compare_double_array_ieee(B, expected, 2, 0.0), "dtrsm_batch_strided alpha zero");
    }
}

static void test_ctrsm_batch(void) {
    TEST_SUITE("ctrsm_batch");

    TEST_CASE("ctrsm_batch 1x1 real diag: (6+4i)/2=3+2i");
    {
        float _Complex A0[1] = {fc(2.0f,0.0f)}, B0[1] = {fc(6.0f,4.0f)};
        const float _Complex a_expected[1] = {fc(2.0f, 0.0f)};
        const float _Complex b_expected[1] = {fc(3.0f, 2.0f)};
        const float _Complex *Ap[1] = {A0};
        float _Complex *Bp[1] = {B0};

        ctrsm_batch('L', 'U', 'N', 'N', 1, 1, fc(1.0f,0.0f), Ap, 1, Bp, 1, 1);
        ASSERT_TRUE(compare_complex_float_array_ieee(A0, a_expected, 1, 0.0f), "ctrsm_batch A unchanged");
        ASSERT_TRUE(compare_complex_float_array_ieee(B0, b_expected, 1, 1e-5f), "ctrsm_batch result");
    }
    TEST_CASE("ctrsm_batch_strided: (9+6i)/3=3+2i");
    {
        float _Complex A[1] = {fc(3.0f,0.0f)}, B[1] = {fc(9.0f,6.0f)};
        const float _Complex a_expected[1] = {fc(3.0f, 0.0f)};
        const float _Complex b_expected[1] = {fc(3.0f, 2.0f)};

        ctrsm_batch_strided('L', 'U', 'N', 'N', 1, 1, fc(1.0f,0.0f), A, 1, 1, B, 1, 1, 1);
        ASSERT_TRUE(compare_complex_float_array_ieee(A, a_expected, 1, 0.0f), "ctrsm_batch_strided A unchanged");
        ASSERT_TRUE(compare_complex_float_array_ieee(B, b_expected, 1, 1e-5f), "ctrsm_batch_strided result");
    }
    TEST_CASE("ctrsm_batch_strided zero batch leaves RHS unchanged");
    {
        float _Complex A[1] = {fc(3.0f, 0.0f)}, B[1] = {fc(9.0f, 6.0f)};
        const float _Complex a_expected[1] = {fc(3.0f, 0.0f)};
        const float _Complex b_expected[1] = {fc(9.0f, 6.0f)};

        ctrsm_batch_strided('L', 'U', 'N', 'N', 1, 1, fc(1.0f, 0.0f), A, 1, 1, B, 1, 1, 0);
        ASSERT_TRUE(compare_complex_float_array_ieee(A, a_expected, 1, 0.0f),
                    "ctrsm_batch_strided zero batch A unchanged");
        ASSERT_TRUE(compare_complex_float_array_ieee(B, b_expected, 1, 0.0f),
                    "ctrsm_batch_strided zero batch B unchanged");
    }
    TEST_CASE("ctrsm_batch alpha zero zeros RHS without requiring A");
    {
        float _Complex B0[1] = {fc(NAN, -INFINITY)};
        float _Complex B1[1] = {fc(INFINITY, -0.0f)};
        const float _Complex expected0[1] = {fc(0.0f, 0.0f)};
        const float _Complex expected1[1] = {fc(0.0f, 0.0f)};
        float _Complex *Bp[2] = {B0, B1};

        ctrsm_batch('L', 'U', 'N', 'N', 1, 1, fc(0.0f, 0.0f), NULL, 1, Bp, 1, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(B0, expected0, 1, 0.0f), "ctrsm_batch alpha zero batch0");
        ASSERT_TRUE(compare_complex_float_array_ieee(B1, expected1, 1, 0.0f), "ctrsm_batch alpha zero batch1");
    }
    TEST_CASE("ctrsm_batch_strided alpha zero zeros RHS without requiring A");
    {
        float _Complex B[2] = {fc(NAN, -INFINITY), fc(INFINITY, -0.0f)};
        const float _Complex expected[2] = {fc(0.0f, 0.0f), fc(0.0f, 0.0f)};

        ctrsm_batch_strided('L', 'U', 'N', 'N', 1, 1, fc(0.0f, 0.0f), NULL, 1, 0, B, 1, 1, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(B, expected, 2, 0.0f), "ctrsm_batch_strided alpha zero B");
    }
}

static void test_ztrsm_batch(void) {
    TEST_SUITE("ztrsm_batch");

    TEST_CASE("ztrsm_batch: (8+4i)/4=2+1i");
    {
        double _Complex A0[1] = {zc(4.0,0.0)}, B0[1] = {zc(8.0,4.0)};
        const double _Complex a_expected[1] = {zc(4.0, 0.0)};
        const double _Complex b_expected[1] = {zc(2.0, 1.0)};
        const double _Complex *Ap[1] = {A0};
        double _Complex *Bp[1] = {B0};

        ztrsm_batch('L', 'U', 'N', 'N', 1, 1, zc(1.0,0.0), Ap, 1, Bp, 1, 1);
        ASSERT_TRUE(compare_complex_double_array_ieee(A0, a_expected, 1, 0.0), "ztrsm_batch A unchanged");
        ASSERT_TRUE(compare_complex_double_array_ieee(B0, b_expected, 1, 1e-12), "ztrsm_batch result");
    }
    TEST_CASE("ztrsm_batch_strided: (6+4i)/2=3+2i");
    {
        double _Complex A[1] = {zc(2.0,0.0)}, B[1] = {zc(6.0,4.0)};
        const double _Complex a_expected[1] = {zc(2.0, 0.0)};
        const double _Complex b_expected[1] = {zc(3.0, 2.0)};

        ztrsm_batch_strided('L', 'U', 'N', 'N', 1, 1, zc(1.0,0.0), A, 1, 1, B, 1, 1, 1);
        ASSERT_TRUE(compare_complex_double_array_ieee(A, a_expected, 1, 0.0), "ztrsm_batch_strided A unchanged");
        ASSERT_TRUE(compare_complex_double_array_ieee(B, b_expected, 1, 1e-12), "ztrsm_batch_strided result");
    }
    TEST_CASE("ztrsm_batch zero batch leaves RHS unchanged");
    {
        double _Complex A0[1] = {zc(4.0, 0.0)}, B0[1] = {zc(8.0, 4.0)};
        const double _Complex a_expected[1] = {zc(4.0, 0.0)};
        const double _Complex b_expected[1] = {zc(8.0, 4.0)};
        const double _Complex *Ap[1] = {A0};
        double _Complex *Bp[1] = {B0};

        ztrsm_batch('L', 'U', 'N', 'N', 1, 1, zc(1.0, 0.0), Ap, 1, Bp, 1, 0);
        ASSERT_TRUE(compare_complex_double_array_ieee(A0, a_expected, 1, 0.0), "ztrsm_batch zero batch A unchanged");
        ASSERT_TRUE(compare_complex_double_array_ieee(B0, b_expected, 1, 0.0), "ztrsm_batch zero batch B unchanged");
    }
    TEST_CASE("ztrsm_batch alpha zero zeros RHS without requiring A");
    {
        double _Complex B0[1] = {zc(NAN, -INFINITY)};
        double _Complex B1[1] = {zc(INFINITY, -0.0)};
        const double _Complex expected0[1] = {zc(0.0, 0.0)};
        const double _Complex expected1[1] = {zc(0.0, 0.0)};
        double _Complex *Bp[2] = {B0, B1};

        ztrsm_batch('L', 'U', 'N', 'N', 1, 1, zc(0.0, 0.0), NULL, 1, Bp, 1, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(B0, expected0, 1, 0.0), "ztrsm_batch alpha zero batch0");
        ASSERT_TRUE(compare_complex_double_array_ieee(B1, expected1, 1, 0.0), "ztrsm_batch alpha zero batch1");
    }
    TEST_CASE("ztrsm_batch_strided alpha zero zeros RHS without requiring A");
    {
        double _Complex B[2] = {zc(NAN, -INFINITY), zc(INFINITY, -0.0)};
        const double _Complex expected[2] = {zc(0.0, 0.0), zc(0.0, 0.0)};

        ztrsm_batch_strided('L', 'U', 'N', 'N', 1, 1, zc(0.0, 0.0), NULL, 1, 0, B, 1, 1, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(B, expected, 2, 0.0), "ztrsm_batch_strided alpha zero B");
    }
}

static void test_ssymm_batch(void) {
    TEST_SUITE("ssymm_batch");

    TEST_CASE("ssymm_batch 2x2 symmetric times identity");
    {
        float A[4] = {2.0f,1.0f,1.0f,3.0f};
        float B[4] = {1.0f,0.0f,0.0f,1.0f};
        float C[4] = {0.0f,0.0f,0.0f,0.0f};
        const float expected[4] = {2.0f, 1.0f, 1.0f, 3.0f};
        const float *Ap[1]={A}; const float *Bp[1]={B}; float *Cp[1]={C};
        ssymm_batch('L','U',2,2,1.0f,Ap,2,Bp,2,0.0f,Cp,2,1);
        ASSERT_TRUE(compare_float_array_ieee(C, expected, 4, 1e-5f), "ssymm_batch result");
    }
    TEST_CASE("cblas_ssymm_batch 1x1 with alpha and beta");
    {
        float A[1]={5.0f}, B[1]={3.0f}, C[1]={1.0f};
        const float expected[1] = {30.5f};
        const float *Ap[1]={A}; const float *Bp[1]={B}; float *Cp[1]={C};
        cblas_ssymm_batch('L','U',1,1,2.0f,Ap,1,Bp,1,0.5f,Cp,1,1);
        ASSERT_TRUE(compare_float_array_ieee(C, expected, 1, 1e-4f), "cblas_ssymm_batch result");
    }
    TEST_CASE("ssymm_batch two 1x1 systems");
    {
        float A0[1]={3.0f},B0[1]={4.0f},C0[1]={0.0f};
        float A1[1]={2.0f},B1[1]={5.0f},C1[1]={0.0f};
        const float expected0[1] = {12.0f};
        const float expected1[1] = {10.0f};
        const float *Ap[2]={A0,A1}; const float *Bp[2]={B0,B1}; float *Cp[2]={C0,C1};
        ssymm_batch('L','U',1,1,1.0f,Ap,1,Bp,1,0.0f,Cp,1,2);
        ASSERT_TRUE(compare_float_array_ieee(C0, expected0, 1, 1e-5f), "ssymm_batch batch0");
        ASSERT_TRUE(compare_float_array_ieee(C1, expected1, 1, 1e-5f), "ssymm_batch batch1");
    }
    TEST_CASE("ssymm_batch zero batch leaves C unchanged");
    {
        float A[1] = {3.0f}, B[1] = {4.0f}, C[1] = {9.0f};
        const float expected[1] = {9.0f};
        const float *Ap[1] = {A};
        const float *Bp[1] = {B};
        float *Cp[1] = {C};
        ssymm_batch('L', 'U', 1, 1, 1.0f, Ap, 1, Bp, 1, 0.0f, Cp, 1, 0);
        ASSERT_TRUE(compare_float_array_ieee(C, expected, 1, 0.0f), "ssymm_batch zero batch");
    }
    TEST_CASE("ssymm_batch alpha zero scales C without input batches");
    {
        float C0[1] = {NAN};
        float C1[1] = {-0.0f};
        float expected0[1] = {NAN};
        float expected1[1] = {-0.0f};
        float *Cp[2] = {C0, C1};

        ssymm_batch('L', 'U', 1, 1, 0.0f, NULL, 1, NULL, 1, 2.0f, Cp, 1, 2);
        ASSERT_TRUE(compare_float_array_ieee(C0, expected0, 1, 0.0f), "ssymm_batch alpha zero batch0");
        ASSERT_TRUE(compare_float_array_ieee(C1, expected1, 1, 0.0f), "ssymm_batch alpha zero batch1");
    }
}

static void test_dsymm_batch(void) {
    TEST_SUITE("dsymm_batch");

    TEST_CASE("dsymm_batch 1x1: 3*4=12");
    {
        double A[1]={3.0},B[1]={4.0},C[1]={0.0};
        const double expected[1] = {12.0};
        const double *Ap[1]={A}; const double *Bp[1]={B}; double *Cp[1]={C};
        dsymm_batch('L','U',1,1,1.0,Ap,1,Bp,1,0.0,Cp,1,1);
        ASSERT_TRUE(compare_double_array_ieee(C, expected, 1, 1e-12), "dsymm_batch result");
    }
    TEST_CASE("dsymm_batch alpha zero scales C without input batches");
    {
        double C0[1] = {NAN};
        double C1[1] = {-0.0};
        double expected0[1] = {NAN};
        double expected1[1] = {-0.0};
        double *Cp[2] = {C0, C1};

        dsymm_batch('L', 'U', 1, 1, 0.0, NULL, 1, NULL, 1, 2.0, Cp, 1, 2);
        ASSERT_TRUE(compare_double_array_ieee(C0, expected0, 1, 0.0), "dsymm_batch alpha zero batch0");
        ASSERT_TRUE(compare_double_array_ieee(C1, expected1, 1, 0.0), "dsymm_batch alpha zero batch1");
    }
}

static void test_csymm_batch(void) {
    TEST_SUITE("csymm_batch");

    TEST_CASE("csymm_batch 1x1: 2*(2+0i)*(3+1i)=12+4i");
    {
        float _Complex A[1]={fc(2.0f,0.0f)},B[1]={fc(3.0f,1.0f)},C[1]={fc(0.0f,0.0f)};
        const float _Complex expected[1] = {fc(12.0f, 4.0f)};
        const float _Complex *Ap[1]={A}; const float _Complex *Bp[1]={B}; float _Complex *Cp[1]={C};
        csymm_batch('L','U',1,1,fc(2.0f,0.0f),Ap,1,Bp,1,fc(0.0f,0.0f),Cp,1,1);
        ASSERT_TRUE(compare_complex_float_array_ieee(C, expected, 1, 1e-5f), "csymm_batch result");
    }
    TEST_CASE("csymm_batch alpha zero scales C without input batches");
    {
        float _Complex C0[1] = {fc(NAN, -0.0f)};
        float _Complex C1[1] = {fc(INFINITY, -INFINITY)};
        float _Complex expected0[1];
        float _Complex expected1[1];
        float _Complex *Cp[2] = {C0, C1};

        expected0[0] = fc(2.0f, 0.0f) * C0[0];
        expected1[0] = fc(2.0f, 0.0f) * C1[0];

        csymm_batch('L', 'U', 1, 1, fc(0.0f, 0.0f), NULL, 1, NULL, 1, fc(2.0f, 0.0f), Cp, 1, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(C0, expected0, 1, 0.0f), "csymm_batch alpha zero batch0");
        ASSERT_TRUE(compare_complex_float_array_ieee(C1, expected1, 1, 0.0f), "csymm_batch alpha zero batch1");
    }
}

static void test_zsymm_batch(void) {
    TEST_SUITE("zsymm_batch");

    TEST_CASE("zsymm_batch 1x1: (3+0i)*(2+1i)=6+3i");
    {
        double _Complex A[1]={zc(3.0,0.0)},B[1]={zc(2.0,1.0)},C[1]={zc(0.0,0.0)};
        const double _Complex expected[1] = {zc(6.0, 3.0)};
        const double _Complex *Ap[1]={A}; const double _Complex *Bp[1]={B}; double _Complex *Cp[1]={C};
        zsymm_batch('L','U',1,1,zc(1.0,0.0),Ap,1,Bp,1,zc(0.0,0.0),Cp,1,1);
        ASSERT_TRUE(compare_complex_double_array_ieee(C, expected, 1, 1e-12), "zsymm_batch result");
    }
    TEST_CASE("zsymm_batch zero batch leaves C unchanged");
    {
        double _Complex A[1] = {zc(3.0, 0.0)}, B[1] = {zc(2.0, 1.0)}, C[1] = {zc(9.0, -4.0)};
        const double _Complex expected[1] = {zc(9.0, -4.0)};
        const double _Complex *Ap[1] = {A};
        const double _Complex *Bp[1] = {B};
        double _Complex *Cp[1] = {C};
        zsymm_batch('L', 'U', 1, 1, zc(1.0, 0.0), Ap, 1, Bp, 1, zc(0.0, 0.0), Cp, 1, 0);
        ASSERT_TRUE(compare_complex_double_array_ieee(C, expected, 1, 0.0), "zsymm_batch zero batch");
    }
    TEST_CASE("zsymm_batch alpha zero scales C without input batches");
    {
        double _Complex C0[1] = {zc(NAN, -0.0)};
        double _Complex C1[1] = {zc(INFINITY, -INFINITY)};
        double _Complex expected0[1];
        double _Complex expected1[1];
        double _Complex *Cp[2] = {C0, C1};

        expected0[0] = zc(2.0, 0.0) * C0[0];
        expected1[0] = zc(2.0, 0.0) * C1[0];

        zsymm_batch('L', 'U', 1, 1, zc(0.0, 0.0), NULL, 1, NULL, 1, zc(2.0, 0.0), Cp, 1, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(C0, expected0, 1, 0.0), "zsymm_batch alpha zero batch0");
        ASSERT_TRUE(compare_complex_double_array_ieee(C1, expected1, 1, 0.0), "zsymm_batch alpha zero batch1");
    }
}

static void test_ssyrk_batch(void) {
    TEST_SUITE("ssyrk_batch");

    TEST_CASE("ssyrk_batch n=1 k=2: 1^2+2^2=5");
    {
        float A[2]={1.0f,2.0f}, C[1]={0.0f};
        const float expected[1] = {5.0f};
        const float *Ap[1]={A}; float *Cp[1]={C};
        ssyrk_batch('U','N',1,2,1.0f,Ap,1,0.0f,Cp,1,1);
        ASSERT_TRUE(compare_float_array_ieee(C, expected, 1, 1e-5f), "ssyrk_batch result");
    }
    TEST_CASE("cblas_ssyrk_batch with beta: 5+0.5*10=10");
    {
        float A[2]={1.0f,2.0f}, C[1]={10.0f};
        const float expected[1] = {10.0f};
        const float *Ap[1]={A}; float *Cp[1]={C};
        cblas_ssyrk_batch('U','N',1,2,1.0f,Ap,1,0.5f,Cp,1,1);
        ASSERT_TRUE(compare_float_array_ieee(C, expected, 1, 1e-5f), "cblas_ssyrk_batch result");
    }
    TEST_CASE("ssyrk_batch two batches each 1x1");
    {
        float A0[1]={3.0f}, C0[1]={0.0f};
        float A1[1]={4.0f}, C1[1]={0.0f};
        const float expected0[1] = {9.0f};
        const float expected1[1] = {16.0f};
        const float *Ap[2]={A0,A1}; float *Cp[2]={C0,C1};
        ssyrk_batch('U','N',1,1,1.0f,Ap,1,0.0f,Cp,1,2);
        ASSERT_TRUE(compare_float_array_ieee(C0, expected0, 1, 1e-5f), "ssyrk_batch batch0");
        ASSERT_TRUE(compare_float_array_ieee(C1, expected1, 1, 1e-5f), "ssyrk_batch batch1");
    }
    TEST_CASE("ssyrk_batch zero batch leaves C unchanged");
    {
        float A[1] = {3.0f}, C[1] = {9.0f};
        const float expected[1] = {9.0f};
        const float *Ap[1] = {A};
        float *Cp[1] = {C};
        ssyrk_batch('U', 'N', 1, 1, 1.0f, Ap, 1, 0.0f, Cp, 1, 0);
        ASSERT_TRUE(compare_float_array_ieee(C, expected, 1, 0.0f), "ssyrk_batch zero batch");
    }
    TEST_CASE("ssyrk_batch k zero scales C without input batches");
    {
        float C0[1] = {NAN};
        float C1[1] = {-0.0f};
        float expected0[1] = {NAN};
        float expected1[1] = {-0.0f};
        float *Cp[2] = {C0, C1};

        ssyrk_batch('U', 'N', 1, 0, 1.0f, NULL, 1, 2.0f, Cp, 1, 2);
        ASSERT_TRUE(compare_float_array_ieee(C0, expected0, 1, 0.0f), "ssyrk_batch k zero batch0");
        ASSERT_TRUE(compare_float_array_ieee(C1, expected1, 1, 0.0f), "ssyrk_batch k zero batch1");
    }
}

static void test_dsyrk_batch(void) {
    TEST_SUITE("dsyrk_batch");

    TEST_CASE("dsyrk_batch n=1 k=2: 3^2+4^2=25");
    {
        double A[2]={3.0,4.0}, C[1]={0.0};
        const double expected[1] = {25.0};
        const double *Ap[1]={A}; double *Cp[1]={C};
        dsyrk_batch('U','N',1,2,1.0,Ap,1,0.0,Cp,1,1);
        ASSERT_TRUE(compare_double_array_ieee(C, expected, 1, 1e-12), "dsyrk_batch result");
    }
    TEST_CASE("dsyrk_batch k zero scales C without input batches");
    {
        double C0[1] = {NAN};
        double C1[1] = {-0.0};
        double expected0[1] = {NAN};
        double expected1[1] = {-0.0};
        double *Cp[2] = {C0, C1};

        dsyrk_batch('U', 'N', 1, 0, 1.0, NULL, 1, 2.0, Cp, 1, 2);
        ASSERT_TRUE(compare_double_array_ieee(C0, expected0, 1, 0.0), "dsyrk_batch k zero batch0");
        ASSERT_TRUE(compare_double_array_ieee(C1, expected1, 1, 0.0), "dsyrk_batch k zero batch1");
    }
}

static void test_csyrk_batch(void) {
    TEST_SUITE("csyrk_batch");

    TEST_CASE("csyrk_batch 1x1: (2+i)^2=3+4i");
    {
        float _Complex A[1]={fc(2.0f,1.0f)}, C[1]={fc(0.0f,0.0f)};
        const float _Complex expected[1] = {fc(3.0f, 4.0f)};
        const float _Complex *Ap[1]={A}; float _Complex *Cp[1]={C};
        csyrk_batch('U','N',1,1,fc(1.0f,0.0f),Ap,1,fc(0.0f,0.0f),Cp,1,1);
        ASSERT_TRUE(compare_complex_float_array_ieee(C, expected, 1, 1e-5f), "csyrk_batch result");
    }
    TEST_CASE("csyrk_batch k zero scales C without input batches");
    {
        float _Complex C0[1] = {fc(NAN, -0.0f)};
        float _Complex C1[1] = {fc(INFINITY, -INFINITY)};
        float _Complex expected0[1];
        float _Complex expected1[1];
        float _Complex *Cp[2] = {C0, C1};

        expected0[0] = fc(2.0f, 0.0f) * C0[0];
        expected1[0] = fc(2.0f, 0.0f) * C1[0];

        csyrk_batch('U', 'N', 1, 0, fc(1.0f, 0.0f), NULL, 1, fc(2.0f, 0.0f), Cp, 1, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(C0, expected0, 1, 0.0f), "csyrk_batch k zero batch0");
        ASSERT_TRUE(compare_complex_float_array_ieee(C1, expected1, 1, 0.0f), "csyrk_batch k zero batch1");
    }
}

static void test_zsyrk_batch(void) {
    TEST_SUITE("zsyrk_batch");

    TEST_CASE("zsyrk_batch 1x1: (1+2i)^2=-3+4i");
    {
        double _Complex A[1]={zc(1.0,2.0)}, C[1]={zc(0.0,0.0)};
        const double _Complex expected[1] = {zc(-3.0, 4.0)};
        const double _Complex *Ap[1]={A}; double _Complex *Cp[1]={C};
        zsyrk_batch('U','N',1,1,zc(1.0,0.0),Ap,1,zc(0.0,0.0),Cp,1,1);
        ASSERT_TRUE(compare_complex_double_array_ieee(C, expected, 1, 1e-12), "zsyrk_batch result");
    }
    TEST_CASE("zsyrk_batch zero batch leaves C unchanged");
    {
        double _Complex A[1] = {zc(1.0, 2.0)}, C[1] = {zc(9.0, -4.0)};
        const double _Complex expected[1] = {zc(9.0, -4.0)};
        const double _Complex *Ap[1] = {A};
        double _Complex *Cp[1] = {C};
        zsyrk_batch('U', 'N', 1, 1, zc(1.0, 0.0), Ap, 1, zc(0.0, 0.0), Cp, 1, 0);
        ASSERT_TRUE(compare_complex_double_array_ieee(C, expected, 1, 0.0), "zsyrk_batch zero batch");
    }
    TEST_CASE("zsyrk_batch k zero scales C without input batches");
    {
        double _Complex C0[1] = {zc(NAN, -0.0)};
        double _Complex C1[1] = {zc(INFINITY, -INFINITY)};
        double _Complex expected0[1];
        double _Complex expected1[1];
        double _Complex *Cp[2] = {C0, C1};

        expected0[0] = zc(2.0, 0.0) * C0[0];
        expected1[0] = zc(2.0, 0.0) * C1[0];

        zsyrk_batch('U', 'N', 1, 0, zc(1.0, 0.0), NULL, 1, zc(2.0, 0.0), Cp, 1, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(C0, expected0, 1, 0.0), "zsyrk_batch k zero batch0");
        ASSERT_TRUE(compare_complex_double_array_ieee(C1, expected1, 1, 0.0), "zsyrk_batch k zero batch1");
    }
}

static void test_ssyr2k_batch(void) {
    TEST_SUITE("ssyr2k_batch");

    TEST_CASE("ssyr2k_batch: A=[2,0] B=[1,0] => 2*(2+0)=4");
    {
        float A[2]={2.0f,0.0f}, B[2]={1.0f,0.0f}, C[1]={0.0f};
        const float expected[1] = {4.0f};
        const float *Ap[1]={A}; const float *Bp[1]={B}; float *Cp[1]={C};
        ssyr2k_batch('U','N',1,2,1.0f,Ap,1,Bp,1,0.0f,Cp,1,1);
        ASSERT_TRUE(compare_float_array_ieee(C, expected, 1, 1e-5f), "ssyr2k_batch result");
    }
    TEST_CASE("cblas_ssyr2k_batch with beta: 12+2*5=22");
    {
        float A[1]={3.0f}, B[1]={2.0f}, C[1]={5.0f};
        const float expected[1] = {22.0f};
        const float *Ap[1]={A}; const float *Bp[1]={B}; float *Cp[1]={C};
        cblas_ssyr2k_batch('U','N',1,1,1.0f,Ap,1,Bp,1,2.0f,Cp,1,1);
        ASSERT_TRUE(compare_float_array_ieee(C, expected, 1, 1e-5f), "cblas_ssyr2k_batch result");
    }
    TEST_CASE("ssyr2k_batch zero batch leaves C unchanged");
    {
        float A[1] = {3.0f}, B[1] = {2.0f}, C[1] = {5.0f};
        const float expected[1] = {5.0f};
        const float *Ap[1] = {A};
        const float *Bp[1] = {B};
        float *Cp[1] = {C};
        ssyr2k_batch('U', 'N', 1, 1, 1.0f, Ap, 1, Bp, 1, 2.0f, Cp, 1, 0);
        ASSERT_TRUE(compare_float_array_ieee(C, expected, 1, 0.0f), "ssyr2k_batch zero batch");
    }
    TEST_CASE("ssyr2k_batch alpha zero scales C without input batches");
    {
        float C0[1] = {NAN};
        float C1[1] = {-0.0f};
        float expected0[1] = {NAN};
        float expected1[1] = {-0.0f};
        float *Cp[2] = {C0, C1};

        ssyr2k_batch('U', 'N', 1, 1, 0.0f, NULL, 1, NULL, 1, 2.0f, Cp, 1, 2);
        ASSERT_TRUE(compare_float_array_ieee(C0, expected0, 1, 0.0f), "ssyr2k_batch alpha zero batch0");
        ASSERT_TRUE(compare_float_array_ieee(C1, expected1, 1, 0.0f), "ssyr2k_batch alpha zero batch1");
    }
}

static void test_dsyr2k_batch(void) {
    TEST_SUITE("dsyr2k_batch");

    TEST_CASE("dsyr2k_batch A=[4] B=[3]: 4*3+3*4=24");
    {
        double A[1]={4.0}, B[1]={3.0}, C[1]={0.0};
        const double expected[1] = {24.0};
        const double *Ap[1]={A}; const double *Bp[1]={B}; double *Cp[1]={C};
        dsyr2k_batch('U','N',1,1,1.0,Ap,1,Bp,1,0.0,Cp,1,1);
        ASSERT_TRUE(compare_double_array_ieee(C, expected, 1, 1e-12), "dsyr2k_batch result");
    }
    TEST_CASE("dsyr2k_batch alpha zero scales C without input batches");
    {
        double C0[1] = {NAN};
        double C1[1] = {-0.0};
        double expected0[1] = {NAN};
        double expected1[1] = {-0.0};
        double *Cp[2] = {C0, C1};

        dsyr2k_batch('U', 'N', 1, 1, 0.0, NULL, 1, NULL, 1, 2.0, Cp, 1, 2);
        ASSERT_TRUE(compare_double_array_ieee(C0, expected0, 1, 0.0), "dsyr2k_batch alpha zero batch0");
        ASSERT_TRUE(compare_double_array_ieee(C1, expected1, 1, 0.0), "dsyr2k_batch alpha zero batch1");
    }
}

static void test_csyr2k_batch(void) {
    TEST_SUITE("csyr2k_batch");

    TEST_CASE("csyr2k_batch: [1+0i]*[2+0i]: 2*(2+2)=4+0i");
    {
        float _Complex A[1]={fc(1.0f,0.0f)}, B[1]={fc(2.0f,0.0f)}, C[1]={fc(0.0f,0.0f)};
        const float _Complex expected[1] = {fc(4.0f, 0.0f)};
        const float _Complex *Ap[1]={A}; const float _Complex *Bp[1]={B}; float _Complex *Cp[1]={C};
        csyr2k_batch('U','N',1,1,fc(1.0f,0.0f),Ap,1,Bp,1,fc(0.0f,0.0f),Cp,1,1);
        ASSERT_TRUE(compare_complex_float_array_ieee(C, expected, 1, 1e-5f), "csyr2k_batch result");
    }
    TEST_CASE("csyr2k_batch alpha zero scales C without input batches");
    {
        float _Complex C0[1] = {fc(NAN, -0.0f)};
        float _Complex C1[1] = {fc(INFINITY, -INFINITY)};
        float _Complex expected0[1];
        float _Complex expected1[1];
        float _Complex *Cp[2] = {C0, C1};

        expected0[0] = fc(2.0f, 0.0f) * C0[0];
        expected1[0] = fc(2.0f, 0.0f) * C1[0];

        csyr2k_batch('U', 'N', 1, 1, fc(0.0f, 0.0f), NULL, 1, NULL, 1, fc(2.0f, 0.0f), Cp, 1, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(C0, expected0, 1, 0.0f), "csyr2k_batch alpha zero batch0");
        ASSERT_TRUE(compare_complex_float_array_ieee(C1, expected1, 1, 0.0f), "csyr2k_batch alpha zero batch1");
    }
}

static void test_zsyr2k_batch(void) {
    TEST_SUITE("zsyr2k_batch");

    TEST_CASE("zsyr2k_batch A=[2] B=[3]: 2*(2*3+3*2)=24 but alpha=1 => 12+12=24? No: 1*(6+6)=12");
    {
        /* alpha*(A*B^T + B*A^T) = 1*(2*3 + 3*2) = 1*12 = 12 */
        double _Complex A[1]={zc(2.0,0.0)}, B[1]={zc(3.0,0.0)}, C[1]={zc(0.0,0.0)};
        const double _Complex expected[1] = {zc(12.0, 0.0)};
        const double _Complex *Ap[1]={A}; const double _Complex *Bp[1]={B}; double _Complex *Cp[1]={C};
        zsyr2k_batch('U','N',1,1,zc(1.0,0.0),Ap,1,Bp,1,zc(0.0,0.0),Cp,1,1);
        ASSERT_TRUE(compare_complex_double_array_ieee(C, expected, 1, 1e-12), "zsyr2k_batch result");
    }
    TEST_CASE("zsyr2k_batch zero batch leaves C unchanged");
    {
        double _Complex A[1] = {zc(2.0, 0.0)}, B[1] = {zc(3.0, 0.0)}, C[1] = {zc(9.0, -4.0)};
        const double _Complex expected[1] = {zc(9.0, -4.0)};
        const double _Complex *Ap[1] = {A};
        const double _Complex *Bp[1] = {B};
        double _Complex *Cp[1] = {C};
        zsyr2k_batch('U', 'N', 1, 1, zc(1.0, 0.0), Ap, 1, Bp, 1, zc(0.0, 0.0), Cp, 1, 0);
        ASSERT_TRUE(compare_complex_double_array_ieee(C, expected, 1, 0.0), "zsyr2k_batch zero batch");
    }
    TEST_CASE("zsyr2k_batch alpha zero scales C without input batches");
    {
        double _Complex C0[1] = {zc(NAN, -0.0)};
        double _Complex C1[1] = {zc(INFINITY, -INFINITY)};
        double _Complex expected0[1];
        double _Complex expected1[1];
        double _Complex *Cp[2] = {C0, C1};

        expected0[0] = zc(2.0, 0.0) * C0[0];
        expected1[0] = zc(2.0, 0.0) * C1[0];

        zsyr2k_batch('U', 'N', 1, 1, zc(0.0, 0.0), NULL, 1, NULL, 1, zc(2.0, 0.0), Cp, 1, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(C0, expected0, 1, 0.0), "zsyr2k_batch alpha zero batch0");
        ASSERT_TRUE(compare_complex_double_array_ieee(C1, expected1, 1, 0.0), "zsyr2k_batch alpha zero batch1");
    }
}

int main(void) {
    test_strsm_batch();
    test_dtrsm_batch();
    test_ctrsm_batch();
    test_ztrsm_batch();
    test_ssymm_batch();
    test_dsymm_batch();
    test_csymm_batch();
    test_zsymm_batch();
    test_ssyrk_batch();
    test_dsyrk_batch();
    test_csyrk_batch();
    test_zsyrk_batch();
    test_ssyr2k_batch();
    test_dsyr2k_batch();
    test_csyr2k_batch();
    test_zsyr2k_batch();
    print_test_summary("TRSM/SYMM/SYRK/SYR2K Batch");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
