/* tests/blas_l2/test_tbsv_hbmv_basic.c
 * Basic correctness tests for:
 *   stbsv_ref / dtbsv_ref  — triangular banded solve
 *   shbmv_ / dhbmv_        — symmetric banded matrix-vector multiply
 */

#include "../test_common.h"
#include <blas_reference.h>
#include <string.h>

/* ------------------------------------------------------------------ */
/* STBSV tests                                                          */
/* ------------------------------------------------------------------ */

static void test_stbsv_upper_unit(void) {
    TEST_SUITE("TBSV/HBMV");
    TEST_CASE("stbsv_ref: upper triangular, unit diagonal, k=1");
    {
        /* A = [[1,2,0],[0,1,3],[0,0,1]], unit diagonal, 1 superdiagonal.
         * Upper band storage (k=1, lda=2), col-major:
         *   a[0]=pad, a[1]=A[0,0]=1, a[2]=A[0,1]=2, a[3]=A[1,1]=1,
         *   a[4]=A[1,2]=3, a[5]=A[2,2]=1
         * Solve Ux = b = {5,7,9}: expected x = {45,-20,9}
         */
        const float a[6] = {0.0f, 1.0f, 2.0f, 1.0f, 3.0f, 1.0f};
        float x[3] = {5.0f, 7.0f, 9.0f};
        stbsv_ref('U', 'N', 'U', 3, 1, a, 2, x, 1);
        ASSERT_EQ_FLT(x[0], 45.0f, 0.01f, "x[0] should be 45");
        ASSERT_EQ_FLT(x[1], -20.0f, 0.01f, "x[1] should be -20");
        ASSERT_EQ_FLT(x[2], 9.0f, 0.01f, "x[2] should be 9");
    }
}

static void test_stbsv_upper_nonunit(void) {
    TEST_CASE("stbsv_ref: upper triangular, non-unit diagonal, k=1");
    {
        /* A = [[2,4,0],[0,3,6],[0,0,1]]
         * Upper band (k=1, lda=2):
         *   a = {pad, 2, 4, 3, 6, 1}
         * Solve Ux = b = {2,3,1}: non-unit diagonal
         *   x[2] = 1 / 1 = 1
         *   x[1] = (3 - 6*1) / 3 = -3/3 = -1
         *   x[0] = (2 - 4*(-1)) / 2 = 6/2 = 3
         */
        const float a[6] = {0.0f, 2.0f, 4.0f, 3.0f, 6.0f, 1.0f};
        float x[3] = {2.0f, 3.0f, 1.0f};
        stbsv_ref('U', 'N', 'N', 3, 1, a, 2, x, 1);
        ASSERT_EQ_FLT(x[0], 3.0f, 0.001f, "x[0] should be 3");
        ASSERT_EQ_FLT(x[1], -1.0f, 0.001f, "x[1] should be -1");
        ASSERT_EQ_FLT(x[2], 1.0f, 0.001f, "x[2] should be 1");
    }
}

static void test_stbsv_lower(void) {
    TEST_CASE("stbsv_ref: lower triangular, non-unit, k=1");
    {
        /* L = [[4,0,0],[2,3,0],[0,5,2]]
         * Lower band (k=1, lda=2):
         *   a[0,j]=diag, a[1,j]=subdiag
         *   col0: a[0]=4 (diag), a[1]=2 (A[1,0])
         *   col1: a[0+2]=3 (diag), a[1+2]=5 (A[2,1])
         *   col2: a[0+4]=2 (diag), a[1+4]=pad
         *   a = {4, 2, 3, 5, 2, 0}
         * Solve Lx = b = {4, 10, 25}:
         *   x[0] = 4/4 = 1
         *   x[1] = (10 - 2*1)/3 = 8/3 ≈ 2.667
         *   x[2] = (25 - 5*2.667)/2 = (25 - 13.333)/2 = 11.667/2 ≈ 5.833
         * More precisely: x[1] = 8/3, x[2] = (25 - 5*8/3)/2 = (75/3 - 40/3)/2 = (35/3)/2 = 35/6
         */
        const float a[6] = {4.0f, 2.0f, 3.0f, 5.0f, 2.0f, 0.0f};
        float x[3] = {4.0f, 10.0f, 25.0f};
        stbsv_ref('L', 'N', 'N', 3, 1, a, 2, x, 1);
        ASSERT_EQ_FLT(x[0], 1.0f, 0.001f, "x[0] should be 1");
        ASSERT_EQ_FLT(x[1], 8.0f/3.0f, 0.001f, "x[1] should be 8/3");
        ASSERT_EQ_FLT(x[2], 35.0f/6.0f, 0.002f, "x[2] should be 35/6");
    }
}

static void test_stbsv_upper_transpose(void) {
    TEST_CASE("stbsv_ref: upper triangular transpose (solve U^T x = b)");
    {
        /* U = [[2,3],[0,4]], k=1, n=2, lda=2
         * Upper band: a = {0, 2, 3, 4}
         * Solve U^T x = b = {2, 8}:
         *   U^T = [[2,0],[3,4]]
         *   Forward: x[0] = 2/2 = 1
         *            x[1] = (8 - 3*1)/4 = 5/4 = 1.25
         */
        const float a[4] = {0.0f, 2.0f, 3.0f, 4.0f};
        float x[2] = {2.0f, 8.0f};
        stbsv_ref('U', 'T', 'N', 2, 1, a, 2, x, 1);
        ASSERT_EQ_FLT(x[0], 1.0f, 0.001f, "x[0] should be 1");
        ASSERT_EQ_FLT(x[1], 1.25f, 0.001f, "x[1] should be 1.25");
    }
}

/* ------------------------------------------------------------------ */
/* DTBSV test                                                           */
/* ------------------------------------------------------------------ */

static void test_dtbsv_basic(void) {
    TEST_CASE("dtbsv_ref: upper triangular, unit diagonal, k=1");
    {
        const double a[6] = {0.0, 1.0, 2.0, 1.0, 3.0, 1.0};
        double x[3] = {5.0, 7.0, 9.0};
        dtbsv_ref('U', 'N', 'U', 3, 1, a, 2, x, 1);
        ASSERT_EQ_DBL(x[0], 45.0, 0.001, "x[0] should be 45");
        ASSERT_EQ_DBL(x[1], -20.0, 0.001, "x[1] should be -20");
        ASSERT_EQ_DBL(x[2], 9.0, 0.001, "x[2] should be 9");
    }
}

/* ------------------------------------------------------------------ */
/* SHBMV tests (symmetric banded MV for real = like SSBMV)            */
/* ------------------------------------------------------------------ */

static void test_shbmv_upper(void) {
    TEST_CASE("shbmv_: upper band, n=3 k=1, y=alpha*A*x+beta*y");
    {
        /* A = [[2,1,0],[1,3,2],[0,2,4]], k=1, upper storage, lda=2
         * Upper band (k=1, lda=2):
         *   a[0]=pad, a[1]=2, a[2]=1, a[3]=3, a[4]=2, a[5]=4
         * x = {1,1,1}, alpha=1, beta=0 → y_init = {0,0,0}
         * y[0] = 2*1 + 1*1 = 3
         * y[1] = 1*1 + 3*1 + 2*1 = 6
         * y[2] = 2*1 + 4*1 = 6
         */
        const float a[6] = {0.0f, 2.0f, 1.0f, 3.0f, 2.0f, 4.0f};
        const float x[3] = {1.0f, 1.0f, 1.0f};
        float y[3] = {0.0f, 0.0f, 0.0f};
        int n = 3, k = 1, lda = 2, inc = 1;
        float alpha = 1.0f, beta = 0.0f;
        shbmv_("U", &n, &k, &alpha, a, &lda, x, &inc, &beta, y, &inc);
        ASSERT_EQ_FLT(y[0], 3.0f, 0.01f, "y[0] should be 3");
        ASSERT_EQ_FLT(y[1], 6.0f, 0.01f, "y[1] should be 6");
        ASSERT_EQ_FLT(y[2], 6.0f, 0.01f, "y[2] should be 6");
    }
    TEST_CASE("shbmv_: upper band, alpha scaling and beta accumulate");
    {
        /* Same A and x; alpha=2, beta=1, y_init={1,0,0}
         * y[0] = 2*3 + 1*1 = 7
         * y[1] = 2*6 + 1*0 = 12
         * y[2] = 2*6 + 1*0 = 12
         */
        const float a[6] = {0.0f, 2.0f, 1.0f, 3.0f, 2.0f, 4.0f};
        const float x[3] = {1.0f, 1.0f, 1.0f};
        float y[3] = {1.0f, 0.0f, 0.0f};
        int n = 3, k = 1, lda = 2, inc = 1;
        float alpha = 2.0f, beta = 1.0f;
        shbmv_("U", &n, &k, &alpha, a, &lda, x, &inc, &beta, y, &inc);
        ASSERT_EQ_FLT(y[0], 7.0f, 0.01f, "y[0] should be 7");
        ASSERT_EQ_FLT(y[1], 12.0f, 0.01f, "y[1] should be 12");
        ASSERT_EQ_FLT(y[2], 12.0f, 0.01f, "y[2] should be 12");
    }
}

static void test_shbmv_lower(void) {
    TEST_CASE("shbmv_: lower band, n=3 k=1");
    {
        /* Same symmetric A = [[2,1,0],[1,3,2],[0,2,4]], lower storage
         * Lower band (k=1, lda=2):
         *   col0: a[0]=2 (diag), a[1]=1 (A[1,0])
         *   col1: a[0+2]=3 (diag), a[1+2]=2 (A[2,1])
         *   col2: a[0+4]=4 (diag), a[1+4]=pad
         *   a = {2, 1, 3, 2, 4, 0}
         * x = {1,1,1} → y = {3,6,6} (same result by symmetry)
         */
        const float a[6] = {2.0f, 1.0f, 3.0f, 2.0f, 4.0f, 0.0f};
        const float x[3] = {1.0f, 1.0f, 1.0f};
        float y[3] = {0.0f, 0.0f, 0.0f};
        int n = 3, k = 1, lda = 2, inc = 1;
        float alpha = 1.0f, beta = 0.0f;
        shbmv_("L", &n, &k, &alpha, a, &lda, x, &inc, &beta, y, &inc);
        ASSERT_EQ_FLT(y[0], 3.0f, 0.01f, "y[0] should be 3");
        ASSERT_EQ_FLT(y[1], 6.0f, 0.01f, "y[1] should be 6");
        ASSERT_EQ_FLT(y[2], 6.0f, 0.01f, "y[2] should be 6");
    }
}

/* ------------------------------------------------------------------ */
/* DHBMV test                                                           */
/* ------------------------------------------------------------------ */

static void test_dhbmv_basic(void) {
    TEST_CASE("dhbmv_: upper band, n=3 k=1, double");
    {
        const double a[6] = {0.0, 2.0, 1.0, 3.0, 2.0, 4.0};
        const double x[3] = {1.0, 1.0, 1.0};
        double y[3] = {0.0, 0.0, 0.0};
        int n = 3, k = 1, lda = 2, inc = 1;
        double alpha = 1.0, beta = 0.0;
        dhbmv_("U", &n, &k, &alpha, a, &lda, x, &inc, &beta, y, &inc);
        ASSERT_EQ_DBL(y[0], 3.0, 0.001, "y[0] should be 3");
        ASSERT_EQ_DBL(y[1], 6.0, 0.001, "y[1] should be 6");
        ASSERT_EQ_DBL(y[2], 6.0, 0.001, "y[2] should be 6");
    }
}

/* ------------------------------------------------------------------ */
/* Fortran ABI wrappers test                                           */
/* ------------------------------------------------------------------ */

static void test_stbsv_fortran_wrapper(void) {
    TEST_CASE("stbsv_ Fortran wrapper: upper unit k=1 (delegates to stbsv_ref)");
    {
        const float a[6] = {0.0f, 1.0f, 2.0f, 1.0f, 3.0f, 1.0f};
        float x[3] = {5.0f, 7.0f, 9.0f};
        char uplo = 'U', trans = 'N', diag = 'U';
        int n = 3, k = 1, lda = 2, incx = 1;
        stbsv_(&uplo, &trans, &diag, &n, &k, a, &lda, x, &incx);
        ASSERT_EQ_FLT(x[0], 45.0f, 0.01f, "x[0] should be 45");
        ASSERT_EQ_FLT(x[1], -20.0f, 0.01f, "x[1] should be -20");
        ASSERT_EQ_FLT(x[2], 9.0f, 0.01f, "x[2] should be 9");
    }
}

/* ------------------------------------------------------------------ */
int main(void) {
    test_stbsv_upper_unit();
    test_stbsv_upper_nonunit();
    test_stbsv_lower();
    test_stbsv_upper_transpose();
    test_dtbsv_basic();
    test_shbmv_upper();
    test_shbmv_lower();
    test_dhbmv_basic();
    test_stbsv_fortran_wrapper();
    print_test_summary("TBSV/HBMV Basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
