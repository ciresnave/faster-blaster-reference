/* Test for slansy_ - Symmetric matrix norm (single precision) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern float slansy_(const char *norm, const char *uplo, const int *n, const float *A, const int *lda, float *work);

#define TOL 1e-5f

/* Helper: compute expected Frobenius norm of symmetric matrix from stored triangle */
static float frobenius_sym(const float *A, int n, int lda, char uplo) {
    float sum = 0.0f;
    for (int i = 0; i < n; i++)
        sum += A[i + i * lda] * A[i + i * lda]; /* diagonal */
    if (uplo == 'U') {
        for (int j = 1; j < n; j++)
            for (int i = 0; i < j; i++)
                sum += 2.0f * A[i + j * lda] * A[i + j * lda]; /* off-diag counted twice */
    } else {
        for (int j = 0; j < n - 1; j++)
            for (int i = j + 1; i < n; i++)
                sum += 2.0f * A[i + j * lda] * A[i + j * lda];
    }
    return sqrtf(sum);
}

/* Helper: compute expected max norm */
static float max_sym(const float *A, int n, int lda, char uplo) {
    float mx = 0.0f;
    if (uplo == 'U') {
        for (int j = 0; j < n; j++)
            for (int i = 0; i <= j; i++) {
                float v = fabsf(A[i + j * lda]);
                if (v > mx)
                    mx = v;
            }
    } else {
        for (int j = 0; j < n; j++)
            for (int i = j; i < n; i++) {
                float v = fabsf(A[i + j * lda]);
                if (v > mx)
                    mx = v;
            }
    }
    return mx;
}

/* Helper: compute expected 1-norm (= inf-norm for symmetric) */
static float onenorm_sym(const float *A, int n, int lda, char uplo) {
    float mx = 0.0f;
    for (int i = 0; i < n; i++) {
        float sum = 0.0f;
        for (int j = 0; j < n; j++) {
            /* Access from stored triangle */
            float v;
            if (uplo == 'U')
                v = (i <= j) ? A[i + j * lda] : A[j + i * lda];
            else
                v = (i >= j) ? A[i + j * lda] : A[j + i * lda];
            sum += fabsf(v);
        }
        if (sum > mx)
            mx = sum;
    }
    return mx;
}

static void test_n0(void) {
    TEST_SUITE("slansy_ n=0");
    int n = 0, lda = 1;
    float work[1];
    float A[1] = {99.0f};
    float r;

    TEST_CASE("Max norm n=0");
    r = slansy_("M", "U", &n, A, &lda, work);
    ASSERT_EQ_FLT(r, 0.0f, TOL, "Max norm n=0 = 0");

    TEST_CASE("Frobenius norm n=0");
    r = slansy_("F", "U", &n, A, &lda, work);
    ASSERT_EQ_FLT(r, 0.0f, TOL, "Frobenius norm n=0 = 0");

    TEST_CASE("1-norm n=0");
    r = slansy_("1", "U", &n, A, &lda, work);
    ASSERT_EQ_FLT(r, 0.0f, TOL, "1-norm n=0 = 0");

    TEST_CASE("Inf norm n=0");
    r = slansy_("I", "U", &n, A, &lda, work);
    ASSERT_EQ_FLT(r, 0.0f, TOL, "Inf norm n=0 = 0");
}

static void test_n1(void) {
    TEST_SUITE("slansy_ n=1");
    int n = 1, lda = 1;
    float work[1];
    float A[1] = {-3.5f};
    float r;

    TEST_CASE("Max norm n=1");
    r = slansy_("M", "U", &n, A, &lda, work);
    ASSERT_EQ_FLT(r, 3.5f, TOL, "Max norm n=1");

    TEST_CASE("Frobenius norm n=1");
    r = slansy_("F", "U", &n, A, &lda, work);
    ASSERT_EQ_FLT(r, 3.5f, TOL, "Frobenius norm n=1");

    TEST_CASE("1-norm n=1");
    r = slansy_("1", "U", &n, A, &lda, work);
    ASSERT_EQ_FLT(r, 3.5f, TOL, "1-norm n=1");

    TEST_CASE("Inf norm n=1");
    r = slansy_("I", "U", &n, A, &lda, work);
    ASSERT_EQ_FLT(r, 3.5f, TOL, "Inf norm n=1");
}

static void test_2x2_upper(void) {
    TEST_SUITE("slansy_ 2x2 upper");
    /* A = [1 2; 2 4] stored upper: A = {1, *, 2, 4} with lda=2 */
    int n = 2, lda = 2;
    float work[2];
    float A[4] = {1.0f, 0.0f, 2.0f, 4.0f}; /* col-major upper */
    float r, expected;

    TEST_CASE("Max norm 2x2 upper");
    r = slansy_("M", "U", &n, A, &lda, work);
    expected = max_sym(A, n, lda, 'U');
    ASSERT_EQ_FLT(r, expected, TOL, "Max norm 2x2 upper");

    TEST_CASE("Frobenius norm 2x2 upper");
    r = slansy_("F", "U", &n, A, &lda, work);
    expected = frobenius_sym(A, n, lda, 'U');
    ASSERT_EQ_FLT(r, expected, TOL, "Frobenius norm 2x2 upper");

    TEST_CASE("1-norm 2x2 upper");
    r = slansy_("1", "U", &n, A, &lda, work);
    expected = onenorm_sym(A, n, lda, 'U');
    ASSERT_EQ_FLT(r, expected, TOL, "1-norm 2x2 upper");

    TEST_CASE("O-norm 2x2 upper");
    r = slansy_("O", "U", &n, A, &lda, work);
    ASSERT_EQ_FLT(r, expected, TOL, "O-norm 2x2 upper");

    TEST_CASE("Inf norm 2x2 upper");
    r = slansy_("I", "U", &n, A, &lda, work);
    ASSERT_EQ_FLT(r, expected, TOL, "Inf norm = 1-norm for symmetric");
}

static void test_2x2_lower(void) {
    TEST_SUITE("slansy_ 2x2 lower");
    /* A = [1 2; 2 4] stored lower: A = {1, 2, *, 4} with lda=2 */
    int n = 2, lda = 2;
    float work[2];
    float A[4] = {1.0f, 2.0f, 0.0f, 4.0f}; /* col-major lower */
    float r, expected;

    TEST_CASE("Max norm 2x2 lower");
    r = slansy_("M", "L", &n, A, &lda, work);
    expected = max_sym(A, n, lda, 'L');
    ASSERT_EQ_FLT(r, expected, TOL, "Max norm 2x2 lower");

    TEST_CASE("Frobenius norm 2x2 lower");
    r = slansy_("F", "L", &n, A, &lda, work);
    expected = frobenius_sym(A, n, lda, 'L');
    ASSERT_EQ_FLT(r, expected, TOL, "Frobenius norm 2x2 lower");

    TEST_CASE("1-norm 2x2 lower");
    r = slansy_("1", "L", &n, A, &lda, work);
    expected = onenorm_sym(A, n, lda, 'L');
    ASSERT_EQ_FLT(r, expected, TOL, "1-norm 2x2 lower");

    TEST_CASE("Inf norm 2x2 lower");
    r = slansy_("I", "L", &n, A, &lda, work);
    ASSERT_EQ_FLT(r, expected, TOL, "Inf norm = 1-norm for symmetric");
}

static void test_3x3_upper(void) {
    TEST_SUITE("slansy_ 3x3 upper");
    /* Symmetric matrix (upper stored):
     *  [2  -1   3]
     *  [-1  5  -2]
     *  [3  -2   1]
     * Upper storage col-major: col0={2,*,*}, col1={-1,5,*}, col2={3,-2,1}
     */
    int n = 3, lda = 3;
    float work[3];
    float A[9] = {2.0f, 0.0f, 0.0f, -1.0f, 5.0f, 0.0f, 3.0f, -2.0f, 1.0f};
    float r, expected;

    TEST_CASE("Max norm 3x3 upper");
    r = slansy_("M", "U", &n, A, &lda, work);
    expected = max_sym(A, n, lda, 'U');
    ASSERT_EQ_FLT(r, expected, TOL, "Max norm 3x3 upper");
    ASSERT_EQ_FLT(r, 5.0f, TOL, "Max norm 3x3 = 5");

    TEST_CASE("Frobenius norm 3x3 upper");
    r = slansy_("F", "U", &n, A, &lda, work);
    expected = frobenius_sym(A, n, lda, 'U');
    ASSERT_EQ_FLT(r, expected, TOL, "Frobenius norm 3x3 upper");
    /* 4+25+1 + 2*(1+9+4) = 30+28 = 58, sqrt(58) */
    ASSERT_EQ_FLT(r, sqrtf(58.0f), TOL, "Frobenius = sqrt(58)");

    TEST_CASE("1-norm 3x3 upper");
    r = slansy_("1", "U", &n, A, &lda, work);
    expected = onenorm_sym(A, n, lda, 'U');
    ASSERT_EQ_FLT(r, expected, TOL, "1-norm 3x3 upper");
    /* Row sums: |2|+|-1|+|3|=6, |-1|+|5|+|-2|=8, |3|+|-2|+|1|=6 -> max=8 */
    ASSERT_EQ_FLT(r, 8.0f, TOL, "1-norm 3x3 = 8");

    TEST_CASE("E-norm 3x3 upper (synonym for F)");
    r = slansy_("E", "U", &n, A, &lda, work);
    ASSERT_EQ_FLT(r, sqrtf(58.0f), TOL, "E-norm = Frobenius");
}

static void test_3x3_lower(void) {
    TEST_SUITE("slansy_ 3x3 lower");
    /* Same matrix as above but lower storage:
     * Lower storage col-major: col0={2,-1,3}, col1={*,5,-2}, col2={*,*,1}
     */
    int n = 3, lda = 3;
    float work[3];
    float A[9] = {2.0f, -1.0f, 3.0f, 0.0f, 5.0f, -2.0f, 0.0f, 0.0f, 1.0f};
    float r, expected;

    TEST_CASE("Max norm 3x3 lower");
    r = slansy_("M", "L", &n, A, &lda, work);
    expected = max_sym(A, n, lda, 'L');
    ASSERT_EQ_FLT(r, expected, TOL, "Max norm 3x3 lower");
    ASSERT_EQ_FLT(r, 5.0f, TOL, "Max norm 3x3 lower = 5");

    TEST_CASE("Frobenius norm 3x3 lower");
    r = slansy_("F", "L", &n, A, &lda, work);
    expected = frobenius_sym(A, n, lda, 'L');
    ASSERT_EQ_FLT(r, expected, TOL, "Frobenius norm 3x3 lower");
    ASSERT_EQ_FLT(r, sqrtf(58.0f), TOL, "Frobenius 3x3 lower = sqrt(58)");

    TEST_CASE("1-norm 3x3 lower");
    r = slansy_("1", "L", &n, A, &lda, work);
    expected = onenorm_sym(A, n, lda, 'L');
    ASSERT_EQ_FLT(r, expected, TOL, "1-norm 3x3 lower");
    ASSERT_EQ_FLT(r, 8.0f, TOL, "1-norm 3x3 lower = 8");
}

static void test_identity(void) {
    TEST_SUITE("slansy_ identity matrix");
    int n = 4, lda = 4;
    float work[4];
    float A[16];
    for (int i = 0; i < 16; i++)
        A[i] = 0.0f;
    for (int i = 0; i < 4; i++)
        A[i + i * 4] = 1.0f;
    float r;

    TEST_CASE("Max norm identity");
    r = slansy_("M", "U", &n, A, &lda, work);
    ASSERT_EQ_FLT(r, 1.0f, TOL, "Max norm I = 1");

    TEST_CASE("Frobenius norm identity");
    r = slansy_("F", "U", &n, A, &lda, work);
    ASSERT_EQ_FLT(r, 2.0f, TOL, "Frobenius norm I = 2 (sqrt(4))");

    TEST_CASE("1-norm identity");
    r = slansy_("1", "U", &n, A, &lda, work);
    ASSERT_EQ_FLT(r, 1.0f, TOL, "1-norm I = 1");

    TEST_CASE("Inf norm identity");
    r = slansy_("I", "U", &n, A, &lda, work);
    ASSERT_EQ_FLT(r, 1.0f, TOL, "Inf norm I = 1");
}

static void test_case_insensitive(void) {
    TEST_SUITE("slansy_ case insensitivity");
    int n = 2, lda = 2;
    float work[2];
    float A[4] = {3.0f, 0.0f, 1.0f, 2.0f};
    float r1, r2;

    TEST_CASE("'m' == 'M'");
    r1 = slansy_("M", "U", &n, A, &lda, work);
    r2 = slansy_("m", "U", &n, A, &lda, work);
    ASSERT_EQ_FLT(r1, r2, TOL, "lowercase m");

    TEST_CASE("'f' == 'F'");
    r1 = slansy_("F", "U", &n, A, &lda, work);
    r2 = slansy_("f", "U", &n, A, &lda, work);
    ASSERT_EQ_FLT(r1, r2, TOL, "lowercase f");

    TEST_CASE("'i' == 'I'");
    r1 = slansy_("I", "U", &n, A, &lda, work);
    r2 = slansy_("i", "U", &n, A, &lda, work);
    ASSERT_EQ_FLT(r1, r2, TOL, "lowercase i");

    TEST_CASE("'o' == 'O' == '1'");
    r1 = slansy_("1", "U", &n, A, &lda, work);
    r2 = slansy_("o", "U", &n, A, &lda, work);
    ASSERT_EQ_FLT(r1, r2, TOL, "lowercase o");
    r2 = slansy_("O", "U", &n, A, &lda, work);
    ASSERT_EQ_FLT(r1, r2, TOL, "uppercase O");

    TEST_CASE("'l' uplo");
    float AU[4] = {3.0f, 0.0f, 1.0f, 2.0f};
    float AL[4] = {3.0f, 1.0f, 0.0f, 2.0f};
    r1 = slansy_("M", "L", &n, AL, &lda, work);
    r2 = slansy_("M", "l", &n, AL, &lda, work);
    ASSERT_EQ_FLT(r1, r2, TOL, "lowercase uplo l");
}

static void test_lda_larger(void) {
    TEST_SUITE("slansy_ lda > n");
    /* 2x2 symmetric stored in array with lda=4 */
    int n = 2, lda = 4;
    float work[2];
    float A[8] = {5.0f, 0.0f, 0.0f, 0.0f, 3.0f, 7.0f, 0.0f, 0.0f};
    float r;

    TEST_CASE("Max norm with lda>n upper");
    r = slansy_("M", "U", &n, A, &lda, work);
    ASSERT_EQ_FLT(r, 7.0f, TOL, "Max norm lda>n");

    TEST_CASE("Frobenius norm with lda>n upper");
    r = slansy_("F", "U", &n, A, &lda, work);
    /* diag: 25+49=74, off-diag: 2*9=18, total=92 */
    ASSERT_EQ_FLT(r, sqrtf(92.0f), TOL, "Frobenius norm lda>n");

    TEST_CASE("1-norm with lda>n upper");
    r = slansy_("1", "U", &n, A, &lda, work);
    /* row sums: |5|+|3|=8, |3|+|7|=10 -> max=10 */
    ASSERT_EQ_FLT(r, 10.0f, TOL, "1-norm lda>n");
}

int main(void) {
    test_n0();
    test_n1();
    test_2x2_upper();
    test_2x2_lower();
    test_3x3_upper();
    test_3x3_lower();
    test_identity();
    test_case_insensitive();
    test_lda_larger();
    print_test_summary("slansy_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
