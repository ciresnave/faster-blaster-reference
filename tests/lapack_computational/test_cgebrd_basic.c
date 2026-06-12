#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cf(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_cgebrd_basic(void) {
    TEST_SUITE("cgebrd_ basic");

    TEST_CASE("Rejects negative m");
    {
        int m = -1;
        int n = 1;
        float _Complex a[1] = {make_cf(0.0F, 0.0F)};
        int lda = 1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float _Complex tauq[1] = {make_cf(0.0F, 0.0F)};
        float _Complex taup[1] = {make_cf(0.0F, 0.0F)};
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};
        int lwork = 1;
        int info = 0;

        cgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "cgebrd negative m info");
    }

    TEST_CASE("Rejects negative n");
    {
        int m = 1;
        int n = -1;
        float _Complex a[1] = {make_cf(0.0F, 0.0F)};
        int lda = 1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float _Complex tauq[1] = {make_cf(0.0F, 0.0F)};
        float _Complex taup[1] = {make_cf(0.0F, 0.0F)};
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};
        int lwork = 1;
        int info = 0;

        cgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "cgebrd negative n info");
    }

    TEST_CASE("Rejects invalid lda");
    {
        int m = 2;
        int n = 1;
        float _Complex a[2] = {make_cf(1.0F, 0.0F), make_cf(2.0F, 0.0F)};
        int lda = 1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float _Complex tauq[1] = {make_cf(0.0F, 0.0F)};
        float _Complex taup[1] = {make_cf(0.0F, 0.0F)};
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};
        int lwork = 1;
        int info = 0;

        cgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, -4, "cgebrd invalid lda info");
    }

    TEST_CASE("Rejects invalid lwork");
    {
        int m = 1;
        int n = 1;
        float _Complex a[1] = {make_cf(1.0F, 0.0F)};
        int lda = 1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float _Complex tauq[1] = {make_cf(0.0F, 0.0F)};
        float _Complex taup[1] = {make_cf(0.0F, 0.0F)};
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};
        int lwork = 0;
        int info = 0;

        cgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, -10, "cgebrd invalid lwork info");
    }

    TEST_CASE("Workspace query reports positive size");
    {
        int m = 3;
        int n = 2;
        float _Complex a[6] = {make_cf(0.0F, 0.0F)};
        int lda = 3;
        float d[2] = {0.0F, 0.0F};
        float e[2] = {0.0F, 0.0F};
        float _Complex tauq[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex taup[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex work[1] = {make_cf(-1.0F, 3.0F)};
        int lwork = -1;
        int info = -1;

        cgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cgebrd workspace query info");
        ASSERT_EQ_FLT(crealf(work[0]), 1.0F, 0.0F, "cgebrd workspace query size");
        ASSERT_EQ_FLT(cimagf(work[0]), 0.0F, 0.0F, "cgebrd workspace query imag");
    }

    TEST_CASE("m=0 quick-return preserves guards");
    {
        int m = 0;
        int n = 2;
        float _Complex A[1] = {make_cf(1.0F, -2.0F)};
        int lda = 1;
        float d[1] = {-0.0F};
        float e[1] = {INFINITY};
        float _Complex tauq[1] = {make_cf(-3.0F, 4.0F)};
        float _Complex taup[1] = {make_cf(5.0F, -6.0F)};
        float _Complex work[1] = {make_cf(7.0F, 8.0F)};
        int lwork = 1;
        int info = -123;
        const float _Complex expected_A[1] = {make_cf(1.0F, -2.0F)};
        const float expected_d[1] = {-0.0F};
        const float expected_e[1] = {INFINITY};
        const float _Complex expected_tauq[1] = {make_cf(-3.0F, 4.0F)};
        const float _Complex expected_taup[1] = {make_cf(5.0F, -6.0F)};
        const float _Complex expected_work[1] = {make_cf(7.0F, 8.0F)};
        cgebrd_(&m, &n, A, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "cgebrd_ info for m=0");
        ASSERT_TRUE(compare_complex_float_array_ieee(A, expected_A, 1, 0.0F), "cgebrd_ preserves A");
        ASSERT_TRUE(compare_float_array_ieee(d, expected_d, 1, 0.0F), "cgebrd_ preserves d");
        ASSERT_TRUE(compare_float_array_ieee(e, expected_e, 1, 0.0F), "cgebrd_ preserves e");
        ASSERT_TRUE(compare_complex_float_array_ieee(tauq, expected_tauq, 1, 0.0F), "cgebrd_ preserves tauq");
        ASSERT_TRUE(compare_complex_float_array_ieee(taup, expected_taup, 1, 0.0F), "cgebrd_ preserves taup");
        ASSERT_TRUE(compare_complex_float_array_ieee(work, expected_work, 1, 0.0F), "cgebrd_ preserves work");
    }

    TEST_CASE("1x1 complex pivot is normalized to a positive real bidiagonal value");
    {
        int m = 1;
        int n = 1;
        float _Complex a[1] = {make_cf(-3.0F, 0.0F)};
        int lda = 1;
        float d[1] = {0.0F};
        float e[1] = {7.0F};
        float _Complex tauq[1] = {make_cf(0.0F, 0.0F)};
        float _Complex taup[1] = {make_cf(5.0F, -6.0F)};
        float _Complex work[1] = {make_cf(7.0F, 8.0F)};
        int lwork = 1;
        int info = -1;

        cgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cgebrd 1x1 info");
        ASSERT_EQ_FLT(d[0], 3.0F, 0.0F, "cgebrd 1x1 singular value");
        ASSERT_EQ_FLT(crealf(a[0]), 3.0F, 0.0F, "cgebrd 1x1 reduced pivot real part");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 0.0F, "cgebrd 1x1 reduced pivot imaginary part");
        ASSERT_EQ_FLT(crealf(tauq[0]), 2.0F, 0.0F, "cgebrd 1x1 tauq real part");
        ASSERT_EQ_FLT(cimagf(tauq[0]), 0.0F, 0.0F, "cgebrd 1x1 tauq imaginary part");
        ASSERT_TRUE(compare_complex_float_array_ieee(taup, (const float _Complex[]){make_cf(0.0F, 0.0F)}, 1, 0.0F),
                    "cgebrd 1x1 taup zero");
        ASSERT_EQ_FLT(e[0], 7.0F, 0.0F, "cgebrd 1x1 e unchanged");
    }
}

int main(void) {
    srand(42);
    test_cgebrd_basic();
    print_test_summary("cgebrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
