#ifndef PGETRS_LABEL
#error PGETRS_LABEL must be defined before including this template.
#endif

#ifndef PGETRS_TYPE
#error PGETRS_TYPE must be defined before including this template.
#endif

#ifndef PGETRS_MAKE
#error PGETRS_MAKE must be defined before including this template.
#endif

#ifndef PGETRS_ASSERT_EQ
#error PGETRS_ASSERT_EQ must be defined before including this template.
#endif

#ifndef PGETRS_ADJOINT
#error PGETRS_ADJOINT must be defined before including this template.
#endif

#ifndef PGETRS_ADJOINT_TRANS
#error PGETRS_ADJOINT_TRANS must be defined before including this template.
#endif

#ifndef PGETRF_CALL
#error PGETRF_CALL must be defined before including this template.
#endif

#ifndef PGETRS_CALL
#error PGETRS_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void pgetrs_assert_vector_eq(const PGETRS_TYPE *actual, const PGETRS_TYPE *expected,
                                    int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        PGETRS_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void pgetrs_compute_rhs_notrans(const PGETRS_TYPE *a, int lda, int n,
                                       const PGETRS_TYPE *x, PGETRS_TYPE *b) {
    for (int row = 0; row < n; ++row) {
        PGETRS_TYPE sum = PGETRS_MAKE(0.0, 0.0);

        for (int col = 0; col < n; ++col) {
            sum += a[row + (col * lda)] * x[col];
        }

        b[row] = sum;
    }
}

static void pgetrs_compute_rhs_adjoint(const PGETRS_TYPE *a, int lda, int n,
                                       const PGETRS_TYPE *x, PGETRS_TYPE *b) {
    for (int row = 0; row < n; ++row) {
        PGETRS_TYPE sum = PGETRS_MAKE(0.0, 0.0);

        for (int col = 0; col < n; ++col) {
            sum += PGETRS_ADJOINT(a[col + (row * lda)]) * x[col];
        }

        b[row] = sum;
    }
}

static void test_pgetrs_basic(void) {
    TEST_SUITE(PGETRS_LABEL " basic");

    TEST_CASE(PGETRS_LABEL ": n=0 quick return preserves buffers");
    {
        char trans = 'N';
        int n = 0;
        int nrhs = 1;
        int ia = 3;
        int ja = 5;
        int ib = 7;
        int jb = 9;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {8};
        int info = -123;
        PGETRS_TYPE a[1] = {PGETRS_MAKE(1.0, -2.0)};
        PGETRS_TYPE b[1] = {PGETRS_MAKE(5.0, -1.0)};
        PGETRS_TYPE expected_b[1] = {PGETRS_MAKE(5.0, -1.0)};

        PGETRS_CALL(&trans, &n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, PGETRS_LABEL " quick return info");
        ASSERT_EQ_INT(8, ipiv[0], PGETRS_LABEL " quick return ipiv");
        pgetrs_assert_vector_eq(b, expected_b, 1, PGETRS_LABEL " quick return b");
    }

    TEST_CASE(PGETRS_LABEL ": invalid trans is rejected");
    {
        char trans = 'X';
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {1};
        int info = 0;
        PGETRS_TYPE a[1] = {PGETRS_MAKE(1.0, 0.0)};
        PGETRS_TYPE b[1] = {PGETRS_MAKE(2.0, 0.0)};

        PGETRS_CALL(&trans, &n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(-1, info, PGETRS_LABEL " invalid trans info");
    }

    TEST_CASE(PGETRS_LABEL ": negative n is rejected");
    {
        char trans = 'N';
        int n = -1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {6};
        int info = 0;
        PGETRS_TYPE a[1] = {PGETRS_MAKE(1.0, 0.0)};
        PGETRS_TYPE b[1] = {PGETRS_MAKE(2.0, 0.0)};

        PGETRS_CALL(&trans, &n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(-2, info, PGETRS_LABEL " negative n info");
        ASSERT_EQ_INT(6, ipiv[0], PGETRS_LABEL " negative n ipiv preserved");
    }

    TEST_CASE(PGETRS_LABEL ": negative nrhs is rejected");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = -1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {7};
        int info = 0;
        PGETRS_TYPE a[1] = {PGETRS_MAKE(1.0, 0.0)};
        PGETRS_TYPE b[1] = {PGETRS_MAKE(2.0, 0.0)};

        PGETRS_CALL(&trans, &n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(-3, info, PGETRS_LABEL " negative nrhs info");
        ASSERT_EQ_INT(7, ipiv[0], PGETRS_LABEL " negative nrhs ipiv preserved");
    }

    TEST_CASE(PGETRS_LABEL ": solves AX=B from factorized matrix");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        int ia = 4;
        int ja = 6;
        int ib = 8;
        int jb = 10;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[2] = {0, 0};
        int info = -1;
        PGETRS_TYPE a_factor[4] = {
            PGETRS_MAKE(1.0, 1.0), PGETRS_MAKE(3.0, -1.0),
            PGETRS_MAKE(2.0, -0.5), PGETRS_MAKE(4.0, 0.25)
        };
        PGETRS_TYPE original[4] = {
            PGETRS_MAKE(1.0, 1.0), PGETRS_MAKE(3.0, -1.0),
            PGETRS_MAKE(2.0, -0.5), PGETRS_MAKE(4.0, 0.25)
        };
        PGETRS_TYPE expected_x[2] = {
            PGETRS_MAKE(1.0, -1.0), PGETRS_MAKE(2.0, 0.5)
        };
        PGETRS_TYPE b[2];

        pgetrs_compute_rhs_notrans(original, n, n, expected_x, b);
        PGETRF_CALL(&n, &n, a_factor, &ia, &ja, desca, ipiv, &info);
        ASSERT_EQ_INT(0, info, PGETRS_LABEL " getrf setup info");

        PGETRS_CALL(&trans, &n, &nrhs, a_factor, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, PGETRS_LABEL " solve notrans info");
        pgetrs_assert_vector_eq(b, expected_x, 2, PGETRS_LABEL " solve notrans x");
    }

    TEST_CASE(PGETRS_LABEL ": solves adjoint system from factorized matrix");
    {
        char trans = PGETRS_ADJOINT_TRANS;
        int n = 2;
        int nrhs = 1;
        int ia = 4;
        int ja = 6;
        int ib = 8;
        int jb = 10;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[2] = {0, 0};
        int info = -1;
        PGETRS_TYPE a_factor[4] = {
            PGETRS_MAKE(1.0, 1.0), PGETRS_MAKE(3.0, -1.0),
            PGETRS_MAKE(2.0, -0.5), PGETRS_MAKE(4.0, 0.25)
        };
        PGETRS_TYPE original[4] = {
            PGETRS_MAKE(1.0, 1.0), PGETRS_MAKE(3.0, -1.0),
            PGETRS_MAKE(2.0, -0.5), PGETRS_MAKE(4.0, 0.25)
        };
        PGETRS_TYPE expected_x[2] = {
            PGETRS_MAKE(1.0, -1.0), PGETRS_MAKE(2.0, 0.5)
        };
        PGETRS_TYPE b[2];

        pgetrs_compute_rhs_adjoint(original, n, n, expected_x, b);
        PGETRF_CALL(&n, &n, a_factor, &ia, &ja, desca, ipiv, &info);
        ASSERT_EQ_INT(0, info, PGETRS_LABEL " adjoint getrf setup info");

        PGETRS_CALL(&trans, &n, &nrhs, a_factor, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, PGETRS_LABEL " adjoint solve info");
        pgetrs_assert_vector_eq(b, expected_x, 2, PGETRS_LABEL " adjoint solve x");
    }
}

int main(void) {
    srand(42);
    test_pgetrs_basic();
    print_test_summary(PGETRS_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
