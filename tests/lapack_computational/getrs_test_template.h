#ifndef GETRS_LABEL
#error GETRS_LABEL must be defined before including this template.
#endif

#ifndef GETRS_TYPE
#error GETRS_TYPE must be defined before including this template.
#endif

#ifndef GETRS_MAKE
#error GETRS_MAKE must be defined before including this template.
#endif

#ifndef GETRS_ASSERT_EQ
#error GETRS_ASSERT_EQ must be defined before including this template.
#endif

#ifndef GETRS_ADJOINT
#error GETRS_ADJOINT must be defined before including this template.
#endif

#ifndef GETRS_ADJOINT_TRANS
#error GETRS_ADJOINT_TRANS must be defined before including this template.
#endif

#ifndef GETRF_CALL
#error GETRF_CALL must be defined before including this template.
#endif

#ifndef GETRS_CALL
#error GETRS_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void getrs_assert_vector_eq(const GETRS_TYPE *actual, const GETRS_TYPE *expected,
                                   int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        GETRS_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void getrs_compute_rhs_notrans(const GETRS_TYPE *a, int lda, int n,
                                      const GETRS_TYPE *x, GETRS_TYPE *b) {
    for (int row = 0; row < n; ++row) {
        GETRS_TYPE sum = GETRS_MAKE(0.0, 0.0);

        for (int col = 0; col < n; ++col) {
            sum += a[row + (col * lda)] * x[col];
        }

        b[row] = sum;
    }
}

static void getrs_compute_rhs_adjoint(const GETRS_TYPE *a, int lda, int n,
                                      const GETRS_TYPE *x, GETRS_TYPE *b) {
    for (int row = 0; row < n; ++row) {
        GETRS_TYPE sum = GETRS_MAKE(0.0, 0.0);

        for (int col = 0; col < n; ++col) {
            sum += GETRS_ADJOINT(a[col + (row * lda)]) * x[col];
        }

        b[row] = sum;
    }
}

static void test_getrs_basic(void) {
    TEST_SUITE(GETRS_LABEL " basic");

    TEST_CASE(GETRS_LABEL ": invalid trans is rejected");
    {
        char trans = 'X';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {1};
        GETRS_TYPE a[1] = {GETRS_MAKE(1.0, 0.0)};
        GETRS_TYPE b[1] = {GETRS_MAKE(2.0, 0.0)};

        GETRS_CALL(&trans, &n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(-1, info, GETRS_LABEL " invalid trans info");
    }

    TEST_CASE(GETRS_LABEL ": negative n is rejected");
    {
        char trans = 'N';
        int n = -1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {3};
        GETRS_TYPE a[1] = {GETRS_MAKE(1.0, 0.0)};
        GETRS_TYPE b[1] = {GETRS_MAKE(2.0, 0.0)};

        GETRS_CALL(&trans, &n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(-2, info, GETRS_LABEL " negative n info");
        ASSERT_EQ_INT(3, ipiv[0], GETRS_LABEL " negative n ipiv preserved");
    }

    TEST_CASE(GETRS_LABEL ": negative nrhs is rejected");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = -1;
        int lda = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {4};
        GETRS_TYPE a[1] = {GETRS_MAKE(1.0, 0.0)};
        GETRS_TYPE b[1] = {GETRS_MAKE(2.0, 0.0)};

        GETRS_CALL(&trans, &n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(-3, info, GETRS_LABEL " negative nrhs info");
        ASSERT_EQ_INT(4, ipiv[0], GETRS_LABEL " negative nrhs ipiv preserved");
    }

    TEST_CASE(GETRS_LABEL ": invalid lda is rejected");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        int lda = 1;
        int ldb = 2;
        int info = 0;
        int ipiv[2] = {1, 2};
        GETRS_TYPE a[4] = {
            GETRS_MAKE(1.0, 0.0), GETRS_MAKE(0.0, 0.0),
            GETRS_MAKE(0.0, 0.0), GETRS_MAKE(1.0, 0.0)
        };
        GETRS_TYPE b[2] = {GETRS_MAKE(3.0, 0.0), GETRS_MAKE(4.0, 0.0)};

        GETRS_CALL(&trans, &n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(-5, info, GETRS_LABEL " invalid lda info");
    }

    TEST_CASE(GETRS_LABEL ": invalid ldb is rejected");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 1;
        int info = 0;
        int ipiv[2] = {1, 2};
        GETRS_TYPE a[4] = {
            GETRS_MAKE(1.0, 0.0), GETRS_MAKE(0.0, 0.0),
            GETRS_MAKE(0.0, 0.0), GETRS_MAKE(1.0, 0.0)
        };
        GETRS_TYPE b[2] = {GETRS_MAKE(3.0, 0.0), GETRS_MAKE(4.0, 0.0)};

        GETRS_CALL(&trans, &n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(-8, info, GETRS_LABEL " invalid ldb info");
    }

    TEST_CASE(GETRS_LABEL ": n=0 quick return preserves buffers");
    {
        char trans = 'N';
        int n = 0;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int info = -123;
        int ipiv[1] = {9};
        GETRS_TYPE a[1] = {GETRS_MAKE(1.0, -2.0)};
        GETRS_TYPE b[1] = {GETRS_MAKE(5.0, -1.0)};
        GETRS_TYPE expected_b[1] = {GETRS_MAKE(5.0, -1.0)};

        GETRS_CALL(&trans, &n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, GETRS_LABEL " quick return info");
        ASSERT_EQ_INT(9, ipiv[0], GETRS_LABEL " quick return ipiv");
        getrs_assert_vector_eq(b, expected_b, 1, GETRS_LABEL " quick return b");
    }

    TEST_CASE(GETRS_LABEL ": solves AX=B from getrf factorization");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        GETRS_TYPE a_factor[4] = {
            GETRS_MAKE(1.0, 1.0), GETRS_MAKE(3.0, -1.0),
            GETRS_MAKE(2.0, -0.5), GETRS_MAKE(4.0, 0.25)
        };
        GETRS_TYPE original[4] = {
            GETRS_MAKE(1.0, 1.0), GETRS_MAKE(3.0, -1.0),
            GETRS_MAKE(2.0, -0.5), GETRS_MAKE(4.0, 0.25)
        };
        GETRS_TYPE expected_x[2] = {
            GETRS_MAKE(1.0, -1.0), GETRS_MAKE(2.0, 0.5)
        };
        GETRS_TYPE b[2];

        getrs_compute_rhs_notrans(original, lda, n, expected_x, b);
        GETRF_CALL(&n, &n, a_factor, &lda, ipiv, &info);
        ASSERT_EQ_INT(0, info, GETRS_LABEL " getrf setup info");

        GETRS_CALL(&trans, &n, &nrhs, a_factor, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, GETRS_LABEL " solve notrans info");
        getrs_assert_vector_eq(b, expected_x, 2, GETRS_LABEL " solve notrans x");
    }

    TEST_CASE(GETRS_LABEL ": solves adjoint system from getrf factorization");
    {
        char trans = GETRS_ADJOINT_TRANS;
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        GETRS_TYPE a_factor[4] = {
            GETRS_MAKE(1.0, 1.0), GETRS_MAKE(3.0, -1.0),
            GETRS_MAKE(2.0, -0.5), GETRS_MAKE(4.0, 0.25)
        };
        GETRS_TYPE original[4] = {
            GETRS_MAKE(1.0, 1.0), GETRS_MAKE(3.0, -1.0),
            GETRS_MAKE(2.0, -0.5), GETRS_MAKE(4.0, 0.25)
        };
        GETRS_TYPE expected_x[2] = {
            GETRS_MAKE(1.0, -1.0), GETRS_MAKE(2.0, 0.5)
        };
        GETRS_TYPE b[2];

        getrs_compute_rhs_adjoint(original, lda, n, expected_x, b);
        GETRF_CALL(&n, &n, a_factor, &lda, ipiv, &info);
        ASSERT_EQ_INT(0, info, GETRS_LABEL " adjoint getrf setup info");

        GETRS_CALL(&trans, &n, &nrhs, a_factor, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, GETRS_LABEL " adjoint solve info");
        getrs_assert_vector_eq(b, expected_x, 2, GETRS_LABEL " adjoint solve x");
    }
}

int main(void) {
    srand(42);
    test_getrs_basic();
    print_test_summary(GETRS_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
