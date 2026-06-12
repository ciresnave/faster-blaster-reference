#ifndef SCALAPACK_PTRMV_FN
#error SCALAPACK_PTRMV_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PTRMV_LABEL
#error SCALAPACK_PTRMV_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PTRMV_TYPE
#error SCALAPACK_PTRMV_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PVALUE
#error SCALAPACK_PVALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PTRMV_ASSERT_EQ
#error SCALAPACK_PTRMV_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

static void test_unit_diagonal_ignores_stored_diagonal_and_offsets(void) {
    TEST_SUITE(SCALAPACK_PTRMV_LABEL " basic");
    TEST_CASE(SCALAPACK_PTRMV_LABEL ": unit diagonal ignores stored diagonal and offsets");

    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'U';
        int n = 3;
        int ia = 42;
        int ja = 24;
        int ix = 17;
        int jx = 19;
        int incx = 1;
        int desca[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int descx[9] = {81, 82, 83, 84, 85, 86, 87, 88, 89};
        SCALAPACK_PTRMV_TYPE a[9] = {
            SCALAPACK_PVALUE(9.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(7.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(-0.5, 0.0),
            SCALAPACK_PVALUE(5.0, 0.0),
            SCALAPACK_PVALUE(3.0, 0.0),
        };
        SCALAPACK_PTRMV_TYPE x[3] = {
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(2.0, 0.0),
            SCALAPACK_PVALUE(-0.25, 0.0),
        };

        SCALAPACK_PTRMV_FN(&uplo, &trans, &diag, &n, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx);

        SCALAPACK_PTRMV_ASSERT_EQ(x[0], SCALAPACK_PVALUE(3.125, 0.0), SCALAPACK_PTRMV_LABEL " x0");
        SCALAPACK_PTRMV_ASSERT_EQ(x[1], SCALAPACK_PVALUE(0.75, 0.0), SCALAPACK_PTRMV_LABEL " x1");
        SCALAPACK_PTRMV_ASSERT_EQ(x[2], SCALAPACK_PVALUE(-0.25, 0.0), SCALAPACK_PTRMV_LABEL " x2");
    }
}

static void test_transpose_uses_mirrored_triangular_entries(void) {
    TEST_CASE(SCALAPACK_PTRMV_LABEL ": transpose uses mirrored triangular entries");

    {
        char uplo = 'U';
        char trans = 'T';
        char diag = 'N';
        int n = 3;
        int ia = 1;
        int ja = 1;
        int ix = 1;
        int jx = 1;
        int incx = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        SCALAPACK_PTRMV_TYPE a[9] = {
            SCALAPACK_PVALUE(2.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(4.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(-0.75, 0.0),
            SCALAPACK_PVALUE(5.0, 0.0),
            SCALAPACK_PVALUE(3.0, 0.0),
        };
        SCALAPACK_PTRMV_TYPE x[3] = {
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(-1.0, 0.0),
            SCALAPACK_PVALUE(0.5, 0.0),
        };

        SCALAPACK_PTRMV_FN(&uplo, &trans, &diag, &n, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx);

        SCALAPACK_PTRMV_ASSERT_EQ(x[0], SCALAPACK_PVALUE(2.0, 0.0), SCALAPACK_PTRMV_LABEL " transpose x0");
        SCALAPACK_PTRMV_ASSERT_EQ(x[1], SCALAPACK_PVALUE(-3.0, 0.0), SCALAPACK_PTRMV_LABEL " transpose x1");
        SCALAPACK_PTRMV_ASSERT_EQ(x[2], SCALAPACK_PVALUE(-4.25, 0.0), SCALAPACK_PTRMV_LABEL " transpose x2");
    }
}

static void test_negative_stride_updates_reversed_storage(void) {
    TEST_CASE(SCALAPACK_PTRMV_LABEL ": negative stride updates reversed storage correctly");

    {
        char uplo = 'L';
        char trans = 'N';
        char diag = 'N';
        int n = 3;
        int ia = 1;
        int ja = 1;
        int ix = 1;
        int jx = 1;
        int incx = -1;
        int desca[9] = {0};
        int descx[9] = {0};
        SCALAPACK_PTRMV_TYPE a[9] = {
            SCALAPACK_PVALUE(2.0, 0.0),
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(-1.5, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(3.0, 0.0),
            SCALAPACK_PVALUE(6.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(4.0, 0.0),
        };
        SCALAPACK_PTRMV_TYPE x[3] = {
            SCALAPACK_PVALUE(3.0, 0.0),
            SCALAPACK_PVALUE(-2.0, 0.0),
            SCALAPACK_PVALUE(1.0, 0.0),
        };

        SCALAPACK_PTRMV_FN(&uplo, &trans, &diag, &n, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx);

        SCALAPACK_PTRMV_ASSERT_EQ(x[0], SCALAPACK_PVALUE(-1.5, 0.0), SCALAPACK_PTRMV_LABEL " neg stride x0");
        SCALAPACK_PTRMV_ASSERT_EQ(x[1], SCALAPACK_PVALUE(-5.0, 0.0), SCALAPACK_PTRMV_LABEL " neg stride x1");
        SCALAPACK_PTRMV_ASSERT_EQ(x[2], SCALAPACK_PVALUE(2.0, 0.0), SCALAPACK_PTRMV_LABEL " neg stride x2");
    }
}

static void test_zero_length_quick_return_leaves_vector_unchanged(void) {
    TEST_CASE(SCALAPACK_PTRMV_LABEL ": n = 0 quick return leaves vector unchanged");

    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 0;
        int ia = 1;
        int ja = 1;
        int ix = 1;
        int jx = 1;
        int incx = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        SCALAPACK_PTRMV_TYPE a[1] = {SCALAPACK_PVALUE(7.0, 0.0)};
        SCALAPACK_PTRMV_TYPE x[2] = {
            SCALAPACK_PVALUE(5.0, 1.0),
            SCALAPACK_PVALUE(-3.0, 2.0),
        };
        SCALAPACK_PTRMV_TYPE expected0 = x[0];
        SCALAPACK_PTRMV_TYPE expected1 = x[1];

        SCALAPACK_PTRMV_FN(&uplo, &trans, &diag, &n, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx);

        SCALAPACK_PTRMV_ASSERT_EQ(x[0], expected0, SCALAPACK_PTRMV_LABEL " quick return x0");
        SCALAPACK_PTRMV_ASSERT_EQ(x[1], expected1, SCALAPACK_PTRMV_LABEL " quick return x1");
    }
}

int main(void) {
    reset_test_stats();
    test_unit_diagonal_ignores_stored_diagonal_and_offsets();
    test_transpose_uses_mirrored_triangular_entries();
    test_negative_stride_updates_reversed_storage();
    test_zero_length_quick_return_leaves_vector_unchanged();
    print_test_summary(SCALAPACK_PTRMV_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
