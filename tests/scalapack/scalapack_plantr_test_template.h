#ifndef SCALAPACK_PLANTR_FN
#error SCALAPACK_PLANTR_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANTR_DIRECT_FN
#error SCALAPACK_PLANTR_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANTR_LABEL
#error SCALAPACK_PLANTR_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANTR_MATRIX_TYPE
#error SCALAPACK_PLANTR_MATRIX_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANTR_REAL_TYPE
#error SCALAPACK_PLANTR_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANTR_VALUE
#error SCALAPACK_PLANTR_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANTR_ASSERT_EQ
#error SCALAPACK_PLANTR_ASSERT_EQ must be defined before including this template.
#endif

static void plantr_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 7;
    }
}

static void test_upper_max_norm_matches_direct_and_ignores_offsets(void) {
    TEST_CASE(SCALAPACK_PLANTR_LABEL ": upper max norm matches direct call while offsets and descriptors are ignored");

    char norm = 'M';
    char uplo = 'U';
    char diag = 'N';
    int m = 2;
    int n = 3;
    int lda = m;
    int ia = 5;
    int ja = 8;
    int desca[9];
    SCALAPACK_PLANTR_REAL_TYPE direct_work[3] = {0};
    SCALAPACK_PLANTR_REAL_TYPE wrapper_work[3] = {0};
    SCALAPACK_PLANTR_MATRIX_TYPE a[6] = {
        SCALAPACK_PLANTR_VALUE(3.0, 4.0),
        SCALAPACK_PLANTR_VALUE(91.0, 17.0),
        SCALAPACK_PLANTR_VALUE(-2.0, 0.0),
        SCALAPACK_PLANTR_VALUE(4.0, -1.0),
        SCALAPACK_PLANTR_VALUE(-5.0, 12.0),
        SCALAPACK_PLANTR_VALUE(6.0, 8.0)
    };

    plantr_fill_desc(desca, 13);

    SCALAPACK_PLANTR_REAL_TYPE direct =
        SCALAPACK_PLANTR_DIRECT_FN(&norm, &uplo, &diag, &m, &n, a, &lda, direct_work);
    SCALAPACK_PLANTR_REAL_TYPE wrapper =
        SCALAPACK_PLANTR_FN(&norm, &uplo, &diag, &m, &n, a, &ia, &ja, desca, wrapper_work);

    SCALAPACK_PLANTR_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANTR_LABEL " upper max norm");
}

static void test_lower_unit_one_norm_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANTR_LABEL ": lower unit one norm matches direct call");

    char norm = '1';
    char uplo = 'L';
    char diag = 'U';
    int m = 3;
    int n = 3;
    int lda = m;
    int ia = 2;
    int ja = 4;
    int desca[9];
    SCALAPACK_PLANTR_REAL_TYPE direct_work[3] = {0};
    SCALAPACK_PLANTR_REAL_TYPE wrapper_work[3] = {0};
    SCALAPACK_PLANTR_MATRIX_TYPE a[9] = {
        SCALAPACK_PLANTR_VALUE(9.0, 9.0),
        SCALAPACK_PLANTR_VALUE(1.0, 2.0),
        SCALAPACK_PLANTR_VALUE(-3.0, 4.0),
        SCALAPACK_PLANTR_VALUE(91.0, 17.0),
        SCALAPACK_PLANTR_VALUE(8.0, -8.0),
        SCALAPACK_PLANTR_VALUE(2.0, -1.0),
        SCALAPACK_PLANTR_VALUE(91.0, 17.0),
        SCALAPACK_PLANTR_VALUE(91.0, 17.0),
        SCALAPACK_PLANTR_VALUE(7.0, 1.0)
    };

    plantr_fill_desc(desca, 23);

    SCALAPACK_PLANTR_REAL_TYPE direct =
        SCALAPACK_PLANTR_DIRECT_FN(&norm, &uplo, &diag, &m, &n, a, &lda, direct_work);
    SCALAPACK_PLANTR_REAL_TYPE wrapper =
        SCALAPACK_PLANTR_FN(&norm, &uplo, &diag, &m, &n, a, &ia, &ja, desca, wrapper_work);

    SCALAPACK_PLANTR_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANTR_LABEL " lower unit one norm");
}

static void test_lowercase_frobenius_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANTR_LABEL ": lowercase frobenius norm matches direct call");

    char norm = 'e';
    char uplo = 'u';
    char diag = 'n';
    int m = 2;
    int n = 3;
    int lda = m;
    int ia = 7;
    int ja = 1;
    int desca[9];
    SCALAPACK_PLANTR_REAL_TYPE direct_work[3] = {0};
    SCALAPACK_PLANTR_REAL_TYPE wrapper_work[3] = {0};
    SCALAPACK_PLANTR_MATRIX_TYPE a[6] = {
        SCALAPACK_PLANTR_VALUE(1.0, 1.0),
        SCALAPACK_PLANTR_VALUE(91.0, 17.0),
        SCALAPACK_PLANTR_VALUE(-2.0, 0.0),
        SCALAPACK_PLANTR_VALUE(3.0, 4.0),
        SCALAPACK_PLANTR_VALUE(4.0, -3.0),
        SCALAPACK_PLANTR_VALUE(-5.0, 12.0)
    };

    plantr_fill_desc(desca, 37);

    SCALAPACK_PLANTR_REAL_TYPE direct =
        SCALAPACK_PLANTR_DIRECT_FN(&norm, &uplo, &diag, &m, &n, a, &lda, direct_work);
    SCALAPACK_PLANTR_REAL_TYPE wrapper =
        SCALAPACK_PLANTR_FN(&norm, &uplo, &diag, &m, &n, a, &ia, &ja, desca, wrapper_work);

    SCALAPACK_PLANTR_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANTR_LABEL " frobenius norm");
}

static void test_invalid_norm_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANTR_LABEL ": invalid norm matches direct call");

    char norm = 'X';
    char uplo = 'L';
    char diag = 'U';
    int m = 3;
    int n = 3;
    int lda = m;
    int ia = 6;
    int ja = 9;
    int desca[9];
    SCALAPACK_PLANTR_REAL_TYPE direct_work[3] = {0};
    SCALAPACK_PLANTR_REAL_TYPE wrapper_work[3] = {0};
    SCALAPACK_PLANTR_MATRIX_TYPE a[9] = {
        SCALAPACK_PLANTR_VALUE(9.0, 9.0),
        SCALAPACK_PLANTR_VALUE(1.0, 2.0),
        SCALAPACK_PLANTR_VALUE(-3.0, 4.0),
        SCALAPACK_PLANTR_VALUE(91.0, 17.0),
        SCALAPACK_PLANTR_VALUE(8.0, -8.0),
        SCALAPACK_PLANTR_VALUE(2.0, -1.0),
        SCALAPACK_PLANTR_VALUE(91.0, 17.0),
        SCALAPACK_PLANTR_VALUE(91.0, 17.0),
        SCALAPACK_PLANTR_VALUE(7.0, 1.0)
    };

    plantr_fill_desc(desca, 47);

    SCALAPACK_PLANTR_REAL_TYPE direct =
        SCALAPACK_PLANTR_DIRECT_FN(&norm, &uplo, &diag, &m, &n, a, &lda, direct_work);
    SCALAPACK_PLANTR_REAL_TYPE wrapper =
        SCALAPACK_PLANTR_FN(&norm, &uplo, &diag, &m, &n, a, &ia, &ja, desca, wrapper_work);

    SCALAPACK_PLANTR_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANTR_LABEL " invalid norm");
}

static void test_zero_size_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANTR_LABEL ": zero-size matrix matches direct call");

    char norm = 'M';
    char uplo = 'U';
    char diag = 'N';
    int m = 0;
    int n = 0;
    int lda = 1;
    int ia = 3;
    int ja = 3;
    int desca[9];
    SCALAPACK_PLANTR_REAL_TYPE direct_work[1] = {0};
    SCALAPACK_PLANTR_REAL_TYPE wrapper_work[1] = {0};
    SCALAPACK_PLANTR_MATRIX_TYPE a[1] = {SCALAPACK_PLANTR_VALUE(0.0, 0.0)};

    plantr_fill_desc(desca, 59);

    SCALAPACK_PLANTR_REAL_TYPE direct =
        SCALAPACK_PLANTR_DIRECT_FN(&norm, &uplo, &diag, &m, &n, a, &lda, direct_work);
    SCALAPACK_PLANTR_REAL_TYPE wrapper =
        SCALAPACK_PLANTR_FN(&norm, &uplo, &diag, &m, &n, a, &ia, &ja, desca, wrapper_work);

    SCALAPACK_PLANTR_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANTR_LABEL " zero size");
}

int main(void) {
    test_upper_max_norm_matches_direct_and_ignores_offsets();
    test_lower_unit_one_norm_matches_direct();
    test_lowercase_frobenius_matches_direct();
    test_invalid_norm_matches_direct();
    test_zero_size_matches_direct();
    print_test_summary(SCALAPACK_PLANTR_LABEL);
    return 0;
}
