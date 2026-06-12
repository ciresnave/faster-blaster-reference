#ifndef SCALAPACK_PLANSY_FN
#error SCALAPACK_PLANSY_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANSY_DIRECT_FN
#error SCALAPACK_PLANSY_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANSY_LABEL
#error SCALAPACK_PLANSY_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANSY_MATRIX_TYPE
#error SCALAPACK_PLANSY_MATRIX_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANSY_REAL_TYPE
#error SCALAPACK_PLANSY_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANSY_VALUE
#error SCALAPACK_PLANSY_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANSY_ASSERT_EQ
#error SCALAPACK_PLANSY_ASSERT_EQ must be defined before including this template.
#endif

static void plansy_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 11;
    }
}

static void test_upper_max_norm_matches_direct_and_ignores_offsets(void) {
    TEST_CASE(SCALAPACK_PLANSY_LABEL ": upper max norm matches direct call while offsets and descriptors are ignored");

    char norm = 'M';
    char uplo = 'U';
    int n = 2;
    int lda = n;
    int ia = 5;
    int ja = 7;
    int desca[9];
    SCALAPACK_PLANSY_REAL_TYPE direct_work[2] = {0};
    SCALAPACK_PLANSY_REAL_TYPE wrapper_work[2] = {0};
    SCALAPACK_PLANSY_MATRIX_TYPE a[4] = {
        SCALAPACK_PLANSY_VALUE(3.0, 4.0),
        SCALAPACK_PLANSY_VALUE(91.0, 17.0),
        SCALAPACK_PLANSY_VALUE(2.0, 3.0),
        SCALAPACK_PLANSY_VALUE(4.0, -1.0)
    };

    plansy_fill_desc(desca, 17);

    SCALAPACK_PLANSY_REAL_TYPE direct =
        SCALAPACK_PLANSY_DIRECT_FN(&norm, &uplo, &n, a, &lda, direct_work);
    SCALAPACK_PLANSY_REAL_TYPE wrapper =
        SCALAPACK_PLANSY_FN(&norm, &uplo, &n, a, &ia, &ja, desca, wrapper_work);

    SCALAPACK_PLANSY_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANSY_LABEL " upper max norm");
}

static void test_lower_one_norm_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANSY_LABEL ": lower one norm matches direct call");

    char norm = 'O';
    char uplo = 'L';
    int n = 2;
    int lda = n;
    int ia = 3;
    int ja = 1;
    int desca[9];
    SCALAPACK_PLANSY_REAL_TYPE direct_work[2] = {0};
    SCALAPACK_PLANSY_REAL_TYPE wrapper_work[2] = {0};
    SCALAPACK_PLANSY_MATRIX_TYPE a[4] = {
        SCALAPACK_PLANSY_VALUE(3.0, 4.0),
        SCALAPACK_PLANSY_VALUE(2.0, 3.0),
        SCALAPACK_PLANSY_VALUE(91.0, 17.0),
        SCALAPACK_PLANSY_VALUE(4.0, -1.0)
    };

    plansy_fill_desc(desca, 29);

    SCALAPACK_PLANSY_REAL_TYPE direct =
        SCALAPACK_PLANSY_DIRECT_FN(&norm, &uplo, &n, a, &lda, direct_work);
    SCALAPACK_PLANSY_REAL_TYPE wrapper =
        SCALAPACK_PLANSY_FN(&norm, &uplo, &n, a, &ia, &ja, desca, wrapper_work);

    SCALAPACK_PLANSY_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANSY_LABEL " lower one norm");
}

static void test_lowercase_frobenius_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANSY_LABEL ": lowercase frobenius norm matches direct call");

    char norm = 'e';
    char uplo = 'U';
    int n = 2;
    int lda = n;
    int ia = 9;
    int ja = 4;
    int desca[9];
    SCALAPACK_PLANSY_REAL_TYPE direct_work[2] = {0};
    SCALAPACK_PLANSY_REAL_TYPE wrapper_work[2] = {0};
    SCALAPACK_PLANSY_MATRIX_TYPE a[4] = {
        SCALAPACK_PLANSY_VALUE(3.0, 4.0),
        SCALAPACK_PLANSY_VALUE(91.0, 17.0),
        SCALAPACK_PLANSY_VALUE(2.0, 3.0),
        SCALAPACK_PLANSY_VALUE(4.0, -1.0)
    };

    plansy_fill_desc(desca, 41);

    SCALAPACK_PLANSY_REAL_TYPE direct =
        SCALAPACK_PLANSY_DIRECT_FN(&norm, &uplo, &n, a, &lda, direct_work);
    SCALAPACK_PLANSY_REAL_TYPE wrapper =
        SCALAPACK_PLANSY_FN(&norm, &uplo, &n, a, &ia, &ja, desca, wrapper_work);

    SCALAPACK_PLANSY_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANSY_LABEL " frobenius norm");
}

static void test_invalid_norm_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANSY_LABEL ": invalid norm matches direct call");

    char norm = 'X';
    char uplo = 'L';
    int n = 2;
    int lda = n;
    int ia = 2;
    int ja = 8;
    int desca[9];
    SCALAPACK_PLANSY_REAL_TYPE direct_work[2] = {0};
    SCALAPACK_PLANSY_REAL_TYPE wrapper_work[2] = {0};
    SCALAPACK_PLANSY_MATRIX_TYPE a[4] = {
        SCALAPACK_PLANSY_VALUE(3.0, 4.0),
        SCALAPACK_PLANSY_VALUE(2.0, 3.0),
        SCALAPACK_PLANSY_VALUE(91.0, 17.0),
        SCALAPACK_PLANSY_VALUE(4.0, -1.0)
    };

    plansy_fill_desc(desca, 53);

    SCALAPACK_PLANSY_REAL_TYPE direct =
        SCALAPACK_PLANSY_DIRECT_FN(&norm, &uplo, &n, a, &lda, direct_work);
    SCALAPACK_PLANSY_REAL_TYPE wrapper =
        SCALAPACK_PLANSY_FN(&norm, &uplo, &n, a, &ia, &ja, desca, wrapper_work);

    SCALAPACK_PLANSY_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANSY_LABEL " invalid norm");
}

static void test_zero_size_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANSY_LABEL ": zero-size matrix matches direct call");

    char norm = 'M';
    char uplo = 'U';
    int n = 0;
    int lda = 1;
    int ia = 6;
    int ja = 6;
    int desca[9];
    SCALAPACK_PLANSY_REAL_TYPE direct_work[1] = {0};
    SCALAPACK_PLANSY_REAL_TYPE wrapper_work[1] = {0};
    SCALAPACK_PLANSY_MATRIX_TYPE a[1] = {SCALAPACK_PLANSY_VALUE(0.0, 0.0)};

    plansy_fill_desc(desca, 67);

    SCALAPACK_PLANSY_REAL_TYPE direct =
        SCALAPACK_PLANSY_DIRECT_FN(&norm, &uplo, &n, a, &lda, direct_work);
    SCALAPACK_PLANSY_REAL_TYPE wrapper =
        SCALAPACK_PLANSY_FN(&norm, &uplo, &n, a, &ia, &ja, desca, wrapper_work);

    SCALAPACK_PLANSY_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANSY_LABEL " zero size");
}

int main(void) {
    test_upper_max_norm_matches_direct_and_ignores_offsets();
    test_lower_one_norm_matches_direct();
    test_lowercase_frobenius_matches_direct();
    test_invalid_norm_matches_direct();
    test_zero_size_matches_direct();
    print_test_summary(SCALAPACK_PLANSY_LABEL);
    return 0;
}
