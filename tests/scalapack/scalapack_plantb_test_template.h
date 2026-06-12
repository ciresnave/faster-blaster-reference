#ifndef SCALAPACK_PLANTB_FN
#error SCALAPACK_PLANTB_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANTB_DIRECT_FN
#error SCALAPACK_PLANTB_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANTB_LABEL
#error SCALAPACK_PLANTB_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANTB_MATRIX_TYPE
#error SCALAPACK_PLANTB_MATRIX_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANTB_REAL_TYPE
#error SCALAPACK_PLANTB_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANTB_VALUE
#error SCALAPACK_PLANTB_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANTB_ASSERT_EQ
#error SCALAPACK_PLANTB_ASSERT_EQ must be defined before including this template.
#endif

static void plantb_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 13;
    }
}

static void test_upper_max_norm_matches_direct_and_ignores_offsets(void) {
    TEST_CASE(SCALAPACK_PLANTB_LABEL ": upper max norm matches direct call while offsets and descriptors are ignored");

    char norm = 'M';
    char uplo = 'U';
    char diag = 'N';
    int n = 4;
    int k = 1;
    int ldab = k + 1;
    int jab = 7;
    int descab[9];
    SCALAPACK_PLANTB_REAL_TYPE direct_work[4] = {0};
    SCALAPACK_PLANTB_REAL_TYPE wrapper_work[4] = {0};
    SCALAPACK_PLANTB_MATRIX_TYPE ab[8] = {
        SCALAPACK_PLANTB_VALUE(0.0, 0.0),
        SCALAPACK_PLANTB_VALUE(2.0, 0.0),
        SCALAPACK_PLANTB_VALUE(1.0, 2.0),
        SCALAPACK_PLANTB_VALUE(3.0, -4.0),
        SCALAPACK_PLANTB_VALUE(-2.0, 0.0),
        SCALAPACK_PLANTB_VALUE(-1.0, 0.0),
        SCALAPACK_PLANTB_VALUE(4.0, -3.0),
        SCALAPACK_PLANTB_VALUE(-8.0, 6.0)
    };

    plantb_fill_desc(descab, 19);

    SCALAPACK_PLANTB_REAL_TYPE direct =
        SCALAPACK_PLANTB_DIRECT_FN(&norm, &uplo, &diag, &n, &k, ab, &ldab, direct_work);
    SCALAPACK_PLANTB_REAL_TYPE wrapper =
        SCALAPACK_PLANTB_FN(&norm, &uplo, &diag, &n, &k, ab, &jab, descab, wrapper_work);

    SCALAPACK_PLANTB_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANTB_LABEL " upper max norm");
}

static void test_lower_unit_one_norm_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANTB_LABEL ": lower unit one norm matches direct call");

    char norm = 'O';
    char uplo = 'L';
    char diag = 'U';
    int n = 4;
    int k = 1;
    int ldab = k + 1;
    int jab = 1;
    int descab[9];
    SCALAPACK_PLANTB_REAL_TYPE direct_work[4] = {0};
    SCALAPACK_PLANTB_REAL_TYPE wrapper_work[4] = {0};
    SCALAPACK_PLANTB_MATRIX_TYPE ab[8] = {
        SCALAPACK_PLANTB_VALUE(9.0, 9.0),
        SCALAPACK_PLANTB_VALUE(1.0, 2.0),
        SCALAPACK_PLANTB_VALUE(8.0, -8.0),
        SCALAPACK_PLANTB_VALUE(-3.0, 4.0),
        SCALAPACK_PLANTB_VALUE(7.0, 1.0),
        SCALAPACK_PLANTB_VALUE(2.0, -1.0),
        SCALAPACK_PLANTB_VALUE(5.0, 0.0),
        SCALAPACK_PLANTB_VALUE(0.0, 0.0)
    };

    plantb_fill_desc(descab, 31);

    SCALAPACK_PLANTB_REAL_TYPE direct =
        SCALAPACK_PLANTB_DIRECT_FN(&norm, &uplo, &diag, &n, &k, ab, &ldab, direct_work);
    SCALAPACK_PLANTB_REAL_TYPE wrapper =
        SCALAPACK_PLANTB_FN(&norm, &uplo, &diag, &n, &k, ab, &jab, descab, wrapper_work);

    SCALAPACK_PLANTB_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANTB_LABEL " lower unit one norm");
}

static void test_lowercase_frobenius_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANTB_LABEL ": lowercase frobenius norm matches direct call");

    char norm = 'e';
    char uplo = 'l';
    char diag = 'u';
    int n = 4;
    int k = 1;
    int ldab = k + 1;
    int jab = 9;
    int descab[9];
    SCALAPACK_PLANTB_REAL_TYPE direct_work[4] = {0};
    SCALAPACK_PLANTB_REAL_TYPE wrapper_work[4] = {0};
    SCALAPACK_PLANTB_MATRIX_TYPE ab[8] = {
        SCALAPACK_PLANTB_VALUE(9.0, 9.0),
        SCALAPACK_PLANTB_VALUE(1.0, 2.0),
        SCALAPACK_PLANTB_VALUE(8.0, -8.0),
        SCALAPACK_PLANTB_VALUE(-3.0, 4.0),
        SCALAPACK_PLANTB_VALUE(7.0, 1.0),
        SCALAPACK_PLANTB_VALUE(2.0, -1.0),
        SCALAPACK_PLANTB_VALUE(5.0, 0.0),
        SCALAPACK_PLANTB_VALUE(0.0, 0.0)
    };

    plantb_fill_desc(descab, 43);

    SCALAPACK_PLANTB_REAL_TYPE direct =
        SCALAPACK_PLANTB_DIRECT_FN(&norm, &uplo, &diag, &n, &k, ab, &ldab, direct_work);
    SCALAPACK_PLANTB_REAL_TYPE wrapper =
        SCALAPACK_PLANTB_FN(&norm, &uplo, &diag, &n, &k, ab, &jab, descab, wrapper_work);

    SCALAPACK_PLANTB_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANTB_LABEL " frobenius norm");
}

static void test_invalid_norm_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANTB_LABEL ": invalid norm matches direct call");

    char norm = 'X';
    char uplo = 'U';
    char diag = 'N';
    int n = 4;
    int k = 1;
    int ldab = k + 1;
    int jab = 11;
    int descab[9];
    SCALAPACK_PLANTB_REAL_TYPE direct_work[4] = {0};
    SCALAPACK_PLANTB_REAL_TYPE wrapper_work[4] = {0};
    SCALAPACK_PLANTB_MATRIX_TYPE ab[8] = {
        SCALAPACK_PLANTB_VALUE(0.0, 0.0),
        SCALAPACK_PLANTB_VALUE(2.0, 0.0),
        SCALAPACK_PLANTB_VALUE(1.0, 2.0),
        SCALAPACK_PLANTB_VALUE(3.0, -4.0),
        SCALAPACK_PLANTB_VALUE(-2.0, 0.0),
        SCALAPACK_PLANTB_VALUE(-1.0, 0.0),
        SCALAPACK_PLANTB_VALUE(4.0, -3.0),
        SCALAPACK_PLANTB_VALUE(-8.0, 6.0)
    };

    plantb_fill_desc(descab, 57);

    SCALAPACK_PLANTB_REAL_TYPE direct =
        SCALAPACK_PLANTB_DIRECT_FN(&norm, &uplo, &diag, &n, &k, ab, &ldab, direct_work);
    SCALAPACK_PLANTB_REAL_TYPE wrapper =
        SCALAPACK_PLANTB_FN(&norm, &uplo, &diag, &n, &k, ab, &jab, descab, wrapper_work);

    SCALAPACK_PLANTB_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANTB_LABEL " invalid norm");
}

static void test_zero_size_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANTB_LABEL ": zero-size matrix matches direct call");

    char norm = 'M';
    char uplo = 'U';
    char diag = 'N';
    int n = 0;
    int k = 0;
    int ldab = 1;
    int jab = 3;
    int descab[9];
    SCALAPACK_PLANTB_REAL_TYPE direct_work[1] = {0};
    SCALAPACK_PLANTB_REAL_TYPE wrapper_work[1] = {0};
    SCALAPACK_PLANTB_MATRIX_TYPE ab[1] = {SCALAPACK_PLANTB_VALUE(0.0, 0.0)};

    plantb_fill_desc(descab, 71);

    SCALAPACK_PLANTB_REAL_TYPE direct =
        SCALAPACK_PLANTB_DIRECT_FN(&norm, &uplo, &diag, &n, &k, ab, &ldab, direct_work);
    SCALAPACK_PLANTB_REAL_TYPE wrapper =
        SCALAPACK_PLANTB_FN(&norm, &uplo, &diag, &n, &k, ab, &jab, descab, wrapper_work);

    SCALAPACK_PLANTB_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANTB_LABEL " zero size");
}

int main(void) {
    test_upper_max_norm_matches_direct_and_ignores_offsets();
    test_lower_unit_one_norm_matches_direct();
    test_lowercase_frobenius_matches_direct();
    test_invalid_norm_matches_direct();
    test_zero_size_matches_direct();
    print_test_summary(SCALAPACK_PLANTB_LABEL);
    return 0;
}
