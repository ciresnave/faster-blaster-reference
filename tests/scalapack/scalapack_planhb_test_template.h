#ifndef SCALAPACK_PLANHB_FN
#error SCALAPACK_PLANHB_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANHB_DIRECT_FN
#error SCALAPACK_PLANHB_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANHB_LABEL
#error SCALAPACK_PLANHB_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANHB_MATRIX_TYPE
#error SCALAPACK_PLANHB_MATRIX_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANHB_REAL_TYPE
#error SCALAPACK_PLANHB_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANHB_VALUE
#error SCALAPACK_PLANHB_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANHB_ASSERT_EQ
#error SCALAPACK_PLANHB_ASSERT_EQ must be defined before including this template.
#endif

static void planhb_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 13;
    }
}

static void test_upper_max_norm_matches_direct_and_ignores_offsets(void) {
    TEST_CASE(SCALAPACK_PLANHB_LABEL ": upper max norm matches direct call while offsets and descriptors are ignored");

    char norm = 'M';
    char uplo = 'U';
    int n = 2;
    int k = 1;
    int ldab = k + 1;
    int jab = 7;
    int descab[9];
    SCALAPACK_PLANHB_REAL_TYPE direct_work[2] = {0};
    SCALAPACK_PLANHB_REAL_TYPE wrapper_work[2] = {0};
    SCALAPACK_PLANHB_MATRIX_TYPE ab[4] = {
        SCALAPACK_PLANHB_VALUE(91.0, 17.0),
        SCALAPACK_PLANHB_VALUE(3.0, 4.0),
        SCALAPACK_PLANHB_VALUE(2.0, 3.0),
        SCALAPACK_PLANHB_VALUE(4.0, -1.0)
    };

    planhb_fill_desc(descab, 19);

    SCALAPACK_PLANHB_REAL_TYPE direct =
        SCALAPACK_PLANHB_DIRECT_FN(&norm, &uplo, &n, &k, ab, &ldab, direct_work);
    SCALAPACK_PLANHB_REAL_TYPE wrapper =
        SCALAPACK_PLANHB_FN(&norm, &uplo, &n, &k, ab, &jab, descab, wrapper_work);

    SCALAPACK_PLANHB_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANHB_LABEL " upper max norm");
}

static void test_lower_one_norm_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANHB_LABEL ": lower one norm matches direct call");

    char norm = 'O';
    char uplo = 'L';
    int n = 2;
    int k = 1;
    int ldab = k + 1;
    int jab = 1;
    int descab[9];
    SCALAPACK_PLANHB_REAL_TYPE direct_work[2] = {0};
    SCALAPACK_PLANHB_REAL_TYPE wrapper_work[2] = {0};
    SCALAPACK_PLANHB_MATRIX_TYPE ab[4] = {
        SCALAPACK_PLANHB_VALUE(3.0, 4.0),
        SCALAPACK_PLANHB_VALUE(2.0, 3.0),
        SCALAPACK_PLANHB_VALUE(4.0, -1.0),
        SCALAPACK_PLANHB_VALUE(91.0, 17.0)
    };

    planhb_fill_desc(descab, 31);

    SCALAPACK_PLANHB_REAL_TYPE direct =
        SCALAPACK_PLANHB_DIRECT_FN(&norm, &uplo, &n, &k, ab, &ldab, direct_work);
    SCALAPACK_PLANHB_REAL_TYPE wrapper =
        SCALAPACK_PLANHB_FN(&norm, &uplo, &n, &k, ab, &jab, descab, wrapper_work);

    SCALAPACK_PLANHB_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANHB_LABEL " lower one norm");
}

static void test_lowercase_frobenius_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANHB_LABEL ": lowercase frobenius norm matches direct call");

    char norm = 'e';
    char uplo = 'U';
    int n = 2;
    int k = 1;
    int ldab = k + 1;
    int jab = 9;
    int descab[9];
    SCALAPACK_PLANHB_REAL_TYPE direct_work[2] = {0};
    SCALAPACK_PLANHB_REAL_TYPE wrapper_work[2] = {0};
    SCALAPACK_PLANHB_MATRIX_TYPE ab[4] = {
        SCALAPACK_PLANHB_VALUE(91.0, 17.0),
        SCALAPACK_PLANHB_VALUE(3.0, 4.0),
        SCALAPACK_PLANHB_VALUE(2.0, 3.0),
        SCALAPACK_PLANHB_VALUE(4.0, -1.0)
    };

    planhb_fill_desc(descab, 43);

    SCALAPACK_PLANHB_REAL_TYPE direct =
        SCALAPACK_PLANHB_DIRECT_FN(&norm, &uplo, &n, &k, ab, &ldab, direct_work);
    SCALAPACK_PLANHB_REAL_TYPE wrapper =
        SCALAPACK_PLANHB_FN(&norm, &uplo, &n, &k, ab, &jab, descab, wrapper_work);

    SCALAPACK_PLANHB_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANHB_LABEL " frobenius norm");
}

static void test_invalid_norm_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANHB_LABEL ": invalid norm matches direct call");

    char norm = 'X';
    char uplo = 'L';
    int n = 2;
    int k = 1;
    int ldab = k + 1;
    int jab = 11;
    int descab[9];
    SCALAPACK_PLANHB_REAL_TYPE direct_work[2] = {0};
    SCALAPACK_PLANHB_REAL_TYPE wrapper_work[2] = {0};
    SCALAPACK_PLANHB_MATRIX_TYPE ab[4] = {
        SCALAPACK_PLANHB_VALUE(3.0, 4.0),
        SCALAPACK_PLANHB_VALUE(2.0, 3.0),
        SCALAPACK_PLANHB_VALUE(4.0, -1.0),
        SCALAPACK_PLANHB_VALUE(91.0, 17.0)
    };

    planhb_fill_desc(descab, 57);

    SCALAPACK_PLANHB_REAL_TYPE direct =
        SCALAPACK_PLANHB_DIRECT_FN(&norm, &uplo, &n, &k, ab, &ldab, direct_work);
    SCALAPACK_PLANHB_REAL_TYPE wrapper =
        SCALAPACK_PLANHB_FN(&norm, &uplo, &n, &k, ab, &jab, descab, wrapper_work);

    SCALAPACK_PLANHB_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANHB_LABEL " invalid norm");
}

static void test_zero_size_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANHB_LABEL ": zero-size matrix matches direct call");

    char norm = 'M';
    char uplo = 'U';
    int n = 0;
    int k = 0;
    int ldab = 1;
    int jab = 3;
    int descab[9];
    SCALAPACK_PLANHB_REAL_TYPE direct_work[1] = {0};
    SCALAPACK_PLANHB_REAL_TYPE wrapper_work[1] = {0};
    SCALAPACK_PLANHB_MATRIX_TYPE ab[1] = {SCALAPACK_PLANHB_VALUE(0.0, 0.0)};

    planhb_fill_desc(descab, 71);

    SCALAPACK_PLANHB_REAL_TYPE direct =
        SCALAPACK_PLANHB_DIRECT_FN(&norm, &uplo, &n, &k, ab, &ldab, direct_work);
    SCALAPACK_PLANHB_REAL_TYPE wrapper =
        SCALAPACK_PLANHB_FN(&norm, &uplo, &n, &k, ab, &jab, descab, wrapper_work);

    SCALAPACK_PLANHB_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANHB_LABEL " zero size");
}

int main(void) {
    test_upper_max_norm_matches_direct_and_ignores_offsets();
    test_lower_one_norm_matches_direct();
    test_lowercase_frobenius_matches_direct();
    test_invalid_norm_matches_direct();
    test_zero_size_matches_direct();
    print_test_summary(SCALAPACK_PLANHB_LABEL);
    return 0;
}
