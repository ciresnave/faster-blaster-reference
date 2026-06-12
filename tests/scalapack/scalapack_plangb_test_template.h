#ifndef SCALAPACK_PLANGB_FN
#error SCALAPACK_PLANGB_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANGB_DIRECT_FN
#error SCALAPACK_PLANGB_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANGB_LABEL
#error SCALAPACK_PLANGB_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANGB_MATRIX_TYPE
#error SCALAPACK_PLANGB_MATRIX_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANGB_REAL_TYPE
#error SCALAPACK_PLANGB_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANGB_VALUE
#error SCALAPACK_PLANGB_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANGB_ASSERT_EQ
#error SCALAPACK_PLANGB_ASSERT_EQ must be defined before including this template.
#endif

static void plangb_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 7;
    }
}

static void test_max_norm_matches_direct_and_ignores_offsets(void) {
    TEST_CASE(SCALAPACK_PLANGB_LABEL ": max norm matches direct call while offsets and descriptors are ignored");

    char norm = 'M';
    int n = 4;
    int kl = 1;
    int ku = 2;
    int ldab = kl + ku + 1;
    int jab = 3;
    int descab[9];
    SCALAPACK_PLANGB_REAL_TYPE direct_work[4] = {0};
    SCALAPACK_PLANGB_REAL_TYPE wrapper_work[4] = {0};
    SCALAPACK_PLANGB_MATRIX_TYPE ab[16] = {
        SCALAPACK_PLANGB_VALUE(0.0, 0.0),
        SCALAPACK_PLANGB_VALUE(0.0, 0.0),
        SCALAPACK_PLANGB_VALUE(8.0, 6.0),
        SCALAPACK_PLANGB_VALUE(7.0, 24.0),
        SCALAPACK_PLANGB_VALUE(0.0, 0.0),
        SCALAPACK_PLANGB_VALUE(-2.0, 0.0),
        SCALAPACK_PLANGB_VALUE(0.0, -3.0),
        SCALAPACK_PLANGB_VALUE(0.0, 4.0),
        SCALAPACK_PLANGB_VALUE(3.0, 4.0),
        SCALAPACK_PLANGB_VALUE(0.0, 5.0),
        SCALAPACK_PLANGB_VALUE(5.0, 12.0),
        SCALAPACK_PLANGB_VALUE(9.0, 12.0),
        SCALAPACK_PLANGB_VALUE(4.0, 0.0),
        SCALAPACK_PLANGB_VALUE(1.0, 0.0),
        SCALAPACK_PLANGB_VALUE(-4.0, 3.0),
        SCALAPACK_PLANGB_VALUE(0.0, 0.0)
    };

    plangb_fill_desc(descab, 17);

    SCALAPACK_PLANGB_REAL_TYPE direct =
        SCALAPACK_PLANGB_DIRECT_FN(&norm, &n, &kl, &ku, ab, &ldab, direct_work);
    SCALAPACK_PLANGB_REAL_TYPE wrapper =
        SCALAPACK_PLANGB_FN(&norm, &n, &kl, &ku, ab, &jab, descab, wrapper_work);

    SCALAPACK_PLANGB_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANGB_LABEL " max norm");
}

static void test_one_norm_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANGB_LABEL ": one norm matches direct call");

    char norm = '1';
    int n = 4;
    int kl = 1;
    int ku = 2;
    int ldab = kl + ku + 1;
    int jab = 1;
    int descab[9];
    SCALAPACK_PLANGB_REAL_TYPE direct_work[4] = {0};
    SCALAPACK_PLANGB_REAL_TYPE wrapper_work[4] = {0};
    SCALAPACK_PLANGB_MATRIX_TYPE ab[16] = {
        SCALAPACK_PLANGB_VALUE(0.0, 0.0),
        SCALAPACK_PLANGB_VALUE(0.0, 0.0),
        SCALAPACK_PLANGB_VALUE(8.0, 6.0),
        SCALAPACK_PLANGB_VALUE(7.0, 24.0),
        SCALAPACK_PLANGB_VALUE(0.0, 0.0),
        SCALAPACK_PLANGB_VALUE(-2.0, 0.0),
        SCALAPACK_PLANGB_VALUE(0.0, -3.0),
        SCALAPACK_PLANGB_VALUE(0.0, 4.0),
        SCALAPACK_PLANGB_VALUE(3.0, 4.0),
        SCALAPACK_PLANGB_VALUE(0.0, 5.0),
        SCALAPACK_PLANGB_VALUE(5.0, 12.0),
        SCALAPACK_PLANGB_VALUE(9.0, 12.0),
        SCALAPACK_PLANGB_VALUE(4.0, 0.0),
        SCALAPACK_PLANGB_VALUE(1.0, 0.0),
        SCALAPACK_PLANGB_VALUE(-4.0, 3.0),
        SCALAPACK_PLANGB_VALUE(0.0, 0.0)
    };

    plangb_fill_desc(descab, 29);

    SCALAPACK_PLANGB_REAL_TYPE direct =
        SCALAPACK_PLANGB_DIRECT_FN(&norm, &n, &kl, &ku, ab, &ldab, direct_work);
    SCALAPACK_PLANGB_REAL_TYPE wrapper =
        SCALAPACK_PLANGB_FN(&norm, &n, &kl, &ku, ab, &jab, descab, wrapper_work);

    SCALAPACK_PLANGB_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANGB_LABEL " one norm");
}

static void test_lowercase_frobenius_norm_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANGB_LABEL ": lowercase Frobenius norm matches direct call");

    char norm = 'e';
    int n = 4;
    int kl = 1;
    int ku = 2;
    int ldab = kl + ku + 1;
    int jab = 5;
    int descab[9];
    SCALAPACK_PLANGB_REAL_TYPE direct_work[4] = {0};
    SCALAPACK_PLANGB_REAL_TYPE wrapper_work[4] = {0};
    SCALAPACK_PLANGB_MATRIX_TYPE ab[16] = {
        SCALAPACK_PLANGB_VALUE(0.0, 0.0),
        SCALAPACK_PLANGB_VALUE(0.0, 0.0),
        SCALAPACK_PLANGB_VALUE(8.0, 6.0),
        SCALAPACK_PLANGB_VALUE(7.0, 24.0),
        SCALAPACK_PLANGB_VALUE(0.0, 0.0),
        SCALAPACK_PLANGB_VALUE(-2.0, 0.0),
        SCALAPACK_PLANGB_VALUE(0.0, -3.0),
        SCALAPACK_PLANGB_VALUE(0.0, 4.0),
        SCALAPACK_PLANGB_VALUE(3.0, 4.0),
        SCALAPACK_PLANGB_VALUE(0.0, 5.0),
        SCALAPACK_PLANGB_VALUE(5.0, 12.0),
        SCALAPACK_PLANGB_VALUE(9.0, 12.0),
        SCALAPACK_PLANGB_VALUE(4.0, 0.0),
        SCALAPACK_PLANGB_VALUE(1.0, 0.0),
        SCALAPACK_PLANGB_VALUE(-4.0, 3.0),
        SCALAPACK_PLANGB_VALUE(0.0, 0.0)
    };

    plangb_fill_desc(descab, 41);

    SCALAPACK_PLANGB_REAL_TYPE direct =
        SCALAPACK_PLANGB_DIRECT_FN(&norm, &n, &kl, &ku, ab, &ldab, direct_work);
    SCALAPACK_PLANGB_REAL_TYPE wrapper =
        SCALAPACK_PLANGB_FN(&norm, &n, &kl, &ku, ab, &jab, descab, wrapper_work);

    SCALAPACK_PLANGB_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANGB_LABEL " frobenius norm");
}

static void test_invalid_norm_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANGB_LABEL ": invalid norm matches direct call");

    char norm = 'X';
    int n = 3;
    int kl = 1;
    int ku = 1;
    int ldab = kl + ku + 1;
    int jab = 7;
    int descab[9];
    SCALAPACK_PLANGB_REAL_TYPE direct_work[3] = {0};
    SCALAPACK_PLANGB_REAL_TYPE wrapper_work[3] = {0};
    SCALAPACK_PLANGB_MATRIX_TYPE ab[9] = {
        SCALAPACK_PLANGB_VALUE(0.0, 0.0),
        SCALAPACK_PLANGB_VALUE(1.0, 2.0),
        SCALAPACK_PLANGB_VALUE(3.0, 4.0),
        SCALAPACK_PLANGB_VALUE(-2.0, 1.0),
        SCALAPACK_PLANGB_VALUE(5.0, -1.0),
        SCALAPACK_PLANGB_VALUE(0.0, 3.0),
        SCALAPACK_PLANGB_VALUE(4.0, 0.0),
        SCALAPACK_PLANGB_VALUE(-1.0, -2.0),
        SCALAPACK_PLANGB_VALUE(0.0, 0.0)
    };

    plangb_fill_desc(descab, 53);

    SCALAPACK_PLANGB_REAL_TYPE direct =
        SCALAPACK_PLANGB_DIRECT_FN(&norm, &n, &kl, &ku, ab, &ldab, direct_work);
    SCALAPACK_PLANGB_REAL_TYPE wrapper =
        SCALAPACK_PLANGB_FN(&norm, &n, &kl, &ku, ab, &jab, descab, wrapper_work);

    SCALAPACK_PLANGB_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANGB_LABEL " invalid norm");
}

static void test_zero_size_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANGB_LABEL ": zero-size matrix matches direct call");

    char norm = 'M';
    int n = 0;
    int kl = 0;
    int ku = 0;
    int ldab = 1;
    int jab = 9;
    int descab[9];
    SCALAPACK_PLANGB_REAL_TYPE direct_work[1] = {0};
    SCALAPACK_PLANGB_REAL_TYPE wrapper_work[1] = {0};
    SCALAPACK_PLANGB_MATRIX_TYPE ab[1] = {SCALAPACK_PLANGB_VALUE(0.0, 0.0)};

    plangb_fill_desc(descab, 67);

    SCALAPACK_PLANGB_REAL_TYPE direct =
        SCALAPACK_PLANGB_DIRECT_FN(&norm, &n, &kl, &ku, ab, &ldab, direct_work);
    SCALAPACK_PLANGB_REAL_TYPE wrapper =
        SCALAPACK_PLANGB_FN(&norm, &n, &kl, &ku, ab, &jab, descab, wrapper_work);

    SCALAPACK_PLANGB_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANGB_LABEL " zero size");
}

int main(void) {
    test_max_norm_matches_direct_and_ignores_offsets();
    test_one_norm_matches_direct();
    test_lowercase_frobenius_norm_matches_direct();
    test_invalid_norm_matches_direct();
    test_zero_size_matches_direct();
    print_test_summary(SCALAPACK_PLANGB_LABEL);
    return 0;
}