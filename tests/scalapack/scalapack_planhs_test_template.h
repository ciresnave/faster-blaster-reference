#ifndef SCALAPACK_PLANHS_FN
#error SCALAPACK_PLANHS_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANHS_DIRECT_FN
#error SCALAPACK_PLANHS_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANHS_LABEL
#error SCALAPACK_PLANHS_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANHS_MATRIX_TYPE
#error SCALAPACK_PLANHS_MATRIX_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANHS_REAL_TYPE
#error SCALAPACK_PLANHS_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANHS_VALUE
#error SCALAPACK_PLANHS_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANHS_ASSERT_EQ
#error SCALAPACK_PLANHS_ASSERT_EQ must be defined before including this template.
#endif

static void planhs_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 9;
    }
}

static void test_max_norm_matches_direct_and_ignores_offsets(void) {
    TEST_CASE(SCALAPACK_PLANHS_LABEL ": max norm matches direct call while offsets and descriptors are ignored");

    char norm = 'm';
    int n = 3;
    int lda = n;
    int ia = 4;
    int ja = 8;
    int desca[9];
    SCALAPACK_PLANHS_REAL_TYPE direct_work[3] = {0};
    SCALAPACK_PLANHS_REAL_TYPE wrapper_work[3] = {0};
    SCALAPACK_PLANHS_MATRIX_TYPE a[9] = {
        SCALAPACK_PLANHS_VALUE(3.0, 4.0),
        SCALAPACK_PLANHS_VALUE(2.0, 0.0),
        SCALAPACK_PLANHS_VALUE(0.0, 0.0),
        SCALAPACK_PLANHS_VALUE(8.0, 0.0),
        SCALAPACK_PLANHS_VALUE(5.0, 12.0),
        SCALAPACK_PLANHS_VALUE(4.0, 0.0),
        SCALAPACK_PLANHS_VALUE(1.0, 0.0),
        SCALAPACK_PLANHS_VALUE(0.0, 7.0),
        SCALAPACK_PLANHS_VALUE(6.0, 0.0)
    };

    planhs_fill_desc(desca, 13);

    SCALAPACK_PLANHS_REAL_TYPE direct = SCALAPACK_PLANHS_DIRECT_FN(&norm, &n, a, &lda, direct_work);
    SCALAPACK_PLANHS_REAL_TYPE wrapper = SCALAPACK_PLANHS_FN(&norm, &n, a, &ia, &ja, desca, wrapper_work);

    SCALAPACK_PLANHS_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANHS_LABEL " max norm");
}

static void test_one_norm_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANHS_LABEL ": one norm matches direct call");

    char norm = '1';
    int n = 3;
    int lda = n;
    int ia = 1;
    int ja = 1;
    int desca[9];
    SCALAPACK_PLANHS_REAL_TYPE direct_work[3] = {0};
    SCALAPACK_PLANHS_REAL_TYPE wrapper_work[3] = {0};
    SCALAPACK_PLANHS_MATRIX_TYPE a[9] = {
        SCALAPACK_PLANHS_VALUE(3.0, 4.0),
        SCALAPACK_PLANHS_VALUE(2.0, 0.0),
        SCALAPACK_PLANHS_VALUE(0.0, 0.0),
        SCALAPACK_PLANHS_VALUE(8.0, 0.0),
        SCALAPACK_PLANHS_VALUE(5.0, 12.0),
        SCALAPACK_PLANHS_VALUE(4.0, 0.0),
        SCALAPACK_PLANHS_VALUE(1.0, 0.0),
        SCALAPACK_PLANHS_VALUE(0.0, 7.0),
        SCALAPACK_PLANHS_VALUE(6.0, 0.0)
    };

    planhs_fill_desc(desca, 25);

    SCALAPACK_PLANHS_REAL_TYPE direct = SCALAPACK_PLANHS_DIRECT_FN(&norm, &n, a, &lda, direct_work);
    SCALAPACK_PLANHS_REAL_TYPE wrapper = SCALAPACK_PLANHS_FN(&norm, &n, a, &ia, &ja, desca, wrapper_work);

    SCALAPACK_PLANHS_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANHS_LABEL " one norm");
}

static void test_infinity_norm_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANHS_LABEL ": infinity norm matches direct call");

    char norm = 'i';
    int n = 3;
    int lda = n;
    int ia = 6;
    int ja = 9;
    int desca[9];
    SCALAPACK_PLANHS_REAL_TYPE direct_work[3] = {0};
    SCALAPACK_PLANHS_REAL_TYPE wrapper_work[3] = {0};
    SCALAPACK_PLANHS_MATRIX_TYPE a[9] = {
        SCALAPACK_PLANHS_VALUE(3.0, 4.0),
        SCALAPACK_PLANHS_VALUE(2.0, 0.0),
        SCALAPACK_PLANHS_VALUE(0.0, 0.0),
        SCALAPACK_PLANHS_VALUE(8.0, 0.0),
        SCALAPACK_PLANHS_VALUE(5.0, 12.0),
        SCALAPACK_PLANHS_VALUE(4.0, 0.0),
        SCALAPACK_PLANHS_VALUE(1.0, 0.0),
        SCALAPACK_PLANHS_VALUE(0.0, 7.0),
        SCALAPACK_PLANHS_VALUE(6.0, 0.0)
    };

    planhs_fill_desc(desca, 37);

    SCALAPACK_PLANHS_REAL_TYPE direct = SCALAPACK_PLANHS_DIRECT_FN(&norm, &n, a, &lda, direct_work);
    SCALAPACK_PLANHS_REAL_TYPE wrapper = SCALAPACK_PLANHS_FN(&norm, &n, a, &ia, &ja, desca, wrapper_work);

    SCALAPACK_PLANHS_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANHS_LABEL " infinity norm");
}

static void test_invalid_norm_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANHS_LABEL ": invalid norm matches direct call");

    char norm = 'X';
    int n = 3;
    int lda = n;
    int ia = 10;
    int ja = 12;
    int desca[9];
    SCALAPACK_PLANHS_REAL_TYPE direct_work[3] = {0};
    SCALAPACK_PLANHS_REAL_TYPE wrapper_work[3] = {0};
    SCALAPACK_PLANHS_MATRIX_TYPE a[9] = {
        SCALAPACK_PLANHS_VALUE(3.0, 4.0),
        SCALAPACK_PLANHS_VALUE(2.0, 0.0),
        SCALAPACK_PLANHS_VALUE(0.0, 0.0),
        SCALAPACK_PLANHS_VALUE(8.0, 0.0),
        SCALAPACK_PLANHS_VALUE(5.0, 12.0),
        SCALAPACK_PLANHS_VALUE(4.0, 0.0),
        SCALAPACK_PLANHS_VALUE(1.0, 0.0),
        SCALAPACK_PLANHS_VALUE(0.0, 7.0),
        SCALAPACK_PLANHS_VALUE(6.0, 0.0)
    };

    planhs_fill_desc(desca, 49);

    SCALAPACK_PLANHS_REAL_TYPE direct = SCALAPACK_PLANHS_DIRECT_FN(&norm, &n, a, &lda, direct_work);
    SCALAPACK_PLANHS_REAL_TYPE wrapper = SCALAPACK_PLANHS_FN(&norm, &n, a, &ia, &ja, desca, wrapper_work);

    SCALAPACK_PLANHS_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANHS_LABEL " invalid norm");
}

static void test_zero_size_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANHS_LABEL ": zero-size matrix matches direct call");

    char norm = 'M';
    int n = 0;
    int lda = 1;
    int ia = 3;
    int ja = 5;
    int desca[9];
    SCALAPACK_PLANHS_REAL_TYPE direct_work[1] = {0};
    SCALAPACK_PLANHS_REAL_TYPE wrapper_work[1] = {0};
    SCALAPACK_PLANHS_MATRIX_TYPE a[1] = {SCALAPACK_PLANHS_VALUE(0.0, 0.0)};

    planhs_fill_desc(desca, 61);

    SCALAPACK_PLANHS_REAL_TYPE direct = SCALAPACK_PLANHS_DIRECT_FN(&norm, &n, a, &lda, direct_work);
    SCALAPACK_PLANHS_REAL_TYPE wrapper = SCALAPACK_PLANHS_FN(&norm, &n, a, &ia, &ja, desca, wrapper_work);

    SCALAPACK_PLANHS_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANHS_LABEL " zero size");
}

int main(void) {
    test_max_norm_matches_direct_and_ignores_offsets();
    test_one_norm_matches_direct();
    test_infinity_norm_matches_direct();
    test_invalid_norm_matches_direct();
    test_zero_size_matches_direct();
    print_test_summary(SCALAPACK_PLANHS_LABEL);
    return 0;
}