#ifndef SCALAPACK_PLANGE_FN
#error SCALAPACK_PLANGE_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANGE_DIRECT_FN
#error SCALAPACK_PLANGE_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANGE_LABEL
#error SCALAPACK_PLANGE_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANGE_MATRIX_TYPE
#error SCALAPACK_PLANGE_MATRIX_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANGE_REAL_TYPE
#error SCALAPACK_PLANGE_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANGE_VALUE
#error SCALAPACK_PLANGE_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLANGE_ASSERT_EQ
#error SCALAPACK_PLANGE_ASSERT_EQ must be defined before including this template.
#endif

static void plange_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 5;
    }
}

static void test_max_norm_matches_direct_and_ignores_offsets(void) {
    TEST_CASE(SCALAPACK_PLANGE_LABEL ": max norm matches direct call while offsets and descriptors are ignored");

    char norm = 'M';
    int m = 3;
    int n = 2;
    int lda = m;
    int ia = 2;
    int ja = 4;
    int desca[9];
    SCALAPACK_PLANGE_REAL_TYPE direct_work[3] = {0};
    SCALAPACK_PLANGE_REAL_TYPE wrapper_work[3] = {0};
    SCALAPACK_PLANGE_MATRIX_TYPE a[6] = {SCALAPACK_PLANGE_VALUE(1.0, -2.0), SCALAPACK_PLANGE_VALUE(-3.0, 4.0),
                                         SCALAPACK_PLANGE_VALUE(5.0, -1.0), SCALAPACK_PLANGE_VALUE(-2.0, 6.0),
                                         SCALAPACK_PLANGE_VALUE(0.5, -0.5), SCALAPACK_PLANGE_VALUE(7.0, 3.0)};

    plange_fill_desc(desca, 11);

    SCALAPACK_PLANGE_REAL_TYPE direct = SCALAPACK_PLANGE_DIRECT_FN(&norm, &m, &n, a, &lda, direct_work);
    SCALAPACK_PLANGE_REAL_TYPE wrapper = SCALAPACK_PLANGE_FN(&norm, &m, &n, a, &ia, &ja, desca, wrapper_work);

    SCALAPACK_PLANGE_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANGE_LABEL " max norm");
}

static void test_one_norm_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANGE_LABEL ": one norm matches direct call");

    char norm = '1';
    int m = 2;
    int n = 3;
    int lda = m;
    int ia = 1;
    int ja = 1;
    int desca[9];
    SCALAPACK_PLANGE_REAL_TYPE direct_work[2] = {0};
    SCALAPACK_PLANGE_REAL_TYPE wrapper_work[2] = {0};
    SCALAPACK_PLANGE_MATRIX_TYPE a[6] = {SCALAPACK_PLANGE_VALUE(1.0, 0.0),  SCALAPACK_PLANGE_VALUE(2.0, -1.0),
                                         SCALAPACK_PLANGE_VALUE(-3.0, 2.0), SCALAPACK_PLANGE_VALUE(4.0, 0.5),
                                         SCALAPACK_PLANGE_VALUE(5.0, -3.0), SCALAPACK_PLANGE_VALUE(-6.0, 1.0)};

    plange_fill_desc(desca, 23);

    SCALAPACK_PLANGE_REAL_TYPE direct = SCALAPACK_PLANGE_DIRECT_FN(&norm, &m, &n, a, &lda, direct_work);
    SCALAPACK_PLANGE_REAL_TYPE wrapper = SCALAPACK_PLANGE_FN(&norm, &m, &n, a, &ia, &ja, desca, wrapper_work);

    SCALAPACK_PLANGE_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANGE_LABEL " one norm");
}

static void test_infinity_norm_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANGE_LABEL ": infinity norm matches direct call");

    char norm = 'I';
    int m = 3;
    int n = 2;
    int lda = m;
    int ia = 5;
    int ja = 7;
    int desca[9];
    SCALAPACK_PLANGE_REAL_TYPE direct_work[3] = {0};
    SCALAPACK_PLANGE_REAL_TYPE wrapper_work[3] = {0};
    SCALAPACK_PLANGE_MATRIX_TYPE a[6] = {SCALAPACK_PLANGE_VALUE(2.0, 1.0),  SCALAPACK_PLANGE_VALUE(-1.0, 2.5),
                                         SCALAPACK_PLANGE_VALUE(3.0, -4.0), SCALAPACK_PLANGE_VALUE(-5.0, 0.0),
                                         SCALAPACK_PLANGE_VALUE(6.0, -2.0), SCALAPACK_PLANGE_VALUE(0.0, 1.5)};

    plange_fill_desc(desca, 37);

    SCALAPACK_PLANGE_REAL_TYPE direct = SCALAPACK_PLANGE_DIRECT_FN(&norm, &m, &n, a, &lda, direct_work);
    SCALAPACK_PLANGE_REAL_TYPE wrapper = SCALAPACK_PLANGE_FN(&norm, &m, &n, a, &ia, &ja, desca, wrapper_work);

    SCALAPACK_PLANGE_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANGE_LABEL " infinity norm");
}

static void test_lowercase_frobenius_norm_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANGE_LABEL ": lowercase Frobenius norm matches direct call");

    char norm = 'f';
    int m = 2;
    int n = 2;
    int lda = m;
    int ia = 8;
    int ja = 9;
    int desca[9];
    SCALAPACK_PLANGE_REAL_TYPE direct_work[2] = {0};
    SCALAPACK_PLANGE_REAL_TYPE wrapper_work[2] = {0};
    SCALAPACK_PLANGE_MATRIX_TYPE a[4] = {SCALAPACK_PLANGE_VALUE(3.0, 4.0), SCALAPACK_PLANGE_VALUE(-1.0, 2.0),
                                         SCALAPACK_PLANGE_VALUE(0.0, -5.0), SCALAPACK_PLANGE_VALUE(2.5, 1.5)};

    plange_fill_desc(desca, 53);

    SCALAPACK_PLANGE_REAL_TYPE direct = SCALAPACK_PLANGE_DIRECT_FN(&norm, &m, &n, a, &lda, direct_work);
    SCALAPACK_PLANGE_REAL_TYPE wrapper = SCALAPACK_PLANGE_FN(&norm, &m, &n, a, &ia, &ja, desca, wrapper_work);

    SCALAPACK_PLANGE_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANGE_LABEL " frobenius norm");
}

static void test_invalid_norm_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANGE_LABEL ": invalid norm matches direct call");

    char norm = 'X';
    int m = 2;
    int n = 2;
    int lda = m;
    int ia = 10;
    int ja = 12;
    int desca[9];
    SCALAPACK_PLANGE_REAL_TYPE direct_work[2] = {0};
    SCALAPACK_PLANGE_REAL_TYPE wrapper_work[2] = {0};
    SCALAPACK_PLANGE_MATRIX_TYPE a[4] = {SCALAPACK_PLANGE_VALUE(1.0, 1.0), SCALAPACK_PLANGE_VALUE(-2.0, 0.5),
                                         SCALAPACK_PLANGE_VALUE(3.0, -4.0), SCALAPACK_PLANGE_VALUE(-1.5, 2.5)};

    plange_fill_desc(desca, 59);

    SCALAPACK_PLANGE_REAL_TYPE direct = SCALAPACK_PLANGE_DIRECT_FN(&norm, &m, &n, a, &lda, direct_work);
    SCALAPACK_PLANGE_REAL_TYPE wrapper = SCALAPACK_PLANGE_FN(&norm, &m, &n, a, &ia, &ja, desca, wrapper_work);

    SCALAPACK_PLANGE_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANGE_LABEL " invalid norm");
}

static void test_zero_size_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLANGE_LABEL ": zero-size matrix matches direct call");

    char norm = 'F';
    int m = 0;
    int n = 4;
    int lda = 1;
    int ia = 3;
    int ja = 6;
    int desca[9];
    SCALAPACK_PLANGE_REAL_TYPE direct_work[1] = {123};
    SCALAPACK_PLANGE_REAL_TYPE wrapper_work[1] = {456};
    SCALAPACK_PLANGE_MATRIX_TYPE a[1] = {SCALAPACK_PLANGE_VALUE(9.0, -9.0)};

    plange_fill_desc(desca, 41);

    SCALAPACK_PLANGE_REAL_TYPE direct = SCALAPACK_PLANGE_DIRECT_FN(&norm, &m, &n, a, &lda, direct_work);
    SCALAPACK_PLANGE_REAL_TYPE wrapper = SCALAPACK_PLANGE_FN(&norm, &m, &n, a, &ia, &ja, desca, wrapper_work);

    SCALAPACK_PLANGE_ASSERT_EQ(wrapper, direct, SCALAPACK_PLANGE_LABEL " zero size");
}

int main(void) {
    test_max_norm_matches_direct_and_ignores_offsets();
    test_one_norm_matches_direct();
    test_infinity_norm_matches_direct();
    test_lowercase_frobenius_norm_matches_direct();
    test_invalid_norm_matches_direct();
    test_zero_size_matches_direct();
    print_test_summary(SCALAPACK_PLANGE_LABEL);
    return 0;
}