#if defined(TRTRI_LABEL) && defined(TRTRI_MATRIX_TYPE) && defined(TRTRI_CALL) && defined(TRTRI_COMPLEX_ZERO) && defined(TRTRI_COMPLEX_ONE) && defined(TRTRI_COMPLEX_ONE_PLUS_I) && defined(TRTRI_COMPLEX_TWO) && defined(TRTRI_COMPLEX_TWO_MINUS_I) && defined(TRTRI_COMPLEX_HALF_MINUS_HALF_I) && defined(TRTRI_COMPLEX_POINT4_PLUS_POINT2_I) && defined(TRTRI_COMPLEX_MINUS_POINT6_PLUS_POINT2_I) && defined(TRTRI_COMPLEX_MINUS_ONE_MINUS_I) && defined(TRTRI_ASSERT_COMPLEX_EQ)

static void TRTRI_TEST_INVALID_UPLO(void) {
    char uplo = 'X';
    char diag = 'N';
    int n = 1;
    int lda = 1;
    int info = 123;
    TRTRI_MATRIX_TYPE a[1] = {TRTRI_COMPLEX_ONE_PLUS_I};

    TEST_CASE(TRTRI_LABEL ": invalid uplo sets info=-1");
    TRTRI_CALL(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, -1, TRTRI_LABEL " invalid uplo info");
}

static void TRTRI_TEST_INVALID_DIAG(void) {
    char uplo = 'U';
    char diag = 'X';
    int n = 1;
    int lda = 1;
    int info = 123;
    TRTRI_MATRIX_TYPE a[1] = {TRTRI_COMPLEX_ONE_PLUS_I};

    TEST_CASE(TRTRI_LABEL ": invalid diag sets info=-2");
    TRTRI_CALL(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, -2, TRTRI_LABEL " invalid diag info");
}

static void TRTRI_TEST_INVALID_N(void) {
    char uplo = 'U';
    char diag = 'N';
    int n = -1;
    int lda = 1;
    int info = 123;
    TRTRI_MATRIX_TYPE a[1] = {TRTRI_COMPLEX_ONE_PLUS_I};

    TEST_CASE(TRTRI_LABEL ": invalid n sets info=-3");
    TRTRI_CALL(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, -3, TRTRI_LABEL " invalid n info");
}

static void TRTRI_TEST_INVALID_LDA(void) {
    char uplo = 'U';
    char diag = 'N';
    int n = 2;
    int lda = 1;
    int info = 123;
    TRTRI_MATRIX_TYPE a[2] = {TRTRI_COMPLEX_ONE, TRTRI_COMPLEX_TWO};

    TEST_CASE(TRTRI_LABEL ": invalid lda sets info=-5");
    TRTRI_CALL(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, -5, TRTRI_LABEL " invalid lda info");
}

static void TRTRI_TEST_ZERO_SIZE(void) {
    char uplo = 'U';
    char diag = 'N';
    int n = 0;
    int lda = 1;
    int info = -77;
    TRTRI_MATRIX_TYPE a[1] = {TRTRI_COMPLEX_ONE_PLUS_I};

    TEST_CASE(TRTRI_LABEL ": n=0 quick return leaves info=0");
    TRTRI_CALL(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, 0, TRTRI_LABEL " n=0 info");
}

static void TRTRI_TEST_SINGULAR_DIAGONAL(void) {
    char uplo = 'U';
    char diag = 'N';
    int n = 1;
    int lda = 1;
    int info = -77;
    TRTRI_MATRIX_TYPE a[1] = {TRTRI_COMPLEX_ZERO};

    TEST_CASE(TRTRI_LABEL ": singular diagonal reports info=1");
    TRTRI_CALL(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, 1, TRTRI_LABEL " singular info");
}

static void TRTRI_TEST_EXACT_ONE_BY_ONE(void) {
    char uplo = 'U';
    char diag = 'N';
    int n = 1;
    int lda = 1;
    int info = -77;
    TRTRI_MATRIX_TYPE a[1] = {TRTRI_COMPLEX_ONE_PLUS_I};

    TEST_CASE(TRTRI_LABEL ": exact 1x1 triangular inverse");
    TRTRI_CALL(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, 0, TRTRI_LABEL " 1x1 info");
    TRTRI_ASSERT_COMPLEX_EQ(a[0], TRTRI_COMPLEX_HALF_MINUS_HALF_I, TRTRI_LABEL " 1x1 inverse");
}

static void TRTRI_TEST_EXACT_UPPER_TWO_BY_TWO(void) {
    char uplo = 'U';
    char diag = 'N';
    int n = 2;
    int lda = 2;
    int info = -77;
    TRTRI_MATRIX_TYPE a[4] = {
        TRTRI_COMPLEX_ONE_PLUS_I, TRTRI_COMPLEX_ZERO,
        TRTRI_COMPLEX_TWO, TRTRI_COMPLEX_TWO_MINUS_I,
    };

    TEST_CASE(TRTRI_LABEL ": exact upper complex 2x2 inverse");
    TRTRI_CALL(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, 0, TRTRI_LABEL " upper 2x2 info");
    TRTRI_ASSERT_COMPLEX_EQ(a[0], TRTRI_COMPLEX_HALF_MINUS_HALF_I, TRTRI_LABEL " upper 2x2 a00");
    TRTRI_ASSERT_COMPLEX_EQ(a[1], TRTRI_COMPLEX_ZERO, TRTRI_LABEL " upper 2x2 a10");
    TRTRI_ASSERT_COMPLEX_EQ(a[2], TRTRI_COMPLEX_MINUS_POINT6_PLUS_POINT2_I, TRTRI_LABEL " upper 2x2 a01");
    TRTRI_ASSERT_COMPLEX_EQ(a[3], TRTRI_COMPLEX_POINT4_PLUS_POINT2_I, TRTRI_LABEL " upper 2x2 a11");
}

static void TRTRI_TEST_EXACT_UPPER_UNIT_TWO_BY_TWO(void) {
    char uplo = 'U';
    char diag = 'U';
    int n = 2;
    int lda = 2;
    int info = -77;
    TRTRI_MATRIX_TYPE a[4] = {
        TRTRI_COMPLEX_ONE, TRTRI_COMPLEX_ZERO,
        TRTRI_COMPLEX_ONE_PLUS_I, TRTRI_COMPLEX_ONE,
    };

    TEST_CASE(TRTRI_LABEL ": exact upper unit complex 2x2 inverse");
    TRTRI_CALL(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, 0, TRTRI_LABEL " upper unit 2x2 info");
    TRTRI_ASSERT_COMPLEX_EQ(a[0], TRTRI_COMPLEX_ONE, TRTRI_LABEL " upper unit 2x2 a00");
    TRTRI_ASSERT_COMPLEX_EQ(a[1], TRTRI_COMPLEX_ZERO, TRTRI_LABEL " upper unit 2x2 a10");
    TRTRI_ASSERT_COMPLEX_EQ(a[2], TRTRI_COMPLEX_MINUS_ONE_MINUS_I, TRTRI_LABEL " upper unit 2x2 a01");
    TRTRI_ASSERT_COMPLEX_EQ(a[3], TRTRI_COMPLEX_ONE, TRTRI_LABEL " upper unit 2x2 a11");
}

static void TRTRI_TEST_EXACT_LOWER_TWO_BY_TWO(void) {
    char uplo = 'L';
    char diag = 'N';
    int n = 2;
    int lda = 2;
    int info = -77;
    TRTRI_MATRIX_TYPE a[4] = {
        TRTRI_COMPLEX_ONE_PLUS_I, TRTRI_COMPLEX_TWO,
        TRTRI_COMPLEX_ZERO, TRTRI_COMPLEX_TWO_MINUS_I,
    };

    TEST_CASE(TRTRI_LABEL ": exact lower non-unit complex 2x2 inverse");
    TRTRI_CALL(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, 0, TRTRI_LABEL " lower 2x2 info");
    TRTRI_ASSERT_COMPLEX_EQ(a[0], TRTRI_COMPLEX_HALF_MINUS_HALF_I, TRTRI_LABEL " lower 2x2 a00");
    TRTRI_ASSERT_COMPLEX_EQ(a[1], TRTRI_COMPLEX_MINUS_POINT6_PLUS_POINT2_I, TRTRI_LABEL " lower 2x2 a10");
    TRTRI_ASSERT_COMPLEX_EQ(a[2], TRTRI_COMPLEX_ZERO, TRTRI_LABEL " lower 2x2 a01");
    TRTRI_ASSERT_COMPLEX_EQ(a[3], TRTRI_COMPLEX_POINT4_PLUS_POINT2_I, TRTRI_LABEL " lower 2x2 a11");
}

static void TRTRI_TEST_EXACT_LOWER_UNIT_TWO_BY_TWO(void) {
    char uplo = 'L';
    char diag = 'U';
    int n = 2;
    int lda = 2;
    int info = -77;
    TRTRI_MATRIX_TYPE a[4] = {
        TRTRI_COMPLEX_ONE, TRTRI_COMPLEX_ONE_PLUS_I,
        TRTRI_COMPLEX_ZERO, TRTRI_COMPLEX_ONE,
    };

    TEST_CASE(TRTRI_LABEL ": exact lower unit complex 2x2 inverse");
    TRTRI_CALL(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, 0, TRTRI_LABEL " lower unit 2x2 info");
    TRTRI_ASSERT_COMPLEX_EQ(a[0], TRTRI_COMPLEX_ONE, TRTRI_LABEL " lower unit 2x2 a00");
    TRTRI_ASSERT_COMPLEX_EQ(a[1], TRTRI_COMPLEX_MINUS_ONE_MINUS_I, TRTRI_LABEL " lower unit 2x2 a10");
    TRTRI_ASSERT_COMPLEX_EQ(a[2], TRTRI_COMPLEX_ZERO, TRTRI_LABEL " lower unit 2x2 a01");
    TRTRI_ASSERT_COMPLEX_EQ(a[3], TRTRI_COMPLEX_ONE, TRTRI_LABEL " lower unit 2x2 a11");
}

static void TRTRI_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(TRTRI_LABEL " basic");
    TRTRI_TEST_INVALID_UPLO();
    TRTRI_TEST_INVALID_DIAG();
    TRTRI_TEST_INVALID_N();
    TRTRI_TEST_INVALID_LDA();
    TRTRI_TEST_ZERO_SIZE();
    TRTRI_TEST_SINGULAR_DIAGONAL();
    TRTRI_TEST_EXACT_ONE_BY_ONE();
    TRTRI_TEST_EXACT_UPPER_TWO_BY_TWO();
    TRTRI_TEST_EXACT_UPPER_UNIT_TWO_BY_TWO();
    TRTRI_TEST_EXACT_LOWER_TWO_BY_TWO();
    TRTRI_TEST_EXACT_LOWER_UNIT_TWO_BY_TWO();
}

#endif