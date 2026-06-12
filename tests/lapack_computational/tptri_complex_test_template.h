#if defined(TPTRI_LABEL) && defined(TPTRI_MATRIX_TYPE) && defined(TPTRI_CALL) && defined(TPTRI_COMPLEX_ZERO) && defined(TPTRI_COMPLEX_HALF) && defined(TPTRI_COMPLEX_TWO) && defined(TPTRI_ASSERT_COMPLEX_EQ)

static void TPTRI_TEST_INVALID_UPLO(void) {
    char uplo = 'X';
    char diag = 'N';
    int n = 1;
    int info = 123;
    TPTRI_MATRIX_TYPE ap[1] = {TPTRI_COMPLEX_TWO};

    TEST_CASE(TPTRI_LABEL ": invalid uplo sets info=-1");
    TPTRI_CALL(&uplo, &diag, &n, ap, &info);
    ASSERT_EQ_INT(info, -1, TPTRI_LABEL " invalid uplo info");
}

static void TPTRI_TEST_INVALID_DIAG(void) {
    char uplo = 'U';
    char diag = 'X';
    int n = 1;
    int info = 123;
    TPTRI_MATRIX_TYPE ap[1] = {TPTRI_COMPLEX_TWO};

    TEST_CASE(TPTRI_LABEL ": invalid diag sets info=-2");
    TPTRI_CALL(&uplo, &diag, &n, ap, &info);
    ASSERT_EQ_INT(info, -2, TPTRI_LABEL " invalid diag info");
}

static void TPTRI_TEST_INVALID_N(void) {
    char uplo = 'U';
    char diag = 'N';
    int n = -1;
    int info = 123;
    TPTRI_MATRIX_TYPE ap[1] = {TPTRI_COMPLEX_TWO};

    TEST_CASE(TPTRI_LABEL ": invalid n sets info=-3");
    TPTRI_CALL(&uplo, &diag, &n, ap, &info);
    ASSERT_EQ_INT(info, -3, TPTRI_LABEL " invalid n info");
}

static void TPTRI_TEST_ZERO_SIZE(void) {
    char uplo = 'U';
    char diag = 'N';
    int n = 0;
    int info = -77;
    TPTRI_MATRIX_TYPE ap[1] = {TPTRI_COMPLEX_TWO};

    TEST_CASE(TPTRI_LABEL ": n=0 quick return leaves info=0");
    TPTRI_CALL(&uplo, &diag, &n, ap, &info);
    ASSERT_EQ_INT(info, 0, TPTRI_LABEL " n=0 info");
}

static void TPTRI_TEST_SINGULAR_DIAGONAL(void) {
    char uplo = 'U';
    char diag = 'N';
    int n = 1;
    int info = -77;
    TPTRI_MATRIX_TYPE ap[1] = {TPTRI_COMPLEX_ZERO};

    TEST_CASE(TPTRI_LABEL ": singular diagonal reports info=1");
    TPTRI_CALL(&uplo, &diag, &n, ap, &info);
    ASSERT_EQ_INT(info, 1, TPTRI_LABEL " singular info");
}

static void TPTRI_TEST_EXACT_ONE_BY_ONE(void) {
    char uplo = 'U';
    char diag = 'N';
    int n = 1;
    int info = -77;
    TPTRI_MATRIX_TYPE ap[1] = {TPTRI_COMPLEX_TWO};

    TEST_CASE(TPTRI_LABEL ": exact 1x1 packed triangular inverse");
    TPTRI_CALL(&uplo, &diag, &n, ap, &info);
    ASSERT_EQ_INT(info, 0, TPTRI_LABEL " 1x1 info");
    TPTRI_ASSERT_COMPLEX_EQ(ap[0], TPTRI_COMPLEX_HALF, TPTRI_LABEL " 1x1 inverse");
}

static void TPTRI_TEST_EXACT_UPPER_TWO_BY_TWO(void) {
    char uplo = 'U';
    char diag = 'N';
    int n = 2;
    int info = -77;
    TPTRI_MATRIX_TYPE quarter = TPTRI_COMPLEX_HALF * TPTRI_COMPLEX_HALF;
    TPTRI_MATRIX_TYPE expected_offdiag = -quarter - quarter * _Complex_I;
    TPTRI_MATRIX_TYPE ap[3] = {TPTRI_COMPLEX_TWO, 1.0 + 1.0 * _Complex_I, TPTRI_COMPLEX_TWO};

    TEST_CASE(TPTRI_LABEL ": exact 2x2 upper packed triangular inverse");
    TPTRI_CALL(&uplo, &diag, &n, ap, &info);
    ASSERT_EQ_INT(info, 0, TPTRI_LABEL " upper 2x2 info");
    TPTRI_ASSERT_COMPLEX_EQ(ap[0], TPTRI_COMPLEX_HALF, TPTRI_LABEL " upper 2x2 inv(0,0)");
    TPTRI_ASSERT_COMPLEX_EQ(ap[1], expected_offdiag, TPTRI_LABEL " upper 2x2 inv(0,1)");
    TPTRI_ASSERT_COMPLEX_EQ(ap[2], TPTRI_COMPLEX_HALF, TPTRI_LABEL " upper 2x2 inv(1,1)");
}

static void TPTRI_TEST_EXACT_LOWER_TWO_BY_TWO(void) {
    char uplo = 'L';
    char diag = 'N';
    int n = 2;
    int info = -77;
    TPTRI_MATRIX_TYPE quarter = TPTRI_COMPLEX_HALF * TPTRI_COMPLEX_HALF;
    TPTRI_MATRIX_TYPE expected_offdiag = -quarter - quarter * _Complex_I;
    TPTRI_MATRIX_TYPE ap[3] = {TPTRI_COMPLEX_TWO, 1.0 + 1.0 * _Complex_I, TPTRI_COMPLEX_TWO};

    TEST_CASE(TPTRI_LABEL ": exact 2x2 lower packed triangular inverse");
    TPTRI_CALL(&uplo, &diag, &n, ap, &info);
    ASSERT_EQ_INT(info, 0, TPTRI_LABEL " lower 2x2 info");
    TPTRI_ASSERT_COMPLEX_EQ(ap[0], TPTRI_COMPLEX_HALF, TPTRI_LABEL " lower 2x2 inv(0,0)");
    TPTRI_ASSERT_COMPLEX_EQ(ap[1], expected_offdiag, TPTRI_LABEL " lower 2x2 inv(1,0)");
    TPTRI_ASSERT_COMPLEX_EQ(ap[2], TPTRI_COMPLEX_HALF, TPTRI_LABEL " lower 2x2 inv(1,1)");
}

static void TPTRI_TEST_LOWER_SINGULAR_SECOND_DIAGONAL(void) {
    char uplo = 'L';
    char diag = 'N';
    int n = 2;
    int info = -77;
    TPTRI_MATRIX_TYPE ap[3] = {TPTRI_COMPLEX_TWO, 1.0 + 1.0 * _Complex_I, TPTRI_COMPLEX_ZERO};

    TEST_CASE(TPTRI_LABEL ": lower 2x2 singular second diagonal reports info=2");
    TPTRI_CALL(&uplo, &diag, &n, ap, &info);
    ASSERT_EQ_INT(info, 2, TPTRI_LABEL " lower singular second diagonal info");
}

static void TPTRI_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(TPTRI_LABEL " basic");
    TPTRI_TEST_INVALID_UPLO();
    TPTRI_TEST_INVALID_DIAG();
    TPTRI_TEST_INVALID_N();
    TPTRI_TEST_ZERO_SIZE();
    TPTRI_TEST_SINGULAR_DIAGONAL();
    TPTRI_TEST_EXACT_ONE_BY_ONE();
    TPTRI_TEST_EXACT_UPPER_TWO_BY_TWO();
    TPTRI_TEST_EXACT_LOWER_TWO_BY_TWO();
    TPTRI_TEST_LOWER_SINGULAR_SECOND_DIAGONAL();
}

#endif
