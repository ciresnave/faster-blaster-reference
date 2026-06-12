#if defined(TRTRS_LABEL) && defined(TRTRS_MATRIX_TYPE) && defined(TRTRS_CALL) && defined(TRTRS_COMPLEX_ZERO) && defined(TRTRS_COMPLEX_ONE) && defined(TRTRS_COMPLEX_ONE_PLUS_I) && defined(TRTRS_COMPLEX_ONE_MINUS_I) && defined(TRTRS_COMPLEX_TWO) && defined(TRTRS_COMPLEX_TWO_PLUS_I) && defined(TRTRS_COMPLEX_TWO_MINUS_I) && defined(TRTRS_COMPLEX_FOUR) && defined(TRTRS_COMPLEX_FIVE) && defined(TRTRS_COMPLEX_SIX_PLUS_TWO_I) && defined(TRTRS_ASSERT_COMPLEX_EQ)

static void TRTRS_TEST_INVALID_UPLO(void) {
    char uplo = 'X';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int info = 123;
    TRTRS_MATRIX_TYPE a[1] = {TRTRS_COMPLEX_ONE_PLUS_I};
    TRTRS_MATRIX_TYPE b[1] = {TRTRS_COMPLEX_ONE};

    TEST_CASE(TRTRS_LABEL ": invalid uplo sets info=-1");
    TRTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, &info);
    ASSERT_EQ_INT(info, -1, TRTRS_LABEL " invalid uplo info");
}

static void TRTRS_TEST_INVALID_TRANS(void) {
    char uplo = 'U';
    char trans = 'X';
    char diag = 'N';
    int n = 1;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int info = 123;
    TRTRS_MATRIX_TYPE a[1] = {TRTRS_COMPLEX_ONE_PLUS_I};
    TRTRS_MATRIX_TYPE b[1] = {TRTRS_COMPLEX_ONE};

    TEST_CASE(TRTRS_LABEL ": invalid trans sets info=-2");
    TRTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, &info);
    ASSERT_EQ_INT(info, -2, TRTRS_LABEL " invalid trans info");
}

static void TRTRS_TEST_INVALID_DIAG(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'X';
    int n = 1;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int info = 123;
    TRTRS_MATRIX_TYPE a[1] = {TRTRS_COMPLEX_ONE_PLUS_I};
    TRTRS_MATRIX_TYPE b[1] = {TRTRS_COMPLEX_ONE};

    TEST_CASE(TRTRS_LABEL ": invalid diag sets info=-3");
    TRTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, &info);
    ASSERT_EQ_INT(info, -3, TRTRS_LABEL " invalid diag info");
}

static void TRTRS_TEST_INVALID_N(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = -1;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int info = 123;
    TRTRS_MATRIX_TYPE a[1] = {TRTRS_COMPLEX_ONE_PLUS_I};
    TRTRS_MATRIX_TYPE b[1] = {TRTRS_COMPLEX_ONE};

    TEST_CASE(TRTRS_LABEL ": invalid n sets info=-4");
    TRTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, &info);
    ASSERT_EQ_INT(info, -4, TRTRS_LABEL " invalid n info");
}

static void TRTRS_TEST_INVALID_NRHS(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int nrhs = -1;
    int lda = 1;
    int ldb = 1;
    int info = 123;
    TRTRS_MATRIX_TYPE a[1] = {TRTRS_COMPLEX_ONE_PLUS_I};
    TRTRS_MATRIX_TYPE b[1] = {TRTRS_COMPLEX_ONE};

    TEST_CASE(TRTRS_LABEL ": invalid nrhs sets info=-5");
    TRTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, &info);
    ASSERT_EQ_INT(info, -5, TRTRS_LABEL " invalid nrhs info");
}

static void TRTRS_TEST_INVALID_LDA(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 2;
    int nrhs = 1;
    int lda = 1;
    int ldb = 2;
    int info = 123;
    TRTRS_MATRIX_TYPE a[2] = {TRTRS_COMPLEX_ONE, TRTRS_COMPLEX_TWO};
    TRTRS_MATRIX_TYPE b[2] = {TRTRS_COMPLEX_ONE, TRTRS_COMPLEX_ONE};

    TEST_CASE(TRTRS_LABEL ": invalid lda sets info=-7");
    TRTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, &info);
    ASSERT_EQ_INT(info, -7, TRTRS_LABEL " invalid lda info");
}

static void TRTRS_TEST_INVALID_LDB(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 2;
    int nrhs = 1;
    int lda = 2;
    int ldb = 1;
    int info = 123;
    TRTRS_MATRIX_TYPE a[4] = {
        TRTRS_COMPLEX_ONE_PLUS_I, TRTRS_COMPLEX_ZERO,
        TRTRS_COMPLEX_TWO, TRTRS_COMPLEX_TWO_MINUS_I,
    };
    TRTRS_MATRIX_TYPE b[2] = {TRTRS_COMPLEX_ONE, TRTRS_COMPLEX_ONE};

    TEST_CASE(TRTRS_LABEL ": invalid ldb sets info=-9");
    TRTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, &info);
    ASSERT_EQ_INT(info, -9, TRTRS_LABEL " invalid ldb info");
}

static void TRTRS_TEST_ZERO_SIZE(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 0;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int info = -77;
    TRTRS_MATRIX_TYPE a[1] = {TRTRS_COMPLEX_ONE_PLUS_I};
    TRTRS_MATRIX_TYPE b[1] = {TRTRS_COMPLEX_ONE};

    TEST_CASE(TRTRS_LABEL ": n=0 quick return leaves info=0");
    TRTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, &info);
    ASSERT_EQ_INT(info, 0, TRTRS_LABEL " n=0 info");
}

static void TRTRS_TEST_SINGULAR_DIAGONAL(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int info = -77;
    TRTRS_MATRIX_TYPE a[1] = {TRTRS_COMPLEX_ZERO};
    TRTRS_MATRIX_TYPE b[1] = {TRTRS_COMPLEX_ONE};

    TEST_CASE(TRTRS_LABEL ": singular diagonal reports info=1");
    TRTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, &info);
    ASSERT_EQ_INT(info, 1, TRTRS_LABEL " singular info");
}

static void TRTRS_TEST_EXACT_ONE_BY_ONE(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int info = -77;
    TRTRS_MATRIX_TYPE a[1] = {TRTRS_COMPLEX_ONE_PLUS_I};
    TRTRS_MATRIX_TYPE b[1] = {TRTRS_COMPLEX_TWO};

    TEST_CASE(TRTRS_LABEL ": exact complex 1x1 solve");
    TRTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, &info);
    ASSERT_EQ_INT(info, 0, TRTRS_LABEL " 1x1 info");
    TRTRS_ASSERT_COMPLEX_EQ(b[0], TRTRS_COMPLEX_ONE_MINUS_I, TRTRS_LABEL " 1x1 solution");
}

static void TRTRS_TEST_EXACT_UPPER_TWO_BY_TWO(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 2;
    int nrhs = 1;
    int lda = 2;
    int ldb = 2;
    int info = -77;
    TRTRS_MATRIX_TYPE a[4] = {
        TRTRS_COMPLEX_ONE_PLUS_I, TRTRS_COMPLEX_ZERO,
        TRTRS_COMPLEX_TWO, TRTRS_COMPLEX_TWO_MINUS_I,
    };
    TRTRS_MATRIX_TYPE b[2] = {
        TRTRS_COMPLEX_SIX_PLUS_TWO_I,
        TRTRS_COMPLEX_FIVE,
    };

    TEST_CASE(TRTRS_LABEL ": exact upper complex 2x2 solve");
    TRTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, &info);
    ASSERT_EQ_INT(info, 0, TRTRS_LABEL " upper 2x2 info");
    TRTRS_ASSERT_COMPLEX_EQ(b[0], TRTRS_COMPLEX_ONE_MINUS_I, TRTRS_LABEL " upper 2x2 x0");
    TRTRS_ASSERT_COMPLEX_EQ(b[1], TRTRS_COMPLEX_TWO_PLUS_I, TRTRS_LABEL " upper 2x2 x1");
}

static void TRTRS_TEST_EXACT_UPPER_UNIT_NO_TRANSPOSE(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'U';
    int n = 2;
    int nrhs = 1;
    int lda = 2;
    int ldb = 2;
    int info = -77;
    TRTRS_MATRIX_TYPE a[4] = {
        TRTRS_COMPLEX_ONE, TRTRS_COMPLEX_ZERO,
        TRTRS_COMPLEX_ONE_PLUS_I, TRTRS_COMPLEX_ONE,
    };
    TRTRS_MATRIX_TYPE b[2] = {
        TRTRS_COMPLEX_FOUR,
        TRTRS_COMPLEX_ONE_MINUS_I,
    };

    TEST_CASE(TRTRS_LABEL ": exact upper unit complex no-transpose solve");
    TRTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, &info);
    ASSERT_EQ_INT(info, 0, TRTRS_LABEL " upper unit no-transpose info");
    TRTRS_ASSERT_COMPLEX_EQ(b[0], TRTRS_COMPLEX_TWO, TRTRS_LABEL " upper unit no-transpose x0");
    TRTRS_ASSERT_COMPLEX_EQ(b[1], TRTRS_COMPLEX_ONE_MINUS_I, TRTRS_LABEL " upper unit no-transpose x1");
}

static void TRTRS_TEST_EXACT_LOWER_NONUNIT_TRANSPOSE(void) {
    char uplo = 'L';
    char trans = 'T';
    char diag = 'N';
    int n = 2;
    int nrhs = 1;
    int lda = 2;
    int ldb = 2;
    int info = -77;
    TRTRS_MATRIX_TYPE a[4] = {
        TRTRS_COMPLEX_ONE_PLUS_I, TRTRS_COMPLEX_ONE,
        TRTRS_COMPLEX_ZERO, TRTRS_COMPLEX_TWO,
    };
    TRTRS_MATRIX_TYPE b[2] = {
        TRTRS_COMPLEX_FOUR,
        TRTRS_COMPLEX_FOUR,
    };

    TEST_CASE(TRTRS_LABEL ": exact lower non-unit complex transpose solve");
    TRTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, &info);
    ASSERT_EQ_INT(info, 0, TRTRS_LABEL " lower non-unit transpose info");
    TRTRS_ASSERT_COMPLEX_EQ(b[0], TRTRS_COMPLEX_ONE_MINUS_I, TRTRS_LABEL " lower non-unit transpose x0");
    TRTRS_ASSERT_COMPLEX_EQ(b[1], TRTRS_COMPLEX_TWO, TRTRS_LABEL " lower non-unit transpose x1");
}

static void TRTRS_TEST_EXACT_LOWER_NONUNIT_CONJ_TRANSPOSE(void) {
    char uplo = 'L';
    char trans = 'C';
    char diag = 'N';
    int n = 2;
    int nrhs = 1;
    int lda = 2;
    int ldb = 2;
    int info = -77;
    TRTRS_MATRIX_TYPE a[4] = {
        TRTRS_COMPLEX_ONE_PLUS_I, TRTRS_COMPLEX_ONE,
        TRTRS_COMPLEX_ZERO, TRTRS_COMPLEX_TWO,
    };
    TRTRS_MATRIX_TYPE b[2] = {
        TRTRS_COMPLEX_FOUR,
        TRTRS_COMPLEX_FOUR,
    };

    TEST_CASE(TRTRS_LABEL ": exact lower non-unit complex conjugate-transpose solve");
    TRTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, &info);
    ASSERT_EQ_INT(info, 0, TRTRS_LABEL " lower non-unit conjugate-transpose info");
    TRTRS_ASSERT_COMPLEX_EQ(b[0], TRTRS_COMPLEX_ONE_PLUS_I, TRTRS_LABEL " lower non-unit conjugate-transpose x0");
    TRTRS_ASSERT_COMPLEX_EQ(b[1], TRTRS_COMPLEX_TWO, TRTRS_LABEL " lower non-unit conjugate-transpose x1");
}

static void TRTRS_TEST_EXACT_LOWER_UNIT_TRANSPOSE(void) {
    char uplo = 'L';
    char trans = 'T';
    char diag = 'U';
    int n = 2;
    int nrhs = 1;
    int lda = 2;
    int ldb = 2;
    int info = -77;
    TRTRS_MATRIX_TYPE a[4] = {
        TRTRS_COMPLEX_ONE, TRTRS_COMPLEX_ONE_PLUS_I,
        TRTRS_COMPLEX_ZERO, TRTRS_COMPLEX_ONE,
    };
    TRTRS_MATRIX_TYPE b[2] = {
        TRTRS_COMPLEX_FOUR,
        TRTRS_COMPLEX_ONE_MINUS_I,
    };

    TEST_CASE(TRTRS_LABEL ": exact lower unit transpose solve");
    TRTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, &info);
    ASSERT_EQ_INT(info, 0, TRTRS_LABEL " lower unit transpose info");
    TRTRS_ASSERT_COMPLEX_EQ(b[0], TRTRS_COMPLEX_TWO, TRTRS_LABEL " lower unit transpose x0");
    TRTRS_ASSERT_COMPLEX_EQ(b[1], TRTRS_COMPLEX_ONE_MINUS_I, TRTRS_LABEL " lower unit transpose x1");
}

static void TRTRS_TEST_EXACT_LOWER_UNIT_CONJ_TRANSPOSE(void) {
    char uplo = 'L';
    char trans = 'C';
    char diag = 'U';
    int n = 2;
    int nrhs = 1;
    int lda = 2;
    int ldb = 2;
    int info = -77;
    TRTRS_MATRIX_TYPE a[4] = {
        TRTRS_COMPLEX_ONE, TRTRS_COMPLEX_ONE_PLUS_I,
        TRTRS_COMPLEX_ZERO, TRTRS_COMPLEX_ONE,
    };
    TRTRS_MATRIX_TYPE b[2] = {
        TRTRS_COMPLEX_FOUR,
        TRTRS_COMPLEX_ONE_PLUS_I,
    };

    TEST_CASE(TRTRS_LABEL ": exact lower unit conjugate-transpose solve");
    TRTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, &info);
    ASSERT_EQ_INT(info, 0, TRTRS_LABEL " lower unit conjugate-transpose info");
    TRTRS_ASSERT_COMPLEX_EQ(b[0], TRTRS_COMPLEX_TWO, TRTRS_LABEL " lower unit conjugate-transpose x0");
    TRTRS_ASSERT_COMPLEX_EQ(b[1], TRTRS_COMPLEX_ONE_PLUS_I, TRTRS_LABEL " lower unit conjugate-transpose x1");
}

static void TRTRS_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(TRTRS_LABEL " basic");
    TRTRS_TEST_INVALID_UPLO();
    TRTRS_TEST_INVALID_TRANS();
    TRTRS_TEST_INVALID_DIAG();
    TRTRS_TEST_INVALID_N();
    TRTRS_TEST_INVALID_NRHS();
    TRTRS_TEST_INVALID_LDA();
    TRTRS_TEST_INVALID_LDB();
    TRTRS_TEST_ZERO_SIZE();
    TRTRS_TEST_SINGULAR_DIAGONAL();
    TRTRS_TEST_EXACT_ONE_BY_ONE();
    TRTRS_TEST_EXACT_UPPER_TWO_BY_TWO();
    TRTRS_TEST_EXACT_UPPER_UNIT_NO_TRANSPOSE();
    TRTRS_TEST_EXACT_LOWER_NONUNIT_TRANSPOSE();
    TRTRS_TEST_EXACT_LOWER_NONUNIT_CONJ_TRANSPOSE();
    TRTRS_TEST_EXACT_LOWER_UNIT_TRANSPOSE();
    TRTRS_TEST_EXACT_LOWER_UNIT_CONJ_TRANSPOSE();
}

#endif
