#if defined(PGERFS_LABEL) && defined(PGERFS_TYPE) && defined(PGERFS_REAL_TYPE) && defined(PGERFS_CALL) && defined(PGERFS_VALUE) && defined(PGERFS_ASSERT_REAL_EQ) && defined(PGERFS_ASSERT_VALUE_EQ)

static void PGERFS_TEST_INVALID_TRANS(void) {
    char trans = 'Q';
    int n = 1;
    int nrhs = 1;
    int ia = 1;
    int ja = 1;
    int iaf = 1;
    int jaf = 1;
    int ib = 1;
    int jb = 1;
    int ix = 1;
    int jx = 1;
    int desca[9] = {0};
    int descaf[9] = {0};
    int descb[9] = {0};
    int descx[9] = {0};
    int ipiv[1] = {1};
    int lwork = 1;
    int liwork = 1;
    int info = 123;
    PGERFS_TYPE a[1] = {PGERFS_VALUE(1.0, 0.0)};
    PGERFS_TYPE af[1] = {PGERFS_VALUE(1.0, 0.0)};
    PGERFS_TYPE b[1] = {PGERFS_VALUE(1.0, 0.0)};
    PGERFS_TYPE x[1] = {PGERFS_VALUE(1.0, 0.0)};
    PGERFS_REAL_TYPE ferr[1] = {(PGERFS_REAL_TYPE)0};
    PGERFS_REAL_TYPE berr[1] = {(PGERFS_REAL_TYPE)0};
    PGERFS_TYPE work[1] = {PGERFS_VALUE(0.0, 0.0)};
    PGERFS_REAL_TYPE rwork[1] = {(PGERFS_REAL_TYPE)0};
    int iwork[1] = {0};

    TEST_CASE(PGERFS_LABEL ": invalid trans is rejected");
    PGERFS_CALL(&trans, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, ipiv, b, &ib, &jb, descb, x, &ix,
                &jx, descx, ferr, berr, work, &lwork, rwork, iwork, &liwork, &info);
    ASSERT_EQ_INT(info, -1, PGERFS_LABEL " invalid trans info");
}

static void PGERFS_TEST_NEGATIVE_N(void) {
    char trans = 'N';
    int n = -1;
    int nrhs = 1;
    int ia = 1;
    int ja = 1;
    int iaf = 1;
    int jaf = 1;
    int ib = 1;
    int jb = 1;
    int ix = 1;
    int jx = 1;
    int desca[9] = {0};
    int descaf[9] = {0};
    int descb[9] = {0};
    int descx[9] = {0};
    int ipiv[1] = {1};
    int lwork = 1;
    int liwork = 1;
    int info = 123;
    PGERFS_TYPE a[1] = {PGERFS_VALUE(1.0, 0.0)};
    PGERFS_TYPE af[1] = {PGERFS_VALUE(1.0, 0.0)};
    PGERFS_TYPE b[1] = {PGERFS_VALUE(1.0, 0.0)};
    PGERFS_TYPE x[1] = {PGERFS_VALUE(1.0, 0.0)};
    PGERFS_REAL_TYPE ferr[1] = {(PGERFS_REAL_TYPE)0};
    PGERFS_REAL_TYPE berr[1] = {(PGERFS_REAL_TYPE)0};
    PGERFS_TYPE work[1] = {PGERFS_VALUE(0.0, 0.0)};
    PGERFS_REAL_TYPE rwork[1] = {(PGERFS_REAL_TYPE)0};
    int iwork[1] = {0};

    TEST_CASE(PGERFS_LABEL ": negative n is rejected");
    PGERFS_CALL(&trans, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, ipiv, b, &ib, &jb, descb, x, &ix,
                &jx, descx, ferr, berr, work, &lwork, rwork, iwork, &liwork, &info);
    ASSERT_EQ_INT(info, -2, PGERFS_LABEL " negative n info");
}

static void PGERFS_TEST_NEGATIVE_NRHS(void) {
    char trans = 'N';
    int n = 1;
    int nrhs = -1;
    int ia = 1;
    int ja = 1;
    int iaf = 1;
    int jaf = 1;
    int ib = 1;
    int jb = 1;
    int ix = 1;
    int jx = 1;
    int desca[9] = {0};
    int descaf[9] = {0};
    int descb[9] = {0};
    int descx[9] = {0};
    int ipiv[1] = {1};
    int lwork = 1;
    int liwork = 1;
    int info = 123;
    PGERFS_TYPE a[1] = {PGERFS_VALUE(1.0, 0.0)};
    PGERFS_TYPE af[1] = {PGERFS_VALUE(1.0, 0.0)};
    PGERFS_TYPE b[1] = {PGERFS_VALUE(1.0, 0.0)};
    PGERFS_TYPE x[1] = {PGERFS_VALUE(1.0, 0.0)};
    PGERFS_REAL_TYPE ferr[1] = {(PGERFS_REAL_TYPE)0};
    PGERFS_REAL_TYPE berr[1] = {(PGERFS_REAL_TYPE)0};
    PGERFS_TYPE work[1] = {PGERFS_VALUE(0.0, 0.0)};
    PGERFS_REAL_TYPE rwork[1] = {(PGERFS_REAL_TYPE)0};
    int iwork[1] = {0};

    TEST_CASE(PGERFS_LABEL ": negative nrhs is rejected");
    PGERFS_CALL(&trans, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, ipiv, b, &ib, &jb, descb, x, &ix,
                &jx, descx, ferr, berr, work, &lwork, rwork, iwork, &liwork, &info);
    ASSERT_EQ_INT(info, -3, PGERFS_LABEL " negative nrhs info");
}

static void PGERFS_TEST_ZERO_SIZE(void) {
    char trans = 'N';
    int n = 0;
    int nrhs = 1;
    int ia = 1;
    int ja = 1;
    int iaf = 1;
    int jaf = 1;
    int ib = 1;
    int jb = 1;
    int ix = 1;
    int jx = 1;
    int desca[9] = {0};
    int descaf[9] = {0};
    int descb[9] = {0};
    int descx[9] = {0};
    int ipiv[1] = {0};
    int lwork = 1;
    int liwork = 1;
    int info = 123;
    PGERFS_TYPE a[1] = {PGERFS_VALUE(0.0, 0.0)};
    PGERFS_TYPE af[1] = {PGERFS_VALUE(0.0, 0.0)};
    PGERFS_TYPE b[1] = {PGERFS_VALUE(0.0, 0.0)};
    PGERFS_TYPE x[1] = {PGERFS_VALUE(7.0, -2.0)};
    PGERFS_REAL_TYPE ferr[1] = {(PGERFS_REAL_TYPE)1.25};
    PGERFS_REAL_TYPE berr[1] = {(PGERFS_REAL_TYPE)2.5};
    PGERFS_TYPE work[1] = {PGERFS_VALUE(0.0, 0.0)};
    PGERFS_REAL_TYPE rwork[1] = {(PGERFS_REAL_TYPE)0};
    int iwork[1] = {0};

    TEST_CASE(PGERFS_LABEL ": zero-size quick return preserves outputs");
    PGERFS_CALL(&trans, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, ipiv, b, &ib, &jb, descb, x, &ix,
                &jx, descx, ferr, berr, work, &lwork, rwork, iwork, &liwork, &info);
    ASSERT_EQ_INT(info, 0, PGERFS_LABEL " zero-size info");
    PGERFS_ASSERT_REAL_EQ(ferr[0], (PGERFS_REAL_TYPE)1.25, (PGERFS_REAL_TYPE)0.0);
    PGERFS_ASSERT_REAL_EQ(berr[0], (PGERFS_REAL_TYPE)2.5, (PGERFS_REAL_TYPE)0.0);
    PGERFS_ASSERT_VALUE_EQ(x[0], PGERFS_VALUE(7.0, -2.0), 0.0);
}

static void PGERFS_TEST_EXACT_RESIDUAL(void) {
    char trans = 'N';
    int n = 2;
    int nrhs = 1;
    int ia = 1;
    int ja = 1;
    int iaf = 1;
    int jaf = 1;
    int ib = 1;
    int jb = 1;
    int ix = 1;
    int jx = 1;
    int desca[9] = {0};
    int descaf[9] = {0};
    int descb[9] = {0};
    int descx[9] = {0};
    int ipiv[2] = {1, 2};
    int lwork = 2;
    int liwork = 1;
    int info = 123;
    PGERFS_TYPE a[4] = {
        PGERFS_VALUE(2.0, 0.0), PGERFS_VALUE(0.0, 0.0),
        PGERFS_VALUE(0.0, 0.0), PGERFS_VALUE(4.0, 0.0)
    };
    PGERFS_TYPE af[4] = {
        PGERFS_VALUE(2.0, 0.0), PGERFS_VALUE(0.0, 0.0),
        PGERFS_VALUE(0.0, 0.0), PGERFS_VALUE(4.0, 0.0)
    };
    PGERFS_TYPE b[2] = {PGERFS_VALUE(2.0, 0.0), PGERFS_VALUE(4.0, 0.0)};
    PGERFS_TYPE x[2] = {PGERFS_VALUE(1.0, 0.0), PGERFS_VALUE(1.0, 0.0)};
    PGERFS_REAL_TYPE ferr[1] = {(PGERFS_REAL_TYPE)-1.0};
    PGERFS_REAL_TYPE berr[1] = {(PGERFS_REAL_TYPE)-1.0};
    PGERFS_TYPE work[2] = {PGERFS_VALUE(0.0, 0.0), PGERFS_VALUE(0.0, 0.0)};
    PGERFS_REAL_TYPE rwork[2] = {(PGERFS_REAL_TYPE)0, (PGERFS_REAL_TYPE)0};
    int iwork[1] = {0};

    TEST_CASE(PGERFS_LABEL ": exact residual gives zero estimates");
    PGERFS_CALL(&trans, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, ipiv, b, &ib, &jb, descb, x, &ix,
                &jx, descx, ferr, berr, work, &lwork, rwork, iwork, &liwork, &info);
    ASSERT_EQ_INT(info, 0, PGERFS_LABEL " exact solve info");
    PGERFS_ASSERT_REAL_EQ(berr[0], (PGERFS_REAL_TYPE)0.0, (PGERFS_REAL_TYPE)1.0e-5);
    PGERFS_ASSERT_REAL_EQ(ferr[0], (PGERFS_REAL_TYPE)0.0, (PGERFS_REAL_TYPE)1.0e-5);
}

static void PGERFS_TEST_CONJ_TRANSPOSE(void) {
    char trans = 'C';
    int n = 2;
    int nrhs = 1;
    int ia = 1;
    int ja = 1;
    int iaf = 1;
    int jaf = 1;
    int ib = 1;
    int jb = 1;
    int ix = 1;
    int jx = 1;
    int desca[9] = {0};
    int descaf[9] = {0};
    int descb[9] = {0};
    int descx[9] = {0};
    int ipiv[2] = {1, 2};
    int lwork = 2;
    int liwork = 1;
    int info = 123;
    PGERFS_TYPE a[4] = {
        PGERFS_VALUE(1.0, 1.0), PGERFS_VALUE(0.0, 0.0),
        PGERFS_VALUE(0.0, 0.0), PGERFS_VALUE(2.0, -1.0)
    };
    PGERFS_TYPE af[4] = {
        PGERFS_VALUE(1.0, 1.0), PGERFS_VALUE(0.0, 0.0),
        PGERFS_VALUE(0.0, 0.0), PGERFS_VALUE(2.0, -1.0)
    };
    PGERFS_TYPE b[2] = {PGERFS_VALUE(1.0, -1.0), PGERFS_VALUE(2.0, 1.0)};
    PGERFS_TYPE x[2] = {PGERFS_VALUE(1.0, 0.0), PGERFS_VALUE(1.0, 0.0)};
    PGERFS_REAL_TYPE ferr[1] = {(PGERFS_REAL_TYPE)-1.0};
    PGERFS_REAL_TYPE berr[1] = {(PGERFS_REAL_TYPE)-1.0};
    PGERFS_TYPE work[2] = {PGERFS_VALUE(0.0, 0.0), PGERFS_VALUE(0.0, 0.0)};
    PGERFS_REAL_TYPE rwork[2] = {(PGERFS_REAL_TYPE)0, (PGERFS_REAL_TYPE)0};
    int iwork[1] = {0};

    TEST_CASE(PGERFS_LABEL ": conjugate-transpose path gives zero estimates");
    PGERFS_CALL(&trans, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, ipiv, b, &ib, &jb, descb, x, &ix,
                &jx, descx, ferr, berr, work, &lwork, rwork, iwork, &liwork, &info);
    ASSERT_EQ_INT(info, 0, PGERFS_LABEL " conjugate-transpose info");
    PGERFS_ASSERT_REAL_EQ(berr[0], (PGERFS_REAL_TYPE)0.0, (PGERFS_REAL_TYPE)1.0e-5);
    PGERFS_ASSERT_REAL_EQ(ferr[0], (PGERFS_REAL_TYPE)0.0, (PGERFS_REAL_TYPE)1.0e-5);
}

static void PGERFS_TEST_INEXACT_SOLUTION(void) {
    char trans = 'N';
    int n = 2;
    int nrhs = 1;
    int ia = 1;
    int ja = 1;
    int iaf = 1;
    int jaf = 1;
    int ib = 1;
    int jb = 1;
    int ix = 1;
    int jx = 1;
    int desca[9] = {0};
    int descaf[9] = {0};
    int descb[9] = {0};
    int descx[9] = {0};
    int ipiv[2] = {1, 2};
    int lwork = 2;
    int liwork = 1;
    int info = 123;
    PGERFS_TYPE a[4] = {
        PGERFS_VALUE(2.0, 0.0), PGERFS_VALUE(0.0, 0.0),
        PGERFS_VALUE(0.0, 0.0), PGERFS_VALUE(4.0, 0.0)
    };
    PGERFS_TYPE af[4] = {
        PGERFS_VALUE(2.0, 0.0), PGERFS_VALUE(0.0, 0.0),
        PGERFS_VALUE(0.0, 0.0), PGERFS_VALUE(4.0, 0.0)
    };
    PGERFS_TYPE b[2] = {PGERFS_VALUE(2.0, 0.0), PGERFS_VALUE(4.0, 0.0)};
    PGERFS_TYPE x[2] = {PGERFS_VALUE(0.0, 0.0), PGERFS_VALUE(0.0, 0.0)};
    PGERFS_REAL_TYPE ferr[1] = {(PGERFS_REAL_TYPE)-1.0};
    PGERFS_REAL_TYPE berr[1] = {(PGERFS_REAL_TYPE)-1.0};
    PGERFS_TYPE work[2] = {PGERFS_VALUE(0.0, 0.0), PGERFS_VALUE(0.0, 0.0)};
    PGERFS_REAL_TYPE rwork[2] = {(PGERFS_REAL_TYPE)0, (PGERFS_REAL_TYPE)0};
    int iwork[1] = {0};

    TEST_CASE(PGERFS_LABEL ": inexact solution produces positive estimates");
    PGERFS_CALL(&trans, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, ipiv, b, &ib, &jb, descb, x, &ix,
                &jx, descx, ferr, berr, work, &lwork, rwork, iwork, &liwork, &info);
    ASSERT_EQ_INT(info, 0, PGERFS_LABEL " inexact solve info");
    PGERFS_ASSERT_REAL_EQ(berr[0], (PGERFS_REAL_TYPE)1.0, (PGERFS_REAL_TYPE)1.0e-5);
    PGERFS_ASSERT_REAL_EQ(ferr[0], (PGERFS_REAL_TYPE)1.0, (PGERFS_REAL_TYPE)1.0e-5);
}

static void PGERFS_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(PGERFS_LABEL " basic");
    PGERFS_TEST_INVALID_TRANS();
    PGERFS_TEST_NEGATIVE_N();
    PGERFS_TEST_NEGATIVE_NRHS();
    PGERFS_TEST_ZERO_SIZE();
    PGERFS_TEST_EXACT_RESIDUAL();
    PGERFS_TEST_CONJ_TRANSPOSE();
    PGERFS_TEST_INEXACT_SOLUTION();
}

#endif
