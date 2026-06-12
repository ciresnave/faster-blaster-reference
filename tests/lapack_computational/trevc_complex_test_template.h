#if defined(TREVC_LABEL) && defined(TREVC_MATRIX_TYPE) && defined(TREVC_REAL_TYPE) && defined(TREVC_CALL) && defined(TREVC_ZERO) && defined(TREVC_ONE) && defined(TREVC_TWO) && defined(TREVC_THREE) && defined(TREVC_NEG_ONE) && defined(TREVC_SENTINEL) && defined(TREVC_ASSERT_EQ)

static void TREVC_TEST_INVALID_SIDE(void) {
    char side = 'X';
    char howmny = 'A';
    int select[1] = {1};
    int n = 1;
    int ldt = 1;
    int ldvl = 1;
    int ldvr = 1;
    int mm = 1;
    int m = -1;
    int info = 123;
    TREVC_MATRIX_TYPE t[1] = {TREVC_ONE};
    TREVC_MATRIX_TYPE vl[1] = {TREVC_ZERO};
    TREVC_MATRIX_TYPE vr[1] = {TREVC_ZERO};
    TREVC_MATRIX_TYPE work[3] = {TREVC_ZERO, TREVC_ZERO, TREVC_ZERO};
    TREVC_REAL_TYPE rwork[2] = {0, 0};

    TEST_CASE(TREVC_LABEL ": invalid side sets info=-1");
    TREVC_CALL(&side, &howmny, select, &n, t, &ldt, vl, &ldvl, vr, &ldvr, &mm, &m, work, rwork, &info);
    ASSERT_EQ_INT(info, -1, TREVC_LABEL " invalid side info");
}

static void TREVC_TEST_INVALID_HOWMNY(void) {
    char side = 'B';
    char howmny = 'X';
    int select[1] = {1};
    int n = 1;
    int ldt = 1;
    int ldvl = 1;
    int ldvr = 1;
    int mm = 1;
    int m = -1;
    int info = 123;
    TREVC_MATRIX_TYPE t[1] = {TREVC_ONE};
    TREVC_MATRIX_TYPE vl[1] = {TREVC_ZERO};
    TREVC_MATRIX_TYPE vr[1] = {TREVC_ZERO};
    TREVC_MATRIX_TYPE work[3] = {TREVC_ZERO, TREVC_ZERO, TREVC_ZERO};
    TREVC_REAL_TYPE rwork[2] = {0, 0};

    TEST_CASE(TREVC_LABEL ": invalid howmny sets info=-2");
    TREVC_CALL(&side, &howmny, select, &n, t, &ldt, vl, &ldvl, vr, &ldvr, &mm, &m, work, rwork, &info);
    ASSERT_EQ_INT(info, -2, TREVC_LABEL " invalid howmny info");
}

static void TREVC_TEST_INVALID_N(void) {
    char side = 'B';
    char howmny = 'A';
    int select[1] = {1};
    int n = -1;
    int ldt = 1;
    int ldvl = 1;
    int ldvr = 1;
    int mm = 1;
    int m = -1;
    int info = 123;
    TREVC_MATRIX_TYPE t[1] = {TREVC_ONE};
    TREVC_MATRIX_TYPE vl[1] = {TREVC_ZERO};
    TREVC_MATRIX_TYPE vr[1] = {TREVC_ZERO};
    TREVC_MATRIX_TYPE work[3] = {TREVC_ZERO, TREVC_ZERO, TREVC_ZERO};
    TREVC_REAL_TYPE rwork[2] = {0, 0};

    TEST_CASE(TREVC_LABEL ": invalid n sets info=-4");
    TREVC_CALL(&side, &howmny, select, &n, t, &ldt, vl, &ldvl, vr, &ldvr, &mm, &m, work, rwork, &info);
    ASSERT_EQ_INT(info, -4, TREVC_LABEL " invalid n info");
}

static void TREVC_TEST_INVALID_LDT(void) {
    char side = 'B';
    char howmny = 'A';
    int select[2] = {1, 1};
    int n = 2;
    int ldt = 1;
    int ldvl = 2;
    int ldvr = 2;
    int mm = 2;
    int m = -1;
    int info = 123;
    TREVC_MATRIX_TYPE t[2] = {TREVC_ONE, TREVC_TWO};
    TREVC_MATRIX_TYPE vl[4] = {TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO};
    TREVC_MATRIX_TYPE vr[4] = {TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO};
    TREVC_MATRIX_TYPE work[6] = {TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO};
    TREVC_REAL_TYPE rwork[4] = {0, 0, 0, 0};

    TEST_CASE(TREVC_LABEL ": invalid ldt sets info=-6");
    TREVC_CALL(&side, &howmny, select, &n, t, &ldt, vl, &ldvl, vr, &ldvr, &mm, &m, work, rwork, &info);
    ASSERT_EQ_INT(info, -6, TREVC_LABEL " invalid ldt info");
}

static void TREVC_TEST_INVALID_LDVL(void) {
    char side = 'B';
    char howmny = 'A';
    int select[2] = {1, 1};
    int n = 2;
    int ldt = 2;
    int ldvl = 1;
    int ldvr = 2;
    int mm = 2;
    int m = -1;
    int info = 123;
    TREVC_MATRIX_TYPE t[4] = {
        TREVC_ONE, TREVC_ZERO,
        TREVC_ZERO, TREVC_TWO,
    };
    TREVC_MATRIX_TYPE vl[2] = {TREVC_ZERO, TREVC_ZERO};
    TREVC_MATRIX_TYPE vr[4] = {TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO};
    TREVC_MATRIX_TYPE work[6] = {TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO};
    TREVC_REAL_TYPE rwork[4] = {0, 0, 0, 0};

    TEST_CASE(TREVC_LABEL ": invalid ldvl sets info=-8");
    TREVC_CALL(&side, &howmny, select, &n, t, &ldt, vl, &ldvl, vr, &ldvr, &mm, &m, work, rwork, &info);
    ASSERT_EQ_INT(info, -8, TREVC_LABEL " invalid ldvl info");
}

static void TREVC_TEST_INVALID_LDVR(void) {
    char side = 'B';
    char howmny = 'A';
    int select[2] = {1, 1};
    int n = 2;
    int ldt = 2;
    int ldvl = 2;
    int ldvr = 1;
    int mm = 2;
    int m = -1;
    int info = 123;
    TREVC_MATRIX_TYPE t[4] = {
        TREVC_ONE, TREVC_ZERO,
        TREVC_ZERO, TREVC_TWO,
    };
    TREVC_MATRIX_TYPE vl[4] = {TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO};
    TREVC_MATRIX_TYPE vr[2] = {TREVC_ZERO, TREVC_ZERO};
    TREVC_MATRIX_TYPE work[6] = {TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO};
    TREVC_REAL_TYPE rwork[4] = {0, 0, 0, 0};

    TEST_CASE(TREVC_LABEL ": invalid ldvr sets info=-10");
    TREVC_CALL(&side, &howmny, select, &n, t, &ldt, vl, &ldvl, vr, &ldvr, &mm, &m, work, rwork, &info);
    ASSERT_EQ_INT(info, -10, TREVC_LABEL " invalid ldvr info");
}

static void TREVC_TEST_INVALID_MM(void) {
    char side = 'B';
    char howmny = 'A';
    int select[2] = {1, 1};
    int n = 2;
    int ldt = 2;
    int ldvl = 2;
    int ldvr = 2;
    int mm = 1;
    int m = -1;
    int info = 123;
    TREVC_MATRIX_TYPE t[4] = {
        TREVC_ONE, TREVC_ZERO,
        TREVC_ZERO, TREVC_TWO,
    };
    TREVC_MATRIX_TYPE vl[4] = {TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO};
    TREVC_MATRIX_TYPE vr[4] = {TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO};
    TREVC_MATRIX_TYPE work[6] = {TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO};
    TREVC_REAL_TYPE rwork[4] = {0, 0, 0, 0};

    TEST_CASE(TREVC_LABEL ": invalid mm sets info=-11");
    TREVC_CALL(&side, &howmny, select, &n, t, &ldt, vl, &ldvl, vr, &ldvr, &mm, &m, work, rwork, &info);
    ASSERT_EQ_INT(info, -11, TREVC_LABEL " invalid mm info");
}

static void TREVC_TEST_ZERO_SIZE(void) {
    char side = 'B';
    char howmny = 'A';
    int select[1] = {1};
    int n = 0;
    int ldt = 1;
    int ldvl = 1;
    int ldvr = 1;
    int mm = 0;
    int m = -1;
    int info = 123;
    TREVC_MATRIX_TYPE t[1] = {TREVC_ONE};
    TREVC_MATRIX_TYPE vl[1] = {TREVC_SENTINEL};
    TREVC_MATRIX_TYPE vr[1] = {TREVC_SENTINEL};
    TREVC_MATRIX_TYPE work[3] = {TREVC_ZERO, TREVC_ZERO, TREVC_ZERO};
    TREVC_REAL_TYPE rwork[2] = {0, 0};

    TEST_CASE(TREVC_LABEL ": n=0 quick return leaves m=0");
    TREVC_CALL(&side, &howmny, select, &n, t, &ldt, vl, &ldvl, vr, &ldvr, &mm, &m, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, TREVC_LABEL " n=0 info");
    ASSERT_EQ_INT(m, 0, TREVC_LABEL " n=0 m");
}

static void TREVC_TEST_EXACT_DIAGONAL_ALL(void) {
    char side = 'B';
    char howmny = 'A';
    int select[3] = {1, 1, 1};
    int n = 3;
    int ldt = 3;
    int ldvl = 3;
    int ldvr = 3;
    int mm = 3;
    int m = -1;
    int info = 123;
    TREVC_MATRIX_TYPE t[9] = {
        TREVC_ONE, TREVC_ZERO, TREVC_ZERO,
        TREVC_ZERO, TREVC_TWO, TREVC_ZERO,
        TREVC_ZERO, TREVC_ZERO, TREVC_THREE,
    };
    TREVC_MATRIX_TYPE vl[9] = {
        TREVC_SENTINEL, TREVC_SENTINEL, TREVC_SENTINEL,
        TREVC_SENTINEL, TREVC_SENTINEL, TREVC_SENTINEL,
        TREVC_SENTINEL, TREVC_SENTINEL, TREVC_SENTINEL,
    };
    TREVC_MATRIX_TYPE vr[9] = {
        TREVC_SENTINEL, TREVC_SENTINEL, TREVC_SENTINEL,
        TREVC_SENTINEL, TREVC_SENTINEL, TREVC_SENTINEL,
        TREVC_SENTINEL, TREVC_SENTINEL, TREVC_SENTINEL,
    };
    TREVC_MATRIX_TYPE work[9] = {
        TREVC_ZERO, TREVC_ZERO, TREVC_ZERO,
        TREVC_ZERO, TREVC_ZERO, TREVC_ZERO,
        TREVC_ZERO, TREVC_ZERO, TREVC_ZERO,
    };
    TREVC_REAL_TYPE rwork[6] = {0, 0, 0, 0, 0, 0};

    TEST_CASE(TREVC_LABEL ": diagonal Schur form yields identity eigenvectors");
    TREVC_CALL(&side, &howmny, select, &n, t, &ldt, vl, &ldvl, vr, &ldvr, &mm, &m, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, TREVC_LABEL " diagonal info");
    ASSERT_EQ_INT(m, 3, TREVC_LABEL " diagonal m");

    for (int j = 0; j < 3; ++j) {
        for (int i = 0; i < 3; ++i) {
            TREVC_MATRIX_TYPE expected = (i == j) ? TREVC_ONE : TREVC_ZERO;
            TREVC_ASSERT_EQ(vl[i + (j * ldvl)], expected, TREVC_LABEL " diagonal vl");
            TREVC_ASSERT_EQ(vr[i + (j * ldvr)], expected, TREVC_LABEL " diagonal vr");
        }
    }
}

static void TREVC_TEST_SELECTED_RIGHT_ONLY(void) {
    char side = 'R';
    char howmny = 'S';
    int select[3] = {1, 0, 1};
    int n = 3;
    int ldt = 3;
    int ldvl = 3;
    int ldvr = 3;
    int mm = 2;
    int m = -1;
    int info = 123;
    TREVC_MATRIX_TYPE t[9] = {
        TREVC_ONE, TREVC_ZERO, TREVC_ZERO,
        TREVC_ZERO, TREVC_TWO, TREVC_ZERO,
        TREVC_ZERO, TREVC_ZERO, TREVC_THREE,
    };
    TREVC_MATRIX_TYPE vl[6] = {
        TREVC_SENTINEL, TREVC_SENTINEL, TREVC_SENTINEL,
        TREVC_SENTINEL, TREVC_SENTINEL, TREVC_SENTINEL,
    };
    TREVC_MATRIX_TYPE vr[6] = {
        TREVC_SENTINEL, TREVC_SENTINEL, TREVC_SENTINEL,
        TREVC_SENTINEL, TREVC_SENTINEL, TREVC_SENTINEL,
    };
    TREVC_MATRIX_TYPE work[9] = {
        TREVC_ZERO, TREVC_ZERO, TREVC_ZERO,
        TREVC_ZERO, TREVC_ZERO, TREVC_ZERO,
        TREVC_ZERO, TREVC_ZERO, TREVC_ZERO,
    };
    TREVC_REAL_TYPE rwork[6] = {0, 0, 0, 0, 0, 0};

    TEST_CASE(TREVC_LABEL ": selected right eigenvectors respect howmny and side");
    TREVC_CALL(&side, &howmny, select, &n, t, &ldt, vl, &ldvl, vr, &ldvr, &mm, &m, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, TREVC_LABEL " selected info");
    ASSERT_EQ_INT(m, 2, TREVC_LABEL " selected m");

    TREVC_ASSERT_EQ(vr[0], TREVC_ONE, TREVC_LABEL " selected vr col0 row0");
    TREVC_ASSERT_EQ(vr[1], TREVC_ZERO, TREVC_LABEL " selected vr col0 row1");
    TREVC_ASSERT_EQ(vr[2], TREVC_ZERO, TREVC_LABEL " selected vr col0 row2");
    TREVC_ASSERT_EQ(vr[3], TREVC_ZERO, TREVC_LABEL " selected vr col1 row0");
    TREVC_ASSERT_EQ(vr[4], TREVC_ZERO, TREVC_LABEL " selected vr col1 row1");
    TREVC_ASSERT_EQ(vr[5], TREVC_ONE, TREVC_LABEL " selected vr col1 row2");

    for (int index = 0; index < 6; ++index) {
        TREVC_ASSERT_EQ(vl[index], TREVC_SENTINEL, TREVC_LABEL " selected vl untouched");
    }
}

static void TREVC_TEST_EXACT_UPPER_RIGHT_TWO_BY_TWO(void) {
    char side = 'R';
    char howmny = 'A';
    int select[2] = {1, 1};
    int n = 2;
    int ldt = 2;
    int ldvl = 2;
    int ldvr = 2;
    int mm = 2;
    int m = -1;
    int info = 123;
    TREVC_MATRIX_TYPE t[4] = {
        TREVC_ONE, TREVC_ZERO,
        TREVC_TWO, TREVC_THREE,
    };
    TREVC_MATRIX_TYPE vl[4] = {
        TREVC_SENTINEL, TREVC_SENTINEL,
        TREVC_SENTINEL, TREVC_SENTINEL,
    };
    TREVC_MATRIX_TYPE vr[4] = {
        TREVC_SENTINEL, TREVC_SENTINEL,
        TREVC_SENTINEL, TREVC_SENTINEL,
    };
    TREVC_MATRIX_TYPE work[6] = {TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO};
    TREVC_REAL_TYPE rwork[4] = {0, 0, 0, 0};

    TEST_CASE(TREVC_LABEL ": exact right eigenvectors for 2x2 upper triangular Schur form");
    TREVC_CALL(&side, &howmny, select, &n, t, &ldt, vl, &ldvl, vr, &ldvr, &mm, &m, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, TREVC_LABEL " right 2x2 info");
    ASSERT_EQ_INT(m, 2, TREVC_LABEL " right 2x2 m");
    TREVC_ASSERT_EQ(vr[0], TREVC_ONE, TREVC_LABEL " right 2x2 col0 row0");
    TREVC_ASSERT_EQ(vr[1], TREVC_ZERO, TREVC_LABEL " right 2x2 col0 row1");
    TREVC_ASSERT_EQ(vr[2], TREVC_ONE, TREVC_LABEL " right 2x2 col1 row0");
    TREVC_ASSERT_EQ(vr[3], TREVC_ONE, TREVC_LABEL " right 2x2 col1 row1");

    for (int index = 0; index < 4; ++index) {
        TREVC_ASSERT_EQ(vl[index], TREVC_SENTINEL, TREVC_LABEL " right 2x2 vl untouched");
    }
}

static void TREVC_TEST_EXACT_UPPER_LEFT_TWO_BY_TWO(void) {
    char side = 'L';
    char howmny = 'A';
    int select[2] = {1, 1};
    int n = 2;
    int ldt = 2;
    int ldvl = 2;
    int ldvr = 2;
    int mm = 2;
    int m = -1;
    int info = 123;
    TREVC_MATRIX_TYPE t[4] = {
        TREVC_ONE, TREVC_ZERO,
        TREVC_TWO, TREVC_THREE,
    };
    TREVC_MATRIX_TYPE vl[4] = {
        TREVC_SENTINEL, TREVC_SENTINEL,
        TREVC_SENTINEL, TREVC_SENTINEL,
    };
    TREVC_MATRIX_TYPE vr[4] = {
        TREVC_SENTINEL, TREVC_SENTINEL,
        TREVC_SENTINEL, TREVC_SENTINEL,
    };
    TREVC_MATRIX_TYPE work[6] = {TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO, TREVC_ZERO};
    TREVC_REAL_TYPE rwork[4] = {0, 0, 0, 0};

    TEST_CASE(TREVC_LABEL ": exact left eigenvectors for 2x2 upper triangular Schur form");
    TREVC_CALL(&side, &howmny, select, &n, t, &ldt, vl, &ldvl, vr, &ldvr, &mm, &m, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, TREVC_LABEL " left 2x2 info");
    ASSERT_EQ_INT(m, 2, TREVC_LABEL " left 2x2 m");
    TREVC_ASSERT_EQ(vl[0], TREVC_ONE, TREVC_LABEL " left 2x2 col0 row0");
    TREVC_ASSERT_EQ(vl[1], TREVC_NEG_ONE, TREVC_LABEL " left 2x2 col0 row1");
    TREVC_ASSERT_EQ(vl[2], TREVC_ZERO, TREVC_LABEL " left 2x2 col1 row0");
    TREVC_ASSERT_EQ(vl[3], TREVC_ONE, TREVC_LABEL " left 2x2 col1 row1");

    for (int index = 0; index < 4; ++index) {
        TREVC_ASSERT_EQ(vr[index], TREVC_SENTINEL, TREVC_LABEL " left 2x2 vr untouched");
    }
}

static void TREVC_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(TREVC_LABEL " basic");
    TREVC_TEST_INVALID_SIDE();
    TREVC_TEST_INVALID_HOWMNY();
    TREVC_TEST_INVALID_N();
    TREVC_TEST_INVALID_LDT();
    TREVC_TEST_INVALID_LDVL();
    TREVC_TEST_INVALID_LDVR();
    TREVC_TEST_INVALID_MM();
    TREVC_TEST_ZERO_SIZE();
    TREVC_TEST_EXACT_DIAGONAL_ALL();
    TREVC_TEST_SELECTED_RIGHT_ONLY();
    TREVC_TEST_EXACT_UPPER_RIGHT_TWO_BY_TWO();
    TREVC_TEST_EXACT_UPPER_LEFT_TWO_BY_TWO();
}

#endif
