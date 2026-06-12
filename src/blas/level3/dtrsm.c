/*
 * dtrsm_ref.c - Triangular Solve with Multiple RHS (Double Precision) 
 * Solves A*X=B or X*A=B where A is triangular
 */

#include <blas_reference.h>

#define SAFE_MIN_DOUBLE 1e-308

static int trsm_side_valid(char side) {
    return side == 'L' || side == 'l' || side == 'R' || side == 'r';
}

static int trsm_uplo_valid(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int trsm_real_trans_valid(char trans) {
    return trans == 'N' || trans == 'n' || trans == 'T' || trans == 't' || trans == 'C' || trans == 'c';
}

static int trsm_diag_valid(char diag) {
    return diag == 'U' || diag == 'u' || diag == 'N' || diag == 'n';
}

BLAS_L3_KERNEL
void dtrsm_ref(char side, char uplo, char trans, char diag, int m, int n, double alpha,
               const double *A, int lda, double *B, int ldb)
{
    int i, j, k;
    double sum, aii;
    int nounit = (diag == 'N' || diag == 'n');
    int left = (side == 'L' || side == 'l');
    int upper = (uplo == 'U' || uplo == 'u');
    int notrans = (trans == 'N' || trans == 'n');

    if (!B || m <= 0 || n <= 0) {
        return;
    }

    if (!trsm_side_valid(side) || !trsm_uplo_valid(uplo) || !trsm_real_trans_valid(trans) || !trsm_diag_valid(diag) ||
        ldb < m) {
        return;
    }

    if (alpha == 0.0) {
        for (j = 0; j < n; ++j) {
            for (i = 0; i < m; ++i) {
                B[i + j * ldb] = 0.0;
            }
        }
        return;
    }

    if (!A || lda < (left ? m : n)) {
        return;
    }

    if (alpha != 1.0) {
        for (j = 0; j < n; ++j) {
            for (i = 0; i < m; ++i) {
                B[i + j * ldb] *= alpha;
            }
        }
    }
    
    if (left) {
        if (upper) {
            if (notrans) {
                for (j = 0; j < n; ++j) {
                    for (i = m - 1; i >= 0; --i) {
                        sum = B[i + j * ldb];
                        for (k = i + 1; k < m; ++k) {
                            sum -= A[i + k * lda] * B[k + j * ldb];
                        }
                        if (nounit) {
                            aii = A[i + i * lda];
                            if (fabs(aii) <= SAFE_MIN_DOUBLE) {
                                return;
                            }
                            B[i + j * ldb] = sum / aii;
                        } else {
                            B[i + j * ldb] = sum;
                        }
                    }
                }
            } else {
                for (j = 0; j < n; ++j) {
                    for (i = 0; i < m; ++i) {
                        sum = B[i + j * ldb];
                        for (k = 0; k < i; ++k) {
                            sum -= A[k + i * lda] * B[k + j * ldb];
                        }
                        if (nounit) {
                            aii = A[i + i * lda];
                            if (fabs(aii) <= SAFE_MIN_DOUBLE) {
                                return;
                            }
                            B[i + j * ldb] = sum / aii;
                        } else {
                            B[i + j * ldb] = sum;
                        }
                    }
                }
            }
        } else {
            if (notrans) {
                for (j = 0; j < n; ++j) {
                    for (i = 0; i < m; ++i) {
                        sum = B[i + j * ldb];
                        for (k = 0; k < i; ++k) {
                            sum -= A[i + k * lda] * B[k + j * ldb];
                        }
                        if (nounit) {
                            aii = A[i + i * lda];
                            if (fabs(aii) <= SAFE_MIN_DOUBLE) {
                                return;
                            }
                            B[i + j * ldb] = sum / aii;
                        } else {
                            B[i + j * ldb] = sum;
                        }
                    }
                }
            } else {
                for (j = 0; j < n; ++j) {
                    for (i = m - 1; i >= 0; --i) {
                        sum = B[i + j * ldb];
                        for (k = i + 1; k < m; ++k) {
                            sum -= A[k + i * lda] * B[k + j * ldb];
                        }
                        if (nounit) {
                            aii = A[i + i * lda];
                            if (fabs(aii) <= SAFE_MIN_DOUBLE) {
                                return;
                            }
                            B[i + j * ldb] = sum / aii;
                        } else {
                            B[i + j * ldb] = sum;
                        }
                    }
                }
            }
        }
    } else {
        if (upper) {
            if (notrans) {
                for (i = 0; i < m; ++i) {
                    for (j = 0; j < n; ++j) {
                        sum = B[i + j * ldb];
                        for (k = 0; k < j; ++k) {
                            sum -= B[i + k * ldb] * A[k + j * lda];
                        }
                        if (nounit) {
                            aii = A[j + j * lda];
                            if (fabs(aii) <= SAFE_MIN_DOUBLE) {
                                return;
                            }
                            B[i + j * ldb] = sum / aii;
                        } else {
                            B[i + j * ldb] = sum;
                        }
                    }
                }
            } else {
                for (i = 0; i < m; ++i) {
                    for (j = n - 1; j >= 0; --j) {
                        sum = B[i + j * ldb];
                        for (k = j + 1; k < n; ++k) {
                            sum -= B[i + k * ldb] * A[j + k * lda];
                        }
                        if (nounit) {
                            aii = A[j + j * lda];
                            if (fabs(aii) <= SAFE_MIN_DOUBLE) {
                                return;
                            }
                            B[i + j * ldb] = sum / aii;
                        } else {
                            B[i + j * ldb] = sum;
                        }
                    }
                }
            }
        } else {
            if (notrans) {
                for (i = 0; i < m; ++i) {
                    for (j = n - 1; j >= 0; --j) {
                        sum = B[i + j * ldb];
                        for (k = j + 1; k < n; ++k) {
                            sum -= B[i + k * ldb] * A[k + j * lda];
                        }
                        if (nounit) {
                            aii = A[j + j * lda];
                            if (fabs(aii) <= SAFE_MIN_DOUBLE) {
                                return;
                            }
                            B[i + j * ldb] = sum / aii;
                        } else {
                            B[i + j * ldb] = sum;
                        }
                    }
                }
            } else {
                for (i = 0; i < m; ++i) {
                    for (j = 0; j < n; ++j) {
                        sum = B[i + j * ldb];
                        for (k = 0; k < j; ++k) {
                            sum -= B[i + k * ldb] * A[j + k * lda];
                        }
                        if (nounit) {
                            aii = A[j + j * lda];
                            if (fabs(aii) <= SAFE_MIN_DOUBLE) {
                                return;
                            }
                            B[i + j * ldb] = sum / aii;
                        } else {
                            B[i + j * ldb] = sum;
                        }
                    }
                }
            }
        }
    }
}

