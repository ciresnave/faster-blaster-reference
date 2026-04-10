/**
 * @file lapack_drivers_reference.h
 * @brief LAPACK Driver Routines (Reference Implementation Headers)
 *
 * Driver routines are the primary LAPACK interface for solving
 * linear systems, least squares, and eigenvalue problems.
 * They combine lower-level computational routines into
 * complete solution algorithms.
 *
 * Driver categories:
 * - Linear System Solvers: General, Banded, Tridiagonal, SPD, Indefinite
 * - Least Squares Solvers: QR, SVD, Complete Orthogonal Factorization
 * - Eigenvalue Solvers: Symmetric/Hermitian, General Non-symmetric
 * - SVD: Full and Partial
 * - Generalized Eigenvalue: SPD, Non-symmetric
 * - Generalized SVD: GSVD factorization
 *
 * Phase: Skeleton headers (will be populated with implementations)
 * Current: 251 operation forward declarations across 12 solver families
 */

#ifndef LAPACK_DRIVERS_REFERENCE_H
#define LAPACK_DRIVERS_REFERENCE_H

#ifdef __cplusplus
extern "C" {
#endif

/**
 * Linear System Solver family (86 operations)
 * GESV family: General Linear System
 * GBSV family: General Banded Linear System
 * GTSV family: General Tridiagonal Linear System
 * POSV family: Positive Definite Linear System
 * PPSV family: Positive Definite Packed Linear System
 * PBSV family: Positive Definite Banded Linear System
 * PTSV family: Positive Definite Tridiagonal Linear System
 * SYSV family: Symmetric Indefinite Linear System
 * HESV family: Hermitian Indefinite Linear System (complex only)
 * SPSV family: Symmetric Packed Indefinite Linear System
 * HPSV family: Hermitian Packed Indefinite Linear System (complex only)
 */
/* TODO: Add 86 linear system solver declarations */

/**
 * Least Squares Solver family (16 operations)
 * GELS family: Overdetermined/Underdetermined Linear System
 * GELSY family: Complete Orthogonal Factorization
 * GELSS family: SVD-based Least Squares
 * GELSD family: Divide-and-Conquer SVD Least Squares
 */
/* TODO: Add 16 least squares solver declarations */

/**
 * Generalized Linear Least Squares (8 operations)
 * GGLSE family: Linear Equality-Constrained Least Squares
 * GGGLM family: Generalized Linear Model
 */
/* TODO: Add 8 generalized least squares declarations */

/**
 * Symmetric/Hermitian Eigenvalue Solver family (52 operations)
 * SYEV family: All eigenvalues and eigenvectors (dense)
 * SPEV family: Packed storage
 * SBEV family: Banded storage
 * STEV family: Tridiagonal storage
 * SYGV family: Generalized eigenvalue (dense)
 * SPGV family: Generalized eigenvalue (packed)
 * SBGV family: Generalized eigenvalue (banded)
 * CSYGV family: Generalized complex symmetric eigenvalue
 */
/* TODO: Add 52 symmetric/hermitian eigenvalue solver declarations */

/**
 * Non-Symmetric Eigenvalue Solver family (16 operations)
 * GEES family: Schur factorization
 * GEEV family: Eigenvalues and eigenvectors
 */
/* TODO: Add 16 non-symmetric eigenvalue solver declarations */

/**
 * Singular Value Decomposition (8 operations)
 * GESVD family: Standard SVD
 * GESDD family: Divide-and-Conquer SVD
 */
/* TODO: Add 8 SVD declarations */

/**
 * Generalized Eigenvalue Solver family (16 operations)
 * GGES family: Generalized Schur factorization
 * GGEV family: Generalized eigenvalues and eigenvectors
 */
/* TODO: Add 16 generalized eigenvalue solver declarations */

/**
 * Generalized SVD (4 operations)
 * GGSVD family: Generalized SVD factorization
 */
/* TODO: Add 4 generalized SVD declarations */

/**
 * SVD Support/Decomposition (8 operations)
 * BDSDC family: Bidiagonal SVD via divide-and-conquer
 * HETD2 family: Hermitian tridiagonal reduction
 */
void sbdsdc_(char *uplo, char *compq, int *n, float *d, float *e, float *u, int *ldu, float *vt, int *ldvt, float *q,
             int *iq, float *work, int *iwork, int *info);
void dbdsdc_(char *uplo, char *compq, int *n, double *d, double *e, double *u, int *ldu, double *vt, int *ldvt,
             double *q, int *iq, double *work, int *iwork, int *info);
/* TODO: Add remaining SVD support declarations */

#ifdef __cplusplus
}
#endif

#endif /* LAPACK_DRIVERS_REFERENCE_H */

