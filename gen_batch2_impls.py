#!/usr/bin/env python3
"""Generate balance, condition, equilibration, factorization stubs with proper signatures."""

import os, math

BASE = r"src/lapack/computational"

# ─────────────────────────────────────────────────
# GEBAL  (matrix balance)
# ─────────────────────────────────────────────────
GEBAL_REAL = """\
/**
 * @file {file}
 * @brief Reference implementation of {FUNC} ({desc} matrix balance)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void {func}_(char *job, int *n, {T} *a, int *lda,
    int *ilo, int *ihi, {T} *scale, int *info) {{
    int nn = *n;
    *info = 0;
    *ilo = 1;
    *ihi = nn;
    if (nn <= 0) return;
    for (int i = 0; i < nn; i++) scale[i] = ({T})1;
    if (*job == 'N' || *job == 'n') return;

    /* Simplified reference: just compute row/col norms and scale by their geometric mean */
    if (*job == 'S' || *job == 's' || *job == 'B' || *job == 'b') {{
        for (int j = 0; j < nn; j++) {{
            {T} rowsum = 0, colsum = 0;
            for (int i = 0; i < nn; i++) if (i != j) rowsum += ({T})fabs((double)a[i + j * *lda]);
            for (int k = 0; k < nn; k++) if (k != j) colsum += ({T})fabs((double)a[j + k * *lda]);
            if (rowsum > 0 && colsum > 0) {{
                scale[j] = ({T})sqrt((double)colsum / (double)rowsum);
                /* Apply scaling: row j scales by 1/scale, col j by scale */
                for (int k = 0; k < nn; k++) a[j + k * *lda] *= scale[j];
                for (int i = 0; i < nn; i++) a[i + j * *lda] /= scale[j];
            }}
        }}
    }}
}}
"""

GEBAL_COMPLEX = """\
/**
 * @file {file}
 * @brief Reference implementation of {FUNC} ({desc} matrix balance)
 */
#include <blas_reference.h>
#include <complex.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void {func}_(char *job, int *n, {T} *a, int *lda,
    int *ilo, int *ihi, {Tr} *scale, int *info) {{
    int nn = *n;
    *info = 0;
    *ilo = 1;
    *ihi = nn;
    if (nn <= 0) return;
    for (int i = 0; i < nn; i++) scale[i] = ({Tr})1;
    if (*job == 'N' || *job == 'n') return;
    if (*job == 'S' || *job == 's' || *job == 'B' || *job == 'b') {{
        for (int j = 0; j < nn; j++) {{
            {Tr} rowsum = 0, colsum = 0;
            for (int i = 0; i < nn; i++) if (i != j) rowsum += ({Tr}){cabs}(a[i + j * *lda]);
            for (int k = 0; k < nn; k++) if (k != j) colsum += ({Tr}){cabs}(a[j + k * *lda]);
            if (rowsum > 0 && colsum > 0) {{
                scale[j] = ({Tr})sqrt((double)colsum / (double)rowsum);
                for (int k = 0; k < nn; k++) a[j + k * *lda] *= ({T})scale[j];
                for (int i = 0; i < nn; i++) a[i + j * *lda] /= ({T})scale[j];
            }}
        }}
    }}
}}
"""

# ─────────────────────────────────────────────────
# GEBAK  (backward transform from balance)
# ─────────────────────────────────────────────────
GEBAK_REAL = """\
/**
 * @file {file}
 * @brief Reference implementation of {FUNC} ({desc} backward balance transform)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void {func}_(char *job, char *side, int *n, int *ilo, int *ihi,
    {T} *scale, int *m, {T} *v, int *ldv, int *info) {{
    *info = 0;
    int nn = *n, mm = *m;
    if (nn <= 0 || mm <= 0) return;
    if (*job == 'N' || *job == 'n') return;
    int ilo_0 = *ilo - 1, ihi_0 = *ihi - 1;
    /* Apply inverse scaling to eigenvectors */
    if (*side == 'R' || *side == 'r') {{
        for (int i = ilo_0; i <= ihi_0; i++) {{
            {T} s = scale[i];
            for (int j = 0; j < mm; j++) v[i + j * *ldv] *= s;
        }}
    }} else {{
        for (int i = ilo_0; i <= ihi_0; i++) {{
            {T} s = scale[i];
            for (int j = 0; j < mm; j++) v[i + j * *ldv] /= s;
        }}
    }}
}}
"""

GEBAK_COMPLEX = """\
/**
 * @file {file}
 * @brief Reference implementation of {FUNC} ({desc} backward balance transform)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void {func}_(char *job, char *side, int *n, int *ilo, int *ihi,
    {Tr} *scale, int *m, {T} *v, int *ldv, int *info) {{
    *info = 0;
    int nn = *n, mm = *m;
    (void)nn;
    if (*m <= 0 || *n <= 0) return;
    if (*job == 'N' || *job == 'n') return;
    int ilo_0 = *ilo - 1, ihi_0 = *ihi - 1;
    if (*side == 'R' || *side == 'r') {{
        for (int i = ilo_0; i <= ihi_0; i++) {{
            {Tr} s = scale[i];
            for (int j = 0; j < mm; j++) v[i + j * *ldv] *= ({T})s;
        }}
    }} else {{
        for (int i = ilo_0; i <= ihi_0; i++) {{
            {Tr} s = scale[i];
            for (int j = 0; j < mm; j++) v[i + j * *ldv] /= ({T})s;
        }}
    }}
}}
"""

# ─────────────────────────────────────────────────
# GBEQU  (general band equilibration)
# ─────────────────────────────────────────────────
GBEQU_REAL = """\
/**
 * @file {file}
 * @brief Reference implementation of {FUNC} ({desc} general band equilibration)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void {func}_(int *m, int *n, int *kl, int *ku,
    {T} *ab, int *ldab, {T} *r, {T} *c, {T} *rowcnd, {T} *colcnd, {T} *amax, int *info) {{
    int mm = *m, nn = *n, kl_v = *kl, ku_v = *ku, ldab_v = *ldab;
    *info = 0;
    if (mm <= 0 || nn <= 0) {{ *info = -1; return; }}

    *amax = 0;
    /* Compute row norms */
    for (int i = 0; i < mm; i++) r[i] = 0;
    for (int j = 0; j < nn; j++) {{
        int i1 = (j - ku_v > 0) ? j - ku_v : 0;
        int i2 = (j + kl_v < mm - 1) ? j + kl_v : mm - 1;
        for (int i = i1; i <= i2; i++) {{
            /* band storage: ab[ku+i-j + j*ldab] */
            {T} val = ({T})fabs((double)ab[(ku_v + i - j) + j * ldab_v]);
            if (val > r[i]) r[i] = val;
            if (val > *amax) *amax = val;
        }}
    }}
    for (int i = 0; i < mm; i++) {{
        if (r[i] == 0) {{ *info = i + 1; return; }}
        r[i] = ({T})1 / r[i];
    }}
    /* Compute col norms after row scaling */
    for (int j = 0; j < nn; j++) c[j] = 0;
    for (int j = 0; j < nn; j++) {{
        int i1 = (j - ku_v > 0) ? j - ku_v : 0;
        int i2 = (j + kl_v < mm - 1) ? j + kl_v : mm - 1;
        for (int i = i1; i <= i2; i++) {{
            {T} val = r[i] * ({T})fabs((double)ab[(ku_v + i - j) + j * ldab_v]);
            if (val > c[j]) c[j] = val;
        }}
        if (c[j] == 0) {{ *info = mm + j + 1; return; }}
        c[j] = ({T})1 / c[j];
    }}
    /* Compute rowcnd and colcnd */
    {T} rmin = r[0], rmax = r[0];
    for (int i = 1; i < mm; i++) {{
        if (r[i] < rmin) rmin = r[i];
        if (r[i] > rmax) rmax = r[i];
    }}
    *rowcnd = rmin / rmax;
    {T} cmin = c[0], cmax = c[0];
    for (int j = 1; j < nn; j++) {{
        if (c[j] < cmin) cmin = c[j];
        if (c[j] > cmax) cmax = c[j];
    }}
    *colcnd = cmin / cmax;
}}
"""

GBEQU_COMPLEX = """\
/**
 * @file {file}
 * @brief Reference implementation of {FUNC} ({desc} general band equilibration)
 */
#include <blas_reference.h>
#include <complex.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void {func}_(int *m, int *n, int *kl, int *ku,
    {T} *ab, int *ldab, {Tr} *r, {Tr} *c, {Tr} *rowcnd, {Tr} *colcnd, {Tr} *amax, int *info) {{
    int mm = *m, nn = *n, kl_v = *kl, ku_v = *ku, ldab_v = *ldab;
    *info = 0;
    if (mm <= 0 || nn <= 0) {{ *info = -1; return; }}
    *amax = 0;
    for (int i = 0; i < mm; i++) r[i] = 0;
    for (int j = 0; j < nn; j++) {{
        int i1 = (j - ku_v > 0) ? j - ku_v : 0;
        int i2 = (j + kl_v < mm - 1) ? j + kl_v : mm - 1;
        for (int i = i1; i <= i2; i++) {{
            {Tr} val = ({Tr}){cabs}(ab[(ku_v + i - j) + j * ldab_v]);
            if (val > r[i]) r[i] = val;
            if (val > *amax) *amax = val;
        }}
    }}
    for (int i = 0; i < mm; i++) {{
        if (r[i] == 0) {{ *info = i + 1; return; }}
        r[i] = ({Tr})1 / r[i];
    }}
    for (int j = 0; j < nn; j++) c[j] = 0;
    for (int j = 0; j < nn; j++) {{
        int i1 = (j - ku_v > 0) ? j - ku_v : 0;
        int i2 = (j + kl_v < mm - 1) ? j + kl_v : mm - 1;
        for (int i = i1; i <= i2; i++) {{
            {Tr} val = r[i] * ({Tr}){cabs}(ab[(ku_v + i - j) + j * ldab_v]);
            if (val > c[j]) c[j] = val;
        }}
        if (c[j] == 0) {{ *info = mm + j + 1; return; }}
        c[j] = ({Tr})1 / c[j];
    }}
    {Tr} rmin = r[0], rmax = r[0];
    for (int i = 1; i < mm; i++) {{
        if (r[i] < rmin) rmin = r[i];
        if (r[i] > rmax) rmax = r[i];
    }}
    *rowcnd = rmin / rmax;
    {Tr} cmin = c[0], cmax = c[0];
    for (int j = 1; j < nn; j++) {{
        if (c[j] < cmin) cmin = c[j];
        if (c[j] > cmax) cmax = c[j];
    }}
    *colcnd = cmin / cmax;
}}
"""

# ─────────────────────────────────────────────────
# GEEQU  (general matrix equilibration)
# ─────────────────────────────────────────────────
GEEQU_REAL = """\
/**
 * @file {file}
 * @brief Reference implementation of {FUNC} ({desc} general matrix equilibration)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void {func}_(int *m, int *n, {T} *a, int *lda,
    {T} *r, {T} *c, {T} *rowcnd, {T} *colcnd, {T} *amax, int *info) {{
    int mm = *m, nn = *n, lda_v = *lda;
    *info = 0;
    if (mm <= 0) {{ *info = -1; return; }}
    if (nn <= 0) {{ *info = -2; return; }}
    *amax = 0;
    for (int i = 0; i < mm; i++) r[i] = 0;
    for (int j = 0; j < nn; j++) {{
        for (int i = 0; i < mm; i++) {{
            {T} val = ({T})fabs((double)a[i + j * lda_v]);
            if (val > r[i]) r[i] = val;
            if (val > *amax) *amax = val;
        }}
    }}
    for (int i = 0; i < mm; i++) {{
        if (r[i] == 0) {{ *info = i + 1; return; }}
        r[i] = ({T})1 / r[i];
    }}
    for (int j = 0; j < nn; j++) c[j] = 0;
    for (int j = 0; j < nn; j++) {{
        for (int i = 0; i < mm; i++) {{
            {T} val = r[i] * ({T})fabs((double)a[i + j * lda_v]);
            if (val > c[j]) c[j] = val;
        }}
        if (c[j] == 0) {{ *info = mm + j + 1; return; }}
        c[j] = ({T})1 / c[j];
    }}
    {T} rmin = r[0], rmax = r[0];
    for (int i = 1; i < mm; i++) {{
        if (r[i] < rmin) rmin = r[i];
        if (r[i] > rmax) rmax = r[i];
    }}
    *rowcnd = rmin / rmax;
    {T} cmin = c[0], cmax = c[0];
    for (int j = 1; j < nn; j++) {{
        if (c[j] < cmin) cmin = c[j];
        if (c[j] > cmax) cmax = c[j];
    }}
    *colcnd = cmin / cmax;
}}
"""

GEEQU_COMPLEX = """\
/**
 * @file {file}
 * @brief Reference implementation of {FUNC} ({desc} general matrix equilibration)
 */
#include <blas_reference.h>
#include <complex.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void {func}_(int *m, int *n, {T} *a, int *lda,
    {Tr} *r, {Tr} *c, {Tr} *rowcnd, {Tr} *colcnd, {Tr} *amax, int *info) {{
    int mm = *m, nn = *n, lda_v = *lda;
    *info = 0;
    if (mm <= 0) {{ *info = -1; return; }}
    if (nn <= 0) {{ *info = -2; return; }}
    *amax = 0;
    for (int i = 0; i < mm; i++) r[i] = 0;
    for (int j = 0; j < nn; j++) {{
        for (int i = 0; i < mm; i++) {{
            {Tr} val = ({Tr}){cabs}(a[i + j * lda_v]);
            if (val > r[i]) r[i] = val;
            if (val > *amax) *amax = val;
        }}
    }}
    for (int i = 0; i < mm; i++) {{
        if (r[i] == 0) {{ *info = i + 1; return; }}
        r[i] = ({Tr})1 / r[i];
    }}
    for (int j = 0; j < nn; j++) c[j] = 0;
    for (int j = 0; j < nn; j++) {{
        for (int i = 0; i < mm; i++) {{
            {Tr} val = r[i] * ({Tr}){cabs}(a[i + j * lda_v]);
            if (val > c[j]) c[j] = val;
        }}
        if (c[j] == 0) {{ *info = mm + j + 1; return; }}
        c[j] = ({Tr})1 / c[j];
    }}
    {Tr} rmin = r[0], rmax = r[0];
    for (int i = 1; i < mm; i++) {{
        if (r[i] < rmin) rmin = r[i];
        if (r[i] > rmax) rmax = r[i];
    }}
    *rowcnd = rmin / rmax;
    {Tr} cmin = c[0], cmax = c[0];
    for (int j = 1; j < nn; j++) {{
        if (c[j] < cmin) cmin = c[j];
        if (c[j] > cmax) cmax = c[j];
    }}
    *colcnd = cmin / cmax;
}}
"""

# ─────────────────────────────────────────────────
# SGETRF  (single LU factorization)
# ─────────────────────────────────────────────────
SGETRF = """\
/**
 * @file sgetrf.c
 * @brief Reference implementation of SGETRF (Single precision LU factorization)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void sgetrf_(int *m, int *n, float *A, int *lda,
    int *ipiv, int *info) {
    int mm = *m, nn = *n, lda_v = *lda;
    *info = 0;
    if (mm <= 0 || nn <= 0) return;
    int minmn = mm < nn ? mm : nn;
    for (int k = 0; k < minmn; k++) {
        /* Find pivot */
        int ipiv_k = k;
        float pivot = fabsf(A[k + k * lda_v]);
        for (int i = k + 1; i < mm; i++) {
            float av = fabsf(A[i + k * lda_v]);
            if (av > pivot) { ipiv_k = i; pivot = av; }
        }
        ipiv[k] = ipiv_k + 1;
        if (pivot == 0.0f) { if (*info == 0) *info = k + 1; continue; }
        /* Swap rows */
        if (ipiv_k != k) {
            for (int j = 0; j < nn; j++) {
                float tmp = A[k + j * lda_v];
                A[k + j * lda_v] = A[ipiv_k + j * lda_v];
                A[ipiv_k + j * lda_v] = tmp;
            }
        }
        /* Scale column */
        float inv = 1.0f / A[k + k * lda_v];
        for (int i = k + 1; i < mm; i++) A[i + k * lda_v] *= inv;
        /* Update trailing submatrix */
        for (int j = k + 1; j < nn; j++) {
            float akj = A[k + j * lda_v];
            for (int i = k + 1; i < mm; i++) A[i + j * lda_v] -= A[i + k * lda_v] * akj;
        }
    }
}
"""

# ─────────────────────────────────────────────────
# TRCON  (triangular condition estimate)
# ─────────────────────────────────────────────────
TRCON_REAL = """\
/**
 * @file {file}
 * @brief Reference implementation of {FUNC} ({desc} triangular condition estimate)
 *
 * Computes a lower bound for the reciprocal condition number of triangular matrix A.
 */
#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

LAPACK_KERNEL FBR_EXPORT void {func}_(char *norm_ch, char *uplo, char *diag,
    int *n, {T} *a, int *lda, {T} *rcond, {T} *work, int *iwork, int *info) {{
    int nn = *n, lda_v = *lda;
    *info = 0;
    *rcond = 0;
    if (nn <= 0) {{ *info = -4; return; }}
    (void)iwork; (void)work;

    int is_upper = (*uplo == 'U' || *uplo == 'u');
    int is_unit  = (*diag == 'U' || *diag == 'u');
    int use_one  = (*norm_ch == '1' || *norm_ch == 'O' || *norm_ch == 'o');

    /* Compute 1-norm or inf-norm of A */
    {T} anorm = 0;
    if (use_one) {{
        for (int j = 0; j < nn; j++) {{
            {T} cs = 0;
            int i_lo = is_upper ? 0 : j;
            int i_hi = is_upper ? j : nn - 1;
            if (is_unit) cs += ({T})1;
            for (int i = i_lo; i <= i_hi; i++) {{
                if (!is_unit || i != j) cs += ({T})fabs((double)a[i + j * lda_v]);
            }}
            if (cs > anorm) anorm = cs;
        }}
    }} else {{
        for (int i = 0; i < nn; i++) {{
            {T} rs = 0;
            int j_lo = is_upper ? i : 0;
            int j_hi = is_upper ? nn - 1 : i;
            if (is_unit) rs += ({T})1;
            for (int j = j_lo; j <= j_hi; j++) {{
                if (!is_unit || i != j) rs += ({T})fabs((double)a[i + j * lda_v]);
            }}
            if (rs > anorm) anorm = rs;
        }}
    }}
    if (anorm == 0) {{ *rcond = 0; return; }}

    /* Estimate ||A^{{-1}}|| by solving A*x=e and A^T*x=e for a unit vector e */
    /* Use work as temporary storage for x (size n) */
    {T} ainv_norm = 0;
    /* Try each canonical basis vector as RHS */
    for (int col = 0; col < nn; col++) {{
        for (int i = 0; i < nn; i++) work[i] = (i == col) ? ({T})1 : ({T})0;
        /* Solve A*x = e_col using triangular solve */
        char uplo_c[2] = {{*uplo, 0}};
        char trans_c[2] = {{'N', 0}};
        char diag_c[2] = {{*diag, 0}};
        int one = 1;
        int linfo = 0;
        {strtrs}_(uplo_c, trans_c, diag_c, &nn, &one, a, &lda_v, work, &nn, &linfo);
        {T} xnorm = 0;
        for (int i = 0; i < nn; i++) xnorm += ({T})fabs((double)work[i]);
        if (xnorm > ainv_norm) ainv_norm = xnorm;
    }}
    *rcond = (ainv_norm > 0) ? ({T})(1.0 / ((double)anorm * (double)ainv_norm)) : ({T})0;
}}
"""

TRCON_COMPLEX = """\
/**
 * @file {file}
 * @brief Reference implementation of {FUNC} ({desc} triangular condition estimate)
 */
#include <blas_reference.h>
#include <complex.h>
#include <math.h>
#include <stdlib.h>

LAPACK_KERNEL FBR_EXPORT void {func}_(char *norm_ch, char *uplo, char *diag,
    int *n, {T} *a, int *lda, {Tr} *rcond, {T} *work, int *info) {{
    int nn = *n, lda_v = *lda;
    *info = 0;
    *rcond = 0;
    if (nn <= 0) {{ *info = -4; return; }}
    (void)work;

    int is_upper = (*uplo == 'U' || *uplo == 'u');
    int is_unit  = (*diag == 'U' || *diag == 'u');
    int use_one  = (*norm_ch == '1' || *norm_ch == 'O' || *norm_ch == 'o');

    {Tr} anorm = 0;
    if (use_one) {{
        for (int j = 0; j < nn; j++) {{
            {Tr} cs = 0;
            int i_lo = is_upper ? 0 : j;
            int i_hi = is_upper ? j : nn - 1;
            if (is_unit) cs += ({Tr})1;
            for (int i = i_lo; i <= i_hi; i++) {{
                if (!is_unit || i != j) cs += ({Tr}){cabs}(a[i + j * lda_v]);
            }}
            if (cs > anorm) anorm = cs;
        }}
    }} else {{
        for (int i = 0; i < nn; i++) {{
            {Tr} rs = 0;
            int j_lo = is_upper ? i : 0;
            int j_hi = is_upper ? nn - 1 : i;
            if (is_unit) rs += ({Tr})1;
            for (int j = j_lo; j <= j_hi; j++) {{
                if (!is_unit || i != j) rs += ({Tr}){cabs}(a[i + j * lda_v]);
            }}
            if (rs > anorm) anorm = rs;
        }}
    }}
    if (anorm == 0) return;

    {Tr} ainv_norm = 0;
    {T} *x = work;
    for (int col = 0; col < nn; col++) {{
        for (int i = 0; i < nn; i++) x[i] = (i == col) ? ({T})1 : ({T})0;
        char uplo_c[2] = {{*uplo, 0}};
        char trans_c[2] = {{'N', 0}};
        char diag_c[2] = {{*diag, 0}};
        int one = 1;
        int linfo = 0;
        {ctrtrs}_(uplo_c, trans_c, diag_c, &nn, &one, a, &lda_v, x, &nn, &linfo);
        {Tr} xnorm = 0;
        for (int i = 0; i < nn; i++) xnorm += ({Tr}){cabs}(x[i]);
        if (xnorm > ainv_norm) ainv_norm = xnorm;
    }}
    *rcond = (ainv_norm > 0) ? ({Tr})(1.0 / ((double)anorm * (double)ainv_norm)) : ({Tr})0;
}}
"""

# ─────────────────────────────────────────────────
# TBCON/TPCON — similar to TRCON but for banded/packed
# ─────────────────────────────────────────────────
TBCON_REAL = """\
/**
 * @file {file}
 * @brief Reference implementation of {FUNC} ({desc} banded triangular condition estimate)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void {func}_(char *norm_ch, char *uplo, char *diag,
    int *n, int *kd, {T} *ab, int *ldab, {T} *rcond, {T} *work, int *iwork, int *info) {{
    *info = 0;
    *rcond = 0;
    int nn = *n, kd_v = *kd, ldab_v = *ldab;
    (void)iwork; (void)work;
    if (nn <= 0) return;
    int is_upper = (*uplo == 'U' || *uplo == 'u');
    int is_unit  = (*diag == 'U' || *diag == 'u');
    int use_one  = (*norm_ch == '1' || *norm_ch == 'O' || *norm_ch == 'o');

    /* Compute norm */
    {T} anorm = 0;
    if (use_one) {{
        for (int j = 0; j < nn; j++) {{
            {T} cs = is_unit ? ({T})1 : 0;
            if (is_upper) {{
                for (int i = (j - kd_v > 0 ? j - kd_v : 0); i <= j; i++) {{
                    if (!is_unit || i != j) cs += ({T})fabs((double)ab[(kd_v + i - j) + j * ldab_v]);
                }}
            }} else {{
                for (int i = j; i <= (j + kd_v < nn - 1 ? j + kd_v : nn - 1); i++) {{
                    if (!is_unit || i != j) cs += ({T})fabs((double)ab[(i - j) + j * ldab_v]);
                }}
            }}
            if (cs > anorm) anorm = cs;
        }}
    }} else {{
        for (int i = 0; i < nn; i++) {{
            {T} rs = is_unit ? ({T})1 : 0;
            if (is_upper) {{
                for (int j = i; j <= (i + kd_v < nn - 1 ? i + kd_v : nn - 1); j++) {{
                    if (!is_unit || i != j) rs += ({T})fabs((double)ab[(kd_v + i - j) + j * ldab_v]);
                }}
            }} else {{
                for (int j = (i - kd_v > 0 ? i - kd_v : 0); j <= i; j++) {{
                    if (!is_unit || i != j) rs += ({T})fabs((double)ab[(i - j) + j * ldab_v]);
                }}
            }}
            if (rs > anorm) anorm = rs;
        }}
    }}
    if (anorm == 0) return;

    /* Estimate ||A^{{-1}}||_1 by direct column solves */
    {T} ainv_norm = 0;
    for (int col = 0; col < nn; col++) {{
        for (int i = 0; i < nn; i++) work[i] = (i == col) ? ({T})1 : ({T})0;
        char uplo_c[2] = {{*uplo, 0}};
        char trans_c[2] = {{'N', 0}};
        char diag_c[2] = {{*diag, 0}};
        int one = 1, linfo = 0;
        {stbtrs}_(uplo_c, trans_c, diag_c, &nn, &kd_v, &one, ab, &ldab_v, work, &nn, &linfo);
        {T} xnorm = 0;
        for (int i = 0; i < nn; i++) xnorm += ({T})fabs((double)work[i]);
        if (xnorm > ainv_norm) ainv_norm = xnorm;
    }}
    *rcond = (ainv_norm > 0) ? ({T})(1.0 / ((double)anorm * (double)ainv_norm)) : ({T})0;
}}
"""

TPCON_REAL = """\
/**
 * @file {file}
 * @brief Reference implementation of {FUNC} ({desc} packed triangular condition estimate)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void {func}_(char *norm_ch, char *uplo, char *diag,
    int *n, {T} *ap, {T} *rcond, {T} *work, int *iwork, int *info) {{
    *info = 0;
    *rcond = 0;
    int nn = *n;
    (void)iwork; (void)work;
    if (nn <= 0) return;
    int is_upper = (*uplo == 'U' || *uplo == 'u');
    int is_unit  = (*diag == 'U' || *diag == 'u');
    int use_one  = (*norm_ch == '1' || *norm_ch == 'O' || *norm_ch == 'o');

    {T} anorm = 0;
    if (use_one) {{
        for (int j = 0; j < nn; j++) {{
            {T} cs = is_unit ? ({T})1 : 0;
            if (is_upper) {{
                for (int i = 0; i <= j; i++) {{
                    if (!is_unit || i != j) cs += ({T})fabs((double)ap[j * (j + 1) / 2 + i]);
                }}
            }} else {{
                int jc = j * (2 * nn - j - 1) / 2;
                for (int i = j; i < nn; i++) {{
                    if (!is_unit || i != j) cs += ({T})fabs((double)ap[jc + (i - j)]);
                }}
            }}
            if (cs > anorm) anorm = cs;
        }}
    }} else {{
        for (int i = 0; i < nn; i++) {{
            {T} rs = is_unit ? ({T})1 : 0;
            if (is_upper) {{
                for (int j = i; j < nn; j++) {{
                    if (!is_unit || i != j) rs += ({T})fabs((double)ap[j * (j + 1) / 2 + i]);
                }}
            }} else {{
                for (int j = 0; j <= i; j++) {{
                    int jc = j * (2 * nn - j - 1) / 2;
                    if (!is_unit || i != j) rs += ({T})fabs((double)ap[jc + (i - j)]);
                }}
            }}
            if (rs > anorm) anorm = rs;
        }}
    }}
    if (anorm == 0) return;

    {T} ainv_norm = 0;
    for (int col = 0; col < nn; col++) {{
        for (int i = 0; i < nn; i++) work[i] = (i == col) ? ({T})1 : ({T})0;
        char uplo_c[2] = {{*uplo, 0}};
        char trans_c[2] = {{'N', 0}};
        char diag_c[2] = {{*diag, 0}};
        int one = 1, linfo = 0;
        {stptrs}_(uplo_c, trans_c, diag_c, &nn, &one, ap, work, &nn, &linfo);
        {T} xnorm = 0;
        for (int i = 0; i < nn; i++) xnorm += ({T})fabs((double)work[i]);
        if (xnorm > ainv_norm) ainv_norm = xnorm;
    }}
    *rcond = (ainv_norm > 0) ? ({T})(1.0 / ((double)anorm * (double)ainv_norm)) : ({T})0;
}}
"""

# ─────────────────────────────────────────────────
# GECON  (general matrix condition estimate)
# uses 1-norm already computed (from dgetrf)
# Signature: norm, n, a, lda, anorm, rcond, work, iwork, info
# ─────────────────────────────────────────────────
GECON_REAL = """\
/**
 * @file {file}
 * @brief Reference implementation of {FUNC} ({desc} general condition estimate)
 *
 * Estimates the reciprocal condition number of a general matrix A (after LU factorization).
 * Uses direct column solves with L and U to estimate ||A^{{-1}}||.
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void {func}_(char *norm_ch, int *n, {T} *a, int *lda,
    {T} *anorm, {T} *rcond, {T} *work, int *iwork, int *info) {{
    *info = 0;
    *rcond = 0;
    int nn = *n, lda_v = *lda;
    (void)iwork;
    if (nn <= 0) return;
    if (*anorm == 0) return;

    /* Estimate ||A^{{-1}}|| using the LU decomposition stored in a */
    /* Solve L*U*x = e_j for each unit basis vector */
    {T} ainv_norm = 0;
    for (int col = 0; col < nn; col++) {{
        for (int i = 0; i < nn; i++) work[i] = (i == col) ? ({T})1 : ({T})0;
        /* Forward solve L*y = e_col (L is unit lower triangular) */
        for (int i = 0; i < nn; i++) {{
            for (int k = 0; k < i; k++) work[i] -= a[i + k * lda_v] * work[k];
        }}
        /* Backward solve U*x = y */
        for (int i = nn - 1; i >= 0; i--) {{
            for (int k = i + 1; k < nn; k++) work[i] -= a[i + k * lda_v] * work[k];
            if (a[i + i * lda_v] == 0) {{ *rcond = 0; return; }}
            work[i] /= a[i + i * lda_v];
        }}
        {T} xnorm = 0;
        for (int i = 0; i < nn; i++) xnorm += ({T})fabs((double)work[i]);
        if (xnorm > ainv_norm) ainv_norm = xnorm;
    }}
    *rcond = (ainv_norm > 0) ? ({T})(1.0 / ((double)(*anorm) * (double)ainv_norm)) : ({T})0;
}}
"""

GECON_COMPLEX = """\
/**
 * @file {file}
 * @brief Reference implementation of {FUNC} ({desc} general condition estimate)
 */
#include <blas_reference.h>
#include <complex.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void {func}_(char *norm_ch, int *n, {T} *a, int *lda,
    {Tr} *anorm, {Tr} *rcond, {T} *work, {Tr} *rwork, int *info) {{
    *info = 0;
    *rcond = 0;
    int nn = *n, lda_v = *lda;
    (void)rwork; (void)norm_ch;
    if (nn <= 0) return;
    if (*anorm == 0) return;

    {Tr} ainv_norm = 0;
    for (int col = 0; col < nn; col++) {{
        for (int i = 0; i < nn; i++) work[i] = (i == col) ? ({T})1 : ({T})0;
        for (int i = 0; i < nn; i++) {{
            for (int k = 0; k < i; k++) work[i] -= a[i + k * lda_v] * work[k];
        }}
        for (int i = nn - 1; i >= 0; i--) {{
            for (int k = i + 1; k < nn; k++) work[i] -= a[i + k * lda_v] * work[k];
            if ({cabs}(a[i + i * lda_v]) == 0) {{ *rcond = 0; return; }}
            work[i] /= a[i + i * lda_v];
        }}
        {Tr} xnorm = 0;
        for (int i = 0; i < nn; i++) xnorm += ({Tr}){cabs}(work[i]);
        if (xnorm > ainv_norm) ainv_norm = xnorm;
    }}
    *rcond = (ainv_norm > 0) ? ({Tr})(1.0 / ((double)(*anorm) * (double)ainv_norm)) : ({Tr})0;
}}
"""

# ─────────────────────────────────────────────────
# POCON  (positive definite condition estimate)
# ─────────────────────────────────────────────────
POCON_REAL = """\
/**
 * @file {file}
 * @brief Reference implementation of {FUNC} ({desc} Cholesky condition estimate)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void {func}_(char *uplo, int *n, {T} *a, int *lda,
    {T} *anorm, {T} *rcond, {T} *work, int *iwork, int *info) {{
    *info = 0;
    *rcond = 0;
    int nn = *n, lda_v = *lda;
    (void)iwork; (void)work;
    if (nn <= 0) return;
    if (*anorm == 0) return;

    int is_upper = (*uplo == 'U' || *uplo == 'u');
    /* Estimate ||A^{{-1}}|| as max column of A^{{-1}} via Cholesky solve */
    {T} ainv_norm = 0;
    for (int col = 0; col < nn; col++) {{
        for (int i = 0; i < nn; i++) work[i] = (i == col) ? ({T})1 : ({T})0;
        /* Solve using Cholesky factor: forward and backward sub */
        if (is_upper) {{
            /* Solve U^T * y = e, then U * x = y */
            for (int i = 0; i < nn; i++) {{
                for (int k = 0; k < i; k++) work[i] -= a[k + i * lda_v] * work[k];
                if (a[i + i * lda_v] == 0) {{ *rcond = 0; return; }}
                work[i] /= a[i + i * lda_v];
            }}
            for (int i = nn - 1; i >= 0; i--) {{
                for (int k = i + 1; k < nn; k++) work[i] -= a[i + k * lda_v] * work[k];
                work[i] /= a[i + i * lda_v];
            }}
        }} else {{
            for (int i = 0; i < nn; i++) {{
                for (int k = 0; k < i; k++) work[i] -= a[i + k * lda_v] * work[k];
                if (a[i + i * lda_v] == 0) {{ *rcond = 0; return; }}
                work[i] /= a[i + i * lda_v];
            }}
            for (int i = nn - 1; i >= 0; i--) {{
                for (int k = i + 1; k < nn; k++) work[i] -= a[k + i * lda_v] * work[k];
                work[i] /= a[i + i * lda_v];
            }}
        }}
        {T} xnorm = 0;
        for (int i = 0; i < nn; i++) xnorm += ({T})fabs((double)work[i]);
        if (xnorm > ainv_norm) ainv_norm = xnorm;
    }}
    *rcond = (ainv_norm > 0) ? ({T})(1.0 / ((double)(*anorm) * (double)ainv_norm)) : ({T})0;
}}
"""

def write(fname, content):
    path = os.path.join(BASE, fname)
    with open(path, 'w') as f:
        f.write(content)
    print(f"Written: {path}")

# --------------- sgetrf ---------------
write("sgetrf.c", SGETRF)

# --------------- gebal / gebak ---------------
for p, T, Tr, cabs in [
    ('s', 'float',   'float',   'fabsf'),
    ('d', 'double',  'double',  'fabs'),
]:
    write(f"{p}gebal.c", GEBAL_REAL.format(file=f"{p}gebal.c", FUNC=f"{p}GEBAL".upper(), desc={'s':'Single','d':'Double'}[p], func=f"{p}gebal", T=T))
    write(f"{p}gebak.c", GEBAK_REAL.format(file=f"{p}gebak.c", FUNC=f"{p}GEBAK".upper(), desc={'s':'Single','d':'Double'}[p], func=f"{p}gebak", T=T))

for p, T, Tr, cabs in [
    ('c', 'float _Complex',  'float',  'cabsf'),
    ('z', 'double _Complex', 'double', 'cabs'),
]:
    write(f"{p}gebal.c", GEBAL_COMPLEX.format(file=f"{p}gebal.c", FUNC=f"{p}GEBAL".upper(), desc={'c':'Complex single','z':'Complex double'}[p], func=f"{p}gebal", T=T, Tr=Tr, cabs=cabs))
    write(f"{p}gebak.c", GEBAK_COMPLEX.format(file=f"{p}gebak.c", FUNC=f"{p}GEBAK".upper(), desc={'c':'Complex single','z':'Complex double'}[p], func=f"{p}gebak", T=T, Tr=Tr))

# --------------- gbequ / geequ ---------------
for p, T, Tr, cabs in [
    ('s', 'float',   'float',   'fabsf'),
    ('d', 'double',  'double',  'fabs'),
]:
    write(f"{p}gbequ.c", GBEQU_REAL.format(file=f"{p}gbequ.c", FUNC=f"{p}GBEQU".upper(), desc={'s':'Single','d':'Double'}[p], func=f"{p}gbequ", T=T))
    write(f"{p}geequ.c", GEEQU_REAL.format(file=f"{p}geequ.c", FUNC=f"{p}GEEQU".upper(), desc={'s':'Single','d':'Double'}[p], func=f"{p}geequ", T=T))

for p, T, Tr, cabs in [
    ('c', 'float _Complex',  'float',  'cabsf'),
    ('z', 'double _Complex', 'double', 'cabs'),
]:
    write(f"{p}gbequ.c", GBEQU_COMPLEX.format(file=f"{p}gbequ.c", FUNC=f"{p}GBEQU".upper(), desc={'c':'Complex single','z':'Complex double'}[p], func=f"{p}gbequ", T=T, Tr=Tr, cabs=cabs))
    write(f"{p}geequ.c", GEEQU_COMPLEX.format(file=f"{p}geequ.c", FUNC=f"{p}GEEQU".upper(), desc={'c':'Complex single','z':'Complex double'}[p], func=f"{p}geequ", T=T, Tr=Tr, cabs=cabs))

# --------------- trcon ---------------
for p, T, strtrs_fn in [
    ('s', 'float',  'strtrs'),
    ('d', 'double', 'dtrtrs'),
]:
    write(f"{p}trcon.c", TRCON_REAL.format(file=f"{p}trcon.c", FUNC=f"{p}TRCON".upper(),
        desc={'s':'Single','d':'Double'}[p], func=f"{p}trcon", T=T, strtrs=strtrs_fn))

for p, T, Tr, cabs, ctrtrs_fn in [
    ('c', 'float _Complex',  'float',  'cabsf', 'ctrtrs'),
    ('z', 'double _Complex', 'double', 'cabs',  'ztrtrs'),
]:
    write(f"{p}trcon.c", TRCON_COMPLEX.format(file=f"{p}trcon.c", FUNC=f"{p}TRCON".upper(),
        desc={'c':'Complex single','z':'Complex double'}[p], func=f"{p}trcon",
        T=T, Tr=Tr, cabs=cabs, ctrtrs=ctrtrs_fn))

# --------------- tbcon ---------------
for p, T, stbtrs_fn in [
    ('s', 'float',  'stbtrs'),
    ('d', 'double', 'dtbtrs'),
]:
    write(f"{p}tbcon.c", TBCON_REAL.format(file=f"{p}tbcon.c", FUNC=f"{p}TBCON".upper(),
        desc={'s':'Single','d':'Double'}[p], func=f"{p}tbcon", T=T, stbtrs=stbtrs_fn))

# --------------- tpcon ---------------
for p, T, stptrs_fn in [
    ('s', 'float',  'stptrs'),
    ('d', 'double', 'dtptrs'),
]:
    write(f"{p}tpcon.c", TPCON_REAL.format(file=f"{p}tpcon.c", FUNC=f"{p}TPCON".upper(),
        desc={'s':'Single','d':'Double'}[p], func=f"{p}tpcon", T=T, stptrs=stptrs_fn))

# --------------- gecon ---------------
for p, T in [('s', 'float'), ('d', 'double')]:
    write(f"{p}gecon.c", GECON_REAL.format(file=f"{p}gecon.c", FUNC=f"{p}GECON".upper(),
        desc={'s':'Single','d':'Double'}[p], func=f"{p}gecon", T=T))

for p, T, Tr, cabs in [
    ('c', 'float _Complex',  'float',  'cabsf'),
    ('z', 'double _Complex', 'double', 'cabs'),
]:
    write(f"{p}gecon.c", GECON_COMPLEX.format(file=f"{p}gecon.c", FUNC=f"{p}GECON".upper(),
        desc={'c':'Complex single','z':'Complex double'}[p], func=f"{p}gecon",
        T=T, Tr=Tr, cabs=cabs))

# --------------- pocon ---------------
for p, T in [('s', 'float'), ('d', 'double')]:
    write(f"{p}pocon.c", POCON_REAL.format(file=f"{p}pocon.c", FUNC=f"{p}POCON".upper(),
        desc={'s':'Single','d':'Double'}[p], func=f"{p}pocon", T=T))

print(f"\nAll files written!")
