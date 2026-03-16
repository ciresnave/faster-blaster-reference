#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

extern void sopgtr_(char *, int *, float *, float *, float *, int *, float *, int *);
extern void sgemm_(char *, char *, int *, int *, int *, float *, float *, int *,
                   float *, int *, float *, float *, int *);

/* SOPMTR - Apply Q from packed symmetric tridiagonalization (float). */
LAPACK_KERNEL FBR_EXPORT void sopmtr_(char *side, char *uplo, char *trans,
                                       int *m, int *n, float *ap,
                                       float *tau, float *c, int *ldc,
                                       float *work, int *info) {
    const int mv   = *m;
    const int nv   = *n;
    const int ldcv = *ldc;
    *info = 0;
    const int left = (side[0] == 'L' || side[0] == 'l');
    const int nq   = left ? mv : nv;

    /* Build Q explicitly via sopgtr_ then multiply */
    float *q = (float*)malloc((size_t)nq * (size_t)nq * sizeof(float));
    if (!q) { *info = -1; return; }
    float *wk = (float*)malloc((size_t)nq * sizeof(float));
    if (!wk) { free(q); *info = -1; return; }

    int ldqv = nq;
    int loc_info = 0;
    sopgtr_(uplo, &nq, ap, tau, q, &ldqv, wk, &loc_info);
    free(wk);

    /* C := Q*C (left) or C := C*Q^T (right) */
    char transa[2], transb[2];
    int k = nq;
    float one = 1.0F, zero = 0.0F;
    if (left) {
        transa[0] = (trans[0]=='N'||trans[0]=='n') ? 'N' : 'T';
        transa[1] = '\0';
        transb[0] = 'N'; transb[1] = '\0';
        float *tmp = (float*)malloc((size_t)mv * (size_t)nv * sizeof(float));
        if (!tmp) { free(q); *info = -1; return; }
        sgemm_(transa, transb, &mv, &nv, &k, &one, q, &ldqv, c, &ldcv, &zero, tmp, &mv);
        for (int j = 0; j < nv; j++)
            for (int i = 0; i < mv; i++)
                c[(size_t)j * (size_t)ldcv + (size_t)i] = tmp[(size_t)j * (size_t)mv + (size_t)i];
        free(tmp);
    } else {
        transa[0] = 'N'; transa[1] = '\0';
        transb[0] = (trans[0]=='N'||trans[0]=='n') ? 'T' : 'N';
        transb[1] = '\0';
        float *tmp = (float*)malloc((size_t)mv * (size_t)nv * sizeof(float));
        if (!tmp) { free(q); *info = -1; return; }
        sgemm_(transa, transb, &mv, &nv, &k, &one, c, &ldcv, q, &ldqv, &zero, tmp, &mv);
        for (int j = 0; j < nv; j++)
            for (int i = 0; i < mv; i++)
                c[(size_t)j * (size_t)ldcv + (size_t)i] = tmp[(size_t)j * (size_t)mv + (size_t)i];
        free(tmp);
    }
    free(q);
    (void)work;
}
