/* claexc - Exchange adjacent diagonal 1x1 blocks in complex Schur form T.
 * In a complex Schur decomposition, all diagonal blocks are 1x1.
 * Applies a unitary similarity G^H * T * G to swap T[j1,j1] and T[j2,j2]
 * where j2 = j1+1, maintaining upper triangular structure.
 * Updates Q = Q*G if wantq is nonzero. */
#include <blas_reference.h>
#include <math.h>

FBR_EXPORT void claexc_(int *wantq, int *n, float _Complex *t, int *ldt, float _Complex *q, int *ldq, int *j1, int *n1,
                        int *n2, float _Complex *work, int *info) {
    (void)work;
    *info = 0;
    if (!n1 || !n2 || *n1 == 0 || *n2 == 0)
        return;

    int j = *j1 - 1; /* convert to 0-indexed */
    int j2 = j + 1;
    int nn = *n;
    int ldt_v = *ldt;
    int ldq_v = *ldq;

    if (j2 >= nn)
        return;

    /* #define T(r,c) t[(r) + (c)*(ldt_v)] (column-major) */
    float _Complex T11 = t[j + j * ldt_v];
    float _Complex T12 = t[j + j2 * ldt_v];
    float _Complex T22 = t[j2 + j2 * ldt_v];

    float absT12 = cabsf(T12);
    float _Complex D = T22 - T11;
    float absD = cabsf(D);

    if (absD == 0.0f && absT12 == 0.0f)
        return; /* identical eigenvalues, no-op */

    if (absT12 == 0.0f) {
        /* No rotation required – just swap diagonal entries. */
        t[j + j * ldt_v] = T22;
        t[j2 + j2 * ldt_v] = T11;
        return;
    }

    /* Build unitary Givens G = [[c, -conj(s)]; [s, c]] such that
     * G^H * [[T11, T12]; [0, T22]] * G = [[T22, *]; [0, T11]].
     * Derivation: require [1,0] = 0:
     *   c*(T22-T11) = s*T12  => s = c*(T22-T11)/T12
     * Together with c^2 + |s|^2 = 1 and c>=0:
     *   c = |T12| / sqrt(|T12|^2 + |T22-T11|^2)
     *   s = D * conj(T12) / (|T12| * N), N = sqrt(|T12|^2 + |D|^2)
     */
    float N = sqrtf(absT12 * absT12 + absD * absD);
    if (N == 0.0f) {
        *info = 1;
        return;
    }

    float c = absT12 / N;                             /* real, >= 0 */
    float _Complex s = D * conjf(T12) / (absT12 * N); /* complex */

    /* Apply G from the right to columns j and j2 of T (rows 0..j2): */
    for (int i = 0; i <= j2; i++) {
        float _Complex ti_j = t[i + j * ldt_v];
        float _Complex ti_j2 = t[i + j2 * ldt_v];
        t[i + j * ldt_v] = c * ti_j + s * ti_j2;
        t[i + j2 * ldt_v] = -conjf(s) * ti_j + c * ti_j2;
    }

    /* Apply G^H from the left to rows j and j2 of T (columns j..n-1): */
    for (int k = j; k < nn; k++) {
        float _Complex tj_k = t[j + k * ldt_v];
        float _Complex tj2_k = t[j2 + k * ldt_v];
        t[j + k * ldt_v] = c * tj_k + conjf(s) * tj2_k;
        t[j2 + k * ldt_v] = -s * tj_k + c * tj2_k;
    }

    /* Enforce exact zero and correct rounding for the [j2,j] element. */
    t[j2 + j * ldt_v] = 0.0f;

    /* Update Q = Q * G if requested. */
    if (*wantq && q) {
        for (int i = 0; i < nn; i++) {
            float _Complex qi_j = q[i + j * ldq_v];
            float _Complex qi_j2 = q[i + j2 * ldq_v];
            q[i + j * ldq_v] = c * qi_j - conjf(s) * qi_j2;
            q[i + j2 * ldq_v] = s * qi_j + c * qi_j2;
        }
    }
}
