/* zlaexc - Exchange adjacent diagonal 1x1 blocks in double-complex Schur form.
 * Double-precision analog of claexc_. All diagonal blocks in a complex Schur
 * form are 1x1, so this function swaps T[j1,j1] and T[j2,j2] (j2=j1+1)
 * using a unitary similarity G^H*T*G preserving upper triangularity. */
#include <blas_reference.h>
#include <math.h>

FBR_EXPORT void zlaexc_(int *wantq, int *n, double _Complex *t, int *ldt, double _Complex *q, int *ldq, int *j1,
                        int *n1, int *n2, double _Complex *work, int *info) {
    (void)work;
    *info = 0;
    if (!n1 || !n2 || *n1 == 0 || *n2 == 0)
        return;

    int j = *j1 - 1; /* 0-indexed */
    int j2 = j + 1;
    int nn = *n;
    int ldt_v = *ldt;
    int ldq_v = *ldq;

    if (j2 >= nn)
        return;

    double _Complex T11 = t[j + j * ldt_v];
    double _Complex T12 = t[j + j2 * ldt_v];
    double _Complex T22 = t[j2 + j2 * ldt_v];

    double absT12 = cabs(T12);
    double _Complex D = T22 - T11;
    double absD = cabs(D);

    if (absD == 0.0 && absT12 == 0.0)
        return;

    if (absT12 == 0.0) {
        t[j + j * ldt_v] = T22;
        t[j2 + j2 * ldt_v] = T11;
        return;
    }

    /* c = |T12|/N, s = D*conj(T12)/(|T12|*N), N = sqrt(|T12|^2+|D|^2) */
    double N = sqrt(absT12 * absT12 + absD * absD);
    if (N == 0.0) {
        *info = 1;
        return;
    }

    double c = absT12 / N;
    double _Complex s = D * conj(T12) / (absT12 * N);

    /* Apply G from the right (columns j, j2) */
    for (int i = 0; i <= j2; i++) {
        double _Complex ti_j = t[i + j * ldt_v];
        double _Complex ti_j2 = t[i + j2 * ldt_v];
        t[i + j * ldt_v] = c * ti_j + s * ti_j2;
        t[i + j2 * ldt_v] = -conj(s) * ti_j + c * ti_j2;
    }

    /* Apply G^H from the left (rows j, j2) */
    for (int k = j; k < nn; k++) {
        double _Complex tj_k = t[j + k * ldt_v];
        double _Complex tj2_k = t[j2 + k * ldt_v];
        t[j + k * ldt_v] = c * tj_k + conj(s) * tj2_k;
        t[j2 + k * ldt_v] = -s * tj_k + c * tj2_k;
    }

    t[j2 + j * ldt_v] = 0.0;

    if (*wantq && q) {
        for (int i = 0; i < nn; i++) {
            double _Complex qi_j = q[i + j * ldq_v];
            double _Complex qi_j2 = q[i + j2 * ldq_v];
            q[i + j * ldq_v] = c * qi_j - conj(s) * qi_j2;
            q[i + j2 * ldq_v] = s * qi_j + c * qi_j2;
        }
    }
}
