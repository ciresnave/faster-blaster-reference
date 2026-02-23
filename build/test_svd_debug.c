#include <stdio.h>
#include <math.h>

extern void sgesvd_(char *jobu, char *jobvt, int *m, int *n, float *a, int *lda,
                    float *s, float *u, int *ldu, float *vt, int *ldvt,
                    float *work, int *lwork, int *info);

int main(void) {
    char jobu = 'N', jobvt = 'N';
    int m = 2, n = 2, lda = 2, ldu = 1, ldvt = 1, lwork = 20, info = 0;
    float a[] = {3.0f, 0.0f, 0.0f, 1.0f};
    float s[2], u[1], vt[1], work[20];
    sgesvd_(&jobu, &jobvt, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, &info);
    printf("info=%d\n", info);
    printf("s[0]=%f s[1]=%f\n", s[0], s[1]);
    return 0;
}
