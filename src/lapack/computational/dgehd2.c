/* DGEHD2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dgehd2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dgehd2: no-underscore C alias for Fortran-convention dgehd2_ */
void dgehd2(int *info) {
    dgehd2_(info);
}
