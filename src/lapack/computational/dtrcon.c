/* DTRCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dtrcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dtrcon: no-underscore C alias for Fortran-convention dtrcon_ */
void dtrcon(int *info) {
    dtrcon_(info);
}
