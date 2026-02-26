/* CTRCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void ctrcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctrcon: no-underscore C alias for Fortran-convention ctrcon_ */
void ctrcon(int *info) {
    ctrcon_(info);
}
