/* DPPCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dppcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dppcon: no-underscore C alias for Fortran-convention dppcon_ */
void dppcon(int *info) {
    dppcon_(info);
}
