/* SGEBAK: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void sgebak_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sgebak: no-underscore C alias for Fortran-convention sgebak_ */
void sgebak(int *info) {
    sgebak_(info);
}
