/* ZPOEQU: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zpoequ_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zpoequ: no-underscore C alias for Fortran-convention zpoequ_ */
void zpoequ(int *info) {
    zpoequ_(info);
}
