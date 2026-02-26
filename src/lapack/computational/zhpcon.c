/* ZHPCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zhpcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zhpcon: no-underscore C alias for Fortran-convention zhpcon_ */
void zhpcon(int *info) {
    zhpcon_(info);
}
