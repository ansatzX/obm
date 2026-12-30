#include "obm.h"
extern int gx_param_load(const char *), gx_param_text(const char *),
    gx_param_is_default(void), gx_param_get(int, double *);
extern void gx_param_reset(void);
extern const char *gx_param_error(void);
int obm_param_load(const char *path) { return gx_param_load(path); }
int obm_param_text(const char *text) { return gx_param_text(text); }
int obm_param_is_default(void) { return gx_param_is_default(); }
int obm_param_get(int z, double out[5]) { return gx_param_get(z, out); }
void obm_param_reset(void) { gx_param_reset(); }
const char *obm_param_error(void) { return gx_param_error(); }
