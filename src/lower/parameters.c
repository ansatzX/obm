// SPDX-License-Identifier: LGPL-3.0-or-later
#define _GNU_SOURCE
#include "response.h"
#include <ctype.h>
#include <math.h>
#include <dlfcn.h>
#include <errno.h>
#include <locale.h>
#include <stddef.h>
#include <stdio.h>
#include <sys/stat.h>

typedef struct {
  const char *key;
  size_t offset;
  int count;
  enum { REAL, POSITIVE, UNIT, NONNEGATIVE, FIXED, RESERVED } kind;
} Field;
#include "defaults.inc"
#define COUNT(x) (sizeof(x) / sizeof(*(x)))
_Thread_local const Parameters *gx_current = &defaults;
static _Thread_local Parameters active;
static _Thread_local char message[512];
extern void gx_batch_thermal(int);
extern void gx_aescache(int), gx_excache(int), dcache(const G *);

static void activate(const Parameters *p) {
  gx_aescache(0);
  gx_excache(0);
  dcache(NULL);
  gx_batch_thermal(0);
  release_response();
  gx_current = p;
  message[0] = 0;
}
void gx_param_reset(void) { activate(&defaults); }
const char *gx_param_error(void) { return message; }
int gx_param_is_default(void) {
  return !memcmp(&defaults, gx_current, sizeof defaults);
}
double gx_param_ax(void) { return gx_current->obm_ax; }
int gx_srobm(void) { return gx_current->obm_two_body; }
double gx_sr_omega(void) { return gx_current->exchange_omega; }
int gx_ci_solver(void) { return gx_current->obm_ci_solver; }
/* W = weight / r_eff. chain multiplies the MNOK radial derivative. */
void gx_sr_kernel(int n, const double *r, double *weight, double *chain) {
  const double omega = gx_current->exchange_omega;
  const double beta = gx_current->exchange_lrscale;
  for (int i = 0; i < n; ++i) {
    double x = omega * r[i];
    weight[i] = gx_current->exchange_frscale + beta * erf(x);
    chain[i] = weight[i] - 2 * beta * x * exp(-x*x) / sqrt(acos(-1.0));
  }
}
int gx_pairing(void) { return gx_current->obm_selector; }
int gx_param_get(int z, double *out) {
  if (!out || z < 1 || z > 103)
    return -1;
  const Parameters *p = gx_current;
  double gam = p->atom_obm_gam[z], scale = p->atom_obm_s1c_scale[z];
  if (!gam)
    gam = elem[z].gam;
  if (!scale)
    scale = p->obm_s1c_scale;
  out[0] = p->obm_ax;
  out[1] = p->obm_etemp;
  out[2] = p->obm_etemp_retry;
  out[3] = gam * scale;
  out[4] = gam * p->obm_gamma_scale;
  return 0;
}
static int fail(int line, const char *why, const char *name) {
  snprintf(message, sizeof message, "line %d: %s: %.400s", line, why,
           name ? name : "");
  return -1;
}
static char *skip(char *s) { return s + strspn(s, " \t\r"); }
static char *trim(char *s) {
  s = skip(s);
  size_t n = strlen(s);
  while (n && strchr(" \t\r", s[n - 1]))
    s[--n] = 0;
  return s;
}
static int compare_field(const void *key, const void *item) {
  return strcmp(key, ((const Field *)item)->key);
}
// Decimal subset only. strtod alone also accepts hex, infinities and NaNs.
static char *number(char *s, double *v, locale_t locale, int integer) {
  char *p = s;
  if (*p == '-' || *p == '+')
    p++;
  if (!isdigit((unsigned char)*p) ||
      (*p == '0' && isdigit((unsigned char)p[1])))
    return NULL;
  p += strspn(p, "0123456789");
  if (!integer && *p == '.') {
    p++;
    if (!isdigit((unsigned char)*p))
      return NULL;
    p += strspn(p, "0123456789");
  }
  if (!integer && (*p == 'e' || *p == 'E')) {
    p++;
    if (*p == '-' || *p == '+')
      p++;
    if (!isdigit((unsigned char)*p))
      return NULL;
    p += strspn(p, "0123456789");
  }
  char *end;
  errno = 0;
  *v = strtod_l(s, &end, locale);
  return !errno && isfinite(*v) && end == p ? skip(p) : NULL;
}
static int assign(Parameters *dst, const Field *f, char *s, locale_t locale) {
  unsigned char *ptr = (unsigned char *)dst + f->offset;
  if (f->count) {
    if (*s != '[')
      return -1;
    s = skip(s + 1);
  }
  for (int i = 0; i < (f->count ? f->count : 1); i++) {
    if (i) {
      if (*s != ',')
        return -1;
      s = skip(s + 1);
    }
    double x;
    s = number(s, &x, locale, f->kind == FIXED);
    if (!s)
      return -1;
    if (f->kind == FIXED) {
      if (x != ((int *)ptr)[i])
        return -1;
    } else {
      double *value = (double *)ptr + i;
      if ((f->kind == RESERVED && x != *value) ||
          (f->kind == POSITIVE && x <= 0) ||
          (f->kind == NONNEGATIVE && x < 0) ||
          (f->kind == UNIT && (x < 0 || x > 1)))
        return -1;
      *value = x;
    }
  }
  if (f->count) {
    if (*s == ',')
      s = skip(s + 1);
    if (*s != ']')
      return -1;
    s = skip(s + 1);
  }
  return *s ? -1 : 0;
}
static int parse(Parameters *dst, char *buf, locale_t locale) {
  int selector_seen = 0, solver_seen = 0, kernel_seen = 0;
  unsigned char seen[COUNT(fields)] = {0}, groups[COUNT(sections)] = {0},
                meta[3] = {0};
  int line = 0;
  const char *group = NULL;
  for (char *row; (row = strsep(&buf, "\n"));) {
    line++;
    row[strcspn(row, "#")] = 0;
    char *s = trim(row);
    if (!*s)
      continue;
    if (*s == '[') {
      char *end = strchr(s, ']');
      if (!end || end[1])
        return fail(line, "invalid section", s);
      *end = 0;
      s = trim(s + 1);
      char *last = strrchr(s, '.');
      if (last && (last[1] == '"' || last[1] == '\'')) {
        char *close = strchr(last + 2, last[1]);
        if (!close || close[1])
          return fail(line, "invalid quotes", s);
        *close = 0;
        memmove(last + 1, last + 2, strlen(last + 2) + 1);
      }
      size_t i = 0;
      while (i < COUNT(sections) && strcmp(s, sections[i]))
        i++;
      if (i == COUNT(sections))
        return fail(line, "unknown section", s);
      if (groups[i]++)
        return fail(line, "duplicate section", s);
      group = sections[i];
      continue;
    }
    char *eq = strchr(s, '=');
    if (!eq || !group)
      return fail(line, "expected section and assignment", s);
    *eq = 0;
    char *key = trim(s), *val = trim(eq + 1);
    if (!strcmp(group, "meta")) {
      int i = !strcmp(key, "name")      ? 0
              : !strcmp(key, "version") ? 1
              : !strcmp(key, "format")  ? 2
                                        : 3;
      if (i == 3 || meta[i]++ || strcmp(val, i ? "1" : "\"OBM1\""))
        return fail(line, "invalid metadata", key);
      continue;
    }
    char full[160];
    if (strchr(key, '.') ||
        snprintf(full, sizeof full, "%s.%s", group, key) >= (int)sizeof full)
      return fail(line, "invalid key", key);
    if (!strcmp(full, "obm.active_selector")) {
      if (selector_seen++)
        return fail(line, "duplicate key", full);
      if (!strcmp(val, "\"mokit\"") || !strcmp(val, "'mokit'"))
        dst->obm_selector = 1;
      else if (!strcmp(val, "\"canonical\"") || !strcmp(val, "'canonical'"))
        dst->obm_selector = 0;
      else
        return fail(line, "expected canonical or mokit", full);
      continue;
    }
    if (!strcmp(full, "obm.ci_solver")) {
      if (solver_seen++)
        return fail(line, "duplicate key", full);
      if (!strcmp(val, "\"auto\"") || !strcmp(val, "'auto'"))
        dst->obm_ci_solver = 0;
      else if (!strcmp(val, "\"dense\"") || !strcmp(val, "'dense'"))
        dst->obm_ci_solver = 1;
      else if (!strcmp(val, "\"davidson\"") || !strcmp(val, "'davidson'"))
        dst->obm_ci_solver = 2;
      else
        return fail(line, "invalid ci_solver", full);
      continue;
    }
    if (!strcmp(full, "obm.two_body")) {
      if (kernel_seen++)
        return fail(line, "duplicate key", full);
      if (!strcmp(val, "\"full\"") || !strcmp(val, "'full'"))
        dst->obm_two_body = 0;
      else if (!strcmp(val, "\"srobm\"") || !strcmp(val, "'srobm'"))
        dst->obm_two_body = 1;
      else
        return fail(line, "invalid two_body", full);
      continue;
    }
    const Field *f =
        bsearch(full, fields, COUNT(fields), sizeof(Field), compare_field);
    if (!f)
      return fail(line, "unknown key", full);
    if (seen[f - fields]++)
      return fail(line, "duplicate key", full);
    if (assign(dst, f, val, locale))
      return fail(line, "invalid value, dimensions or fixed field", full);
  }
  return 0;
}
static int load_buffer(char *buf) {
  Parameters *p = malloc(sizeof *p);
  locale_t locale = newlocale(LC_NUMERIC_MASK, "C", NULL);
  int rc;
  if (!p || !locale || !buf)
    rc = fail(0, "allocation failure", "");
  else {
    memcpy(p, &defaults, sizeof defaults);
    rc = parse(p, buf, locale);
    if (!rc) {
      memcpy(&active, p, sizeof active);
      activate(&active);
    }
  }
  if (locale)
    freelocale(locale);
  free(buf);
  free(p);
  return rc;
}
int gx_param_text(const char *s) {
  return s ? load_buffer(strdup(s)) : fail(0, "null input", "");
}
static int read_file(const char *path, int optional) {
  FILE *fp = fopen(path, "rb");
  if (!fp)
    return optional && errno == ENOENT ? 1 : fail(0, strerror(errno), path);
  struct stat st;
  if (fstat(fileno(fp), &st) || !S_ISREG(st.st_mode) ||
      st.st_size > 16 * 1024 * 1024) {
    fclose(fp);
    return fail(0, "expected regular file up to 16 MiB", path);
  }
  size_t n = st.st_size;
  char *buf = malloc(n + 1);
  int ok = buf && fread(buf, 1, n, fp) == n && !memchr(buf, 0, n) &&
           fgetc(fp) == EOF && !ferror(fp);
  fclose(fp);
  if (!ok) {
    free(buf);
    return fail(0, "invalid or unreadable file", path);
  }
  buf[n] = 0;
  return load_buffer(buf);
}
static int search(const char *dir, const char *sub) {
  char *path = NULL;
  if (asprintf(&path, "%s/%s/obm1.toml", dir, sub) < 0)
    return fail(0, "allocation failure", "");
  int rc = read_file(path, 1);
  free(path);
  return rc;
}
int gx_param_load(const char *path) {
  if (path)
    return read_file(path, 0);
  const char *file = getenv("OBM_PARAM_FILE");
  if (file && *file)
    return read_file(file, 0);
  const char *paths = getenv("OBM_PARAM_PATH");
  if (paths) {
    char *dirs = strdup(paths), *cur = dirs, *dir;
    if (!dirs)
      return fail(0, "allocation failure", "");
    while ((dir = strsep(&cur, ":"))) {
      if (!*dir)
        continue;
      int rc = search(dir, ".");
      if (rc != 1) {
        free(dirs);
        return rc;
      }
    }
    free(dirs);
  }
  Dl_info info;
  if (dladdr(&defaults, &info)) {
    char *dir = realpath(info.dli_fname, NULL);
    if (dir) {
      char *slash = strrchr(dir, '/');
      if (slash)
        *slash = 0;
      int rc = search(dir, OBM_PARAM_DIR);
      if (rc == 1)
        rc = search(dir, "obm-source-params");
      if (rc == 1)
        rc = search(dir, "params");
      free(dir);
      if (rc != 1)
        return rc;
    }
  }
  gx_param_reset();
  return 0;
}
