#include "output.h"

FILE *open_output(const char *prefix, const char *suffix, const char *mode) {
    char path[4096];
    int n = snprintf(path, sizeof path, "%s%s", prefix, suffix);
    if (n < 0 || (size_t)n >= sizeof path) {
        fputs("Output path too long\n", stderr);
        return NULL;
    }
    FILE *f = fopen(path, mode);
    if (!f)
        perror(path);
    return f;
}

bool close_output(FILE *f) {
    if (!f)
        return true;
    bool ok = !ferror(f);
    if (fclose(f) != 0)
        ok = false;
    if (!ok)
        fputs("Output write failed\n", stderr);
    return ok;
}
