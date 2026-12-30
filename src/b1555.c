#include "b1555.h"
#include <stdio.h>
#include <stdlib.h>

int main(int argc, char **argv) {
    if (argc > 2) {
        fprintf(stderr, "Usage: %s [output-prefix]\n", argv[0]);
        return EXIT_FAILURE;
    }
    const char *prefix = argc == 2 ? argv[1] : "b1555";
    Model pub = table4_model();
    Model refit;
    Evaluation p, e;
    int iterations;
    if (!evaluate_model(pub, &p) || !fit_model(pub, &refit, &e, &iterations)) {
        fputs("Model calculation or fit failed\n", stderr);
        return EXIT_FAILURE;
    }
    return write_report(prefix, pub, p, refit, e, iterations) ? EXIT_SUCCESS : EXIT_FAILURE;
}
