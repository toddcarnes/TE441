/*
 * SPDX-License-Identifier: MIT
 *
 * MIT License
 *
 * Copyright (c) 2026 Todd Carnes
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */

/*
 * demo.c
 * ======
 * Minimal command-line example demonstrating the universal `te441` reader API.
 *
 * Usage:
 *   te441_demo <ephem_file> [reference_file] [jed]
 *
 * Opens any supported ephemeris file (TE441p.bin, TE441c.bin, official JPL
 * DE441.eph, or any standalone per-body .bin), prints a summary of every
 * mounted target at `jed` (default: J2000.0 = 2451545.0 TDB), and optionally
 * compares every shared target against a second reference ephemeris file.
 */

#include "te441.h"

#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define RAD_TO_ARCSEC 206264.806247096355

/* Print file metadata and evaluate every mounted target (0..14) at `jed`.
 * Returns 0 if every mounted target evaluated cleanly, or 1 if any failed. */
static int print_summary(TeEph *eph, const char *label, double jed) {
    int had_error = 0;
    printf("=== %s [%s, %s] ===\n",
           label, te_file_kind_name(eph->info.kind),
           eph->info.in_memory ? "RAM" : "STREAM");
    printf("  Span      : JED %.2f to %.2f (TDB)\n", eph->info.t_start, eph->info.t_end);
    printf("  Constants : %zu (AU=%.15g, EMRAT=%.16f)\n",
           te_const_count(eph), eph->info.au_km, eph->info.emrat);

    for (int b = 0; b <= 14; ++b) {
        TeBodyId id = (TeBodyId)b;
        if (!te_has_body(eph, id)) continue;
        if (id == TE_BODY_NUTATION) {
            double nut[2], rate[2];
            int rc = te_eval_nutation(eph, jed, nut, rate);
            if (rc == 0) {
                printf("  %-14s: dpsi=%+.6f\"  deps=%+.6f\"\n",
                       te_body_name(id), nut[0] * RAD_TO_ARCSEC, nut[1] * RAD_TO_ARCSEC);
            } else {
                fprintf(stderr, "  %-14s: (eval failed: %s, rc=%d)\n",
                        te_body_name(id), te_status_name(rc), rc);
                had_error = 1;
            }
        } else if (id == TE_BODY_LIBRATION) {
            double eul[3], rate[3];
            int rc = te_eval_libration(eph, jed, eul, rate);
            if (rc == 0) {
                printf("  %-14s: phi=%+.8f  theta=%+.8f  psi=%+.6f rad\n",
                       te_body_name(id), eul[0], eul[1], eul[2]);
            } else {
                fprintf(stderr, "  %-14s: (eval failed: %s, rc=%d)\n",
                        te_body_name(id), te_status_name(rc), rc);
                had_error = 1;
            }
        } else {
            double p[3], v[3];
            int rc = te_eval_body(eph, id, jed, p, v);
            if (rc == 0) {
                printf("  %-14s: pos=(%15.3f, %15.3f, %15.3f) km\n",
                       te_body_name(id), p[0], p[1], p[2]);
            } else {
                fprintf(stderr, "  %-14s: (eval failed: %s, rc=%d)\n",
                        te_body_name(id), te_status_name(rc), rc);
                had_error = 1;
            }
        }
    }
    return had_error;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "Usage: te441_demo <ephem_file> [reference_file] [jed]\n");
        return 1;
    }

    const char *path1 = argv[1];
    const char *path2 = (argc >= 3) ? argv[2] : NULL;
    double jed = 2451545.0;
    if (argc >= 4) {
        char *endptr = NULL;
        errno = 0;
        jed = strtod(argv[3], &endptr);
        if (endptr == argv[3] || *endptr != '\0' || errno == ERANGE || !isfinite(jed)) {
            fprintf(stderr, "Invalid JED value: %s\n", argv[3]);
            return 1;
        }
    }

    /* Open primary ephemeris (TE_LOAD_AUTO uses RAM for <= 64 MB, streams larger files) */
    TeEph e1;
    int rc = te_open(path1, TE_LOAD_AUTO, &e1);
    if (rc != TE_OK) {
        fprintf(stderr, "Failed to open %s: %s (rc=%d)\n", path1, te_status_name(rc), rc);
        return 1;
    }
    int exit_code = print_summary(&e1, path1, jed);

    /* Optional side-by-side comparison against a second ephemeris (e.g. DE441.eph) */
    if (path2) {
        TeEph e2;
        rc = te_open(path2, TE_LOAD_AUTO, &e2);
        if (rc != TE_OK) {
            fprintf(stderr, "Failed to open %s: %s (rc=%d)\n", path2, te_status_name(rc), rc);
            te_close(&e1);
            return 1;
        }
        printf("\n=== Comparison at JED %.2f: %s vs %s ===\n", jed, path1, path2);
        for (int b = 0; b <= 14; ++b) {
            TeBodyId id = (TeBodyId)b;
            if (!te_has_body(&e1, id) || !te_has_body(&e2, id)) continue;
            if (id == TE_BODY_NUTATION) {
                double a[2], b2[2];
                int rc1 = te_eval_nutation(&e1, jed, a, NULL);
                int rc2 = te_eval_nutation(&e2, jed, b2, NULL);
                if (rc1 == TE_OK && rc2 == TE_OK) {
                    printf("  %-14s: delta = %.6f\"\n",
                           te_body_name(id), hypot(a[0] - b2[0], a[1] - b2[1]) * RAD_TO_ARCSEC);
                } else {
                    fprintf(stderr, "  %-14s: (compare failed: rc1=%d [%s], rc2=%d [%s])\n",
                            te_body_name(id), rc1, te_status_name(rc1), rc2, te_status_name(rc2));
                    exit_code = 1;
                }
            } else if (id == TE_BODY_LIBRATION) {
                double a[3], b2[3];
                int rc1 = te_eval_libration(&e1, jed, a, NULL);
                int rc2 = te_eval_libration(&e2, jed, b2, NULL);
                if (rc1 == TE_OK && rc2 == TE_OK) {
                    double d = sqrt((a[0]-b2[0])*(a[0]-b2[0]) + (a[1]-b2[1])*(a[1]-b2[1]) + (a[2]-b2[2])*(a[2]-b2[2])) * RAD_TO_ARCSEC;
                    printf("  %-14s: delta = %.6f\"\n", te_body_name(id), d);
                } else {
                    fprintf(stderr, "  %-14s: (compare failed: rc1=%d [%s], rc2=%d [%s])\n",
                            te_body_name(id), rc1, te_status_name(rc1), rc2, te_status_name(rc2));
                    exit_code = 1;
                }
            } else {
                double p1[3], p2[3];
                int rc1 = te_eval_body(&e1, id, jed, p1, NULL);
                int rc2 = te_eval_body(&e2, id, jed, p2, NULL);
                if (rc1 == TE_OK && rc2 == TE_OK) {
                    double dp = sqrt((p1[0]-p2[0])*(p1[0]-p2[0]) + (p1[1]-p2[1])*(p1[1]-p2[1]) + (p1[2]-p2[2])*(p1[2]-p2[2]));
                    printf("  %-14s: delta_pos = %.6f km\n", te_body_name(id), dp);
                } else {
                    fprintf(stderr, "  %-14s: (compare failed: rc1=%d [%s], rc2=%d [%s])\n",
                            te_body_name(id), rc1, te_status_name(rc1), rc2, te_status_name(rc2));
                    exit_code = 1;
                }
            }
        }
        te_close(&e2);
    }

    te_close(&e1);
    return exit_code;
}
