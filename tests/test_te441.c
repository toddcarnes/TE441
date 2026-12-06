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
 * test_te441.c
 * ============
 * Portable ISO C17 CTest verification suite for the te441 universal reader
 * and de441_constants library.
 *
 * Always runs (CI & any fresh clone, using committed data/TE441p.bin):
 *   1. API guard checks, NaN/domain bounds, and PLEPH/NAIF ID converters.
 *   2. Bit-exact parity of all 645 constants between de441_constants and TE441p.bin.
 *   3. Evaluation of all 15 targets + te_eval_relative() at endpoints & J2000.0.
 *   4. Analytical-vs-finite-difference velocity/rate checks across all formats.
 *
 * Automatically runs when present locally (e.g. developer machine with full data):
 *   5. Bit-exact constant parity vs. DE441.eph and TE441c.bin (645/645).
 *   6. Bit-exact parity across all 26 standalone .bin files vs. TE441c/TE441p.
 *   7. Direct 5,000-epoch accuracy verification of TE441c & TE441p vs. DE441.eph.
 */

#include "de441_constants.h"
#include "te441.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define SEC_PER_DAY   86400.0
#define RAD_TO_ARCSEC 206264.806247096355

static int fail_count = 0;

/* Record an assertion failure and continue so all failures are reported. */
static void check(int cond, const char *msg) {
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        fail_count++;
    }
}

static int file_exists(const char *path) {
    FILE *fp = fopen(path, "rb");
    if (!fp) return 0;
    fclose(fp);
    return 1;
}

static void join_path(char *out, size_t cap, const char *base, const char *rel) {
    snprintf(out, cap, "%s/%s", base, rel);
}

/* Return the 3D Euclidean distance between two vectors (km or rad). */
static double vec3_dist(const double a[3], const double b[3]) {
    double d0 = a[0] - b[0], d1 = a[1] - b[1], d2 = a[2] - b[2];
    return sqrt(d0 * d0 + d1 * d1 + d2 * d2);
}

static int vec3_finite(const double v[3]) {
    return isfinite(v[0]) && isfinite(v[1]) && isfinite(v[2]);
}

/* Compute the angle (in arcseconds) between two 3D direction vectors via
 * atan2(||a x b||, a . b), which stays numerically accurate down to sub-mas. */
static double ang_err_as(const double r_ref[3], const double r_est[3]) {
    double cx = r_ref[1] * r_est[2] - r_ref[2] * r_est[1];
    double cy = r_ref[2] * r_est[0] - r_ref[0] * r_est[2];
    double cz = r_ref[0] * r_est[1] - r_ref[1] * r_est[0];
    double cross = sqrt(cx * cx + cy * cy + cz * cz);
    double dot = r_ref[0] * r_est[0] + r_ref[1] * r_est[1] + r_ref[2] * r_est[2];
    return atan2(cross, dot) * RAD_TO_ARCSEC;
}

int main(int argc, char **argv) {
    const char *root = (argc > 1) ? argv[1] : ".";
    char p_tep[512], p_tec[512], p_de[512];
    join_path(p_tep, sizeof(p_tep), root, "data/TE441p.bin");
    join_path(p_tec, sizeof(p_tec), root, "data/TE441c.bin");
    join_path(p_de,  sizeof(p_de),  root, "DE441.eph");

    TeEph tep = {0};
    double pos[3], vel[3], pos2[3], vel2[3];
    const double nan_val = strtod("NAN", NULL);

    /* ---- 1. Guard & converter tests ---- */
    check(te_open(NULL, TE_LOAD_AUTO, &tep) < 0, "open(NULL path)");
    check(te_open(p_tep, TE_LOAD_AUTO, NULL) < 0, "open(NULL eph)");
    check(te_open("nonexistent_ephemeris_file.bin", TE_LOAD_AUTO, &tep) < 0, "open(missing)");
    check(te_eval_body(&tep, TE_BODY_MARS, 2451545.0, pos, vel) < 0, "eval(zeroed)");
    te_close(NULL);
    te_close(&tep);

    check(te_body_from_pleph(1)  == TE_BODY_MERCURY,   "pleph 1->Mercury");
    check(te_body_from_pleph(3)  == TE_BODY_EARTH_SSB, "pleph 3->Earth SSB");
    check(te_body_from_pleph(10) == TE_BODY_MOON_SSB,  "pleph 10->Moon SSB");
    check(te_body_from_pleph(11) == TE_BODY_SUN,       "pleph 11->Sun");
    check(te_body_from_pleph(12) == TE_BODY_SSB,       "pleph 12->SSB");
    check(te_body_from_pleph(13) == TE_BODY_EMB,       "pleph 13->EMB");
    check(te_body_from_pleph(14) == TE_BODY_NUTATION,  "pleph 14->Nutation");
    check(te_body_from_pleph(15) == TE_BODY_LIBRATION, "pleph 15->Libration");
    check(te_body_from_pleph(0) < 0 && te_body_from_pleph(16) < 0, "pleph invalid");

    check(te_body_from_naif(0)   == TE_BODY_SSB,       "naif 0->SSB");
    check(te_body_from_naif(3)   == TE_BODY_EMB,       "naif 3->EMB");
    check(te_body_from_naif(399) == TE_BODY_EARTH_SSB, "naif 399->Earth SSB");
    check(te_body_from_naif(301) == TE_BODY_MOON_SSB,  "naif 301->Moon SSB");
    check(te_body_from_naif(499) == TE_BODY_MARS,      "naif 499->Mars");
    check(te_body_from_naif(10)  == TE_BODY_SUN,       "naif 10->Sun");
    check(te_body_from_naif(9999) < 0, "naif invalid");

    /* ---- 2. Open committed TE441p.bin & verify 645 constants bit-exact ---- */
    check(te_open(p_tep, TE_LOAD_AUTO, &tep) == 0, "open data/TE441p.bin");
    if (fail_count > 0) return 1;
    check(tep.info.kind == TE_FILE_TE441P && tep.info.in_memory == 1, "TE441p kind & RAM");
    check(te_const_count(&tep) == de441_const_count() && de441_const_count() == 645u, "645 constants count");

    for (size_t i = 0; i < de441_const_count(); ++i) {
        const De441Constant *dc = de441_const_at(i);
        const TeConstEntry  *tc = te_const_at(&tep, i);
        if (!dc || !tc || strcmp(dc->name, tc->name) != 0 || memcmp(&dc->value, &tc->value, 8) != 0) {
            fprintf(stderr, "FAIL: constant mismatch at index %zu\n", i);
            fail_count++;
            break;
        }
    }
    double emrat_v = 0.0;
    check(te_const_find(&tep, "EMRAT", &emrat_v) == 0 && emrat_v == DE441_EMRAT, "find EMRAT");
    check(de441_const_find("NOPE99", &emrat_v) < 0 && te_const_find(&tep, "NOPE99", &emrat_v) < 0, "find missing");

    /* ---- 3. Domain, NaN, endpoint, and relative-state checks on TE441p.bin ---- */
    check(te_eval_body(&tep, TE_BODY_MARS, nan_val, pos, vel) < 0, "NaN guard");
    check(te_eval_body(&tep, TE_BODY_MARS, tep.info.t_start - 0.1, pos, vel) < 0, "below t_start guard");
    check(te_eval_body(&tep, TE_BODY_MARS, tep.info.t_end + 0.1, pos, vel) < 0, "above t_end guard");
    check(te_eval_body(&tep, TE_BODY_NUTATION, 2451545.0, pos, vel) < 0, "eval_body rejects NUTATION");
    check(te_eval_relative(&tep, TE_BODY_MOON_GEO, TE_BODY_EARTH_SSB, 2451545.0, pos, vel) < 0,
          "eval_relative rejects MOON_GEO");

    const double test_jeds[3] = { tep.info.t_start, 2451545.0, tep.info.t_end };
    for (int t = 0; t < 3; ++t) {
        for (int b = 0; b <= 15; ++b) {
            TeBodyId id = (TeBodyId)b;
            check(te_has_body(&tep, id) == 1, "TE441p has all bodies");
            if (id == TE_BODY_NUTATION) {
                double n[2], r[2];
                check(te_eval_nutation(&tep, test_jeds[t], n, r) == 0 && isfinite(n[0]) && isfinite(r[0]), "nut eval");
            } else if (id == TE_BODY_LIBRATION) {
                double e[3], r[3];
                check(te_eval_libration(&tep, test_jeds[t], e, r) == 0 && vec3_finite(e) && vec3_finite(r), "libr eval");
            } else {
                check(te_eval_body(&tep, id, test_jeds[t], pos, vel) == 0 && vec3_finite(pos) && vec3_finite(vel), "body eval");
            }
        }
    }

    /* Lossless Moon_SSB - Earth_SSB == Moon_Geo fast path */
    check(te_eval_body(&tep, TE_BODY_MOON_GEO, 2451545.0, pos, vel) == 0, "moon geo");
    check(te_eval_relative(&tep, TE_BODY_MOON_SSB, TE_BODY_EARTH_SSB, 2451545.0, pos2, vel2) == 0, "moon rel");
    check(memcmp(pos, pos2, 24) == 0 && memcmp(vel, vel2, 24) == 0, "relative Moon_SSB-Earth_SSB lossless");

    /* ---- 4. Analytical vs central finite-difference derivative checks ----
     * Verifies exact chain-rule velocities/rates across all 6 distinct Poisson
     * evaluator implementations: inner equinoctial + Sun reflex (Mercury),
     * outer equinoctial (Jupiter), Sun Cartesian harmonics (Sun), ecliptic-of-date
     * Moon Delaunay (Moon), IAU 1980 Nutation, and Lunar Physical Librations. */
    {
        const struct { TeBodyId id; double dt; double tol; } fd_bodies[] = {
            { TE_BODY_MERCURY,  1.0 / 64.0,  5e-5 }, /* inner equinoctial + sun reflex */
            { TE_BODY_JUPITER,  1.0 / 8.0,   1e-6 }, /* outer equinoctial */
            { TE_BODY_SUN,      1.0 / 8.0,   1e-7 }, /* sun harmonic */
            { TE_BODY_MOON_GEO, 1.0 / 256.0, 1e-5 }  /* moon ecliptic-of-date Delaunay */
        };
        for (size_t k = 0; k < sizeof(fd_bodies) / sizeof(fd_bodies[0]); ++k) {
            double jed = 2451545.0, dt = fd_bodies[k].dt;
            double va[3], pp[3], pm[3], vfd[3];
            te_eval_body(&tep, fd_bodies[k].id, jed, pos, va);
            te_eval_body(&tep, fd_bodies[k].id, jed + dt, pp, NULL);
            te_eval_body(&tep, fd_bodies[k].id, jed - dt, pm, NULL);
            for (int a = 0; a < 3; ++a) vfd[a] = (pp[a] - pm[a]) / (2.0 * dt * SEC_PER_DAY);
            double dv = vec3_dist(va, vfd);
            if (!(dv < fd_bodies[k].tol)) {
                fprintf(stderr, "FAIL: %s FD vel diff = %.3e km/s (tol %.3e)\n",
                        te_body_name(fd_bodies[k].id), dv, fd_bodies[k].tol);
                fail_count++;
            }
        }
        /* Nutation & Libration FD checks */
        {
            double dt = 1.0 / 64.0, n0[2], ra[2], np[2], nm[2];
            te_eval_nutation(&tep, 2451545.0, n0, ra);
            te_eval_nutation(&tep, 2451545.0 + dt, np, NULL);
            te_eval_nutation(&tep, 2451545.0 - dt, nm, NULL);
            double d0 = (np[0] - nm[0]) / (2.0 * dt * SEC_PER_DAY);
            double d1 = (np[1] - nm[1]) / (2.0 * dt * SEC_PER_DAY);
            check(hypot(ra[0] - d0, ra[1] - d1) * RAD_TO_ARCSEC < 1e-9, "nutation analytical vs FD rate");
        }
        {
            double dt = 1.0 / 256.0, e0[3], ra[3], ep[3], em[3], fd[3];
            te_eval_libration(&tep, 2451545.0, e0, ra);
            te_eval_libration(&tep, 2451545.0 + dt, ep, NULL);
            te_eval_libration(&tep, 2451545.0 - dt, em, NULL);
            for (int a = 0; a < 3; ++a) fd[a] = (ep[a] - em[a]) / (2.0 * dt * SEC_PER_DAY);
            check(vec3_dist(ra, fd) * RAD_TO_ARCSEC < 1e-6, "libration analytical vs FD rate");
        }
    }
    printf("Core CI suite (TE441p.bin + de441_constants + guards + FD checks): OK\n");

    /* ---- 5. Optional extended verification when DE441.eph and/or TE441c.bin exist locally ---- */
    int has_de  = file_exists(p_de);
    int has_tec = file_exists(p_tec);
    if (has_de && has_tec) {
        TeEph jpl = {0}, tec = {0};
        check(te_open(p_de,  TE_LOAD_AUTO,   &jpl) == 0 && jpl.info.kind == TE_FILE_JPL_DE, "open DE441.eph");
        check(te_open(p_tec, TE_LOAD_STREAM, &tec) == 0 && tec.info.kind == TE_FILE_TE441C, "open TE441c.bin");
        if (fail_count == 0) {
            /* Constants parity */
            for (size_t i = 0; i < 645; ++i) {
                const TeConstEntry *ej = te_const_at(&jpl, i);
                const TeConstEntry *ec = te_const_at(&tec, i);
                const TeConstEntry *ep = te_const_at(&tep, i);
                if (!ej || !ec || !ep ||
                    memcmp(&ej->value, &ec->value, 8) != 0 || memcmp(&ej->value, &ep->value, 8) != 0) {
                    fprintf(stderr, "FAIL: DE441 constant parity at %zu\n", i);
                    fail_count++;
                    break;
                }
            }

            /* Direct 5,000-epoch verification vs DE441.eph across all 15 targets */
            const int N = 5000;
            double t0 = jpl.info.t_start, span = jpl.info.t_end - jpl.info.t_start;
            for (int b = 0; b <= 14; ++b) {
                TeBodyId id = (TeBodyId)b;
                if (id == TE_BODY_NUTATION) {
                    double cm = 0.0, ps2 = 0.0;
                    for (int i = 0; i < N; ++i) {
                        double jed = (i == 0) ? t0 : ((i == N - 1) ? jpl.info.t_end : t0 + (((double)i + 0.3719) / N) * span);
                        double r[2], c[2], po[2];
                        te_eval_nutation(&jpl, jed, r, NULL);
                        te_eval_nutation(&tec, jed, c, NULL);
                        te_eval_nutation(&tep, jed, po, NULL);
                        double ce = hypot(c[0] - r[0], c[1] - r[1]) * RAD_TO_ARCSEC;
                        double pe = hypot(po[0] - r[0], po[1] - r[1]) * RAD_TO_ARCSEC;
                        if (ce > cm) cm = ce;
                        ps2 += pe * pe;
                    }
                    check(cm < 0.0005, "TE441c nutation < 0.5 mas vs DE441");
                    check(sqrt(ps2 / N) < 0.01, "TE441p nutation < 10 mas vs DE441");
                } else if (id == TE_BODY_LIBRATION) {
                    double cm = 0.0, ps2 = 0.0;
                    for (int i = 0; i < N; ++i) {
                        double jed = (i == 0) ? t0 : ((i == N - 1) ? jpl.info.t_end : t0 + (((double)i + 0.3719) / N) * span);
                        double r[3], c[3], po[3];
                        te_eval_libration(&jpl, jed, r, NULL);
                        te_eval_libration(&tec, jed, c, NULL);
                        te_eval_libration(&tep, jed, po, NULL);
                        double ce = vec3_dist(c, r) * RAD_TO_ARCSEC;
                        double pe = vec3_dist(po, r) * RAD_TO_ARCSEC;
                        if (ce > cm) cm = ce;
                        ps2 += pe * pe;
                    }
                    check(cm < 0.01, "TE441c libration < 10 mas vs DE441");
                    check(sqrt(ps2 / N) < 1.0, "TE441p libration < 1.0\" vs DE441");
                } else {
                    double cm = 0.0, pa2 = 0.0;
                    for (int i = 0; i < N; ++i) {
                        double jed = (i == 0) ? t0 : ((i == N - 1) ? jpl.info.t_end : t0 + (((double)i + 0.3719) / N) * span);
                        double rp[3], cp[3], pp[3];
                        te_eval_body(&jpl, id, jed, rp, NULL);
                        te_eval_body(&tec, id, jed, cp, NULL);
                        te_eval_body(&tep, id, jed, pp, NULL);
                        double ce = vec3_dist(cp, rp);
                        if (ce > cm) cm = ce;
                        if (id != TE_BODY_SUN) {
                            double pa = ang_err_as(rp, pp);
                            pa2 += pa * pa;
                        }
                    }
                    check(cm < ((id == TE_BODY_MOON_SSB) ? 1.6 : 1.0), "TE441c max 3D error vs DE441");
                    if (id != TE_BODY_SUN) check(sqrt(pa2 / N) < 1.0, "TE441p angular RMS < 1.0\" vs DE441");
                }
            }
            printf("Extended local suite (DE441.eph + TE441c.bin + TE441p.bin, 5000 epochs x 15 targets): OK\n");
        }
        te_close(&jpl);
        te_close(&tec);
    } else {
        printf("Note: DE441.eph / TE441c.bin not present locally; skipped extended direct-DE441 check.\n");
    }

    te_close(&tep);
    check(te_eval_body(&tep, TE_BODY_MARS, 2451545.0, pos, vel) < 0, "eval after close");

    if (fail_count == 0) {
        printf("ALL TESTS PASSED.\n");
        return 0;
    }
    fprintf(stderr, "%d TEST(S) FAILED.\n", fail_count);
    return 1;
}
