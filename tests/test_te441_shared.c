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
 * test_te441_shared.c
 * ===================
 * Public ABI verification suite linked strictly against te441::te441_shared
 * and te441::de441_constants_shared. Exercises every exported symbol from
 * include/te441.h and include/de441_constants.h without touching any internal
 * headers.
 */

#include "de441_constants.h"
#include "te441.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int fail_count = 0;

static void check(int cond, const char *msg) {
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        fail_count++;
    }
}

static unsigned char *read_file_all(const char *path, size_t *out_len) {
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    if (fseek(fp, 0, SEEK_END) != 0) {
        fclose(fp);
        return NULL;
    }
    long sz = ftell(fp);
    if (sz <= 0 || fseek(fp, 0, SEEK_SET) != 0) {
        fclose(fp);
        return NULL;
    }
    unsigned char *buf = (unsigned char *)malloc((size_t)sz);
    if (!buf) {
        fclose(fp);
        return NULL;
    }
    if (fread(buf, 1, (size_t)sz, fp) != (size_t)sz) {
        free(buf);
        fclose(fp);
        return NULL;
    }
    fclose(fp);
    *out_len = (size_t)sz;
    return buf;
}

int main(int argc, char **argv) {
    const char *repo_root = (argc > 1 && argv[1] && argv[1][0] != '\0') ? argv[1] : ".";
    char tep_path[1024];
    snprintf(tep_path, sizeof(tep_path), "%s/data/TE441p.bin", repo_root);

    /* 1. Exercise te_open() on TE441p.bin */
    TeEph eph = {0};
    int rc = te_open(tep_path, TE_LOAD_AUTO, &eph);
    check(rc == TE_OK, "te_open(TE441p.bin) succeeds");
    check(eph.info.kind == TE_FILE_TE441P, "file kind is TE_FILE_TE441P");
    check(te_has_body(&eph, TE_BODY_MARS) != 0, "te_has_body(MARS)");
    check(te_has_body(&eph, TE_BODY_EARTH_SSB) != 0, "te_has_body(EARTH_SSB)");
    check(te_has_body(&eph, TE_BODY_NUTATION) != 0, "te_has_body(NUTATION)");
    check(te_has_body(&eph, TE_BODY_LIBRATION) != 0, "te_has_body(LIBRATION)");

    /* 2. Exercise te_eval_body(), te_eval_relative(), te_eval_nutation(), te_eval_libration() */
    const double j2000 = 2451545.0;
    double pos[3] = {0}, vel[3] = {0};
    double rel_pos[3] = {0}, rel_vel[3] = {0};
    double nut[2] = {0}, nut_rate[2] = {0};
    double lib[3] = {0}, lib_rate[3] = {0};

    check(te_eval_body(&eph, TE_BODY_MARS, j2000, pos, vel) == TE_OK, "te_eval_body(MARS)");
    check(isfinite(pos[0]) && isfinite(pos[1]) && isfinite(pos[2]), "Mars pos finite");
    check(isfinite(vel[0]) && isfinite(vel[1]) && isfinite(vel[2]), "Mars vel finite");

    check(te_eval_relative(&eph, TE_BODY_MARS, TE_BODY_EARTH_SSB, j2000, rel_pos, rel_vel) == TE_OK,
          "te_eval_relative(MARS, EARTH_SSB)");
    check(isfinite(rel_pos[0]) && isfinite(rel_pos[1]) && isfinite(rel_pos[2]), "Mars geo pos finite");
    check(isfinite(rel_vel[0]) && isfinite(rel_vel[1]) && isfinite(rel_vel[2]), "Mars geo vel finite");

    check(te_eval_nutation(&eph, j2000, nut, nut_rate) == TE_OK, "te_eval_nutation()");
    check(isfinite(nut[0]) && isfinite(nut[1]) && isfinite(nut_rate[0]) && isfinite(nut_rate[1]),
          "Nutation values finite");

    check(te_eval_libration(&eph, j2000, lib, lib_rate) == TE_OK, "te_eval_libration()");
    check(isfinite(lib[0]) && isfinite(lib[1]) && isfinite(lib[2]), "Libration angles finite");
    check(isfinite(lib_rate[0]) && isfinite(lib_rate[1]) && isfinite(lib_rate[2]),
          "Libration rates finite");

    /* 3. Exercise te_open_memory() and verify identical output */
    size_t file_len = 0;
    unsigned char *buf = read_file_all(tep_path, &file_len);
    check(buf != NULL && file_len > 0, "read TE441p.bin into memory");
    if (buf) {
        TeEph mem_eph = {0};
        check(te_open_memory(buf, file_len, TE_LOAD_MEMORY, &mem_eph) == TE_OK,
              "te_open_memory(TE441p.bin) succeeds");
        free(buf); /* safe to free because TE_LOAD_MEMORY copied payload */

        double mem_pos[3] = {0}, mem_vel[3] = {0};
        check(te_eval_relative(&mem_eph, TE_BODY_MARS, TE_BODY_EARTH_SSB, j2000, mem_pos, mem_vel) == TE_OK,
              "te_eval_relative() on memory handle");
        check(memcmp(rel_pos, mem_pos, sizeof(rel_pos)) == 0 &&
              memcmp(rel_vel, mem_vel, sizeof(rel_vel)) == 0,
              "te_open_memory() matches te_open() bit-for-bit");
        te_close(&mem_eph);
    }

    /* 4. Exercise constants APIs on both te441_shared and de441_constants_shared */
    size_t n_te = te_const_count(&eph);
    size_t n_c  = de441_const_count();
    check(n_te == DE441_NCON && n_c == DE441_NCON, "constant count == 645 on both shared libs");
    for (size_t i = 0; i < n_c && i < n_te; ++i) {
        const TeConstEntry *te_e = te_const_at(&eph, i);
        const De441Constant *c_e = de441_const_at(i);
        if (!te_e || !c_e || strcmp(te_e->name, c_e->name) != 0 || te_e->value != c_e->value) {
            check(0, "constant table parity mismatch");
            break;
        }
    }

    double au_te = 0.0, au_c = 0.0;
    check(te_const_find(&eph, "AU", &au_te) == TE_OK, "te_const_find(AU)");
    check(de441_const_find("AU", &au_c) == 0, "de441_const_find(AU)");
    check(au_te == au_c && au_te == DE441_CONST_AU, "AU matches across shared libs");

    /* 5. Exercise ID converters and diagnostic name helpers */
    check(te_body_from_pleph(4) == TE_BODY_MARS, "te_body_from_pleph(4) == MARS");
    check(te_body_from_naif(499) == TE_BODY_MARS, "te_body_from_naif(499) == MARS");
    check(te_body_name(TE_BODY_MARS) != NULL && te_body_name(TE_BODY_MARS)[0] != '\0',
          "te_body_name(MARS) non-empty");
    check(te_file_kind_name(TE_FILE_TE441P) != NULL && te_file_kind_name(TE_FILE_TE441P)[0] != '\0',
          "te_file_kind_name(TE_FILE_TE441P) non-empty");
    check(te_status_name(TE_OK) != NULL && te_status_name(TE_OK)[0] != '\0',
          "te_status_name(TE_OK) non-empty");

    te_close(&eph);

    if (fail_count > 0) {
        fprintf(stderr, "test_te441_shared: %d failure(s)\n", fail_count);
        return 1;
    }
    printf("test_te441_shared: ALL PASSED\n");
    return 0;
}
