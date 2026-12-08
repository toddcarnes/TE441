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
 * build_de441_constants.c
 * =======================
 * Reads all 645 named constants + header metadata directly from JPL DE441.eph
 * (Records 0 and 1) and emits the standalone C17 distro/de441-constants
 * header and source files with round-trip-exact IEEE-754 double literals.
 */

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "te441.h"
#include "gen_mkdir.h"

int main(int argc, char **argv) {
    const char *eph_path = (argc > 1) ? argv[1] : "DE441.eph";
    const char *hdr_path = (argc > 2) ? argv[2] : "include/de441_constants.h";
    const char *src_path = (argc > 3) ? argv[3] : "src/de441_constants.c";

    /* Read header metadata and all exact constants dynamically via te441. */
    TeEph eph = {0};
    if (te_open(eph_path, TE_LOAD_STREAM, &eph) != 0) {
        fprintf(stderr, "Failed to open %s via te441\n", eph_path);
        return 1;
    }

    size_t ncon_sz = te_const_count(&eph);
    if (ncon_sz == 0) {
        fprintf(stderr, "No constants found in %s\n", eph_path);
        te_close(&eph);
        return 1;
    }
    int ncon = (int)ncon_sz;
    int32_t denum = eph.info.jpl_denum;
    double t_start = eph.info.t_start;
    double t_end   = eph.info.t_end;
    double au      = eph.info.au_km;
    double emrat   = eph.info.emrat;
    double granule = 32.0;
    if (eph.info.kind == TE_FILE_JPL_DE) {
        FILE *fp = fopen(eph_path, "rb");
        if (fp) {
            if (fseek(fp, 2668L, SEEK_SET) == 0) {
                double g = 0.0;
                if (fread(&g, sizeof(double), 1, fp) == 1 && g > 0.0) granule = g;
            }
            fclose(fp);
        }
    }

    static const char MIT_HEADER[] =
        "/*\n"
        " * SPDX-License-Identifier: MIT\n"
        " *\n"
        " * MIT License\n"
        " *\n"
        " * Copyright (c) 2026 Todd Carnes\n"
        " *\n"
        " * Permission is hereby granted, free of charge, to any person obtaining a copy\n"
        " * of this software and associated documentation files (the \"Software\"), to deal\n"
        " * in the Software without restriction, including without limitation the rights\n"
        " * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell\n"
        " * copies of the Software, and to permit persons to whom the Software is\n"
        " * furnished to do so, subject to the following conditions:\n"
        " *\n"
        " * The above copyright notice and this permission notice shall be included in all\n"
        " * copies or substantial portions of the Software.\n"
        " *\n"
        " * THE SOFTWARE IS PROVIDED \"AS IS\", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR\n"
        " * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,\n"
        " * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE\n"
        " * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER\n"
        " * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,\n"
        " * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE\n"
        " * SOFTWARE.\n"
        " */\n\n";

    /* Emit header */
    int rc = 1;
    FILE *hf = NULL;
    FILE *sf = NULL;
    if (te_ensure_parent_dirs(hdr_path) != 0) {
        fprintf(stderr, "ERROR: failed creating parent directories for %s\n", hdr_path);
        goto cleanup;
    }
    hf = fopen(hdr_path, "wb");
    if (!hf) { perror("open header"); goto cleanup; }
    fputs(MIT_HEADER, hf);
    fprintf(hf,
        "/*\n"
        " * de441_constants.h\n"
        " * =================\n"
        " * Standalone C17 library exporting all %d exact IEEE-754 double-precision\n"
        " * physical and dynamical constants from the JPL DE441/LE441 header\n"
        " * (Records 0-1 of DE441.eph).\n"
        " */\n\n"
        "#ifndef DE441_CONSTANTS_H\n"
        "#define DE441_CONSTANTS_H\n\n"
        "#include <stddef.h>\n"
        "#include <stdint.h>\n\n"
        "#ifdef __cplusplus\n"
        "extern \"C\" {\n"
        "#endif\n\n"
        "/* Core DE441 header metadata */\n"
        "#define DE441_DENUM      %d\n"
        "#define DE441_NCON       %d\n"
        "#define DE441_T_START    ((double)%.17g)\n"
        "#define DE441_T_END      ((double)%.17g)\n"
        "#define DE441_GRANULE_D  ((double)%.17g)\n"
        "#define DE441_AU_KM      ((double)%.17g)\n"
        "#define DE441_EMRAT      ((double)%.17g)\n\n",
        ncon, denum, ncon, t_start, t_end, granule, au, emrat);

    /* Emit convenience #defines for key astronomical constants */
    const char *featured[] = {
        "CLIGHT", "GMS", "GM1", "GM2", "GMB", "GM4", "GM5", "GM6", "GM7", "GM8", "GM9",
        "RE", "AM", "J2E", "J3E", "J4E", "AU", "EMRAT", "JDEPOC", "BETA", "GAMMA"
    };
    fprintf(hf, "/* Convenience macros for primary astronomical & planetary constants */\n");
    for (size_t f = 0; f < sizeof(featured)/sizeof(featured[0]); ++f) {
        double v = 0.0;
        if (te_const_find(&eph, featured[f], &v) == 0) {
            fprintf(hf, "#define DE441_CONST_%-6s ((double)%.17g)\n", featured[f], v);
        }
    }

    fprintf(hf,
        "\ntypedef struct {\n"
        "    const char *name;  /* Null-terminated trimmed DE441 constant name (<= 6 chars) */\n"
        "    double      value; /* Exact IEEE-754 double value from DE441.eph Record 1 */\n"
        "} De441Constant;\n\n"
        "/* Total number of constants exported (645 for DE441). */\n"
        "size_t de441_const_count(void);\n\n"
        "/* Return pointer to constant entry at index [0, de441_const_count()-1], or NULL. */\n"
        "const De441Constant *de441_const_at(size_t index);\n\n"
        "/* Look up a constant by trimmed case-sensitive DE441 name (e.g. \"EMRAT\", \"GMS\", \"MA0001\").\n"
        " * Writes the value to *out_value (if non-NULL) and returns 0 on success, or -1 if not found. */\n"
        "int de441_const_find(const char *name, double *out_value);\n\n"
        "#ifdef __cplusplus\n"
        "}\n"
        "#endif\n\n"
        "#endif /* DE441_CONSTANTS_H */\n");
    int hf_err = ferror(hf);
    if (fclose(hf) != 0 || hf_err) {
        hf = NULL;
        fprintf(stderr, "ERROR: write failed for %s\n", hdr_path);
        goto cleanup;
    }
    hf = NULL;

    /* Emit source */
    if (te_ensure_parent_dirs(src_path) != 0) {
        fprintf(stderr, "ERROR: failed creating parent directories for %s\n", src_path);
        goto cleanup;
    }
    sf = fopen(src_path, "wb");
    if (!sf) { perror("open source"); goto cleanup; }
    fputs(MIT_HEADER, sf);
    fprintf(sf,
        "/*\n"
        " * de441_constants.c\n"
        " * =================\n"
        " * Complete table of all %d exact constants extracted from JPL DE441.eph.\n"
        " */\n\n"
        "#include \"de441_constants.h\"\n\n"
        "#include <string.h>\n\n"
        "static const De441Constant DE441_CONST_TABLE[%d] = {\n",
        ncon, ncon);

    for (int i = 0; i < ncon; ++i) {
        const TeConstEntry *ce = te_const_at(&eph, (size_t)i);
        if (!ce) {
            fprintf(stderr, "ERROR: missing constant at index %d\n", i);
            goto cleanup;
        }
        fprintf(sf, "    { \"%s\", %.17g }%s\n",
                ce->name, ce->value, (i + 1 < ncon) ? "," : "");
    }

    fprintf(sf,
        "};\n\n"
        "size_t de441_const_count(void) {\n"
        "    return (size_t)DE441_NCON;\n"
        "}\n\n"
        "const De441Constant *de441_const_at(size_t index) {\n"
        "    if (index >= (size_t)DE441_NCON) return NULL;\n"
        "    return &DE441_CONST_TABLE[index];\n"
        "}\n\n"
        "int de441_const_find(const char *name, double *out_value) {\n"
        "    if (!name) return -1;\n"
        "    for (size_t i = 0; i < (size_t)DE441_NCON; ++i) {\n"
        "        if (strcmp(DE441_CONST_TABLE[i].name, name) == 0) {\n"
        "            if (out_value) *out_value = DE441_CONST_TABLE[i].value;\n"
        "            return 0;\n"
        "        }\n"
        "    }\n"
        "    return -1;\n"
        "}\n");
    int sf_err = ferror(sf);
    if (fclose(sf) != 0 || sf_err) {
        sf = NULL;
        fprintf(stderr, "ERROR: write failed for %s\n", src_path);
        goto cleanup;
    }
    sf = NULL;

    printf("Generated %s and %s (%d exact constants).\n", hdr_path, src_path, ncon);
    rc = 0;

cleanup:
    if (hf) fclose(hf);
    if (sf) fclose(sf);
    te_close(&eph);
    return rc;
}
