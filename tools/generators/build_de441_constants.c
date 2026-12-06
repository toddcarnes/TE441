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

#include <ctype.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "gen_mkdir.h"

#define REC_DOUBLES 1018
#define REC_BYTES   (REC_DOUBLES * (int64_t)sizeof(double))

/* Strip trailing spaces from fixed 6-char JPL DE441 constant names. */
static void trim_right(char *s) {
    size_t n = strlen(s);
    while (n > 0 && isspace((unsigned char)s[n - 1])) s[--n] = '\0';
}

int main(int argc, char **argv) {
    const char *eph_path = (argc > 1) ? argv[1] : "DE441.eph";
    const char *hdr_path = (argc > 2) ? argv[2] : "include/de441_constants.h";
    const char *src_path = (argc > 3) ? argv[3] : "src/de441_constants.c";

    /* Read JPL DE441 Record 0 (metadata & constant names) and Record 1 (values). */
    FILE *fp = fopen(eph_path, "rb");
    if (!fp) { perror("open DE441.eph"); return 1; }

    unsigned char rec0[REC_BYTES];
    double cvals[REC_DOUBLES];
    if (fread(rec0, 1, REC_BYTES, fp) != REC_BYTES ||
        fread(cvals, sizeof(double), REC_DOUBLES, fp) != REC_DOUBLES) {
        fprintf(stderr, "Failed to read DE441 Records 0-1\n");
        fclose(fp);
        return 1;
    }
    fclose(fp);

    double ss[3], au, emrat;
    int32_t ncon, denum;
    memcpy(ss,     rec0 + 2652, 24);
    memcpy(&ncon,  rec0 + 2676, 4);
    memcpy(&au,    rec0 + 2680, 8);
    memcpy(&emrat, rec0 + 2688, 8);
    memcpy(&denum, rec0 + 2840, 4);

    if (ncon <= 0 || ncon > REC_DOUBLES) {
        fprintf(stderr, "Unexpected ncon=%d\n", ncon);
        return 1;
    }

    /* Extract 6-char constant names: first 400 at byte 252, overflow at 2856. */
    char names[REC_DOUBLES][8];
    for (int i = 0; i < ncon; ++i) {
        if (i < 400) memcpy(names[i], rec0 + 252 + i * 6, 6);
        else         memcpy(names[i], rec0 + 2856 + (i - 400) * 6, 6);
        names[i][6] = '\0';
        trim_right(names[i]);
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
    te_ensure_parent_dirs(hdr_path);
    FILE *hf = fopen(hdr_path, "wb");
    if (!hf) { perror("open header"); return 1; }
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
        ncon, denum, ncon, ss[0], ss[1], ss[2], au, emrat);

    /* Emit convenience #defines for key astronomical constants */
    const char *featured[] = {
        "CLIGHT", "GMS", "GM1", "GM2", "GMB", "GM4", "GM5", "GM6", "GM7", "GM8", "GM9",
        "RE", "AM", "J2E", "J3E", "J4E", "AU", "EMRAT", "JDEPOC", "BETA", "GAMMA"
    };
    fprintf(hf, "/* Convenience macros for primary astronomical & planetary constants */\n");
    for (size_t f = 0; f < sizeof(featured)/sizeof(featured[0]); ++f) {
        for (int i = 0; i < ncon; ++i) {
            if (strcmp(names[i], featured[f]) == 0) {
                fprintf(hf, "#define DE441_CONST_%-6s ((double)%.17g)\n", names[i], cvals[i]);
                break;
            }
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
    fclose(hf);

    /* Emit source */
    te_ensure_parent_dirs(src_path);
    FILE *sf = fopen(src_path, "wb");
    if (!sf) { perror("open source"); return 1; }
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
        fprintf(sf, "    { \"%s\", %.17g }%s\n",
                names[i], cvals[i], (i + 1 < ncon) ? "," : "");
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
    fclose(sf);

    printf("Generated %s and %s (%d exact constants).\n", hdr_path, src_path, ncon);
    return 0;
}
