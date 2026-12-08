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
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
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
 * gen_mkdir.h
 * ===========
 * Portable ISO C17 helper to create parent directories before writing
 * generated ephemeris binaries into data/Chebyshev/ or data/Poisson/.
 */

#ifndef TE441_GEN_MKDIR_H
#define TE441_GEN_MKDIR_H

#include <errno.h>
#include <stddef.h>
#include <string.h>

#if defined(_WIN32)
#include <direct.h>
#define TE_MKDIR(p) _mkdir(p)
#else
#include <sys/stat.h>
#include <sys/types.h>
#define TE_MKDIR(p) mkdir((p), 0755)
#endif

#if defined(__GNUC__) || defined(__clang__)
#define TE_MAYBE_UNUSED __attribute__((unused))
#else
#define TE_MAYBE_UNUSED
#endif

/*
 * Recursively create all parent directories of `filepath` (equivalent to
 * `mkdir -p $(dirname filepath)`), ignoring existing directories.
 * Returns 0 on success, or -1 if the path is invalid/too long or mkdir fails.
 */
static inline TE_MAYBE_UNUSED int te_ensure_parent_dirs(const char *filepath) {
  if (!filepath)
    return -1;
  char buf[1024];
  size_t len = strlen(filepath);
  if (len == 0 || len >= sizeof(buf))
    return -1;
  memcpy(buf, filepath, len + 1);
  for (size_t i = 1; i < len; ++i) {
    if (buf[i] == '/' || buf[i] == '\\') {
      if (i == 2 && buf[1] == ':')
        continue; /* Windows drive root C:\ */
      char saved = buf[i];
      buf[i] = '\0';
      if (TE_MKDIR(buf) != 0 && errno != EEXIST)
        return -1;
      buf[i] = saved;
    }
  }
  return 0;
}

#endif /* TE441_GEN_MKDIR_H */
