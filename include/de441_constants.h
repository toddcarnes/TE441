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
 * de441_constants.h
 * =================
 * Standalone C17 library exporting all 645 exact IEEE-754 double-precision
 * physical and dynamical constants from the JPL DE441/LE441 header
 * (Records 0-1 of DE441.eph).
 */

#ifndef DE441_CONSTANTS_H
#define DE441_CONSTANTS_H

#include <stddef.h>
#include <stdint.h>

#ifndef DE441_CONST_API
#  if defined(_WIN32) || defined(__CYGWIN__)
#    if defined(DE441_CONST_BUILDING_DLL)
#      define DE441_CONST_API __declspec(dllexport)
#    elif defined(DE441_CONST_SHARED)
#      define DE441_CONST_API __declspec(dllimport)
#    else
#      define DE441_CONST_API
#    endif
#  elif defined(__GNUC__) && __GNUC__ >= 4
#    if defined(DE441_CONST_BUILDING_DLL)
#      define DE441_CONST_API __attribute__((visibility("default")))
#    else
#      define DE441_CONST_API
#    endif
#  else
#    define DE441_CONST_API
#  endif
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* Core DE441 header metadata */
#define DE441_DENUM      441
#define DE441_NCON       645
#define DE441_T_START    ((double)-3027215.5)
#define DE441_T_END      ((double)7930192.5)
#define DE441_GRANULE_D  ((double)32)
#define DE441_AU_KM      ((double)149597870.69999999)
#define DE441_EMRAT      ((double)81.300568221497215)

/* Convenience macros for primary astronomical & planetary constants */
#define DE441_CONST_CLIGHT ((double)299792.45799999998)
#define DE441_CONST_GMS    ((double)0.00029591220828411956)
#define DE441_CONST_GM1    ((double)4.9125001948893182e-11)
#define DE441_CONST_GM2    ((double)7.2434523326441187e-10)
#define DE441_CONST_GMB    ((double)8.9970113929473466e-10)
#define DE441_CONST_GM4    ((double)9.5495488297258119e-11)
#define DE441_CONST_GM5    ((double)2.8253458252257917e-07)
#define DE441_CONST_GM6    ((double)8.4597059933762903e-08)
#define DE441_CONST_GM7    ((double)1.2920265649682399e-08)
#define DE441_CONST_GM8    ((double)1.5243573478851939e-08)
#define DE441_CONST_GM9    ((double)2.1750964648933581e-12)
#define DE441_CONST_RE     ((double)6378.1365999999998)
#define DE441_CONST_AM     ((double)1738)
#define DE441_CONST_J2E    ((double)0.00108262539)
#define DE441_CONST_J3E    ((double)-2.53241e-06)
#define DE441_CONST_J4E    ((double)-1.6198980000000001e-06)
#define DE441_CONST_AU     ((double)149597870.69999999)
#define DE441_CONST_EMRAT  ((double)81.300568221497215)
#define DE441_CONST_JDEPOC ((double)2440400.5)
#define DE441_CONST_BETA   ((double)1)
#define DE441_CONST_GAMMA  ((double)1)

typedef struct {
    const char *name;  /* Null-terminated trimmed DE441 constant name (<= 6 chars) */
    double      value; /* Exact IEEE-754 double value from DE441.eph Record 1 */
} De441Constant;

/* Total number of constants exported (645 for DE441). */
DE441_CONST_API size_t de441_const_count(void);

/* Return pointer to constant entry at index [0, de441_const_count()-1], or NULL. */
DE441_CONST_API const De441Constant *de441_const_at(size_t index);

/* Look up a constant by trimmed case-sensitive DE441 name (e.g. "EMRAT", "GMS", "MA0001").
 * Writes the value to *out_value (if non-NULL) and returns 0 on success, or -1 if not found. */
DE441_CONST_API int de441_const_find(const char *name, double *out_value);

#ifdef __cplusplus
}
#endif

#endif /* DE441_CONSTANTS_H */
