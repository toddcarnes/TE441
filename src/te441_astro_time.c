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
 * te441_astro_time.c
 * ==================
 * Calendar <-> JD/MJD (exact for negative JDs), TAI <-> TT, and pure-periodic
 * analytical TT <-> TDB conversions.
 */

#include "te441_astro.h"

#include <math.h>
#include <stdint.h>

/* Integer JD at noon of Gregorian 1582-10-15 (start of Gregorian calendar) */
#define TE_GREGORIAN_START_JDN ((int64_t)2299161)

/* Integer JD at noon of Julian 0000-03-01 (1 BC March 1) */
#define TE_JULIAN_EPOCH_0000_03_01_JDN ((int64_t)1721118)

/* Integer JD at noon of Gregorian 1970-01-01 (Unix epoch) */
#define TE_GREGORIAN_UNIX_EPOCH_JDN ((int64_t)2440588)

static int64_t floor_div64(int64_t a, int64_t b)
{
    int64_t q = a / b;
    int64_t r = a % b;
    if (r < 0) {
        q -= 1;
    }
    return q;
}

static int is_leap_year(int64_t year, int is_gregorian)
{
    if (is_gregorian) {
        return ((year % 4 == 0) && (year % 100 != 0)) || (year % 400 == 0);
    }
    return (year % 4 == 0);
}

static int days_in_month(int64_t year, int month, int is_gregorian)
{
    static const int k_days[12] = {
        31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31
    };
    if (month < 1 || month > 12) {
        return 0;
    }
    if (month == 2 && is_leap_year(year, is_gregorian)) {
        return 29;
    }
    return k_days[month - 1];
}

/* Proleptic Gregorian (year, month, day) -> integer JDN (noon JD) */
static int64_t gregorian_to_jdn(int64_t y, int m, int d)
{
    int64_t y_adj = y - (m <= 2 ? 1 : 0);
    int64_t era   = floor_div64(y_adj, 400);
    int64_t yoe   = y_adj - era * 400;                                     /* [0, 399] */
    int64_t doy   = (153 * (m + (m > 2 ? -3 : 9)) + 2) / 5 + (d - 1);      /* [0, 365] */
    int64_t doe   = yoe * 365 + yoe / 4 - yoe / 100 + doy;                 /* [0, 146096] */
    int64_t days_from_unix = era * 146097 + doe - 719468;
    return days_from_unix + TE_GREGORIAN_UNIX_EPOCH_JDN;
}

/* Integer JDN (noon JD) -> Proleptic Gregorian (year, month, day) */
static void jdn_to_gregorian(int64_t jdn, int *year_out, int *month_out, int *day_out)
{
    int64_t z   = (jdn - TE_GREGORIAN_UNIX_EPOCH_JDN) + 719468;
    int64_t era = floor_div64(z, 146097);
    int64_t doe = z - era * 146097;                                        /* [0, 146096] */
    int64_t yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;   /* [0, 399] */
    int64_t y   = yoe + era * 400;
    int64_t doy = doe - (365 * yoe + yoe / 4 - yoe / 100);                 /* [0, 365] */
    int64_t mp  = (5 * doy + 2) / 153;                                     /* [0, 11] */
    int64_t d   = doy - (153 * mp + 2) / 5 + 1;                            /* [1, 31] */
    int64_t m   = mp + (mp < 10 ? 3 : -9);                                 /* [1, 12] */
    y += (m <= 2 ? 1 : 0);

    *year_out  = (int)y;
    *month_out = (int)m;
    *day_out   = (int)d;
}

/* Proleptic Julian (year, month, day) -> integer JDN (noon JD) */
static int64_t julian_to_jdn(int64_t y, int m, int d)
{
    int64_t y_adj = y - (m <= 2 ? 1 : 0);
    int64_t era   = floor_div64(y_adj, 4);
    int64_t yoe   = y_adj - era * 4;                                       /* [0, 3] */
    int64_t doy   = (153 * (m + (m > 2 ? -3 : 9)) + 2) / 5 + (d - 1);      /* [0, 365] */
    int64_t doe   = yoe * 365 + doy;                                       /* [0, 1460] */
    return era * 1461 + doe + TE_JULIAN_EPOCH_0000_03_01_JDN;
}

/* Integer JDN (noon JD) -> Proleptic Julian (year, month, day) */
static void jdn_to_julian(int64_t jdn, int *year_out, int *month_out, int *day_out)
{
    int64_t z   = jdn - TE_JULIAN_EPOCH_0000_03_01_JDN;
    int64_t era = floor_div64(z, 1461);
    int64_t doe = z - era * 1461;                                          /* [0, 1460] */
    int64_t yoe = (doe - doe / 1460) / 365;                                /* [0, 3] */
    int64_t y   = yoe + era * 4;
    int64_t doy = doe - 365 * yoe;                                         /* [0, 365] */
    int64_t mp  = (5 * doy + 2) / 153;                                     /* [0, 11] */
    int64_t d   = doy - (153 * mp + 2) / 5 + 1;                            /* [1, 31] */
    int64_t m   = mp + (mp < 10 ? 3 : -9);                                 /* [1, 12] */
    y += (m <= 2 ? 1 : 0);

    *year_out  = (int)y;
    *month_out = (int)m;
    *day_out   = (int)d;
}

int te_astro_cal_to_jd(const TeAstroDateTime *dt, TeAstroCalendar cal, double *jd_out)
{
    int is_gregorian = 0;
    int dim;
    int64_t jdn;
    double frac_day;

    if (!dt || !jd_out) {
        return TE_ERR_INVALID;
    }
    if (dt->month < 1 || dt->month > 12 ||
        dt->hour < 0 || dt->hour > 23 ||
        dt->min < 0 || dt->min > 59 ||
        !isfinite(dt->sec) || dt->sec < 0.0 || dt->sec >= 60.0) {
        return TE_ERR_INVALID;
    }

    switch (cal) {
    case TE_ASTRO_CAL_GREGORIAN:
        is_gregorian = 1;
        break;
    case TE_ASTRO_CAL_JULIAN:
        is_gregorian = 0;
        break;
    case TE_ASTRO_CAL_HISTORICAL:
        if (dt->year > 1582 ||
            (dt->year == 1582 && dt->month > 10) ||
            (dt->year == 1582 && dt->month == 10 && dt->day >= 15)) {
            is_gregorian = 1;
        } else if (dt->year < 1582 ||
                   (dt->year == 1582 && dt->month < 10) ||
                   (dt->year == 1582 && dt->month == 10 && dt->day <= 4)) {
            is_gregorian = 0;
        } else {
            /* Non-existent skipped dates: 1582-10-05 through 1582-10-14 */
            return TE_ERR_INVALID;
        }
        break;
    default:
        return TE_ERR_INVALID;
    }

    dim = days_in_month((int64_t)dt->year, dt->month, is_gregorian);
    if (dt->day < 1 || dt->day > dim) {
        return TE_ERR_INVALID;
    }

    jdn = is_gregorian
        ? gregorian_to_jdn((int64_t)dt->year, dt->month, dt->day)
        : julian_to_jdn((int64_t)dt->year, dt->month, dt->day);

    frac_day = ((double)dt->hour * 3600.0 + (double)dt->min * 60.0 + dt->sec)
               / TE_ASTRO_SECONDS_PER_DAY;
    *jd_out = ((double)jdn - 0.5) + frac_day;
    return TE_OK;
}

int te_astro_jd_to_cal(double jd, TeAstroCalendar cal, TeAstroDateTime *dt_out)
{
    double jd_shifted;
    double day_floor;
    double frac_day;
    double total_sec;
    int64_t jdn;
    int hour, min;
    double sec;
    int is_gregorian;

    if (!dt_out || !isfinite(jd)) {
        return TE_ERR_INVALID;
    }
    if (cal != TE_ASTRO_CAL_GREGORIAN &&
        cal != TE_ASTRO_CAL_JULIAN &&
        cal != TE_ASTRO_CAL_HISTORICAL) {
        return TE_ERR_INVALID;
    }
    /* Guard against overflow when converting to int64_t */
    if (jd < -1.0e15 || jd > 1.0e15) {
        return TE_ERR_INVALID;
    }

    jd_shifted = jd + 0.5;
    day_floor  = floor(jd_shifted);
    jdn        = (int64_t)day_floor;
    frac_day   = jd_shifted - day_floor;

    total_sec = frac_day * TE_ASTRO_SECONDS_PER_DAY;
    if (total_sec < 0.0) {
        total_sec = 0.0;
    }

    hour = (int)(total_sec / 3600.0);
    total_sec -= (double)hour * 3600.0;
    min = (int)(total_sec / 60.0);
    sec = total_sec - (double)min * 60.0;

    if (sec >= 60.0) {
        sec -= 60.0;
        min += 1;
    }
    if (min >= 60) {
        min -= 60;
        hour += 1;
    }
    if (hour >= 24) {
        hour -= 24;
        jdn += 1;
    }

    if (cal == TE_ASTRO_CAL_GREGORIAN) {
        is_gregorian = 1;
    } else if (cal == TE_ASTRO_CAL_JULIAN) {
        is_gregorian = 0;
    } else {
        is_gregorian = (jdn >= TE_GREGORIAN_START_JDN);
    }

    if (is_gregorian) {
        jdn_to_gregorian(jdn, &dt_out->year, &dt_out->month, &dt_out->day);
    } else {
        jdn_to_julian(jdn, &dt_out->year, &dt_out->month, &dt_out->day);
    }
    dt_out->hour = hour;
    dt_out->min  = min;
    dt_out->sec  = sec;
    return TE_OK;
}

double te_astro_jd_to_mjd(double jd)
{
    return jd - TE_ASTRO_MJD_OFFSET;
}

double te_astro_mjd_to_jd(double mjd)
{
    return mjd + TE_ASTRO_MJD_OFFSET;
}

double te_astro_tai_to_tt(double jd_tai)
{
    return jd_tai + (TE_ASTRO_TAI_TT_SEC / TE_ASTRO_SECONDS_PER_DAY);
}

double te_astro_tt_to_tai(double jd_tt)
{
    return jd_tt - (TE_ASTRO_TAI_TT_SEC / TE_ASTRO_SECONDS_PER_DAY);
}

/*
 * Top 20 pure-periodic A-terms of Fairhead & Bretagnon (1990), A&A 229, 240:
 *   TDB - TT = sum_i A_i * sin(w_i * T + phi_i)   [seconds]
 * where T = (JD_TT - 2451545.0) / 365250.0 (Julian millennia from J2000.0).
 * Omitting secular T*sin terms keeps the series strictly bounded and accurate
 * across TE441's entire +/-15,000-year span while achieving < 5 us near J2000.
 */
double te_astro_tdb_minus_tt_sec(double jd_tt)
{
    static const struct {
        double amp_sec;
        double freq_rad_per_jmill;
        double phase_rad;
    } k_terms[20] = {
        { 1656.674564e-6,  6283.075849991, 6.240054195 },
        {   22.417471e-6,  5753.384884897, 4.296977442 },
        {   13.839792e-6, 12566.151699983, 6.196904410 },
        {    4.770086e-6,   529.690965095, 0.444401603 },
        {    4.676740e-6,  6069.776754553, 4.021195093 },
        {    2.256707e-6,   213.299095438, 5.543113262 },
        {    1.694205e-6,    -3.523118349, 5.025132748 },
        {    1.554905e-6, 77713.771468121, 5.198467090 },
        {    1.276839e-6,  7860.419392439, 5.988822341 },
        {    1.193379e-6,  5223.693919802, 3.649823730 },
        {    1.115322e-6,  3930.209696220, 1.422745069 },
        {    0.794185e-6, 11506.769769794, 2.322313077 },
        {    0.600309e-6,  1577.343542448, 2.678271909 },
        {    0.496817e-6,  6208.294251424, 5.696701824 },
        {    0.486306e-6,  5884.926846583, 0.520007179 },
        {    0.468597e-6,  6244.942814354, 5.866398759 },
        {    0.447061e-6,    26.298319800, 3.615796498 },
        {    0.435206e-6,  -398.149003408, 4.349338347 },
        {    0.432392e-6,    74.781598567, 2.435898309 },
        {    0.375510e-6,  5507.553238667, 4.103476804 }
    };

    double t_mill = (jd_tt - TE_ASTRO_J2000_JD) / 365250.0;
    double sum = 0.0;
    size_t i;

    for (i = 0; i < sizeof(k_terms) / sizeof(k_terms[0]); ++i) {
        sum += k_terms[i].amp_sec *
               sin(k_terms[i].freq_rad_per_jmill * t_mill + k_terms[i].phase_rad);
    }
    return sum;
}

double te_astro_tt_to_tdb(double jd_tt)
{
    return jd_tt + (te_astro_tdb_minus_tt_sec(jd_tt) / TE_ASTRO_SECONDS_PER_DAY);
}

double te_astro_tdb_to_tt(double jd_tdb)
{
    double jd_tt = jd_tdb - (te_astro_tdb_minus_tt_sec(jd_tdb) / TE_ASTRO_SECONDS_PER_DAY);
    jd_tt = jd_tdb - (te_astro_tdb_minus_tt_sec(jd_tt) / TE_ASTRO_SECONDS_PER_DAY);
    return jd_tt;
}
