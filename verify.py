#!/usr/bin/env python3
"""Recompute the numbers in "Gaia detections of three gamma-ray burst afterglows".

python3 verify.py             check the paper against the files in data/
python3 verify.py --figures   also redraw the figures
"""

import argparse
import csv
import gzip
import math
import sys
import textwrap
from collections import Counter
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

MATCH = 1.0  # arcsec within which a log row and a catalogue star are the same object
ZERO_POINT = 25.6237  # G magnitude of one electron per second, from the release itself
PASSES = {  # transit identifiers of the four observations: burst, pass
    23145415759631664: ("141221A", 1),
    23149508058337952: ("141221A", 2),
    53926308561313913: ("160629A", 1),
    104895171145126458: ("190106A", 1),
}
# Table 1: UT at Gaia, hours, barycentric time, right ascension, declination, offset, flux and G with errors
TABLE_1 = [
    ("2014-12-21 09:58:51", 1.861, 1815.415469, 198.28662, 8.20518, 0.31, 148.9, 5.5, 20.19, 0.04),
    ("2014-12-21 11:45:25", 3.638, 1815.489483, 198.28662, 8.20517, 0.32, 57.6, 4.7, 21.22, 0.09),
    ("2016-06-30 01:44:35", 3.418, 2372.071463, 4.86354, 76.96693, 0.56, 129.9, 5.7, 20.34, 0.05),
    ("2019-01-07 19:38:42", 30.066, 3293.821459, 29.88000, 23.84548, 0.50, 114.3, 6.3, 20.48, 0.06),
]
PRINTED = dict(zip(PASSES.values(), TABLE_1))

results = []


def check(label, passed):
    results.append(bool(passed))
    text = f"[{'PASS' if passed else 'FAIL'}] {label}"
    print(textwrap.fill(text, 110, initial_indent="  ", subsequent_indent=" " * 9, break_on_hyphens=False))


def rows(name):
    with (gzip.open if name.endswith(".gz") else open)(DATA / name, "rt", newline="") as f:
        return list(csv.DictReader(f))


def column(table, name, kind=float):
    return np.array([kind(r[name]) if r[name] else np.nan for r in table])


BURSTS = {r["burst"]: r for r in rows("bursts.csv")}
FURTHER = rows("further_bursts.csv")  # two bursts read afterwards, one line for each of their passes
POSITION = {r["burst"]: r for r in [*BURSTS.values(), *FURTHER]}
TRIGGER = {b: datetime.fromisoformat(r["trigger_ut"]) for b, r in POSITION.items()}


def offsets(table, burst):
    """Arcseconds east and north of the published position."""
    ra, dec = float(POSITION[burst]["ra_deg"]), float(POSITION[burst]["dec_deg"])
    east = (column(table, "ra_deg") - ra) * 3600 * np.cos(np.radians(dec))
    return east, (column(table, "dec_deg") - dec) * 3600


# ------------------------------------------------------------------ Section 2


def clock():
    """Time at Gaia (barycentric coordinate time, days since 2010) as a function of the transit identifier."""
    table = rows("gaia_clock.csv")
    days, ns = column(table, "time_at_gaia"), column(table, "onboard_ns", int)
    x = (ns - ns[0]) / 8.64e13
    line = np.polyfit(x, days - days[0], 1)
    worst = np.abs(days - days[0] - np.polyval(line, x)).max() * 86400
    check(f"on-board clock: {len(days)} pairs on a straight line to {worst:.3f} s", worst < 0.0155)
    return lambda transit: days[0] + np.polyval(line, ((transit >> 17) * 204800 - ns[0]) / 8.64e13)


def ut(days):
    """UT for a barycentric coordinate time, both at the position of Gaia."""
    leap = 35 + (days >= 2007) + (days >= 2557)  # leap seconds of 1 July 2015 and 1 January 2017
    drift = 1.550519768e-8 * (days + 2455197.5 - 2443144.5003725) * 86400
    return datetime(2010, 1, 1) + timedelta(days=float(days), seconds=-float(32.184 + leap + drift))


def hours_after(burst, days):
    return (ut(days) - TRIGGER[burst]).total_seconds() / 3600


def passes(name, time_at_gaia):
    """Split a log file into single passes and compare each with the steady stars of the field."""
    log, catalogue, found = rows(name), rows("gaia_catalogue.csv.gz"), []
    for burst in BURSTS:
        part = [r for r in log if r["burst"] == burst]
        ids = column(part, "transit_id", int)
        east, north = offsets(part, burst)
        stars = [r for r in catalogue if r["burst"] == burst and int(r["passes"]) >= 3]
        star_g, (star_east, star_north) = column(stars, "g"), offsets(stars, burst)
        motion = np.nan_to_num([column(stars, "pm_ra"), column(stars, "pm_dec")]) / 1000
        cuts = np.flatnonzero(np.diff((ids >> 17) * 204800e-9) > 100) + 1
        for i in np.split(np.arange(len(ids)), cuts):
            days = time_at_gaia(ids[i[0]])
            years = (days - 2739.4) / 365.25  # catalogue positions are for the middle of 2017
            x, y = star_east + motion[0] * years, star_north + motion[1] * years
            distance = np.hypot(east[i][:, None] - x, north[i][:, None] - y)
            seen, near = distance.min(0) < MATCH, (np.hypot(x, y) < 100) & (star_g < 19.7)
            found.append(
                dict(
                    burst=burst,
                    ids=ids[i],
                    ra=column(part, "ra_deg")[i],
                    dec=column(part, "dec_deg")[i],
                    hours=hours_after(burst, days),
                    east=east[i],
                    north=north[i],
                    radius=np.hypot(east[i], north[i]),
                    star_g=star_g,
                    star_seen=seen,
                    star_radius=np.hypot(x, y),
                    star_distance=distance.min(1),
                    star_index=distance.argmin(1),
                    recorded=seen[near].mean() >= 0.6,
                    detection=PASSES.get(next((int(t) for t in ids[i] if int(t) in PASSES), 0)),
                )
            )
    return found


def precision(fields):
    """Scatter of the log positions of faint stars about their catalogue positions."""
    distance = [
        d for p in fields for d, k in zip(p["star_distance"], p["star_index"]) if 20 < p["star_g"][k] < 21.3
    ]
    distance = np.array([d for d in distance if d < MATCH])
    inner = np.percentile(distance, 200 / 3)
    check(
        f"log positions of {len(distance)} star observations with G = 20 to 21.3: two thirds within"
        f" {inner:.2f} arcsec",
        round(inner, 2) == 0.09,
    )


def bursts_examined():
    table = rows("swift_bursts.csv")
    passed = [r for r in table if int(r["passes_within_48_h"])]
    number = sum(int(r["passes_within_48_h"]) for r in passed)
    kind = Counter(r["afterglow"] for r in passed)
    check(
        f"{len(table)} bursts from {table[0]['trigger_ut'][:10]} to {table[-1]['trigger_ut'][:10]}; Gaia"
        f" passed over {len(passed)} within 48 h, {number} times",
        (len(table), len(passed), number) == (444, 29, 74),
    )
    count = [
        kind[k] for k in ("treated in the paper", "too faint or uncertain", "no optical detection reported")
    ]
    read = sum(r["burst"] in POSITION for r in passed)
    check(
        "of the {}, {} are treated here, {} were too faint or uncertain, {} have no reported optical"
        " detection; the log was read at {}".format(len(passed), *count, read),
        count == [3, 9, 17] and read == 5,
    )


def further_positions(time_at_gaia):
    """The log at two more of the 29 positions, read after the detections were known."""
    log, stars = rows("gaia_further_log.csv"), rows("gaia_further_stars.csv.gz")

    def on_pass(table, r):
        return [q for q in table if (q["burst"], q["pass"]) == (r["burst"], r["pass"])]

    def recorded(group):
        return sum(bool(q["transit_id"]) for q in group), len(group)

    in_time, forecast, nearest, faint, own_row, other_rows = [], [], [], [], [], []
    for r in FURTHER:
        field, around = on_pass(log, r), on_pass(stars, r)
        times = [hours_after(r["burst"], time_at_gaia(int(q["transit_id"]))) for q in field]
        in_time.append(np.abs(np.array(times) - float(r["hours_after_trigger"])).max() < 0.015)
        if r["burst"] == "171123A":
            forecast += [float(r["g"]), float(r["g_error"])]
            nearest.append(np.hypot(*offsets(field, r["burst"])).min())
            faint += [recorded([q for q in around if g <= float(q["g"]) < g + 0.5]) for g in (20, 20.5)]
        else:
            bright = [q for q in around if float(q["g"]) < 19.5]
            own_row.append(recorded([q for q in bright if q["detector_row"] == r["detector_row"]]))
            other_rows.append(recorded([q for q in bright if q["detector_row"] != r["detector_row"]]))
    check(
        "GRB 171123A: forecast G = {} +- {} and {} +- {}, nearest row of the log {:.1f} and {:.1f} arcsec"
        " away".format(*forecast, *nearest)
        + "; on the first pass the log has {} of {} stars with G = 20 to 20.5 and {} of {} with G = 20.5"
        " to 21".format(*faint[0], *faint[1]),
        all(in_time)
        and forecast == [21.2, 0.9, 22.3, 0.6]
        and min(nearest) > 27
        and faint[:2] == [(47, 57), (25, 43)],
    )
    check(
        "GRB 150323A: on the detector row of the position the log has {} of {} and {} of {} stars brighter"
        " than G = 19.5, on the others {} of {} and {} of {}".format(*sum(own_row + other_rows, ())),
        own_row == [(0, 81), (0, 86)] and other_rows == [(131, 132), (209, 210)],
    )


def light_curve(burst):
    """Published photometry: hours after the trigger, magnitude as G, error, and the rows of the table."""
    table = [r for r in rows("published_photometry.csv") if r["burst"] == burst]
    g = column(table, "magnitude") + column(table, "g_minus_band")
    return column(table, "hours_after_trigger"), g, column(table, "error"), table


def power_law(a, b, hours):
    """Magnitude at a given time on the power law through two points (hours, magnitude)."""
    return a[1] + (b[1] - a[1]) * math.log(hours / a[0]) / math.log(b[0] / a[0])


def forecasts():
    """Repeat the forecasts from the published light curves alone."""
    table = {(r["burst"], int(r["pass"])): r for r in rows("forecasts.csv")}
    hours = {k: float(r["hours_after_trigger"]) for k, r in table.items()}

    def point(burst, telescope, limit=""):
        t, g, _, lines = light_curve(burst)
        return [
            (t[i], g[i]) for i, r in enumerate(lines) if (r["telescope"], r["limit"]) == (telescope, limit)
        ]

    again = {}
    for k in (("141221A", 1), ("141221A", 2)):
        again[k] = power_law(point("141221A", "TAROT")[-1], point("141221A", "LCOGT")[0], hours[k])
    k = ("160629A", 1)
    again[k] = power_law(point("160629A", "BTA")[-1], point("160629A", "AbAO", "limit")[0], hours[k])
    k = ("190106A", 1)
    t, g, error, lines = light_curve("190106A")
    use = (t > 23) & (t < 51) & np.array(["GCN" in r["source"] for r in lines])
    fit = np.polyfit(np.log10(t[use] / hours[k]), g[use], 1, w=1 / np.hypot(error[use], 0.1))[1]
    t0, g0 = point("190106A", "AbAO")[0]
    again[k] = (fit + g0 + 2.5 * 1.3 * math.log10(hours[k] / t0)) / 2
    printed = dict(zip(table, ((19.78, 0.28), (20.74, 0.35), (20.28, 0.30), (20.56, 0.17))))
    for k, r in table.items():
        check(
            f"GRB {k[0]}, pass {k[1]}: published light curve gives G = {again[k]:.2f} after {hours[k]:.2f} h,"
            f" forecast {r['g']} +- {r['g_error']}",
            (float(r["g"]), float(r["g_error"])) == printed[k] and abs(again[k] - printed[k][0]) < 0.01,
        )
    return {k: (float(r["g"]), float(r["g_error"])) for k, r in table.items()}


# ------------------------------------------------------------------ Section 3


def weighted_mean(flux, error):
    """Weighted mean, its error from the scatter as in the release, and chi-square per degree of freedom.

    The error includes the correction for a small number of readings, which raises it by 3 to 5 in 100.
    """
    n, w = len(flux), error**-2.0
    mean = (flux * w).sum() / w.sum()
    chi2 = ((flux - mean) ** 2 * w).sum() / (n - 1)
    bias = math.sqrt(2 / (n - 1)) * math.gamma(n / 2) / math.gamma((n - 1) / 2)
    return mean, math.sqrt(chi2 / w.sum()) / bias, chi2


def readings(transit):
    """The nine detector readings of one pass and the selection used for the magnitude."""
    table = [r for r in rows("gaia_detectors.csv") if r["transit_id"] == str(transit)]
    numbers = [name for name in table[0] if name not in ("burst", "transit_id", "used_in_astrometry")]
    data = {name: column(table, name) for name in numbers}
    # Bit 1: predicted position failed or outside the window. Bit 6: excluded from the mean. Bit 7: outlier.
    # On the second pass of GRB 141221A all nine readings have bits 1 and 6, and all are used.
    flags = column(table, "flags", int)
    data["excluded"], data["rejected"] = (flags & 66) == 66, (flags & 128) > 0
    accepted = ~data["excluded"] & ~data["rejected"]
    data["accepted"] = accepted if accepted.any() else np.ones(9, bool)
    data["used_in_astrometry"] = np.array([r["used_in_astrometry"] == "true" for r in table])
    return data


def observation(transit, field, forecast):
    """Compare one pass with Table 1."""
    burst, number = key = PASSES[transit]
    moment, hours, barycentric, ra, dec, offset, flux, flux_error, g, g_error = PRINTED[key]
    label, d = f"GRB {burst}, pass {number}", readings(transit)
    inside = np.flatnonzero(field["radius"] < float(BURSTS[burst]["search_radius_arcsec"]))
    distance = field["radius"][inside[0]]
    place = field["ra"][inside[0]], field["dec"][inside[0]]
    check(
        f"{label}: one row of the log within the search radius, at {place[0]:.5f}, {place[1]:+.5f}, "
        f"{distance:.2f} arcsec from the published position",
        list(field["ids"][inside]) == [transit]
        and np.abs(np.subtract(place, (ra, dec))).max() < 5.1e-6
        and abs(distance - offset) < 0.0051,
    )

    middle = d["time_at_gaia"].mean()
    at_sun = (d["time_at_gaia"] + d["barycentric_correction_s"] / 86400).mean()
    curve = next(r for r in rows("gaia_light_curves.csv") if r["transit_id"] == str(transit))
    ut_text = f"{ut(middle) + timedelta(seconds=0.5):%Y-%m-%d %H:%M:%S}"
    check(
        f"{label}: middle of the pass {ut_text} UT, {hours_after(burst, middle):.3f} h after the trigger",
        ut_text == moment and abs(hours_after(burst, middle) - hours) < 0.00051,
    )
    check(
        f"{label}: barycentric time {at_sun:.6f}, in the light curve {float(curve['time_barycentric']):.6f}",
        abs(at_sun - barycentric) < 2e-6 and abs(at_sun - float(curve["time_barycentric"])) < 2e-6,
    )

    use = d["accepted"]
    mean, error, chi2 = weighted_mean(d["flux"][use], d["flux_error"][use])
    magnitude, magnitude_error = ZERO_POINT - 2.5 * math.log10(mean), 2.5 / math.log(10) * error / mean
    check(
        f"{label}: {use.sum()} readings give {mean:.1f} +- {error:.1f} e/s, G = {magnitude:.2f} +-"
        f" {magnitude_error:.2f}, chi-square per degree of freedom {chi2:.2f}",
        abs(mean - flux) < 0.051
        and abs(error - flux_error) < 0.051
        and abs(magnitude - g) < 0.0051
        and abs(magnitude_error - g_error) < 0.0051,
    )
    signal, span = d["flux"] / d["flux_error"], np.ptp(d["time_at_gaia"]) * 86400
    check(
        f"{label}: light on all nine detectors within {span:.1f} s, at least {signal.min():.1f} times the"
        " error",
        signal.min() > 2 and len(signal) == 9 and span < 39,
    )
    difference = magnitude - forecast[0]
    ratio = abs(difference) / math.hypot(forecast[1], magnitude_error)
    check(
        f"{label}: {difference:+.2f} mag from the forecast, {ratio:.1f} times the error of the difference",
        abs(difference) < 0.5 and ratio < 2,
    )
    place = field["east"][inside[0]], field["north"][inside[0]]
    return magnitude, magnitude_error, mean, error, *place, hours_after(burst, middle)


def colours():
    """BP and RP of the single passes; the first pass of GRB 141221A has a negative BP flux."""
    printed = {
        ("141221A", 2): (21.38, 0.42, 20.11, 0.25),
        ("160629A", 1): (20.53, 0.30, 19.47, 0.16),
        ("190106A", 1): (21.07, 0.41, 19.52, 0.20),
    }
    for r in rows("gaia_light_curves.csv"):
        burst, number = key = PASSES[int(r["transit_id"])]
        if key in printed:
            value = []
            for band in ("bp", "rp"):
                value += [
                    float(r[band]),
                    2.5 / math.log(10) * float(r[band + "_flux_error"]) / float(r[band + "_flux"]),
                ]
            check(
                f"GRB {burst}, pass {number}: BP = {value[0]:.2f} +- {value[1]:.2f}, RP = {value[2]:.2f} +-"
                f" {value[3]:.2f}",
                np.abs(np.subtract(value, printed[key])).max() < 0.0051,
            )


def outlier(transit):
    """The sixth reading of the first pass of GRB 141221A."""
    d = readings(transit)
    hit, others = d["rejected"], ~d["rejected"]
    flux, shift = d["flux"], np.abs(d["along_scan_mas"]) / 1000
    everything = weighted_mean(flux, d["flux_error"])
    without = weighted_mean(flux[others], d["flux_error"][others])
    released = next(float(r["g"]) for r in rows("gaia_light_curves.csv") if r["transit_id"] == str(transit))
    check(
        f"GRB 141221A, pass 1: detector {np.flatnonzero(hit)[0] + 1} reads {flux[hit][0]:.0f} e/s, "
        f"the others {flux[others].min():.0f} to {flux[others].max():.0f}",
        hit.sum() == 1
        and round(flux[hit][0]) == 690
        and (round(flux[others].min()), round(flux[others].max())) == (132, 171),
    )
    check(
        f"GRB 141221A, pass 1: its image is displaced by {shift[hit][0]:.3f} arcsec, the others by at most"
        f" {shift[others].max():.3f}; the astrometry of the release does not use it",
        (round(shift[hit][0], 3), round(shift[others].max(), 3)) == (0.091, 0.013)
        and not d["used_in_astrometry"][hit].any(),
    )
    excluded = {
        key: d["excluded"].nonzero()[0] + 1 for d, key in ((readings(t), key) for t, key in PASSES.items())
    }
    check(
        "readings marked as excluded from the mean: detectors"
        f" {' and '.join(map(str, excluded['141221A', 1]))} on pass 1 of GRB 141221A, all"
        f" {len(excluded['141221A', 2])} on pass 2, none of GRB 160629A and GRB 190106A",
        [len(e) for e in excluded.values()] == [2, 9, 0, 0] and list(excluded["141221A", 1]) == [4, 7],
    )
    g = [ZERO_POINT - 2.5 * math.log10(m[0]) for m in (everything, without)]
    check(
        f"GRB 141221A, pass 1: all nine readings give G = {g[0]:.2f} (released light curve {released:.2f})"
        f" with chi-square per degree of freedom {everything[2]:.0f}, without detector 6 G = {g[1]:.2f}",
        abs(g[0] - 19.96) < 0.0051
        and abs(released - 19.96) < 0.0051
        and abs(g[1] - 20.17) < 0.0051
        and everything[2] > 100,
    )


def other_field(g):
    """Sources of the other field of view near the source on the first pass over GRB 141221A."""
    table = rows("gaia_other_field.csv")
    distance = {
        name: np.hypot(column(table, "arcsec_along_scan"), column(table, f"arcsec_across_scan_{name}"))
        for name in ("af1", "af6", "bp", "rp")
    }
    star = np.argmax(column(table, "code", int))
    magnitude = 21 - column(table, "code", int)[star] / 64
    near = [distance[name][star] for name in ("af1", "bp", "rp")]
    check(
        "GRB 141221A, pass 1: at the sixth detector no other row of the log within"
        f" {distance['af6'].min():.1f} arcsec; a star of magnitude {magnitude:.1f} in the other field"
        f" {near[0]:.0f} arcsec away at the first, {near[1]:.1f} on BP and {near[2]:.1f} on RP",
        distance["af6"].min() > 5
        and round(magnitude, 1) == 14.9
        and round(near[0]) == 13
        and min(near[1:]) > 3.9
        and max(near[1:]) < 5,
    )
    first = next(r for r in rows("gaia_light_curves.csv") if PASSES[int(r["transit_id"])] == ("141221A", 1))
    check(
        f"GRB 141221A, pass 1: BP flux {float(first['bp_flux']):.0f} e/s, RP = {float(first['rp']):.2f},"
        f" {g - float(first['rp']):.1f} mag brighter than G",
        float(first["bp_flux"]) < 0
        and abs(float(first["rp"]) - 18.51) < 0.0051
        and round(g - float(first["rp"]), 1) == 1.7,
    )


def fading(seen):
    a, b = seen["141221A", 1], seen["141221A", 2]
    fade, error = b[0] - a[0], math.hypot(a[1], b[1])
    span = 2.5 * math.log10(b[6] / a[6])
    check(
        f"GRB 141221A: fainter by {fade:.2f} +- {error:.2f} mag on the second pass, decay index"
        f" {fade / span:.2f} +- {error / span:.2f}",
        abs(fade - 1.03) < 0.0051
        and abs(error - 0.10) < 0.0051
        and abs(fade / span - 1.42) < 0.0051
        and abs(error / span - 0.13) < 0.0051,
    )
    apart = math.hypot(a[4] - b[4], a[5] - b[5])
    minutes = 60 * (b[6] - a[6])
    check(
        f"GRB 141221A: the two passes are {minutes:.0f} minutes apart, their positions {apart:.3f} arcsec",
        round(minutes) == 107 and apart < 0.05,
    )


def later_photometry(g, hours):
    """GRB 190106A: the R magnitudes of Zhu et al. (2023) on both sides of the pass."""
    t, published, _, lines = light_curve("190106A")
    two = [(t[i], published[i]) for i, r in enumerate(lines) if r["source"].startswith("Zhu")]
    value = power_law(*two, hours)
    check(
        f"GRB 190106A: Zhu et al. (2023) interpolated to the pass give G = {value:.2f}, Gaia {g:.2f}",
        abs(value - 20.34) < 0.0051 and abs(value - g) < 0.2,
    )


def other_positions(seen):
    """Distance of Gaia's positions from those of other telescopes."""
    distance = {}
    for burst in BURSTS:
        part = [r for r in rows("published_positions.csv") if r["burst"] == burst]
        for r, east, north in zip(part, *offsets(part, burst)):
            distance[burst, r["telescope"], r["source"]] = math.hypot(
                east - seen[burst, 1][4], north - seen[burst, 1][5]
            )
    *close, far = sorted(distance.values())
    nearest = min(distance, key=distance.get)
    check(
        f"{len(close)} of {len(distance)} published positions lie {close[0]:.2f} ({nearest[1]}, GRB"
        f" {nearest[0]}) to {close[-1]:.2f} arcsec from Gaia's, one {far:.1f} arcsec",
        (len(close), round(close[0], 2), round(close[-1], 2), round(far, 1)) == (10, 0.10, 0.63, 4.2)
        and nearest[:2] == ("190106A", "ZTF"),
    )


def catalogue_entries():
    """The catalogue position of GRB 141221A is off because both scans ran in nearly the same direction."""
    table = rows("gaia_entries.csv")
    errors = np.concatenate([column(table, "ra_error_mas"), column(table, "dec_error_mas")]) / 1000
    entry = table[0]
    offset = np.concatenate(offsets([entry], entry["burst"]))
    x, y = offset / (float(entry["ra_error_mas"]) / 1000, float(entry["dec_error_mas"]) / 1000)
    c = float(entry["ra_dec_correlation"])
    chi2 = (x * x - 2 * c * x * y + y * y) / (1 - c * c)
    check(
        f"GRB {entry['burst']}: the catalogue entry lies {np.hypot(*offset):.2f} arcsec from the published"
        f" position, chi-square {chi2:.1f} for two degrees of freedom; errors of the three entries"
        f" {errors.min():.2f} to {errors.max():.2f} arcsec",
        round(np.hypot(*offset), 1) == 1.7
        and round(chi2, 1) == 3.8
        and (round(errors.min(), 1), round(errors.max(), 1)) == (0.4, 0.9),
    )


# ------------------------------------------------------------------ Section 4


def other_passes(near):
    """Nothing else at the three positions between 2014 and 2020."""
    others = [p for p in near if p["recorded"] and not p["detection"]]
    counts = {b: sum(p["burst"] == b for p in others) for b in BURSTS}
    lost = sum(not p["recorded"] for p in near)
    total = [sum(p["burst"] == b for p in near) for b in BURSTS]
    check(
        "passes over the three positions: {} + {} + {} = {}, ".format(*total, len(near))
        + f"of which 4 with an afterglow, {len(others)} others, {lost} without the stars of the field",
        (total, len(others), lost) == ([57, 100, 54], 194, 13),
    )
    closest = {b: min(p["radius"].min() for p in others if p["burst"] == b) for b in BURSTS}
    check(
        "nearest row of the log on the other passes: "
        + ", ".join(f"GRB {b} {closest[b]:.1f} arcsec on {counts[b]}" for b in BURSTS),
        [round(closest[b], 1) for b in BURSTS] == [26.9, 5.2, 11.4]
        and [counts[b] for b in BURSTS] == [49, 94, 51],
    )
    following = {
        b: min(p["hours"] for p in others if p["burst"] == b and p["hours"] > 0) / 24 for b in BURSTS
    }
    soon = sum(0 < p["hours"] < 60 * 24 for p in others)
    check(
        "next passes after the detections: "
        + ", ".join(f"GRB {b} {following[b]:.0f} days" for b in BURSTS)
        + f" after the burst; {soon} passes within 60 days",
        [round(following[b]) for b in BURSTS] == [31, 31, 33] and soon == 7,
    )
    before = -60 * max(p["hours"] for p in others if p["burst"] == "160629A" and p["hours"] < 0)
    check(f"GRB 160629A: the pass {before:.0f} minutes before the burst shows nothing", round(before) == 49)


def steady_sources(fields, seen):
    """Would a steady source of the same brightness have been recorded on the other passes?"""
    distance = {
        b: min(
            np.hypot(*offsets([r], b))[0]
            for r in rows("gaia_catalogue.csv.gz")
            if r["burst"] == b and int(r["passes"]) >= 3
        )
        for b in BURSTS
    }
    check(
        "nearest catalogue entry of three or more passes: "
        + ", ".join(f"GRB {b} {distance[b]:.0f} arcsec" for b in BURSTS),
        [round(distance[b]) for b in BURSTS] == [36, 24, 34],
    )
    bright = {
        b: min(
            np.hypot(*offsets([r], b))[0]
            for r in rows("gaia_catalogue.csv.gz")
            if r["burst"] == b and float(r["g"] or 99) < 15
        )
        for b in BURSTS
    }
    check(
        "nearest star brighter than G = 15: " + ", ".join(f"GRB {b} {bright[b]:.0f} arcsec" for b in BURSTS),
        min(bright.values()) > 60,
    )
    share = {}
    for key, values in seen.items():
        recorded = []
        for p in fields:
            if p["burst"] == key[0] and p["recorded"] and not p["detection"]:
                alike = (np.abs(p["star_g"] - values[0]) < 0.3) & (p["star_radius"] < 280)
                recorded.extend(p["star_seen"][alike])
        share[key] = np.mean(recorded)
    check(
        "share of the passes that recorded stars within 0.3 mag of the afterglow: "
        + ", ".join(f"{v:.2f} (GRB {k[0]}, pass {k[1]})" for k, v in share.items()),
        [round(v, 2) for v in share.values()] == [0.74, 0.12, 0.79, 0.69],
    )


def unidentified(fields):
    """Rows of the log on the four passes that belong to no steady source."""
    entries = [r for r in rows("gaia_catalogue.csv.gz") if int(r["passes"]) < 3]
    unknown, confirmed, rates = 0, [], []
    for p in (p for p in fields if p["detection"]):
        short = [r for r in entries if r["burst"] == p["burst"]]
        east, north = offsets(short, p["burst"])
        good = (column(short, "spurious_class") == 0) & (column(short, "verified_passes") > 0)
        alone = np.flatnonzero(p["star_distance"] > 5)
        for k in alone:
            distance = np.hypot(east - p["east"][k], north - p["north"][k])
            # the entry of GRB 141221A lies 1.5 arcsec from its two rows, within its own errors
            if distance.min() < 1.6 and good[distance.argmin()]:
                confirmed.append(int(p["ids"][k]))
        circle = math.pi * float(BURSTS[p["burst"]]["search_radius_arcsec"]) ** 2
        rates.append(1e5 * (len(alone) - 1) * circle / (np.ptp(p["east"]) * np.ptp(p["north"])))
        unknown += len(alone)
    check(
        f"{unknown} rows of the log on the four passes lie more than 5 arcsec from every entry of three or"
        f" more passes; {len(confirmed)} belong to an entry that the image processing verified, those of the"
        " afterglows",
        unknown == 28 and confirmed == list(PASSES),
    )
    check(
        "chance that one of the others falls into the search circle, in 100,000: "
        + ", ".join(f"{r:.1f}" for r in rates),
        round(max(rates)) == 12,
    )


def motion():
    """Asteroids would move along the scan while they cross the nine detectors."""
    printed = (0.59, 0.49), (-1.00, 1.13), (0.64, 0.75), (-0.07, 0.74)
    for (transit, (burst, number)), expected in zip(PASSES.items(), printed):
        d = readings(transit)
        use = d["used_in_astrometry"]
        hours = (d["time_at_gaia"] - d["time_at_gaia"].mean()) * 24
        weight = 1000 / d["along_scan_error_mas"][use]
        line, covariance = np.polyfit(
            hours[use], d["along_scan_mas"][use] / 1000, 1, w=weight, cov="unscaled"
        )
        error = math.sqrt(covariance[0, 0])
        check(
            f"GRB {burst}, pass {number}: motion along the scan {line[0]:+.2f} +- {error:.2f} arcsec/h",
            np.abs(np.subtract((line[0], error), expected)).max() < 0.0051 and abs(line[0]) < 2 * error,
        )


def asteroids():
    """Known asteroids near the positions, as seen from Gaia."""
    bright = [r for r in rows("asteroids.csv") if float(r["magnitude_v"]) <= 22]
    for burst, limit in (("141221A", 11.7), ("190106A", 6.0)):
        near = min((r for r in bright if r["burst"] == burst), key=lambda r: float(r["arcmin_from_position"]))
        check(
            f"GRB {burst}: the nearest asteroid brighter than V = 22 is {near['asteroid']}, V ="
            f" {near['magnitude_v']}, at {near['arcmin_from_position']} arcmin",
            float(near["arcmin_from_position"]) == limit,
        )
    speed = {
        b: [
            abs(float(r["arcsec_per_hour_along_scan"]))
            for r in bright
            if (r["burst"], r["service"]) == (b, "JPL")
        ]
        for b in BURSTS
    }
    count = [len(v) for v in speed.values()]
    chance = 1e6 * max(count) * math.pi * (0.8 / 3600) ** 2
    check(
        "asteroids brighter than V = 22 in one square degree: {}, {} and {}, ".format(*count)
        + f"at most {chance:.1f} in a million per search circle",
        count == [11, 0, 23] and chance < 4,
    )
    slow = sum(v < 1.5 for v in speed["190106A"])
    check(
        f"along the scan those near GRB 141221A move by {min(speed['141221A']):.0f} arcsec/h or more, "
        f"{slow} of those near GRB 190106A by less than 1.5",
        round(min(speed["141221A"])) == 18 and slow == 3,
    )


# ------------------------------------------------------------------ Figures


def style():
    import logging

    import matplotlib

    matplotlib.use("Agg")
    logging.getLogger("fontTools").setLevel(logging.ERROR)
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "font.family": "cmr10",
            "mathtext.fontset": "cm",
            "axes.formatter.use_mathtext": True,
            "font.size": 9.5,
            "axes.titlesize": 9.5,
            "axes.linewidth": 0.6,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "xtick.minor.width": 0.4,
            "ytick.minor.width": 0.4,
            "pdf.fonttype": 42,
        }
    )
    return plt


INK, WARM, GREY = "#173757", "#c8501e", "#6b6b6b"


def save(fig, name):
    fig.savefig(
        HERE / "figures" / name,
        bbox_inches="tight",
        pad_inches=0.03,
        metadata={"CreationDate": None, "Creator": None, "Producer": None},
    )
    print(f"figures/{name} written")


def figure_afterglows(near, seen, forecast):
    """Light curves with Gaia's points, and the nearest row of the log on every pass."""
    plt = style()
    fig, axes = plt.subplots(2, 3, figsize=(6.26, 3.2), gridspec_kw={"wspace": 0.08, "hspace": 0.5})
    fig.subplots_adjust(0, 0, 1, 1)
    ranges = {"141221A": (0.02, 30), "160629A": (0.1, 100), "190106A": (0.2, 200)}
    for ax, burst, letter in zip(axes[0], BURSTS, "abc"):
        ax.set(xscale="log", xlim=ranges[burst], ylim=(23.2, 15), xlabel="hours after the burst")
        t, g, error, lines = light_curve(burst)
        limit = np.array([bool(r["limit"]) for r in lines])
        ax.errorbar(
            t[~limit],
            g[~limit],
            error[~limit],
            fmt="o",
            ms=2.8,
            color=GREY,
            elinewidth=0.7,
            label="published",
        )
        for x, y in zip(t[limit], g[limit]):
            ax.plot(x, y, "_", ms=6, color=GREY)
            ax.annotate(
                "",
                (x, y + 0.8),
                (x, y),
                arrowprops={"arrowstyle": "->", "color": GREY, "lw": 0.7, "shrinkA": 0},
            )
        for key in (k for k in seen if k[0] == burst):
            hours = PRINTED[key][1]
            ax.errorbar(
                hours, *forecast[key], fmt="s", ms=5, mfc="white", color=INK, elinewidth=0.9, label="forecast"
            )
            ax.errorbar(
                hours, *seen[key][:2], fmt="D", ms=3.8, color=WARM, elinewidth=0.9, zorder=5, label="Gaia"
            )
        ax.set_xticks([x for x in (0.1, 1, 10, 100) if ranges[burst][0] <= x <= ranges[burst][1]])
        ax.xaxis.set_major_formatter("{x:g}")
        ax.set_yticks(range(16, 24, 2))
        ax.set_title(f"({letter}) GRB {burst}", loc="left")
    axes[0, 2].legend(loc="lower left", frameon=False, fontsize=8.5, handletextpad=0.2, borderaxespad=0.1)
    axes[0, 0].set_ylabel("magnitude $G$")
    for ax, burst, letter in zip(axes[1], BURSTS, "def"):
        for p in (p for p in near if p["burst"] == burst and p["recorded"]):
            year = 2010 + (TRIGGER[burst] + timedelta(hours=p["hours"]) - datetime(2010, 1, 1)).days / 365.25
            look = {"ms": 4.5, "color": WARM} if p["detection"] else {"ms": 2.4, "color": INK}
            ax.plot(year, p["radius"].min(), "o", **look)
        ax.set(
            yscale="log", xlim=(2014.3, 2020.3), ylim=(0.15, 150), xlabel="year", xticks=[2015, 2017, 2019]
        )
        ax.set_yticks([1, 10, 100], ["1", "10", "100"])
        ax.set_title(f"({letter}) GRB {burst}", loc="left")
    axes[1, 0].set_ylabel("nearest detection (arcsec)")
    for ax in axes[:, 1:].flat:
        ax.tick_params(labelleft=False)
    save(fig, "afterglows.pdf")


def figure_readings():
    """The nine detector readings of each pass."""
    plt = style()
    fig, axes = plt.subplots(1, 4, figsize=(6.26, 1.25), gridspec_kw={"wspace": 0.32})
    fig.subplots_adjust(0, 0, 1, 1)
    for ax, (transit, key), letter in zip(axes, PASSES.items(), "abcd"):
        d = readings(transit)
        seconds = (d["time_at_gaia"] - d["time_at_gaia"].mean()) * 86400
        ax.axhline(
            weighted_mean(d["flux"][d["accepted"]], d["flux_error"][d["accepted"]])[0], color=GREY, lw=0.7
        )
        for use, colour, face in (
            (d["accepted"], INK, INK),
            (~d["accepted"] & ~d["rejected"], INK, "white"),
            (d["rejected"], WARM, WARM),
        ):
            error = d["flux_error"][use]
            ax.errorbar(
                seconds[use], d["flux"][use], error, fmt="o", ms=3.5, color=colour, mfc=face, elinewidth=0.8
            )
        ax.set(
            xlim=(-24, 24),
            ylim=(0, 750 if d["rejected"].any() else 210),
            xticks=[-20, 0, 20],
            xlabel="time (s)",
        )
        ax.set_title(f"({letter}) GRB {key[0]}, {PRINTED[key][1]:.1f} h", loc="left", fontsize=8.5)
    axes[0].set_ylabel("electrons per second")
    save(fig, "readings.pdf")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--figures", action="store_true", help="redraw the figures")
    arguments = parser.parse_args()

    print("Section 2. Gaia's records, the bursts and the forecasts")
    time_at_gaia = clock()
    fields = passes("gaia_log_fields.csv.gz", time_at_gaia)
    near = passes("gaia_log_positions.csv.gz", time_at_gaia)
    precision(fields)
    bursts_examined()
    further_positions(time_at_gaia)
    forecast = forecasts()

    print("\nSection 3. The observations")
    seen = {}
    for transit, key in PASSES.items():
        field = next(p for p in fields if p["detection"] == key)
        seen[key] = observation(transit, field, forecast[key])
    colours()
    outlier(next(t for t, key in PASSES.items() if key == ("141221A", 1)))
    other_field(seen["141221A", 1][0])
    fading(seen)
    later_photometry(seen["190106A", 1][0], seen["190106A", 1][6])
    other_positions(seen)
    catalogue_entries()

    print("\nSection 4. Other explanations")
    other_passes(near)
    steady_sources(fields, seen)
    unidentified(fields)
    motion()
    asteroids()

    if arguments.figures:
        print()
        figure_afterglows(near, seen, forecast)
        figure_readings()
    failed = results.count(False)
    print(f"\n{len(results) - failed} of {len(results)} checks passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
