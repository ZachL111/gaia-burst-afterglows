# Data

All files were downloaded on 24 December 2026 and need no login, or were
compiled from sources read on that day. An empty field means that no value is
given.

| File | Content | Source |
|---|---|---|
| `gaia_log_positions.csv.gz` | On-board detection log: all rows in squares 3.6 arcmin wide centred on the three positions, on every pass from 2014 to 2020. `code` is the magnitude estimated on board, G = 21 - code / 64 | [Gaia archive](https://www.cosmos.esa.int/web/gaia/data-release-4), table `gaiadr4.onboard_detection_af_xp` |
| `gaia_log_fields.csv.gz` | The same log in square fields 9.6 arcmin wide, on 76 of these passes | same |
| `gaia_catalogue.csv.gz` | Catalogue entries within 7.5 arcmin of the positions, with proper motion (mas per year), magnitude and number of passes. The verified passes and the spurious class are given for entries made of one or two passes | same, `gaiadr4.all_source_astrometry` and `gaiadr4.all_source_photometry` |
| `gaia_entries.csv` | The three entries that hold the afterglows: astrometry and mean flux | same |
| `gaia_light_curves.csv` | Their light curves, one row per pass, with flux (electrons per second) and magnitude in G, BP and RP | same, product `EPOCH_PHOTOMETRY` |
| `gaia_detectors.csv` | The nine detector readings of each pass: time, flux, flags, position along the scan | same, `EPOCH_PHOTOMETRY_CCD` and `EPOCH_ASTROMETRY` |
| `gaia_clock.csv` | On-board time and barycentric coordinate time of 61 instants | same, `gaiadr4.commanded_scan_law` |
| `gaia_other_field.csv` | First pass over GRB 141221A: log rows of the other field of view on the same detector row, with their distance from the source at the first and sixth of the nine detectors and on BP and RP | same, `gaiadr4.onboard_detection_af_xp`; distances computed here from the scan law |
| `swift_bursts.csv` | 444 bursts, and the passes of Gaia within 48 hours and 0.41 degrees | time and position from the [Swift burst table](https://swift.gsfc.nasa.gov/archive/grb_table/), NASA; passes computed here from the scan law; notes from the circulars named |
| `bursts.csv` | Trigger time, position and search radius of the three bursts | [GCN Circulars](https://gcn.nasa.gov/circulars) named in the file |
| `published_positions.csv` | Positions of the three afterglows from other telescopes | same, and I. Andreoni et al. (2020), [doi:10.3847/1538-4357/abbf4c](https://doi.org/10.3847/1538-4357/abbf4c), Table 1 |
| `published_photometry.csv` | Published magnitudes, with the difference between G and the band | same, and Z.-P. Zhu et al. (2023), [doi:10.3847/1538-4357/acbd96](https://doi.org/10.3847/1538-4357/acbd96); difference computed here |
| `forecasts.csv` | Magnitudes forecast before the log was read | computed here from the published magnitudes |
| `further_bursts.csv` | GRB 150323A and GRB 171123A, read after the three detections were known: position, search radius, detector row and forecast for each of the two passes | positions from the circulars named in the file; the rest computed here |
| `gaia_further_log.csv` | The log in square fields 9.6 arcmin wide around these two positions, on these four passes | as `gaia_log_positions.csv.gz` |
| `gaia_further_stars.csv.gz` | Catalogue stars with G = 15 to 21.5 within 15 arcmin of these positions that crossed a detector on these passes and have no neighbour within 3 arcsec. `transit_id` is the row of the log within 0.6 arcsec, empty if there is none | same, `gaiadr4.gaia_source` and `gaiadr4.onboard_detection_af_xp`; detector row computed here from the scan law |
| `asteroids.csv` | Known asteroids near the positions at the times of the passes, as seen from Gaia | [JPL Small-Body Identification](https://ssd.jpl.nasa.gov/tools/sb_ident.html) down to V = 22, and eight objects from [SkyBoT](https://ssp.imcce.fr/webservices/skybot/), moved to the position of Gaia with [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) |

Times in the Gaia files are days of barycentric coordinate time (TCB) since
JD 2455197.5. `time_at_gaia` is the time at the spacecraft, `time_barycentric`
includes the light travel time to the barycentre of the solar system. The
on-board time of a log row, in nanoseconds, is `(transit_id >> 17) * 204800`.
Bit 1 of `flags` means "predicted position computation failed or predicted
position outside window", bit 6 "excluded from the generation of the mean source
photometry", bit 7 "rejected in the source accumulation process", that is, an
outlier. The release has a separate mark for removed cosmic rays, bit 7 of
`ccd_proc_flags`, which is not included here. It is not set for the outlier.

`published_photometry.csv` is not a complete collection. Its times follow the
circulars, and most are the middle of the exposure. Circulars 23636 and 23668
give the start, and circular 19623 does not say which it gives. The last TAROT
value, exposed from 1536 to 2486 s, is placed at the geometric mean of these
times. Circular 23660 prints 8.0 h for the Liverpool magnitude, but its start
time in UT gives the 7.6 h used here. Circular 23636 prints 5.97 h for an
exposure that ended at 19:48:25 UT, which is 6.23 h after the burst. Zhu et al.
give 23.59 h and R = 19.77 for the magnitude listed at 23.33 h.

The forecast for GRB 171123A is the mean of two estimates. One continues R =
22.7 at 14.5 h (GCN 22162) with a decay index of 1.2, the other is a power law
fitted to this value and to the limits in circulars 22154, 22157, 22160
and 22169. The forecast for GRB 150323A lies halfway between R = 20.3 at 15.6 h
(GCN 17642) and the limit of 21.2 at 20.4 h (GCN 17647), both continued with the
same index. G was taken to be 0.11 mag fainter than R for the first burst and
0.12 mag for the second. Within 5 minutes of the two passes over GRB 150323A all
rows of the log from the detector row of the position are virtual objects, as a
query by time alone shows.

The Gaia tables were selected by place and time. Positions and a few other
values were rounded and some times and units converted, nothing else was
changed. Rows of the log that belong to artificial detections (virtual objects)
were left out. JPL was asked for a field of one square degree around each
position and lists no asteroid brighter than V = 22 near GRB 160629A. SkyBoT was
asked for a circle of one degree and lists 141 objects around GRB 141221A, 185
around GRB 190106A and none around GRB 160629A. For the first two the file keeps
the three nearest of any brightness and the nearest down to V = 22. The motion
is given in total and along the direction of Gaia's scan.

## Details of the measurements

These steps are not all in the paper, but they affect the numbers.

**Errors of the forecasts.** The errors in `forecasts.csv` were fixed together
with the forecasts. Each is the square root of a sum of squares, with 0.10 mag
for the conversion to G in every case. For GRB 141221A the other terms are 0.3
mag for the LCOGT value, 0.22 mag for the unfiltered TAROT value, 0.10 mag for a
possible curvature of the light curve and, after the LCOGT value, 0.3 in the
decay index. Between the two values their errors are weighted by the distance in
the logarithm of time. For GRB 160629A the terms are 0.06 mag for the BTA value,
0.25 mag for its single comparison star, 0.15 in the decay index and 0.03 mag
for spectral indices of 0.4 or 1.2 instead of 0.8. For GRB 190106A they are 0.08
mag for the AbAO value, 0.10 mag for the different telescopes, 0.7 in the decay
index and half the difference of the two estimates. In the fit to the six
magnitudes 0.10 mag was added in quadrature to each error.

**Share of recorded stars (Section 4).** The 76 passes in
`gaia_log_fields.csv.gz` are the four with an afterglow and, for each position,
24 others chosen beforehand from those within 0.28 degrees of the centre line.
The share comes from the 71 of these 72 that record enough of the bright stars.
It is the share of the catalogue entries of three or more passes within 280
arcsec for which the log has a row within 1 arcsec. The rows of a pass were
selected within 8 s of its time, which on seven passes cuts off a small corner
of the field, more than 380 arcsec from the centre.

**Passes after the bursts (Section 2.2).** The scan law was read from the
archive in steps of two minutes. Our copy lacks the time from 6 September 2017,
23:58, to 6 November 2017, 0:00. For the 14 bursts of this time and of the two
days before it, the pointing was computed with the equations of the nominal scan
law, with constants fitted to the 60 days before. It agrees within 0.001 degrees
with 314 pointings of these 60 days that were read from the archive for other
positions, and within 0.002 degrees with the law after the gap. The only pass
found is the one after GRB 170912B. Swift saw no optical afterglow of this burst
(GCN 21881), which lies behind much dust. The log was not read there. GRB
180409A has no time in the Swift table and is left out.

**Passes over the three positions (Section 4).** The 57, 100 and 54 passes are
those on which the log has a row in the squares of `gaia_log_positions.csv.gz`.
By the scan law the positions of GRB 141221A, GRB 160629A and GRB 190106A came
within 0.36 degrees of the centre line on 4, 8 and 3 further passes without such
a row. On all but one of these the distance was more than 0.31 degrees, near the
edge of the detectors. Virtual objects are left out of the count. None of them
lies within 5 arcsec of a position either.

## Terms and acknowledgements

The files keep the terms of their providers. None of the providers has reviewed
or approved this work.

- **Gaia.** Credit: ESA/Gaia/DPAC. All files whose names begin with `gaia_` are
  extracts of Gaia Data Release 4 under the licence
  [CC BY-NC 3.0 IGO](https://creativecommons.org/licenses/by-nc/3.0/igo/). They
  may be passed on and changed for non-commercial purposes only. The same holds
  for the passes in `swift_bursts.csv` and the passes and detector rows in
  `further_bursts.csv`, computed here from Gaia's scan law. "This work has
  made use of data from the European Space Agency (ESA) mission Gaia
  (https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and
  Analysis Consortium (DPAC,
  https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for the DPAC has
  been provided by national institutions, in particular the institutions
  participating in the Gaia Multilateral Agreement."
- **NASA.** The Swift burst table and the GCN Circulars are public. Single
  values are quoted here with their sources.
- **JPL.** Small-body identification, NASA/JPL Solar System Dynamics. "Giorgini,
  JD and JPL Solar System Dynamics Group, NASA/JPL Horizons On-Line Ephemeris
  System, <https://ssd.jpl.nasa.gov/horizons/>, data retrieved 2026-DEC-24."
- **SkyBoT.** "This research has made use of LTE SkyBoT VO tool."
- **SVO.** The differences between G and other bands were computed with filter
  curves of the
  [SVO Filter Profile Service](https://svo2.cab.inta-csic.es/theory/fps/). "This
  research has made use of the SVO Filter Profile Service 'Carlos Rodrigo',
  funded by MCIN/AEI/10.13039/501100011033/ through grant PID2023-146210NB-I00."
