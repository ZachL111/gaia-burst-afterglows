# Gaia detections of three gamma-ray burst afterglows

**Zachary J. Lewis** | Independent researcher

[zachthinksmedia@gmail.com](mailto:zachthinksmedia@gmail.com) | December 2026

[Read the paper](gaia-burst-afterglows.pdf) | [LaTeX source](gaia-burst-afterglows.tex) | [Verifier](verify.py) | [Data](data/README.md)

## Result

Within 31 hours after the gamma-ray bursts GRB 141221A, GRB 160629A and GRB
190106A, ESA's Gaia spacecraft passed by chance over their positions. Its fourth
data release of 2 December 2026 contains light of all three afterglows, the
fading sources that such bursts leave behind. GRB 141221A was observed on two
passes and faded by 1.03 ± 0.10 mag between them. The other two were observed
once each, and their identification rests on position, time and a brightness
within 0.5 mag of the forecast.

| Burst | Observed by Gaia (UT) | Hours after the burst | G magnitude |
|---|---|---:|---:|
| GRB 141221A | 21 December 2014, 09:58:51 | 1.86 | 20.19 ± 0.04 |
| GRB 141221A | 21 December 2014, 11:45:25 | 3.64 | 21.22 ± 0.09 |
| GRB 160629A | 30 June 2016, 01:44:35 | 3.42 | 20.34 ± 0.05 |
| GRB 190106A | 7 January 2019, 19:38:42 | 30.07 | 20.48 ± 0.06 |

NASA's Swift satellite determined precise positions of 444 bursts between July
2014 and January 2020. Gaia passed over 29 of them within 48 hours. The data
release includes a log of the detections made on board. This log was read at the
three bursts for which published light curves implied a bright enough source,
and later at two less certain ones. It contains nothing at GRB 171123A and has
no data for GRB 150323A. On 194 other passes over the positions of the three
afterglows it contains nothing within 5 arcsec. The criterion for a detection,
fixed beforehand, excluded catalogued sources and so gave no result, because the
release lists the afterglows themselves. It was changed after the data had been
seen. The afterglows were known from other telescopes. No earlier report of the
afterglow of a known burst in Gaia data was found. The Astrophysics Data System
and The Astronomer's Telegram could not be searched.

## Files

| File | Contents |
|---|---|
| [gaia-burst-afterglows.pdf](gaia-burst-afterglows.pdf), [gaia-burst-afterglows.tex](gaia-burst-afterglows.tex) | The paper and its source |
| [verify.py](verify.py), [verification.txt](verification.txt) | Program that recomputes the numbers in the paper, and its recorded output |
| [requirements.txt](requirements.txt) | The packages that the program needs |
| [data/](data/README.md) | Extracts of Gaia's log and catalogue, published positions and magnitudes, the bursts of the Swift table and asteroids, with sources and terms |
| [figures/](figures) | The two figures of the paper |
| [SHA256SUMS](SHA256SUMS) | File hashes for this copy |

## Reading the argument

1. **Section 2.** Gaia's records, the bursts examined, the forecasts made before
   the log was read, and the criterion for a detection.
2. **Section 3.** Times, positions and magnitudes, the detector reading that was
   left out, and the comparison with other telescopes.
3. **Sections 4 and 5.** Steady sources, false detections and asteroids, and the
   limits of the identification.

## Reproduction

Run the following with Python 3.9 or later.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -I -B verify.py
```

The program checks 65 statements of the paper against the files in `data/` and
takes about a second. The expected output is in
[verification.txt](verification.txt). With the option `--figures` the program
also redraws the figures. To rebuild the PDF, use Tectonic or two passes of
pdfLaTeX.

```sh
tectonic gaia-burst-afterglows.tex
```

## Status and disclosure

This is an unrefereed preprint and has not undergone human peer review. The
verifier covers the arithmetic and the stated comparisons. It does not vouch for
the source data. Section 6 of the paper lists what the verifier leaves out.

Zachary J. Lewis is the sole author. The author credits **Claude Opus 5.6** and
**Claude Fable 5.2** (Anthropic) as AI research assistants. AI tools helped find
the detections, write the analysis code and prepare the manuscript.

The [MIT licence](LICENSE) covers the code and the text. The files in `data/`
keep the terms of their providers, given in [data/README.md](data/README.md).
The Gaia files, and the Gaia data shown in the two figures, are under CC BY-NC
3.0 IGO (credit: ESA/Gaia/DPAC) and may be used for non-commercial
purposes only.
