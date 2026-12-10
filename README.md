# Supplementary Material

Bosen, A. K., Harris, S. E., and Neely, S. T. *Predicting hearing-aid benefit
before fitting.* Submitted to Frontiers in Audiology and Otology.

This repository is the paper's Supplementary Material: what is needed to
reproduce the numbers and the figures, and nothing else. The manuscript itself
is not here.

## What reproduces today, and what does not

**The three figures reproduce from this repository alone.** They are drawn from
`figs/figdata.json`, which holds the plotted values, so the commands below
redraw Figures 1, 2 and 3 with no further input.

**The numbers do not.** `hab_manuscript.m` recomputes every numbered value in
the paper, but it reads individual-level measurements from 97 adults that are
not in this repository. Whether those measurements can be posted is a question
for the Boys Town National Research Hospital Institutional Review Board and for
the consent under which they were collected, and it is not yet settled. Until it
is, they are available from the authors on request, as the paper's data
availability statement says, and the code here serves as the exact specification
of the analysis rather than as a working replication.

## The numbers

    matlab -nodisplay -batch "hab_manuscript"

`hab_manuscript.m` prints the values in document order, section by section, each
labeled with the section of the paper it belongs to. It reads the data through
`hab_prediction.m`, which assembles the analysis matrices from a workbook with
one row per participant across four sheets (audiometry and tympanometry, hearing
history and the RHHI, the consonant test, hearing-aid details) together with
trial-level files for the consonant test and the loudness scaling. The comments
in both files name the columns they expect, so the input they require can be read
off the code.

Two details in it are worth knowing, because both are places where a
reimplementation would silently go wrong. In the consonant-test sheet, columns
3 to 6 are per-block percent correct and columns 8 to 11 are the matching
functional averages; using the second set as the first yields plausible-looking
nonsense. And three Run-3 entries exceed 100 percent and are screened to NaN, so
the block-3 comparison rests on 37 of the 40 aided ears rather than all of them.

## The figures

    matlab -nodisplay -batch "hab_manuscript('figdata')"
    cd figs && python3 gen_fig1.py && python3 gen_fig2.py && python3 gen_fig3.py
    python3 -c "import render; [render.render('fig%d' % n) for n in (1, 2, 3)]"

The first command rewrites `figs/figdata.json` and needs the data; the rest do
not, so the second and third commands alone redraw the figures as published.
`figdata.json` is written by the same helpers that produce the numbers in the
text, so a figure and the text cannot disagree about a value. Each generator
writes a self-contained pltfile with its data inline, and `render.py` runs
`tplt -m8` to SVG and `rsvg-convert` to PNG. The `.plt` files can be read
without either tool, since each one carries its own data.

The 40 values in `figdata.json` are the coordinates of the points Figure 1
plots.

## The unaided speech intelligibility index

`sii_unaided.m` computes the index reported post hoc in section 4.1, by the
one-third-octave procedure of ANSI S3.5-1997 with self-speech masking and the
upward spread of masking. Its speech and noise spectra are measured from the
test material rather than taken from the standard's tables, which the stimulus
set makes possible: each test token is speech plus noise and the matching
practice token is the same speech at 60 dB SNR, so subtracting one from the other
recovers the noise. The speech component is built at unit rms and presented at
65 dB SPL, which fixes the calibration.

Those band levels are cached in `sii_bands.mat`, so this part reproduces from
this repository alone, without the stimulus waveforms, which are not here. Only
the per-ear step needs the audiograms.

Two choices in it look like shortcuts and are not. The spectra are measured over
the speech-active part of each token rather than the whole file, because the
leading and trailing silence dilutes the speech but not the noise and puts every
token about 1.6 dB below its nominal SNR; measured in speech the ratios come back
at nominal within 0.6 dB, which is the check that the basis is right. And the
level distortion factor is omitted because at this presentation level it clips
to 1.

## The pre-analysis plan

`PRESPECIFICATION.md` is the plan as it stood before the predictive analyses were
run. It fixes the candidate predictors, the outcome and the cross-validation
scheme in advance. It is included because it is what lets a reader check which
analyses in the paper were planned and which were not: section 6 of it is the
reason some results are labeled post hoc, and the labels can be verified against
it rather than taken on trust.

## One thing to know before rerunning the consonant test

Each consonant token was mixed with noise at its own signal-to-noise ratio:
18 dB for b and v, 15 for n, 4 for d, 3 for g, and 0 for k, s, sh, t and z.
These are the values in the distributed waveforms and in the trial logs, and the
ones section 2.3 of the paper reports. Table 2 of the Hajicek et al.
task-development preprint gives 15 dB for b and v, which is the center value of
a three-level manipulation in an earlier experiment rather than the tokens used
here; the authors of that paper intend to correct it. Take the values from the
waveforms.

## Dependencies

MATLAB with the Statistics and Machine Learning Toolbox (`fitlm`) for the
numbers, Python 3 for the figure generators, and PLT with `rsvg-convert` to
render them.

## License

The code is released under the MIT license; see `LICENSE`. The license covers
the code only. It says nothing about the measurements, which are not in this
repository.
