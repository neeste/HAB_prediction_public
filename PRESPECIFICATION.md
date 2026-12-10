# Prespecified tests for the next batch of aided ears

Written 2026-11-23, before any new aided ear has been measured. The two
hypotheses below were found by looking at the present 40 aided ears, so they
cannot be tested on those ears. This document fixes them, and the rule for
deciding them, in advance of new data. Nothing here is a result.

Companion to `HAB_prediction.md` and reproducible from `hab_manuscript.m`.

**Why this exists even though the manuscript does not cite it.** Section 3.2 of
the manuscript says of the reduced three-parameter model that it "is stated
here as a prespecified hypothesis for the next set of aided ears rather than as
a result of this one". That sentence is a claim about procedure, and it is true
only if the hypothesis and its decision rule were in fact fixed before any new
data existed. Sections 1 to 7 are what make it true rather than rhetorical. If
they were deleted, that sentence in the paper would have to be weakened.

Whether the tests are ever run is a separate matter. There is no cheap source
of new aided ears, since ears with little or no hearing loss were never fitted,
and the learning curve says more ears would barely narrow the interval on an
individual prediction. The tests may therefore sit unused, or be taken up by
someone replicating. Neither outcome affects the sentence above: what the paper
claims is that the hypothesis was fixed in advance, not that it will be tested.

## 1. What is already established on the 40 ears

Cross-validated by leave-one-out, predicting the aided functional average and
subtracting the measured unaided value, scored against benefit:

| model | parameters | R-squared (LOO) | RMSE, dB | r |
|---|---:|---:|---:|---:|
| wPTA + PTA3 + PC (the reported model) | 4 | 0.277 | 6.23 | 0.532 |
| level + difference + PC (same model, rewritten) | 4 | 0.277 | 6.23 | 0.532 |
| difference + PC | 3 | 0.290 | 6.17 | 0.553 |
| level + PC | 3 | 0.058 | 7.10 | 0.349 |
| 8 kHz threshold + PC | 3 | 0.305 | 6.10 | 0.558 |
| 6 kHz threshold + PC | 3 | 0.381 | 5.76 | 0.617 |
| 8 kHz threshold + PTA3 + PC | 4 | 0.260 | 6.29 | 0.523 |
| PC alone | 2 | 0.058 | 7.10 | 0.387 |
| wPTA + PTA3, no consonant test | 3 | 0.095 | 6.96 | 0.462 |

Every row of that table is reproduced by `hab_manuscript('prespec')`, using the
frozen definitions in section 2, so it can be checked against the code rather
than taken on trust.

Two readings follow, and both are the hypotheses below. Dropping the level term
costs nothing, so the audiogram contributes its configuration and not its
degree. And a single high-frequency threshold carries the configuration at
least as well as the two averages together, which is unsurprising given that
the difference correlates 0.853 with the 8 kHz threshold and 0.866 with the
high-minus-low slope.

## 2. Frozen definitions

These are fixed and will not be recomputed, refitted or reweighted.

- **wPTA** = speech-weighted average of the air-conduction thresholds at 0.25,
  1.5, 4 and 8 kHz, weights 0.0957287186, 0.3791137341, 0.3180954286,
  0.2070621186, in that order. The weights are frozen at these values. This
  quantity was written PTA in the copy of this document dated 2026-11-23 and
  is renamed here to match the manuscript. The definition is unchanged.
- **PTA3** = unweighted mean of the air-conduction thresholds at 1, 2 and 4 kHz.
- **level** = (wPTA + PTA3) / 2. **difference** = wPTA - PTA3. Note that
  `difference` is *not* the `dif` column of the candidate matrix in
  `hab_manuscript.m>candidates`, which is a questionnaire field.
- **ac6**, **ac8** = air-conduction threshold at 6 and at 8 kHz, in dB HL.
- **PC** = unaided qVCV percent correct from the pooled four-block confusion
  matrix, 200 trials, 65 dB SPL. This is what the section 1 table was computed
  from. A single block gives a cross-validated R-squared of 0.22 to 0.30 against
  0.277 pooled, reported in section 3.5 of the manuscript.
- **Target** = aided functional pure-tone average from the confusion matrix.
- **Benefit** = measured unaided functional average minus *predicted* aided
  functional average. The unaided value is never a predictor.

## 3. Test 1, primary: the level term is inert

**Hypothesis.** `aided pPTA ~ 1 + difference + PC` predicts new ears no worse
than `aided pPTA ~ 1 + wPTA + PTA3 + PC`.

**Confirmed if** the reduced model's RMSE on the new ears exceeds the
four-parameter model's by no more than 1.0 dB. The margin is set by the
outcome's own resolution: the sampling standard deviation of the aided
functional average is 2.24 dB, so a difference below 1 dB is not a difference
anyone can measure or a patient could notice.

**Refuted if** the reduced model is worse by more than 1.0 dB RMSE. The
four-parameter model then stands as reported and section 3.2's reparameterization
paragraph is left as a description of these 40 ears only.

## 4. Test 2, secondary: one high-frequency threshold replaces both averages

**Hypothesis.** `aided pPTA ~ 1 + ac8 + PC` predicts new ears at least as well
as the four-parameter model.

**Confirmed if** its RMSE on the new ears is lower than the four-parameter
model's and a one-sided Wilcoxon signed-rank test on the paired absolute
errors gives p below 0.05.

**Disclosure.** The 8 kHz threshold is the primary endpoint of this test
because it is a standard audiometric frequency and was named before the
remaining thresholds were examined. It was not the best performer. A scan of
single thresholds on these 40 ears put 6 kHz ahead of it, at 0.381 against
0.305, and `ac6 + PC` is recorded here as a **secondary** endpoint for that
reason: its advantage was selected by that scan and carries correspondingly
less weight. If 6 kHz outperforms 8 kHz again on the new ears, that is
evidence; if it is reported without this paragraph, it is not.

**Not a ceiling artifact.** One of the 40 ears has a no-response code, 120 dB HL
at 8 kHz and 100 at 6 kHz. Excluding it leaves `ac8 + PC` at 0.299 and
`ac6 + PC` at 0.367 against the four-parameter model's 0.277 on the same 39
ears, so the advantage does not come from that one point.

## 5. Validation design

The new ears are a held-out sample, not additional cross-validation folds.

1. Fit each of the three models once on the present 40 aided ears. Those
   coefficients are then fixed.
2. Predict each new ear. No refitting, no recentering, no pooling until step 4.
3. Score on the new ears alone: RMSE, mean absolute error, the paired Wilcoxon
   test above, and R-squared against the mean benefit of the new ears.
4. Only after step 3 is reported, refit on all ears pooled and report the
   leave-one-out figures for the record. The pooled figures do not decide
   either test.

**Minimum sample.** 20 new aided ears. Below that the comparison is reported as
descriptive and decides nothing, because the paired differences in absolute
error are themselves noisy at 6 dB.

**No-response thresholds.** An ear whose 6 or 8 kHz threshold is a no-response
is excluded from test 2 and retained in test 1, and the count is reported. No
substitute value is imputed.

**Missing data.** An ear missing any frozen variable is excluded from both
tests and counted.

## 6. What will not be done

- No reselection from the 16 candidates. The candidate search is closed.
- No refitting of the wPTA weights or the pPTA mapping.
- No addition of loudness scaling, self-reported handicap, age, or any
  post-fitting measure, all of which lowered cross-validated accuracy on the
  40 ears.
- No outlier removal beyond the two stated exclusion rules.
- No change to either margin or to the 0.05 threshold after the new ears are
  seen.
- No reporting of a cross-validated correlation in place of a cross-validated
  coefficient of determination.

## 7. Consequences

If test 1 confirms, the reduced three-parameter model becomes the reported
model and the manuscript's claim about configuration over degree is upheld on
data that did not generate it. If test 2 also confirms, the audiogram's
contribution reduces to a single high-frequency threshold, which is a stronger
and more clinically usable statement than either.

If both fail, the four-parameter model stands, section 3.2's reparameterization
remains a description of the original sample, and that outcome is to be
reported with the same prominence as a confirmation.

---

# 8. Prespecified re-analysis of fitting variability

**TRIGGER REOPENED AND RUN, 2026-12-10.** This section had been closed on
2026-11-23 on the premise that the verification for the missing aided ears
existed only as Verifit screenshots that would never be read. SN located those
screenshots and copied them to `Data/Verifit` on 2026-12-10. They are Audioscan
printouts carrying the numeric table view, so the premise was wrong. The sheet
was completed from them (`VERIFIT-EXTRACTION.md`), the usable count went from
18 ears to 32 of the 40, and the rule written below was applied unchanged.

**Outcome: the set-aside FAILS.** By section 8.3, on both of the grounds that
section names and for two of the four measures:

| measure | r with the residual | p | n | matched change in cv R-squared |
|---|---:|---:|---:|---:|
| mean deviation from target | +0.07 | 0.682 | 33 | -0.052 |
| **absolute deviation** | **-0.33** | **0.064** | 33 | **+0.067** |
| **aided SII** | **+0.28** | **0.088** | 37 | **+0.059** |
| aided sensation level | +0.12 | 0.513 | 33 | -0.023 |

Fitting accuracy recomputed under section 8.5: 224 ear-frequencies from 33
ears, mean -2.0 dB, SD 4.6 dB, within 5 dB at 74%, beyond 10 dB at 4%, against
the frozen 122, 18, -2.1, 4.4, 76% and 4%.

Section 8.1 named the absolute deviation, then at p 0.101, as the test at risk
if the sample doubled, and named in advance the two moves that would be
tempting afterwards. Neither was made: the signed deviation was not substituted
for the absolute one, and no ear was dropped. Ears excluded for missing data,
as section 8.4 permits and requires to be counted: of the 40 aided ears, three
have no verification record, two have one saved only as a graph and so carrying
no numbers, and two carry a target without a laboratory measurement, which
leaves 33. The aided SII rests on 37, since it is printed on the graph as well
as the table. The participant codes are in `VERIFIT-EXTRACTION.md`, which is not
part of the public supplement.

Two independent checks, run by the loudness-model session on 2026-12-10 and
logged in `Data/Verifit/_extraction/`:

- A separate extraction of the printouts, written independently and by a
  different method, agrees with the completed workbook on all 609 target,
  laboratory, personal and threshold values and on all 37 SII values.
- The outcome above was reproduced by running the code as it stood at bb4bea5,
  the commit before any of this work, on the completed sheet. The correlations
  and the rise from 0.210 to 0.269 are identical, so the failure does not depend
  on the change made to `sec_fitvar` at the same time. That change was to score
  each addition against the pre-fitting model refitted on its own ears; the
  frozen code scored against an unmatched baseline and closed with a hard-coded
  sentence asserting that no post-fitting measure improves the prediction.

One ear of the 33 carries a target at 1 and 2 kHz but none at 4 kHz, and the
frozen means use `omitnan`, so it enters on two frequencies. Section 8.2
specifies the mean over 1, 2 and 4 kHz without saying what a two-frequency ear
does, and section 8.4 permits exclusion for missing data provided the count is
reported. Both readings are reported: with that ear the absolute deviation is
-0.33 at p 0.064 on 33 ears, without it -0.34 at p 0.061 on 32, and every
verdict is the same. The manuscript states this.

Section 4.5 paragraph three of the manuscript was rewritten, and section 4.6,
section 5 and the abstract were qualified, on 2026-12-10.

One analysis was added to section 4.5 on 2026-12-10 that is NOT part of this
plan and is labeled exploratory in the text. The Personal block of the fitting
workbook shows that the devices participants arrived wearing sat 12.9 dB from
the same prescriptive target the laboratory fittings were verified against,
against 5.1 dB for those fittings, and almost entirely below it. `sec_owndev`
asks whether the ears whose own aid sat furthest below target are the ears the
laboratory fitting helped most; the correlations run -0.36 and +0.35 at p 0.102
and 0.113 on 22 ears. It is reported because section 4.5 now argues from the
size of the fitting deviation and the own-aid condition is the only place in
these data where that deviation is large. It is not confirmatory, it does not
enter any model, and no conclusion of this plan rests on it. The frozen baseline
below is left exactly as it was written.

A second analysis outside this plan was added on 2026-12-10, for a different
reason: it defends a prespecified result rather than extending it. The analyzer
records show that the prescriptive formula was not uniform, so the association
this plan tests could in principle be a difference between two formula groups
rather than an association inside either. `sec_fitvar` asks directly, refitting
the model within each group so that no ear is scored against a fit the other
group helped make. Within the 24 ears verified against NAL-NL1 targets the
correlation is -0.31 against -0.33 pooled, and the groups differ in neither the
deviation from target (4.56 against 5.63 dB, p 0.283) nor the residual (+1.08
against -0.62 dB, p 0.478); the nine NAL-NL2 ears are printed and are too few to
read. This is a robustness check on a number section 8.3 already decided, not a
test of its own: it was devised after the formulas were found, it cannot change
the section 8.3 verdict either way, and section 4.5 states in the text that it
was not prespecified. The manuscript's three figures for it are read back out of
the prose and compared with the computed values, as the rest of section 4.5
already is.

## 8.1 Why this needs fixing in advance

Section 4.5 sets fitting variability aside as an explanation for the
unexplained variance, and that conclusion presently rests on 18 to 21 ears.
One of the four tests is at the edge. The frozen baseline, from the 21 ears on
record at a 65 dB SPL input:

| measure | r with the residual | p | n |
|---|---:|---:|---:|
| mean deviation from target | +0.32 | 0.191 | 18 |
| **absolute deviation** | **-0.40** | **0.101** | **18** |
| aided SII | +0.26 | 0.285 | 19 |
| aided sensation level | +0.16 | 0.524 | 18 |

The absolute deviation misses the p < 0.10 screen by 0.001, and its sign is the
one that would undermine the claim: a larger absolute deviation goes with a
measured benefit below the predicted value, which is what fitting variability
would do. Doubling the sample could easily push it through. If it does, there
will be an obvious temptation to attribute it to a few poorly fitted ears or to
switch to the signed deviation, which does not show the effect. This section
removes that option.

Fitting accuracy itself, also frozen: 122 ear-frequencies, mean deviation
-2.1 dB, SD 4.4 dB, within 5 dB of target at 76%, beyond 10 dB at 4%.

## 8.2 Frozen definitions

Computed at 1, 2 and 4 kHz only, from the sheet named `65`:

- **deviation from target** = mean over those frequencies of (Lab - Target).
- **absolute deviation** = mean over those frequencies of |Lab - Target|.
- **aided SII** = the sheet's aided speech intelligibility index.
- **aided sensation level** = mean over those frequencies of (Lab - threshold).
- **residual** = measured benefit minus the leave-one-out prediction of the
  pre-fitting model `wPTA + PTA3 + PC`, fitted on the ears available for that
  comparison.

The frequency set is frozen at 1, 2 and 4 kHz. The screen is the two-sided
Pearson correlation with the residual, at p < 0.10, which is deliberately
lenient because the claim being tested is a null.

## 8.3 Decision rule

Rerun `sec_fitting` and `sec_fitvar` on all available ears once the sheet is
complete, and report every one of the four measures whatever the outcome.

**The set-aside stands** only if all four still miss p < 0.10 and no measure
added to the pre-fitting model raises cross-validated R-squared.

**The set-aside fails** if any of the four reaches p < 0.10, or if adding any
of them to the pre-fitting model raises cross-validated R-squared. Section 4.5's
third paragraph is then rewritten to state that fitting variability accounts
for part of the residual, and the conclusion that the limit is the pre-fitting
predictors is qualified accordingly in section 4.5, section 5 and the abstract.
That outcome is a finding and is reported as one, not as a caveat.

## 8.4 What will not be done

- No change to the frequency set, the measures, the screen or the 0.10
  threshold after the new ears are seen.
- No substitution of the signed deviation for the absolute deviation, or the
  reverse, on the basis of which one shows an effect.
- No exclusion of influential or poorly fitted ears. An ear is excluded only
  for missing data, and the count is reported.
- No reporting of the surviving tests without the failing one.

## 8.5 Also required on arrival

The descriptive figures in section 4.5 (n, mean deviation, SD, the 76% and 4%)
must be recomputed and the text updated. `sec_fitting` prints a line comparing
them with the quoted values for exactly this reason.
