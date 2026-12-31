# Protocol of the experiments

Model for the simulations: the model of the paper with Gaussian noise of level 1. Seeds are fixed in the scripts.

## 1. Checks of the theory
- Lemma 1 (`lemma1.py`): 27 cases, three envelopes (20/80, 50/50, 90/10), r/w = 1.3, 2, 4 and horizons 20, 33, 47; the sum of squares of the exact quadratic program against the formula.
- Law (`law.py`): least favourable stream, w = 0.02, r/w = 1.05, 1.1, 1.25, 2, 4; gamma = 10^4, 10^6, 10^8; scan with the shape of r/w, lags on a geometric grid (ratio 1.03), formula threshold; 2,000 runs per point.
- Price of tolerance (`price_of_tolerance.py`): r/w = 1.5, 2, 3, 5, 10; gamma = 10^4, 10^6, 10^12; 512 lags; delays with and without drift; 2,000 runs per arm.
- Level jumps (`level_jumps.py`): r = 3w, w = 0.03, Lambda = 1.8 (hiding time 30 steps) and Lambda = 0; 2,000 runs.

Sections 2 to 4 use gamma = 10^4 and a horizon of 2 gamma = 20,000 steps.

## 2. Detectors at equal false-alarm probability (Table II)
- Every detector is a statistic in cone coordinates. Its largest false-alarm probability is on the path that is constant there, so each threshold is the median of the largest value over 20,000 steps in 2,000 runs of pure noise.
- Fault: on the least favourable base; r/w = 1.1, 1.25, 1.5, 2, 4, 10; w is set so that k* = 40 steps; 1,024 steps of history; 4,000 runs per point.
- Detectors: the scan with known shape and with 12 shapes (lags 1 to 256); the trend scan (windows 3 to 512); the two-block scan (blocks 1 to 256); the squared distance of the last 200 points from their best nondecreasing fit; one slope window (30, 40, 50, 60, 70, 80 or 100 points); an adaptive chart (weight 1/20, 1/30, 1/40, 1/60 or 1/100; mean of the last 7, 15, 25 or 35 points). For the last two, the setting that is best at r = 2w is reported.
- The settings of the last three detectors were chosen after an independent check had shown that the first adaptive chart (weight 1/20, 7 points) was badly tuned. Its results are kept in `detectors_results.json`.
- `high_thresholds.txt`: the same detectors at common thresholds 4.67, 6.1, 8, 12 and 16 (2,000 runs).

## 3. False alarms (Section VIII-A)
The 12-shape scan on 2,000 runs each of: constant path; path rising at w = 0.0502; path switching between the extreme speeds every 40 steps on average; uniform noise; t noise with 5 degrees of freedom; autoregressive noise (0.3) with and without the long-run variance.

## 4. References that follow the data (supplementary table)
Tracker gain 0.1; speed caps 0.5, 0.1 and 0.05; alarm level 4.69; gate level = 99 % quantile of the scan on pure noise; 1,000 runs. Compared: gated, frozen at the alarm, not gated. The paper shows caps 0.5 and 0.05.

## 5. Photovoltaic streams (Table IV; supplement, Table S3 and Section S5; `photovoltaic/`)
- Streams: four arrays in Alice Springs (measured energy divided by the energy that a pvlib model predicts from the weather) and 24 further streams on energy over insolation. Outage days are removed. A day on which the index is below half of its expected value also counts as an outage.
- First 60 % of each stream: long-run noise level, envelope (1st and 99th percentiles of 90-day slopes; narrower envelope: 10th and 90th), thresholds. Then frozen.
- Last 40 %: runs of 365 days with onsets every 30 valid days. Faults: ramps of 2 and 5 % per year and 0.05, 0.1, 0.2 and 0.5 % per day; steps of 3, 5 and 10 %; no fault; and a ramp of 0.01 % per year as a check (it must not change the alarm share, and it does not).
- Thresholds: (a) the largest value in the training period; (b) the 90 % quantile of the largest values of those no-fault runs of the same stream that do not overlap the tested run.
- Fixed after a first look at the data: the narrower envelope, the outage rule at half of the expected value (one array, AS33, has almost a year of dead output in the test period), and threshold (b). An earlier version of (b) used all no-fault runs of the stream. Overlapping runs share their largest value, so any fault, however small, then set off a whole group of runs. That version is not used.

## 6. Price of tolerance on measured noise (Section VI-B, Table III, `photovoltaic/7_price_on_measured_noise.py`)
This protocol was written before the experiment was run and was not changed afterwards.
- Question: on real measurement noise, does the delay of the scan grow with the tolerated drift as the theory predicts, that is, with the effective rate r - sqrt(r a) on a base that rises by a per step in cone coordinates?
- Data: the four arrays in Alice Springs after steps 1 and 3; daily log index in per cent; outage days and dead days (index below -69.3) removed, as in step 4. The whole record of each array is used.
- Noise: the centred moving median over 181 valid days (at least 60 days in the window) is subtracted within each jump-free segment, so that the only drift is the one that is added. The series is divided by its long-run noise level, computed as in step 3. All rates below are in noise units per day.
- Envelope: rho_- = rho_+ = 0.025, so w = 0.05.
- Normal bases, in cone coordinates z = y + rho_- t: (A) level falling at full speed, slope 0; (B) constant level, slope w/2; (C) least favourable base, slope w, the level rising at full speed before and after the onset. Inside the window of the matched template, C is the base of the V twin.
- Faults: ramps with r/w = 1.5, 2, 4 and 8 from the day after the onset. Onsets every 30 valid days from day 730 to 366 days before the end; each run is followed for 365 days.
- Detectors: the scan with 12 shapes and lags 1 to 512; the trend scan with windows of 3 to 512 days.
- Thresholds: the target is an alarm in 10 % of the no-fault runs on the worst normal path (A). Each run is judged by the 90 % quantile of the largest values of those no-fault runs on base A of the same array whose onsets are more than 455 days away.
- Reported: for each array, base, rate and detector, the share of runs with an alarm and the median delay. Tests: (1) the ratio of the median delays on bases C and A, and B and A, against (1 - sqrt(w/r))^(-2/3) and (1 - sqrt(w/(2r)))^(-2/3), which do not depend on the threshold or the noise level, with the prediction of the naive margin (1 - w/r)^(-2/3) beside them; (2) the median delay against the lag at which the mean of the scan reaches the median threshold x, (3 x^2 / (r - sqrt(r a))^2)^(1/3); (3) the share of no-fault runs with an alarm on bases B and C.
- Runs overlap, so shares and medians are descriptive. Intervals: bootstrap over the runs of an array in blocks of 13 consecutive onsets, 2,000 resamples, seed 20261230.
- Robustness, fixed in advance: the experiment is repeated with detrending windows of 91 and 365 days. The 181-day result is the main one.

## 7. Drift outside the envelope (Section VI-C, supplementary table, `photovoltaic/8_envelope_excursions.py`)
- For the 1/99 envelope of section 5: the share of 90-day windows whose least-squares slope lies outside the envelope, in the training period (2 % by construction) and in the test period of the four arrays in Alice Springs. Windows and slopes are computed as in step 3.
- The no-fault runs of section 5 (threshold (b), target 10 %) are split by whether the run contains a 90-day window that falls faster than rho_-, and the share with an alarm is given for each part and each detector.
