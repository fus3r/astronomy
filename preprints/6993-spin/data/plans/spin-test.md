# TESS test definition

27 December 2026 UTC, after extraction in sector 43 and before accessing any held-out flux. Sector 43 shows a moving source within 0.14 pixels of the predicted center. In development the retrograde template removed 24% of weighted variance and the prograde template 9%. No phase or period adjustments. The files listed in `spin-test.sha256` specify the method.

* Use quality zero, other cadences 3.3–7.35 pixels away and within three days for background. Mask the object on references. Align the integer crops and fit small local background, scale and image derivative differences. The main extraction is a fixed circular sum of two Gaussians with widths 0.7 and 1.4 pixels and peak ratio 0.13, with a fitted constant, within 3.5 pixels. Reject poor coverage as in the code.
* Evaluate at exposure center after subtracting TIMECORR, using spacecraft position from Horizons. Subtract the weighted daily mean of data and each template. Use the same robust weights for each sense. Allow a nonnegative amplitude for each detector sequence.
* Report fraction of weighted residual sum of squares removed by each signal. Positive **retrograde minus prograde** favors the negative latitude solution. Show sectors and all reserved data, with whole-day resampling across cameras. Confidence ranges describe day-to-day scatter conditional on these two frozen predictions and weights.
* Controls at detector x offsets of ±4 pixels, also predictions shifted by an eighth of a full rotation. Shifted positive-pole prediction need not be orthogonal to the unshifted negative-pole prediction. Injections and model variants follow as sensitivity tests.

