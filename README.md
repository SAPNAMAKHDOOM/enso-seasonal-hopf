# enso-seasonal-hopf

Toy study: when the growth term of a linear recharge oscillator varies seasonally, when does its stability boundary move?

**Model:** dx/dt = A(t) x, with A(t) = [[R0 + R1 cos(Wt), g], [-a, -r0]]. The period is 12 months and rates are per month.

Stability comes from the Floquet multipliers of the monodromy matrix, not from the instantaneous sign of any term.

## Files

- `seasonal_hopf.py`: monodromy matrix, Floquet growth rate, and bisection for the critical R0 (general: both terms can vary, with phases)
- `modulation_number.py`: the test described below
- `modulation_number_collapse.png`: results of the test
- `boundary_vs_amplitude.png`: first exploratory figure (g = a = 0.5, natural period about 14 months, not ENSO-like)
- `requirement.txt`: numpy, scipy, matplotlib

## How to run
pip install -r requirement.txt
python modulation_number.py

The script takes about 30 to 60 seconds and prints the boundary shift for four natural periods.

## Finding

Define Lambda = R1 / (2|W - 2 w0|), where W is the annual frequency and w0 is the natural frequency of the mean system.

- Lambda below 1: the boundary stays at mean(R) = mean(r), so there is no shift.
- Lambda above 1: the multipliers become real and the boundary moves.
- Natural periods of 34, 40, 48 and 60 months give an onset ratio of about 1.04 to 1.2, so the collapse is approximate, not exact.
- Far above onset, shift/R1 approaches about 0.44 for all four periods.

![Seasonal modulation number collapse](modulation_number_collapse.png)

## Limits

- This is a linear toy model with arbitrary parameters, not calibrated to the ocean-atmosphere system.
- The amplitudes needed (R1 of 0.25 to 1.9 per month, against r0 = 0.05) are far larger than a realistic seasonal cycle. In a linear model a realistic seasonal cycle does not move the boundary, so the interesting case needs the nonlinear terms.
- Not checked against the Hill/Mathieu equation literature. The scaling may be a known result in another form.
- Only the growth term R varies in the test. Both terms and phase offsets are available in `seasonal_hopf.py` but not scanned.

## Next

Add a cubic term, track the limit cycle, and scan the seasonal amplitude and phase of both terms.

## License

MIT. See `LICENSE`.
