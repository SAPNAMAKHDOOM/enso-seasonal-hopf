# enso-seasonal-hopf
Seasonal forcing and stability boundaries in a toy ENSO recharge oscillator (Floquet analysis, Python)
enso-seasonal-hopf
Toy study: when the growth term of a linear recharge oscillator varies seasonally, when does its stability boundary move?

Model: dx/dt = A(t) x, A(t) = [[R0 + R1 cos(Wt), g], [-a, -r0]], period 12 months, rates per month.
Stability comes from Floquet multipliers of the monodromy matrix, not from the instantaneous sign of any term.

Files
seasonal_hopf.py: monodromy matrix, Floquet growth rate, bisection for the critical R0 (general: both terms can vary, with phases)

modulation_number.py: the test below

modulation_number_collapse.png: results

boundary_vs_amplitude.png: first exploratory figure (g = a = 0.5, natural period about 14 months, not ENSO-like)

Finding
Define Lambda = R1 / (2|W - 2 w0|), where w0 is the natural frequency of the mean system.

Lambda below 1: the boundary stays at mean(R) = mean(r) (no shift).

Lambda above 1: the multipliers become real and the boundary moves.

Natural periods of 34, 40, 48 and 60 months give an onset ratio of about 1.04 to 1.2, so the collapse is approximate, not exact.

Far above onset, shift/R1 approaches about 0.44 for all four periods.

Limits
Linear toy model with arbitrary parameters, not calibrated to the ocean-atmosphere system.

The amplitudes needed (R1 of 0.25 to 1.9 per month, against r0 = 0.05) are far larger than a realistic seasonal cycle. In a linear model a realistic seasonal cycle does not move the boundary, so the interesting case needs the nonlinear terms.

Not checked against the Hill/Mathieu equation literature. The scaling may be a known result in another form.
